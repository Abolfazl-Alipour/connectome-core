"""MR estimator on per-condition cleaned monkey data, conditions x subnetworks.

DESCRIPTIVE ONLY. No criticality verdict language anywhere: no tau/alpha,
no exponent relation, no claim about criticality. The gate still blocks
any monkey criticality claim.

Data flow (Reza order Nov 27 2026, per-condition ICA): load the day zip,
MNE filter the SESSION (1-120 Hz + 50-250 Hz notches, per-channel
z-score) exactly as Phase A, cut to the condition segment AFTER filtering
(filtering a cut segment directly would put FIR edge transients at both
cut boundaries), LOAD the saved per-condition ICA fit from
outputs/ica_percondition/ica_fits/ica_<day>_<sess>_<cond>.npz (DO NOT
refit ICA), reconstruct sources S = (Z - mean_) @ components_.T, zero the
removed components from outputs/ica_percondition/ica_percondition_picks_
<day>_<cond>.json, inverse-transform Z_clean = S_clean @ mixing_.T +
mean_, then build the raster with the NEW per-pulse coherence_raster
from pipeline (threshold 4 SD, R 0.75, 1-ms bins).

Do NOT use coherence_raster_segmax (old), do NOT use the old EM
preprocessing, do NOT use the per-session fits or the per-session
rules-only sets (outputs/ica_rules_only/), and do NOT reuse the cached
rasters in ncc_matlab_runs/ica_bestpractice/rasters/ (built with the old
segmax raster) or any raster in mr_cleaned_monkey/ (retired old-pick
outputs). New rasters go to mr_percondition/rasters/.

Component identities are per-condition: the old 0813 component 74/101
calls do NOT apply and are not carried forward.

One whole128 raster is built per scan; subnetwork rows are subsets of
its rows (coherence propagation is computed on the full channel set).

Estimator: pipeline.branching_estimates(raster) -> (beggs, mr, n_inside).
MR is the Wilting-Priesemann slope of E[a_{t+1}|a_t] vs a_t; Beggs is the
mean within-avalanche a_{t+1}/a_t. mean_size = total events / number of
avalanches (consecutive non-empty 1-ms bins) in the subnetwork raster.

Usage (on Beast, from the connectome-neurotycho dir):
  python3 scripts/run_mr_percondition.py --day 20120730PF [--force]
  python3 scripts/run_mr_percondition.py --day 20120813KT --cond awake_open  # smoke test
Resume: rasters are reused if the .npy already exists; CSV rows are
appended incrementally, so a re-run skips finished cells.
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import (  # noqa: E402
    load_day_zip, filter_session_mne, coherence_raster, branching_estimates,
)

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "mr_percondition")
RASTERDIR = os.path.join(OUTDIR, "rasters")
PICKDIR = os.path.join(BASE, "outputs", "ica_percondition")
FITDIR = os.path.join(PICKDIR, "ica_fits")
ALT = os.path.join(BASE, "outputs", "alternative_sets")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip",
             "20120719KT": "20120719KT_Chibi.zip",
             "20120813KT": "20120813KT_Chibi.zip"}
CUTS = {
    "Session1": {"awake_open": ("AwakeEyesOpened-Start", "AwakeEyesOpened-End"),
                 "awake_closed": ("AwakeEyesClosed-Start", "AwakeEyesClosed-End")},
    "Session2": {"anesthetized": ("Anesthetized-Start", "Anesthetized-End"),
                 "recovery_closed": ("RecoveryEyesClosed-Start", "RecoveryEyesClosed-End")},
    "Session3": {"recovery_open": ("RecoveryEyesOpened-Start", "RecoveryEyesOpened-End")},
}
GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]
SET_FILES = {"FPN-noPCC": "ALT-B_FPN-noPCC.csv",
             "FTN-noPCC": "ALT-B_FTN-noPCC.csv"}

CSV_COLS = ["day", "session", "condition", "subnetwork", "mr", "beggs",
            "n_events", "mean_size", "n_inside_bins", "n_channels",
            "duration_s", "n_removed", "removed_components", "cleaning",
            "missing", "missing_reason"]


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in SET_FILES.items():
        chs = []
        with open(os.path.join(ALT, fn)) as f:
            r = csv.DictReader(f)
            for row in r:
                chs.append(int(row["channel"]) - 1)
        groups[name] = np.sort(np.array(chs, dtype=int))
    return groups


def load_pick(day, cond):
    path = os.path.join(PICKDIR, f"ica_percondition_picks_{day}_{cond}.json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def load_fit(day, sess, cond):
    path = os.path.join(FITDIR, f"ica_{day}_{sess}_{cond}.npz")
    if not os.path.exists(path):
        return None, path
    z = np.load(path)
    return {"mixing_": z["mixing_"], "components_": z["components_"],
            "mean_": z["mean_"], "n_iter": int(z["n_iter"]),
            "converged": bool(z["converged"])}, path


def mean_avalanche_size(Rsub):
    """Mean avalanche size: events / number of avalanches (runs of
    non-empty 1-ms bins)."""
    act = Rsub.sum(axis=0) > 0
    if not act.any():
        return 0.0
    n_av = int(np.sum(act & ~np.concatenate(([False], act[:-1]))))
    return float(Rsub.sum()) / n_av if n_av else 0.0


def build_cleaned_raster(fit, Zseg, removed, threshold):
    """Direct-algebra ICA cleaning from the SAVED per-condition fit
    (no refit), then the NEW per-pulse raster."""
    mean_ = fit["mean_"]
    S = (Zseg.T - mean_) @ fit["components_"].T  # (T, 128)
    if removed:
        S[:, np.asarray(removed, dtype=int)] = 0.0
    Zc = (S @ fit["mixing_"].T + mean_).T  # (128, T)
    del S
    R = coherence_raster(np.ascontiguousarray(Zc, dtype=np.float64),
                         threshold=threshold, R=0.75)
    del Zc
    return R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--day", required=True, choices=DAYS)
    ap.add_argument("--cond", default=None,
                    help="run a single condition only (smoke test)")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    day = args.day
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(RASTERDIR, exist_ok=True)
    runlog = os.path.join(OUTDIR, f"run_{day}.log")
    csv_path = os.path.join(OUTDIR, f"mr_results_{day}.csv")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log(f"== MR per-condition cleaning, day {day} cond={args.cond} force={args.force}")
    groups = load_groups()
    for name in GROUPS:
        log(f"group {name}: N={len(groups[name])}")

    done = set()
    if os.path.exists(csv_path) and not args.force:
        with open(csv_path) as f:
            for row in csv.DictReader(f):
                done.add((row["condition"], row["subnetwork"]))
        log(f"resumed {len(done)} done cells from {csv_path}")

    def write_row(row):
        exists = os.path.exists(csv_path)
        with open(csv_path, "a", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CSV_COLS)
            if not exists:
                w.writeheader()
            w.writerow({k: row.get(k) for k in CSV_COLS})

    def missing_row(sess, cond, reason):
        for gname in GROUPS:
            if (cond, gname) in done:
                continue
            write_row({"day": day, "session": sess, "condition": cond,
                       "subnetwork": gname, "mr": "", "beggs": "",
                       "n_events": "", "mean_size": "", "n_inside_bins": "",
                       "n_channels": len(groups[gname]), "duration_s": "",
                       "n_removed": "", "removed_components": "",
                       "cleaning": "per-condition",
                       "missing": 1, "missing_reason": reason})
            done.add((cond, gname))
        log(f"     {cond}: MISSING ({reason})")

    zpath = os.path.join(DATA, DAY_FILES[day])
    log(f"== day {day}")
    days = load_day_zip(zpath)
    for sess in sorted(days):
        dd = days[sess]
        Zfull = filter_session_mne(dd["X"], fs=1000, zscore=True)
        log(f"  -- {sess}: MNE filtered {Zfull.shape}")
        for cond, (la, lb) in CUTS.get(sess, {}).items():
            if args.cond is not None and cond != args.cond:
                continue
            conds = dd["conditions"]
            if la not in conds or lb not in conds:
                missing_row(sess, cond, f"condition bounds {la}/{lb} absent")
                continue
            a = max(0, int(conds[la]))
            b = min(Zfull.shape[1], int(conds[lb]))
            if b <= a:
                missing_row(sess, cond, f"EMPTY segment ({conds[la]}:{conds[lb]})")
                continue
            pick = load_pick(day, cond)
            if pick is None:
                missing_row(sess, cond, "NO PER-CONDITION PICK FILE")
                continue
            removed = [int(c) for c in pick["components_removed"]]
            fit, fit_path = load_fit(day, sess, cond)
            if fit is None:
                missing_row(sess, cond, f"NO PER-CONDITION FIT FILE {fit_path}")
                continue
            ident = float(np.max(np.abs(
                fit["components_"] @ fit["mixing_"] - np.eye(128))))
            log(f"     {cond}: per-condition removals {removed} "
                f"(fit {os.path.basename(fit_path)}, converged={fit['converged']}, "
                f"n_iter={fit['n_iter']}, |C@M-I|max={ident:.2e})")
            Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
            log(f"     {cond}: segment {Zseg.shape} ({Zseg.shape[1]/1000:.1f}s)")
            rpath = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_percond_thr4.0.npy")
            if os.path.exists(rpath) and not args.force:
                R = np.load(rpath)
                log(f"     raster REUSE thr4 per-condition cleaned: events={int(R.sum())}")
            else:
                tb = time.time()
                R = build_cleaned_raster(fit, Zseg, removed, 4.0)
                np.save(rpath, R)
                log(f"     raster BUILT thr4 per-condition cleaned: shape={R.shape} "
                    f"events={int(R.sum())} ({time.time()-tb:.0f}s)")
            del Zseg
            dur_s = R.shape[1] / 1000.0
            for gname in GROUPS:
                if (cond, gname) in done:
                    continue
                chs = groups[gname]
                Rsub = R[chs, :]
                beggs, mr, n_inside = branching_estimates(Rsub)
                write_row({"day": day, "session": sess, "condition": cond,
                           "subnetwork": gname, "mr": mr, "beggs": beggs,
                           "n_events": int(Rsub.sum()),
                           "mean_size": round(mean_avalanche_size(Rsub), 3),
                           "n_inside_bins": int(n_inside),
                           "n_channels": len(chs), "duration_s": round(dur_s, 1),
                           "n_removed": len(removed),
                           "removed_components": json.dumps(removed),
                           "cleaning": "per-condition",
                           "missing": 0, "missing_reason": ""})
                done.add((cond, gname))
                log(f"     {cond} {gname}: MR={mr:.4f} Beggs={beggs:.4f} "
                    f"events={int(Rsub.sum())} mean_size={mean_avalanche_size(Rsub):.2f} "
                    f"n_inside={int(n_inside)}")
            del R
        del Zfull
    log(f"== day {day} DONE ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
