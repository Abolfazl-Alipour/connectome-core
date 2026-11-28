"""MR estimator on cleaned monkey data, conditions x subnetworks.

DESCRIPTIVE ONLY. No criticality verdict language anywhere: no tau/alpha,
no exponent relation, no claim about criticality. The gate still blocks
any monkey criticality claim.

Data flow (same as scripts/run_ica_bestpractice_phaseCD.py, copied, not
imported): load the day zip, MNE filter the session (1-120 Hz + 50-250 Hz
notches, per-channel z-score), fit FastICA(n_components=128,
random_state=0, max_iter=500, tol=1e-4, whiten='unit-variance') on a
random 100,000-point subsample (seed 0), transform the condition segment
only, zero the removed components from the FROZEN pick files
(outputs/ica_visual_picks_<day>_<condition>.json), inverse-transform to
cleaned continuous data, then build the raster with the NEW per-pulse
coherence_raster from pipeline (threshold 4 SD, R 0.75, 1-ms bins).

Do NOT use coherence_raster_segmax (old), do NOT use the old EM
preprocessing, and do NOT reuse the cached rasters in
ncc_matlab_runs/ica_bestpractice/rasters/ (built with the old segmax
raster). New rasters go to mr_cleaned_monkey/rasters/.

One whole128 raster is built per scan; subnetwork rows are subsets of
its rows (coherence propagation is computed on the full channel set).

Estimator: pipeline.branching_estimates(raster) -> (beggs, mr, n_inside).
MR is the Wilting-Priesemann slope of E[a_{t+1}|a_t] vs a_t; Beggs is the
mean within-avalanche a_{t+1}/a_t.

Usage (on Beast, from the connectome-neurotycho dir):
  python3 scripts/run_mr_cleaned_monkey.py --day 20120730PF [--force]
Resume: rasters are reused if the .npy already exists; CSV rows are
appended incrementally, so a re-run skips finished cells.
"""
import argparse
import csv
import json
import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import (  # noqa: E402
    load_day_zip, filter_session_mne, coherence_raster, branching_estimates,
)

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "mr_cleaned_monkey")
RASTERDIR = os.path.join(OUTDIR, "rasters")
PICKDIR = os.path.join(BASE, "outputs")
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
            "n_events", "n_inside_bins", "n_channels", "duration_s",
            "n_removed", "removed_components", "pending_0813",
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
    path = os.path.join(PICKDIR, f"ica_visual_picks_{day}_{cond}.json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def build_cleaned_raster(ica, Sseg, removed, threshold):
    """Zero removed source rows, inverse-transform, NEW per-pulse raster."""
    Sc = Sseg.copy()
    if removed:
        Sc[np.asarray(removed, dtype=int), :] = 0.0
    Zc = ica.inverse_transform(Sc.T).T
    del Sc
    R = coherence_raster(np.ascontiguousarray(Zc, dtype=np.float64),
                         threshold=threshold, R=0.75)
    del Zc
    return R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--day", required=True, choices=DAYS)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    day = args.day
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(RASTERDIR, exist_ok=True)
    runlog = os.path.join(OUTDIR, f"run_{day}.log")
    csv_path = os.path.join(OUTDIR, f"mr_results_{day}.csv")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log(f"== MR cleaned monkey, day {day} force={args.force}")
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
                       "n_events": "", "n_inside_bins": "",
                       "n_channels": len(groups[gname]), "duration_s": "",
                       "n_removed": "", "removed_components": "",
                       "pending_0813": 1 if day == "20120813KT" else 0,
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
        from sklearn.decomposition import FastICA
        from sklearn.exceptions import ConvergenceWarning
        rng = np.random.default_rng(0)
        Tfull = Zfull.shape[1]
        idx = rng.choice(Tfull, size=min(100000, Tfull),
                         replace=False) if Tfull > 100000 else np.arange(Tfull)
        ica = FastICA(n_components=128, random_state=0, max_iter=500,
                      tol=1e-4, whiten="unit-variance")
        t1 = time.time()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            ica.fit(Zfull[:, idx].T)
        converged = not any(issubclass(w.category, ConvergenceWarning)
                            for w in caught)
        log(f"     FastICA fitted (seed 0): converged={converged} ({time.time()-t1:.0f}s)")
        for cond, (la, lb) in CUTS.get(sess, {}).items():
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
                missing_row(sess, cond, "NO FROZEN PICK FILE")
                continue
            removed = [int(c) for c in pick["components_removed"]]
            log(f"     {cond}: frozen removals {removed}")
            Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
            Sseg = ica.transform(Zseg.T).T
            log(f"     {cond}: segment {Zseg.shape} ({Zseg.shape[1]/1000:.1f}s)")
            rpath = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_cleaned_thr4.0.npy")
            if os.path.exists(rpath) and not args.force:
                R = np.load(rpath)
                log(f"     raster REUSE thr4 cleaned: events={int(R.sum())}")
            else:
                tb = time.time()
                R = build_cleaned_raster(ica, Sseg, removed, 4.0)
                np.save(rpath, R)
                log(f"     raster BUILT thr4 cleaned: shape={R.shape} "
                    f"events={int(R.sum())} ({time.time()-tb:.0f}s)")
            del Sseg, Zseg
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
                           "n_inside_bins": int(n_inside),
                           "n_channels": len(chs), "duration_s": round(dur_s, 1),
                           "n_removed": len(removed),
                           "removed_components": json.dumps(removed),
                           "pending_0813": 1 if day == "20120813KT" else 0,
                           "missing": 0, "missing_reason": ""})
                done.add((cond, gname))
                log(f"     {cond} {gname}: MR={mr:.4f} Beggs={beggs:.4f} "
                    f"events={int(Rsub.sum())} n_inside={int(n_inside)}")
            del R
        del Zfull, ica
    log(f"== day {day} DONE ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
