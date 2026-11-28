"""Phase C/D of the ICA best-practice track: rebuild rasters with the
FROZEN removal sets, fit with the code-faithful NCC port, run the
5-cell stability grid on the 4 awake days.

Reads ONLY frozen pick files (outputs/ica_visual_picks_<day>_<condition>.json,
new format with reza_picks + agent_additions + components_removed).
Nothing runs for a scan whose pick file is missing: that scan is
reported as NOT FROZEN and skipped.

Per scan (20 scans; the 20120802PF Session3 recovery_open segment
EXISTS after the cache correction of 2026-11-26: Session3 T=1,002,598,
RecoveryEyesOpened-Start=-100, RecoveryEyesOpened-End=1,000,901, clamped
to [0, 1000901] = 1000.9 s genuine segment. The old (128,0) file was a
stale pilot-cache artifact of a negative-start slicing bug, not missing
data; it is fitted like every other scan):
  1. Load the day zip, MNE filter the session (1-120 Hz + 50-250 Hz
     notches, FIR, zero-phase, per-channel z-score over the session).
  2. Fit FastICA(n_components=128, random_state=0, max_iter=500,
     tol=1e-4, whiten='unit-variance') on a random 100,000-point
     subsample (seed 0) of the full filtered session. Transform the
     condition segment only. (Same settings as Phase A and the blind
     pack, so component numbering matches the pick files.)
  3. Build TWO whole-brain coherence rasters (threshold 4 SD, R 0.75,
     1-ms bins): baseline remove-0, and the frozen-removal raster
     (removed source rows zeroed, inverse-transformed). The remove-0
     raster is the clean comparator for the same scan under the same
     (fixed-denominator) code.
  4. Fit with scripts/ncc_matlab.py via run_core_codefaithful_beast
     .fit_row (seed 12345, full fit): whole128 + FPN-noPCC + FTN-noPCC
     + PHZ-DISJOINT + GNW-DISJOINT on the removal raster; whole128
     only on the baseline raster.

Stability grid (awake-open only, all 4 days, FILTERING_PROTOCOL.md §4):
  5 cells per day, SAME frozen removal set: thresholds 3, 3.5, 4, 4.25
  at 1-ms bins, plus 2-ms bins at threshold 4. Threshold-4/1-ms is
  the Phase C raster (reused). The other three thresholds are rebuilt
  with the frozen removals. Fits via run_threshold_bin_grid_beast
  .fit_row (same code-faithful fit, handles threshold + binning):
  whole128 + FPN-noPCC + FTN-noPCC per cell. Binning rule: sum of
  consecutive 1-ms bins, trailing partial bin dropped.

Minimum-N rule: no exponent fit for N < 16 channels, or < 500
avalanches, or < 100 fitted points (enforced inside fit_row; such
rows carry descriptive stats only).

Outputs (on Beast):
  outputs/ica_bestpractice_results.csv (one row per scan/group/set/cell)
  outputs/ica_bestpractice_results.jsonl (same rows, append-only)
  ncc_matlab_runs/ica_bestpractice/<tag>_seed12345.json (per-row detail)
  ncc_matlab_runs/ica_bestpractice/rasters/<day>_<sess>_<cond>_<set>_thr<thr>.npy
  ncc_matlab_runs/ica_bestpractice/run.log
Resume: rows whose per-row JSON already exists are skipped unless
--force is passed. Rasters are reused if the .npy already exists.

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_ica_bestpractice_phaseCD.py > ncc_matlab_runs/ica_bestpractice/run.log 2>&1 &
"""
import argparse
import csv
import io
import json
import os
import sys
import time
import warnings
import zipfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import ncc_matlab as nm  # noqa: F401 (parity import, as in the sensitivity run)
import run_core_codefaithful_beast as core
import run_threshold_bin_grid_beast as gridmod
from pipeline import load_day_zip, filter_session_mne, coherence_raster
from scipy.io import loadmat

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "ncc_matlab_runs", "ica_bestpractice")
RASTERDIR = os.path.join(OUTDIR, "rasters")
CSV_PATH = os.path.join(BASE, "outputs", "ica_bestpractice_results.csv")
JSONL_PATH = os.path.join(BASE, "outputs", "ica_bestpractice_results.jsonl")
PICKDIR = os.path.join(BASE, "outputs")

SEED = 12345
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
# condition label for the Varley table lookup in core.fit_row
COND_LABEL = {"awake_open": "awake", "awake_closed": "awake_closed",
              "anesthetized": None,  # drug filled per day below
              "recovery_open": "recovery", "recovery_closed": "recovery_closed"}
GROUPS_MAIN = ["whole128", "FPN-noPCC", "FTN-noPCC", "PHZ-DISJOINT", "GNW-DISJOINT"]
GROUPS_GRID = ["whole128", "FPN-noPCC", "FTN-noPCC"]
GRID_CELLS = [(3.0, 1), (3.5, 1), (4.0, 1), (4.25, 1), (4.0, 2)]


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def drug_of(day):
    return "propofol" if "PF" in day else "ketamine"


def cond_label(day, cond):
    if cond == "anesthetized":
        return drug_of(day)
    return COND_LABEL[cond]


def load_pick(day, cond):
    path = os.path.join(PICKDIR, f"ica_visual_picks_{day}_{cond}.json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def build_raster(ica, Sseg, removed, threshold):
    """Zero removed source rows, inverse-transform, coherence raster."""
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
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--grid-only", action="store_true",
                    help="skip Phase C; run only the awake stability grid")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(RASTERDIR, exist_ok=True)
    runlog = os.path.join(OUTDIR, "run.log")
    clog = os.path.join(OUTDIR, "candidates.jsonl")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log(f"== ICA best-practice Phase C/D: seed {SEED} force={args.force} "
        f"grid_only={args.grid_only}")
    groups = core.load_groups()
    for name, chs in sorted(groups.items()):
        if name in GROUPS_MAIN:
            log(f"group {name}: N={len(chs)}")

    rows = []
    if os.path.exists(JSONL_PATH) and not args.force:
        with open(JSONL_PATH) as f:
            for line in f:
                if line.strip():
                    rows.append(json.loads(line))
        log(f"resumed {len(rows)} rows from {JSONL_PATH}")

    def row_path(tag):
        return os.path.join(OUTDIR, f"{tag}_seed{SEED}.json")

    def save_row(row, detail, tag):
        with open(row_path(tag), "w") as f:
            json.dump(detail, f, indent=1)
        rows.append(row)
        with open(JSONL_PATH, "a") as f:
            f.write(json.dumps(row) + "\n")
        with open(CSV_PATH, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CSV_COLS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in CSV_COLS})
        log(f"  SAVED {tag} tau={row.get('tau')} alpha={row.get('alpha')}")

    def fit_and_save(day, sess, cond, kind, group, R_full, raster_source,
                     raster_path_str, ica_set, removed, threshold, bin_ms,
                     tag, use_grid_fit=False, Rc=None):
        if not args.force and os.path.exists(row_path(tag)):
            log(f"  SKIP done {tag}")
            return
        if use_grid_fit:
            row, det = gridmod.fit_row(
                day, group, groups[group], Rc, bin_ms, threshold,
                raster_source, raster_path_str, 0, 0, log, clog)
            row["kind"] = kind
            row["session"] = sess
            row["condition"] = cond_label(day, cond)
        else:
            row, det = core.fit_row(
                day, sess, cond_label(day, cond), kind, group,
                groups[group], R_full, raster_source, raster_path_str,
                SEED, log, clog, do_full=True)
            row["bin_ms"] = int(bin_ms)
        row["ica"] = True
        row["ica_set"] = ica_set
        row["ica_removed"] = json.dumps(removed)
        row["ica_n_removed"] = len(removed)
        row["threshold"] = float(threshold)
        det["ica_set"] = ica_set
        det["ica_removed"] = removed
        det["tag"] = tag
        save_row(row, det, tag)

    # ---- Phase C: per-scan thr4 fits (removal + baseline) ----
    # ---- Phase D: awake stability grid ----
    # Both phases need the same per-day/session ICA + segment sources,
    # so they run inside one pass over days/sessions.
    for day in DAYS:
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
                    continue
                a = max(0, int(conds[la])); b = min(Zfull.shape[1], int(conds[lb]))
                if b <= a:
                    log(f"     {cond}: EMPTY segment ({conds[la]}:{conds[lb]}) - recorded, not fitted")
                    continue
                pick = load_pick(day, cond)
                if pick is None:
                    log(f"     {cond}: NO FROZEN PICK FILE - skipped")
                    continue
                removed = [int(c) for c in pick["components_removed"]]
                log(f"     {cond}: frozen removals {removed} "
                    f"(reza {pick.get('reza_picks', [])} + added "
                    f"{[x['component'] for x in pick.get('agent_additions', [])]})")
                Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
                Sseg = ica.transform(Zseg.T).T
                log(f"     {cond}: segment {Zseg.shape} ({Zseg.shape[1]/1000:.1f}s)")
                # --- thr4 removal raster (reuse or build) ---
                rpath = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_bestpractice_thr4.0.npy")
                if os.path.exists(rpath) and not args.force:
                    R4 = np.load(rpath)
                    log(f"     raster REUSE thr4 removal: events={int(R4.sum())}")
                else:
                    tb = time.time()
                    R4 = build_raster(ica, Sseg, removed, 4.0)
                    np.save(rpath, R4)
                    log(f"     raster BUILT thr4 removal: shape={R4.shape} events={int(R4.sum())} ({time.time()-tb:.0f}s)")
                if not args.grid_only:
                    # --- baseline remove-0 raster (whole128 fit only) ---
                    bpath = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_baseline_remove0_thr4.0.npy")
                    if os.path.exists(bpath) and not args.force:
                        R0 = np.load(bpath)
                        log(f"     raster REUSE thr4 baseline: events={int(R0.sum())}")
                    else:
                        tb = time.time()
                        R0 = build_raster(ica, Sseg, [], 4.0)
                        np.save(bpath, R0)
                        log(f"     raster BUILT thr4 baseline: shape={R0.shape} events={int(R0.sum())} ({time.time()-tb:.0f}s)")
                    tag0 = f"{day}_{sess}_{cond}_whole128_baseline_remove0_thr4_bin1"
                    fit_and_save(day, sess, cond, "ica_bestpractice_baseline",
                                 "whole128", R0, "ours_port_ica_removed", bpath,
                                 "baseline_remove0", [], 4.0, 1, tag0)
                    del R0
                    for gname in GROUPS_MAIN:
                        tag = f"{day}_{sess}_{cond}_{gname}_bestpractice_thr4_bin1"
                        fit_and_save(day, sess, cond, "ica_bestpractice",
                                     gname, R4, "ours_port_ica_removed", rpath,
                                     "bestpractice", removed, 4.0, 1, tag)
                # --- Phase D grid (awake-open only) ---
                if cond == "awake_open":
                    rasters = {4.0: R4}
                    for thr, bin_ms in GRID_CELLS:
                        if thr == 4.0 and bin_ms == 1:
                            continue
                        if bin_ms == 2:
                            continue  # binned from the thr4 raster below
                        gp = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_bestpractice_thr{thr}.npy")
                        if os.path.exists(gp) and not args.force:
                            rasters[thr] = np.load(gp)
                            log(f"     grid raster REUSE thr{thr}: events={int(rasters[thr].sum())}")
                        else:
                            tb = time.time()
                            rasters[thr] = build_raster(ica, Sseg, removed, thr)
                            np.save(gp, rasters[thr])
                            log(f"     grid raster BUILT thr{thr}: shape={rasters[thr].shape} events={int(rasters[thr].sum())} ({time.time()-tb:.0f}s)")
                    for thr, bin_ms in GRID_CELLS:
                        R1 = rasters[thr]
                        if bin_ms == 1:
                            Rc, n_drop, tail_lost = R1.astype(np.int16), 0, 0
                        else:
                            Rc, n_drop, tail_lost = gridmod.bin_raster_counts(R1, bin_ms)
                        rp = os.path.join(RASTERDIR, f"{day}_{sess}_{cond}_bestpractice_thr{thr}.npy") if thr != 4.0 else rpath
                        for gname in GROUPS_GRID:
                            tag = f"{day}_{sess}_{cond}_{gname}_bestpractice_thr{thr}_bin{bin_ms}"
                            fit_and_save(day, sess, cond, "ica_bestpractice_grid",
                                         gname, R1, "ours_port_ica_removed", rp,
                                         "bestpractice", removed, thr, bin_ms, tag,
                                         use_grid_fit=True, Rc=Rc)
                        del Rc
                    for thr in list(rasters):
                        if thr != 4.0:
                            del rasters[thr]
                del Sseg, Zseg, R4
            del Zfull, ica
        del days
    log(f"== ALL DONE in {time.time() - t0:.0f}s; {len(rows)} rows in {CSV_PATH}")


CSV_COLS = [
    "day", "session", "condition", "kind", "group", "n_channels",
    "raster_source", "raster_path", "method", "filter", "ica",
    "ica_set", "ica_removed", "ica_n_removed",
    "threshold", "bin_ms", "seed", "n_events", "n_bins",
    "event_rate_per_ms", "n_avalanches", "mean_size", "max_size",
    "mean_duration_ms", "max_duration_ms", "exponent_not_estimable",
    "exponent_reason", "tau", "tau_xmin", "tau_xmax", "tau_p_final",
    "tau_p_search", "tau_ks", "tau_sigmaTau", "tau_accepted",
    "tau_ranges_tested", "size_n_fit", "alpha", "alpha_xmin",
    "alpha_xmax", "alpha_p_final", "alpha_p_search", "alpha_ks",
    "alpha_sigmaTau", "alpha_accepted", "alpha_ranges_tested",
    "dur_n_fit", "inv_svz_reg", "inv_svz_reg_se", "inv_svz_reg_durmin",
    "inv_svz_reg_durmax", "inv_svz_pred", "exp_rel_pct_diff",
    "inv_svz_collapse", "collapse_error", "collapse_secondDrv",
    "collapse_std", "collapse_n_profiles", "brestimate_br",
    "brestimate_brsimple", "brestimate_amplitude", "varley_tau",
    "varley_alpha",
]

if __name__ == "__main__":
    main()
