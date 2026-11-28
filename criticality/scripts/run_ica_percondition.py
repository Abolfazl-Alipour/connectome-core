"""Per-condition ICA fits + features + rules-only removal sets.

Reza direct order Nov 27, 2026 (WhatsApp): "cut the time series to each
condition FIRST, then run ICA independently within each condition and
clean up independently within each condition." 20 separate ICA fits
(4 days x 5 conditions). This SUPERSEDES the per-session ICA (one fit
per session, shared mixing vector) and the rules-only recompute on it
(outputs/ica_rules_only/, 164 -> 137) for the MR run. Component
identities no longer match across conditions at all; the 74/101
cross-condition questions dissolve into per-condition rule decisions.

FILTER NOTE: the MNE filter is applied to the full session (exactly as
in Phase A and the MR worker), then the segment is cut. Filtering a cut
segment directly would put FIR edge transients at both cut boundaries.
The CUT that this order changes is the ICA fit: it sees only the
condition segment, never the rest of the session.

ICA FIT per condition: FastICA(n_components=128, random_state=0,
max_iter=500, tol=1e-4, whiten='unit-variance') on a random 100,000-point
subsample (seed 0) of the segment alone. If a segment is shorter than
100,000 points, the full segment is used and flagged. If a segment is
shorter than 16,384 points (128x128, the number of free parameters in
the unmixing matrix), NO fit is forced: the scan is recorded as a
missing cell with its duration and reason.

FEATURES: identical code to scripts/run_ica_bestpractice_phaseA.py
(score_features, same columns and ranks). RULES: identical numeric
rules to scripts/recompute_ica_rules_only.py (R1, R2, R3, R5 numeric
only, R6, R7; R4 deleted; no floor, no override, no cross-condition
rule, no hand forcing, no tuning).

FITTED ICA OBJECTS are saved (mixing_, components_, mean_) so the MR
worker can reuse them WITHOUT refitting:
    S = (Z - mean_) @ components_.T
    Z_clean = S_clean @ mixing_.T + mean_
This identity is verified numerically per scan (max abs diff logged).
If the direct algebra does NOT match the sklearn transform to 1e-9, a
pickled fitted object is saved as well and flagged loudly.

BLINDING: no tau, no alpha, no raster, no avalanche quantity of any kind.
This script does NOT write to ITERATION_LOG.md (the parent appends one
entry at the end; parallel workers must never rewrite the log).

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_ica_percondition.py --day 20120730PF \
    > outputs/ica_percondition/run_20120730PF.log 2>&1 &
One worker per day, 4 in parallel.
"""
import argparse
import csv
import json
import os
import pickle
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from pipeline import load_day_zip, filter_session_mne  # noqa: E402
from run_ica_bestpractice_phaseA import (  # noqa: E402
    score_features, ranks_desc, FEAT_COLS)
from recompute_ica_rules_only import apply_rules, desc_rank  # noqa: E402

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "outputs", "ica_percondition")
FITDIR = os.path.join(OUTDIR, "ica_fits")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip",
             "20120719KT": "20120719KT_Chibi.zip",
             "20120813KT": "20120813KT_Chibi.zip"}
# session -> {condition: (start_label, end_label)} (same as Phase A)
CUTS = {
    "Session1": {"awake_open": ("AwakeEyesOpened-Start", "AwakeEyesOpened-End"),
                 "awake_closed": ("AwakeEyesClosed-Start", "AwakeEyesClosed-End")},
    "Session2": {"anesthetized": ("Anesthetized-Start", "Anesthetized-End"),
                 "recovery_closed": ("RecoveryEyesClosed-Start", "RecoveryEyesClosed-End")},
    "Session3": {"recovery_open": ("RecoveryEyesOpened-Start", "RecoveryEyesOpened-End")},
}
SUBSAMPLE = 100000
SEED = 0
# Hard floor: fewer samples than free parameters in the 128x128 unmixing
# matrix -> no fit is forced; record as a missing cell.
MIN_FIT_POINTS = 128 * 128


def log(msg):
    print(msg, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--day", required=True, choices=DAYS)
    args = ap.parse_args()
    day = args.day
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(FITDIR, exist_ok=True)
    runlog = os.path.join(OUTDIR, f"run_{day}.log")
    # Stdout is redirected to the same file by the nohup launch line, so
    # log2 writes ONLY to the file handle (writing to both would double
    # every line).
    log_f = open(runlog, "a", buffering=1)

    def log2(msg):
        log_f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")

    t0 = time.time()
    log2(f"== per-condition ICA, day {day} (Reza order Nov 27 2026)")
    summary = {}
    zpath = os.path.join(DATA, DAY_FILES[day])
    days = load_day_zip(zpath)
    log2(f"  sessions: {sorted(days)}")
    for sess in sorted(days):
        dd = days[sess]
        log2(f"  -- {sess}: T={dd['T']} labels={dd['labels']}")
        t_filt = time.time()
        Zfull = filter_session_mne(dd["X"], fs=1000, zscore=True)
        log2(f"     MNE filtered: {Zfull.shape} ({time.time() - t_filt:.0f}s)")
        for cond, (la, lb) in CUTS.get(sess, {}).items():
            tag = f"{day}_{sess}_{cond}"
            conds = dd["conditions"]
            if la not in conds or lb not in conds:
                log2(f"     SKIP {cond}: labels missing")
                summary[tag] = {"day": day, "session": sess,
                                "condition": cond, "status": "labels_missing"}
                continue
            a = max(0, int(conds[la]))
            b = min(Zfull.shape[1], int(conds[lb]))
            if b <= a:
                log2(f"     SKIP {cond}: clamped segment empty "
                     f"({conds[la]}:{conds[lb]})")
                summary[tag] = {"day": day, "session": sess,
                                "condition": cond, "status": "empty_segment",
                                "raw_start": int(conds[la]),
                                "raw_end": int(conds[lb])}
                continue
            Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
            Tseg = Zseg.shape[1]
            log2(f"     {cond}: segment {Zseg.shape} ({Tseg / 1000:.1f}s)")
            if Tseg < MIN_FIT_POINTS:
                log2(f"     SKIP {cond}: segment too short for a stable "
                     f"128-component fit ({Tseg} points < {MIN_FIT_POINTS}); "
                     f"recorded as missing cell, NO fit forced")
                summary[tag] = {"day": day, "session": sess,
                                "condition": cond,
                                "status": "too_short_for_stable_fit",
                                "segment_s": float(Tseg / 1000.0),
                                "segment_points": int(Tseg),
                                "min_fit_points": MIN_FIT_POINTS}
                del Zseg
                continue
            # --- per-condition ICA fit on the segment alone ---
            from sklearn.decomposition import FastICA
            from sklearn.exceptions import ConvergenceWarning
            rng = np.random.default_rng(SEED)
            if Tseg > SUBSAMPLE:
                idx = rng.choice(Tseg, size=SUBSAMPLE, replace=False)
                subsample_full = False
            else:
                idx = np.arange(Tseg)
                subsample_full = True
            log2(f"     FastICA fit on {len(idx)} points of this segment "
                 f"only (seed {SEED}, full_segment={subsample_full})")
            ica = FastICA(n_components=128, random_state=0, max_iter=500,
                          tol=1e-4, whiten="unit-variance")
            t1 = time.time()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", ConvergenceWarning)
                ica.fit(Zseg[:, idx].T)
            converged = not any(issubclass(w.category, ConvergenceWarning)
                                for w in caught)
            n_iter = int(getattr(ica, "n_iter_", -1))
            log2(f"     FastICA fitted: converged={converged} "
                 f"n_iter={n_iter} ({time.time() - t1:.0f}s)")
            # --- verify the direct-algebra reuse identity ---
            nchk = min(1000, Tseg)
            Zt = Zseg[:, :nchk]
            S_direct = (Zt - ica.mean_[:, None]).T @ ica.components_.T
            S_sk = ica.transform(Zt.T)
            d_transform = float(np.max(np.abs(S_direct - S_sk)))
            Z_rec = S_sk @ ica.mixing_.T + ica.mean_[None, :]
            d_roundtrip = float(np.max(np.abs(Z_rec - Zt.T)))
            log2(f"     algebra check (first {nchk} pts): "
                 f"max|direct - sklearn.transform| = {d_transform:.2e}, "
                 f"max|roundtrip - Z| = {d_roundtrip:.2e}")
            algebra_ok = d_transform < 1e-9 and d_roundtrip < 1e-9
            fit_path = os.path.join(
                FITDIR, f"ica_{day}_{sess}_{cond}.npz")
            np.savez(fit_path, mixing_=ica.mixing_,
                     components_=ica.components_, mean_=ica.mean_,
                     n_iter=np.array(n_iter),
                     converged=np.array(converged),
                     subsample_n=np.array(len(idx)), seed=np.array(SEED))
            pkl_path = None
            if not algebra_ok:
                pkl_path = os.path.join(
                    FITDIR, f"ica_{day}_{sess}_{cond}.pkl")
                with open(pkl_path, "wb") as f:
                    pickle.dump(ica, f)
                log2(f"     WARNING: direct algebra does NOT match sklearn "
                     f"transform; pickled fitted object saved at {pkl_path} "
                     f"— MR worker must use the pickle, NOT the npz")
            else:
                log2(f"     fit saved: {fit_path} "
                     f"(mixing_/components_/mean_; MR worker reuses without "
                     f"refitting: S=(Z-mean)@components_.T, "
                     f"Z=S@mixing_.T+mean_)")
            # --- sources + features on the segment ---
            Sseg = ica.transform(Zseg.T).T
            del Zseg
            log2(f"     sources {Sseg.shape}")
            rk = score_features(Sseg, ica.mixing_)
            rk["rank_a"] = ranks_desc(rk["ratio"])
            rk["rank_b"] = ranks_desc(rk["kurtosis"])
            rk["rank_c"] = ranks_desc(rk["ptp"])
            rk["rank_d"] = ranks_desc(rk["var_exp"])
            lf_rank = desc_rank(rk["low_share"].tolist())
            band_rank = desc_rank(rk["band30_120_share"].tolist())
            csv_path = os.path.join(
                OUTDIR, f"ica_percondition_features_{tag}.csv")
            with open(csv_path, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(FEAT_COLS)
                for c in range(128):
                    w.writerow([c, float(rk["ratio"][c]), int(rk["rank_a"][c]),
                                float(rk["kurtosis"][c]), int(rk["rank_b"][c]),
                                float(rk["ptp"][c]), int(rk["rank_c"][c]),
                                float(rk["ptp_med"][c]),
                                float(rk["burstiness"][c]),
                                float(rk["var_exp"][c]), int(rk["rank_d"][c]),
                                float(rk["low_share"][c]),
                                float(rk["hf_share"][c]),
                                float(rk["band30_120_share"][c]),
                                float(rk["top1_l1"][c]),
                                float(rk["top1_l2"][c]),
                                int(rk["n_above_half_max"][c]),
                                float(rk["ac1"][c]),
                                float(rk["slope_7_75"][c]),
                                float(rk["line50_ratio"][c])])
            log2(f"     features saved: {csv_path}")
            # --- rules-only removal set ---
            new_rules = {}
            for c in range(128):
                r = {"kurtosis": float(rk["kurtosis"][c]),
                     "rank_c": int(rk["rank_c"][c]),
                     "rank_a": int(rk["rank_a"][c]),
                     "hi_lo_ratio": float(rk["ratio"][c]),
                     "variance_explained": float(rk["var_exp"][c]),
                     "lowfreq_rank": int(lf_rank[c]),
                     "autocorr_lag1": float(rk["ac1"][c]),
                     "line50_peak_ratio": float(rk["line50_ratio"][c]),
                     "band_rank": int(band_rank[c]),
                     "top1_l2_share": float(rk["top1_l2"][c])}
                fired = apply_rules(r)
                if fired:
                    new_rules[c] = fired
            new_set = sorted(new_rules)
            log2(f"     rules-only removals ({len(new_set)}): {new_set}")
            for c in new_set:
                log2(f"       comp {c}: {new_rules[c]}")
            picks_path = os.path.join(
                OUTDIR, f"ica_percondition_picks_{day}_{cond}.json")
            out = {
                "day": day, "session": sess, "condition": cond,
                "method": ("per-condition ICA fit (cut first, fit on the "
                           "condition segment alone) + rules-only numeric "
                           "R1,R2,R3,R5,R6,R7 (BEST_PRACTICES_ICA.md sec 3); "
                           "R4 deleted; R5 visual clause dropped; no floor, "
                           "no visual-spike override, no cross-condition "
                           "rule, no hand forcing; Reza order Nov 27 2026"),
                "ica_fit": fit_path,
                "ica_fit_pickle": pkl_path,
                "components_removed": new_set,
                "n_components_removed": len(new_set),
                "per_component_rules": {str(c): new_rules[c]
                                        for c in new_set},
                "segment_s": float(Tseg / 1000.0),
                "segment_points": int(Tseg),
                "subsample_n": int(len(idx)),
                "subsample_seed": SEED,
                "subsample_full_segment": bool(subsample_full),
                "ica_converged": bool(converged),
                "ica_n_iter": n_iter,
                "algebra_max_abs_diff_transform": d_transform,
                "algebra_max_abs_diff_roundtrip": d_roundtrip,
            }
            with open(picks_path, "w") as fh:
                json.dump(out, fh, indent=1)
            log2(f"     picks saved: {picks_path}")
            summary[tag] = {
                "day": day, "session": sess, "condition": cond,
                "status": "done",
                "segment_s": float(Tseg / 1000.0),
                "segment_points": int(Tseg),
                "subsample_n": int(len(idx)),
                "subsample_seed": SEED,
                "subsample_full_segment": bool(subsample_full),
                "ica_converged": bool(converged),
                "ica_n_iter": n_iter,
                "algebra_ok": bool(algebra_ok),
                "algebra_max_abs_diff_transform": d_transform,
                "algebra_max_abs_diff_roundtrip": d_roundtrip,
                "ica_fit": fit_path,
                "ica_fit_pickle": pkl_path,
                "features_csv": csv_path,
                "picks_json": picks_path,
                "n_removed": len(new_set),
                "components_removed": new_set,
                "per_component_rules": {str(c): new_rules[c]
                                        for c in new_set},
            }
            del Sseg, ica
        del Zfull
    del days
    with open(os.path.join(OUTDIR, f"summary_{day}.json"), "w") as f:
        json.dump(summary, f, indent=1)
    log2(f"== day {day} DONE in {time.time() - t0:.0f}s")
    log2("SUMMARY " + json.dumps(summary))
    log_f.close()


if __name__ == "__main__":
    main()
