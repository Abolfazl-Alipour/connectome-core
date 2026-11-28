"""Step 2 threshold sweep on the REAL monkey data (Worker 2, Monkey
Criticality or Bust, step 2).

Applies the step-1 gate passers to the real monkey ECoG and measures
whether tau / MR / mean size move toward criticality vs the Varley 4.0
baseline (which is REUSED from mr_percondition, never recomputed).

Data flow per scan (20 scans: 4 days x 5 conditions), identical to
scripts/run_mr_percondition.py: load the day zip, MNE filter the SESSION
(1-120 Hz + 50-250 Hz notches, per-channel z-score; REAL MNE, never the
scipy replica), cut to the condition segment AFTER filtering, LOAD the
saved per-condition ICA fit from outputs/ica_percondition/ica_fits/
(DO NOT refit ICA), zero the removed components from the saved
per-condition picks (rules-only removal), inverse-transform. One cleaned
trace Zc per scan; all three detectors run on the SAME Zc in memory.

Detectors (all on the cleaned trace Zc):
 (a) matched_filter_empirical_sd_3.0: matched filter + peak detection.
     Template is the SIM pulse EXACTLY (Gaussian, sigma 4 ms, amplitude
     6.0, half-width 12 ms) -- NOT tuned to the monkey data. The empirical
     SD is computed per scan from the monkey matched-filter output.
     find_peaks on the MF output, height = 3.0 * per-channel empirical SD,
     distance 1 ms, then binarize peak times.
 (b) matched_filter_empirical_sd_4.0: same at 4.0 SD.
 (c) varley_2.5: pipeline.coherence_raster(Zc, threshold=2.5, R=0.75),
     the literal Varley per-pulse coherence raster at 2.5 SD.
Baseline (d) varley_4.0_baseline: REUSED from mr_percondition/
    mr_results.csv + avalanche_fits.csv + avalanche_fits_detail.json
    (gamma_collapse_op / collapse_error_op / scaling_rel_diff from the
    detail JSON, so the collapse definition matches fit_row_ours).
    No baseline raster is rebuilt and no baseline fit is re-run.

Fit: our_pipeline.fit_row_ours(Rsub, seed=0) per cell (60 cells per
method: 20 scans x 3 subnetworks whole128 / FPN-noPCC / FTN-noPCC),
same as everywhere. MR is the one-step MR from
pipeline.branching_estimates via fit_row_ours (br_mr); the branching
parameter sigma (Beggs & Plenz 2003) is br_beggs. Missing rule identical
to scripts/run_avalanche_fits.py: a cell is missing/insufficient exactly
when fit_row_ours flags exponent_not_estimable; tau/alpha/gamma are then
blank but n_events / n_avalanches / mean_size / MR are still reported.

No matched pursuit, no peak-splitting, no deconvolution (retired by Reza
Nov 26 2026). No new terminology.

Outputs (Beast): monkey_bust/step2_monkey/threshold_sweep.csv (240 rows:
180 new + 60 baseline), threshold_sweep_new.csv (180 new rows),
threshold_sweep_details.json, mf_sd_per_scan.csv, rasters/ (60 .npy),
run.log

Usage on Beast (from the connectome-neurotycho dir):
  nohup python3 monkey_bust/step2_monkey/run_step2_monkey.py --workers 4 \
    > monkey_bust/step2_monkey/run.log 2>&1 &
"""
import argparse
import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "monkey_bust", "step2_monkey")
RASTERDIR = os.path.join(OUTDIR, "rasters")
DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]

# Sim pulse template EXACT (Gaussian sigma 4 ms, amp 6.0, half-width 12 ms).
_T = np.arange(-12, 13, dtype=np.float64)
TEMPLATE = 6.0 * np.exp(-0.5 * (_T / 4.0) ** 2)

METHODS = [
    ("matched_filter_empirical_sd_3.0", "mf", 3.0),
    ("matched_filter_empirical_sd_4.0", "mf", 4.0),
    ("varley_2.5", "varley", 2.5),
]


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def matched_filter_output(Z):
    from scipy.signal import fftconvolve
    kern = TEMPLATE.astype(np.float32)
    n, T = Z.shape
    M = np.empty((n, T), dtype=np.float32)
    for i in range(n):
        M[i] = fftconvolve(Z[i], kern, mode="same").astype(np.float32)
    return M


def raster_mf_peaks(M, sd, thr):
    from scipy.signal import find_peaks
    n, T = M.shape
    R = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        pk, _ = find_peaks(M[i], height=thr * sd[i], distance=1)
        R[i, pk] = 1
    return R


def fit_cell(Rsub, groups_n, day, sess, cond, gname, method, thr,
             mf_sd_stats, seed=0):
    """One fit_row_ours cell -> (row dict, detail dict). Never raises:
    a failed fit is reported as a missing row with the reason."""
    import our_pipeline as op
    t1 = time.time()
    try:
        row_fit, det = op.fit_row_ours(Rsub, seed=seed)
    except Exception as exc:  # noqa: BLE001 - report, do not kill the day
        row = {
            "day": day, "session": sess, "condition": cond,
            "subnetwork": gname, "method": method, "threshold_sd": thr,
            "threshold_scale": "", "mf_sd_median": None,
            "mf_sd_p10": None, "mf_sd_p90": None,
            "threshold_value_median": None,
            "n_events": int(Rsub.sum()), "n_avalanches": None,
            "mean_size": None, "n_channels": groups_n,
            "duration_s": Rsub.shape[1] / 1000.0,
            "missing": 1, "missing_reason": f"fit raised {exc!r}",
            "seconds_fit": round(time.time() - t1, 1),
        }
        return row, {"error": repr(exc)}
    missing = bool(row_fit.get("exponent_not_estimable", False))
    row = {
        "day": day, "session": sess, "condition": cond,
        "subnetwork": gname, "method": method, "threshold_sd": thr,
        "threshold_scale": ("per-channel empirical SD of matched-filter "
                            "output" if method.startswith("matched_filter")
                            else "SD of z-scored filtered trace Z "
                            "(per-channel SD)"),
        "mf_sd_median": mf_sd_stats.get("median"),
        "mf_sd_p10": mf_sd_stats.get("p10"),
        "mf_sd_p90": mf_sd_stats.get("p90"),
        "threshold_value_median": mf_sd_stats.get("thr_value_median"),
        "n_events": int(Rsub.sum()),
        "n_avalanches": row_fit.get("n_avalanches"),
        "mean_size": row_fit.get("mean_size"),
        "mean_size_ci_lo": row_fit.get("mean_size_ci_lo"),
        "mean_size_ci_hi": row_fit.get("mean_size_ci_hi"),
        "mean_duration_ms": row_fit.get("mean_duration_ms"),
        "max_duration_ms": row_fit.get("max_duration_ms"),
        "max_size": row_fit.get("max_size"),
        "tau": row_fit.get("tau"), "tau_xmin": row_fit.get("tau_xmin"),
        "tau_xmax": row_fit.get("tau_xmax"), "tau_p": row_fit.get("tau_p"),
        "tau_se": row_fit.get("tau_se"),
        "tau_exact": row_fit.get("tau_exact"),
        "tau_err_pct_vs_exact": row_fit.get("tau_err_pct_vs_exact"),
        "alpha": row_fit.get("alpha"),
        "alpha_xmin": row_fit.get("alpha_xmin"),
        "alpha_xmax": row_fit.get("alpha_xmax"),
        "alpha_p": row_fit.get("alpha_p"),
        "alpha_se": row_fit.get("alpha_se"),
        "alpha_exact": row_fit.get("alpha_exact"),
        "alpha_err_pct_vs_exact": row_fit.get("alpha_err_pct_vs_exact"),
        "gamma_reg": row_fit.get("gamma_reg"),
        "gamma_collapse": row_fit.get("gamma_collapse"),
        "collapse_error": row_fit.get("collapse_error"),
        "scaling_rel_diff": row_fit.get("scaling_rel_diff"),
        "scaling_pass": row_fit.get("scaling_pass"),
        "gamma_implied": row_fit.get("gamma_implied"),
        "br_beggs": row_fit.get("br_beggs"),
        "br_mr": row_fit.get("br_mr"),
        "n_channels": groups_n, "duration_s": Rsub.shape[1] / 1000.0,
        "missing": 1 if missing else 0,
        "missing_reason": row_fit.get("exponent_reason", "") if missing
                          else "",
        "seconds_fit": round(time.time() - t1, 1),
    }
    return row, det


def job_day(day):
    """One day: filter sessions, clean scans, detect x3, fit x9 per scan."""
    import pipeline
    import run_mr_percondition as mr

    tag = f"day-{day}"
    log(f"START {tag}")
    t0 = time.time()
    groups = mr.load_groups()
    rows, details, mf_scans = [], {}, []
    zpath = os.path.join(BASE, "data", mr.DAY_FILES[day])
    days = mr.load_day_zip(zpath)
    for sess in sorted(days):
        dd = days[sess]
        Zfull = pipeline.filter_session_mne(dd["X"], fs=1000, zscore=True)
        log(f"  {tag} {sess}: MNE filtered {Zfull.shape} "
            f"({time.time()-t0:.0f}s)")
        for cond, (la, lb) in mr.CUTS.get(sess, {}).items():
            conds = dd["conditions"]
            if la not in conds or lb not in conds:
                log(f"  {tag} {sess} {cond}: MISSING bounds absent")
                continue
            a = max(0, int(conds[la]))
            b = min(Zfull.shape[1], int(conds[lb]))
            if b <= a:
                log(f"  {tag} {sess} {cond}: MISSING empty segment")
                continue
            pick = mr.load_pick(day, cond)
            removed = [int(c) for c in pick["components_removed"]]
            fit, _ = mr.load_fit(day, sess, cond)
            Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
            mean_ = fit["mean_"]
            S = (Zseg.T - mean_) @ fit["components_"].T
            if removed:
                S[:, np.asarray(removed, dtype=int)] = 0.0
            Zc = (S @ fit["mixing_"].T + mean_).T
            del S, Zseg
            Zc = np.ascontiguousarray(Zc, dtype=np.float64)
            log(f"  {tag} {sess} {cond}: cleaned {Zc.shape} "
                f"removed={len(removed)} ({time.time()-t0:.0f}s)")

            # ---- matched filter (one build per scan) + both thresholds
            t1 = time.time()
            M = matched_filter_output(Zc)
            sd_emp = M.std(axis=1)
            sd_stats = {
                "median": float(np.median(sd_emp)),
                "p10": float(np.quantile(sd_emp, 0.1)),
                "p90": float(np.quantile(sd_emp, 0.9)),
                "min": float(sd_emp.min()),
                "max": float(sd_emp.max()),
            }
            mf_scans.append({"day": day, "session": sess,
                             "condition": cond, **sd_stats,
                             "thr3_value_median": 3.0 * sd_stats["median"],
                             "thr4_value_median": 4.0 * sd_stats["median"],
                             "n_removed": len(removed)})
            log(f"  {tag} {sess} {cond}: MF build ({time.time()-t1:.0f}s) "
                f"SD(emp) median={sd_stats['median']:.2f} "
                f"p10={sd_stats['p10']:.2f} p90={sd_stats['p90']:.2f}")
            rasters = {}
            for method, kind, thr in METHODS:
                if kind == "mf":
                    stats = dict(sd_stats)
                    stats["thr_value_median"] = thr * sd_stats["median"]
                    R = raster_mf_peaks(M, sd_emp, thr)
                    rasters[method] = (R, stats)
                else:
                    t1 = time.time()
                    R = pipeline.coherence_raster(Zc, threshold=thr,
                                                  R=0.75)
                    rasters[method] = (R, {})
                    log(f"  {tag} {sess} {cond}: varley {thr} SD "
                        f"events={int(R.sum())} ({time.time()-t1:.0f}s)")
            del M
            for method, kind, thr in METHODS:
                R, stats = rasters[method]
                fn = (f"{day}_{sess}_{cond}_mf_emp{thr}.npy" if kind == "mf"
                      else f"{day}_{sess}_{cond}_varley{thr}.npy")
                np.save(os.path.join(RASTERDIR, fn), R)
                log(f"  {tag} {sess} {cond}: {method} events="
                    f"{int(R.sum())} saved {fn}")
                for gname in GROUPS:
                    Rsub = R[groups[gname], :]
                    row, det = fit_cell(Rsub, len(groups[gname]), day,
                                        sess, cond, gname, method, thr,
                                        stats)
                    rows.append(row)
                    details[f"{day}|{sess}|{cond}|{gname}|{method}"] = det
                    log(f"    {cond} {gname} {method}: tau={row['tau']} "
                        f"alpha={row['alpha']} mr={row['br_mr']} "
                        f"mean_size={row['mean_size']} "
                        f"n_av={row['n_avalanches']} "
                        f"missing={row['missing']}")
                del R
            del Zc
        del Zfull
    log(f"DONE {tag} ({time.time()-t0:.0f}s) rows={len(rows)}")
    return rows, details, mf_scans


CSV_COLS = [
    "day", "session", "condition", "subnetwork", "method", "threshold_sd",
    "threshold_scale", "mf_sd_median", "mf_sd_p10", "mf_sd_p90",
    "threshold_value_median", "n_events", "n_avalanches", "mean_size",
    "mean_size_ci_lo", "mean_size_ci_hi", "mean_duration_ms",
    "max_duration_ms", "max_size", "tau", "tau_xmin", "tau_xmax", "tau_p",
    "tau_se", "tau_exact", "tau_err_pct_vs_exact", "alpha", "alpha_xmin",
    "alpha_xmax", "alpha_p", "alpha_se", "alpha_exact",
    "alpha_err_pct_vs_exact", "gamma_reg", "gamma_collapse",
    "collapse_error", "scaling_rel_diff", "scaling_pass", "gamma_implied",
    "br_beggs", "br_mr", "n_channels", "duration_s", "n_removed",
    "removed_components", "cleaning", "missing", "missing_reason",
    "seconds_fit",
]


def build_baseline_rows():
    """Baseline (d) Varley 4.0 rows COPIED from the existing CSVs + detail
    JSON. No raster rebuilt, no fit re-run. tau_exact / alpha_exact are
    recomputed from the RECORDED xmin/xmax with the same closed-form
    exact-target functions fit_row_ours uses (our_pipeline.
    exact_tau_target / exact_alpha_target); flagged in provenance."""
    import our_pipeline as op

    mr_ref, fit_ref, det_ref = {}, {}, {}
    with open(os.path.join(BASE, "mr_percondition", "mr_results.csv")) as f:
        for r in csv.DictReader(f):
            mr_ref[(r["day"], r["session"], r["condition"],
                    r["subnetwork"])] = r
    with open(os.path.join(BASE, "mr_percondition",
                           "avalanche_fits.csv")) as f:
        for r in csv.DictReader(f):
            fit_ref[(r["day"], r["session"], r["condition"],
                     r["subnetwork"])] = r
    with open(os.path.join(BASE, "mr_percondition",
                           "avalanche_fits_detail.json")) as f:
        det_ref = json.load(f)
    rows = []
    for key, fr in sorted(fit_ref.items()):
        day, sess, cond, gname = key
        mr_r = mr_ref[key]
        det = det_ref.get(f"{day}|{sess}|{cond}|{gname}", {})
        tau_xmin = int(fr["xmin_tau"]) if fr["xmin_tau"] else None
        alpha_xmin = int(fr["xmin_alpha"]) if fr["xmin_alpha"] else None
        tau_xmax = det.get("size_xmax")
        alpha_xmax = det.get("dur_xmax")
        tau_exact = alpha_exact = None
        tau_err = alpha_err = None
        if tau_xmin is not None and tau_xmax is not None:
            tau_exact = float(op.exact_tau_target(tau_xmin, tau_xmax))
            if fr["tau"]:
                tau_err = 100 * (float(fr["tau"]) - tau_exact) / tau_exact
        if alpha_xmin is not None and alpha_xmax is not None:
            alpha_exact = float(op.exact_alpha_target(alpha_xmin,
                                                      alpha_xmax))
            if fr["alpha"]:
                alpha_err = 100 * (float(fr["alpha"]) - alpha_exact) \
                    / alpha_exact
        rows.append({
            "day": day, "session": sess, "condition": cond,
            "subnetwork": gname, "method": "varley_4.0_baseline",
            "threshold_sd": 4.0,
            "threshold_scale": "SD of z-scored filtered trace Z "
                               "(per-channel SD)",
            "mf_sd_median": "", "mf_sd_p10": "", "mf_sd_p90": "",
            "threshold_value_median": "",
            "n_events": int(fr["n_events"]),
            "n_avalanches": int(fr["n_avalanches"]),
            "mean_size": float(fr["mean_size"]),
            "mean_size_ci_lo": "", "mean_size_ci_hi": "",
            "mean_duration_ms": "", "max_duration_ms": "",
            "max_size": "",
            "tau": float(fr["tau"]) if fr["tau"] else None,
            "tau_xmin": tau_xmin, "tau_xmax": tau_xmax,
            "tau_p": float(fr["tau_p"]) if fr["tau_p"] else None,
            "tau_se": det.get("tau_se"),
            "tau_exact": tau_exact, "tau_err_pct_vs_exact": tau_err,
            "alpha": float(fr["alpha"]) if fr["alpha"] else None,
            "alpha_xmin": alpha_xmin, "alpha_xmax": alpha_xmax,
            "alpha_p": float(fr["alpha_p"]) if fr["alpha_p"] else None,
            "alpha_se": det.get("alpha_se"),
            "alpha_exact": alpha_exact,
            "alpha_err_pct_vs_exact": alpha_err,
            "gamma_reg": float(fr["regression_slope"])
                         if fr["regression_slope"] else None,
            "gamma_collapse": det.get("gamma_collapse_op"),
            "collapse_error": det.get("collapse_error_op"),
            "scaling_rel_diff": det.get("scaling_rel_diff"),
            "scaling_pass": det.get("scaling_pass"),
            "gamma_implied": float(fr["predicted_slope"])
                             if fr["predicted_slope"] else None,
            "br_beggs": float(mr_r["beggs"]),
            "br_mr": float(mr_r["mr"]),
            "n_channels": int(fr["n_channels"]),
            "duration_s": float(fr["duration_s"]),
            "n_removed": int(mr_r["n_removed"]),
            "removed_components": mr_r["removed_components"],
            "cleaning": "per-condition",
            "missing": int(fr["missing"]),
            "missing_reason": fr["missing_reason"],
            "seconds_fit": "",
        })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset of days, e.g. 20120813KT")
    args = ap.parse_args()
    sys.path.insert(0, os.path.join(BASE, "scripts"))
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(RASTERDIR, exist_ok=True)
    import mne
    prov = {
        "script": os.path.basename(__file__),
        "filter": "pipeline.filter_session_mne (REAL MNE), "
                  "per-condition ICA fits loaded, never refit",
        "mne_version": mne.__version__,
        "template": "Gaussian sigma 4 ms, amp 6.0, half-width 12 ms "
                    "(exact sim pulse; NOT tuned to monkey data)",
        "template_norm": float(np.linalg.norm(TEMPLATE)),
        "methods": [m[0] for m in METHODS],
        "fit": "our_pipeline.fit_row_ours(seed=0)",
        "mr": "pipeline.branching_estimates one-step (br_mr); "
              "br_beggs is the branching parameter sigma "
              "(Beggs & Plenz 2003)",
        "baseline": "copied from mr_percondition/mr_results.csv + "
                    "avalanche_fits.csv + avalanche_fits_detail.json; "
                    "tau_exact/alpha_exact recomputed from RECORDED "
                    "xmin/xmax via our_pipeline.exact_*_target; "
                    "gamma_collapse/collapse_error/scaling_rel_diff "
                    "from detail JSON gamma_collapse_op (fit_row_ours "
                    "definition, same as new methods)",
        "started_utc": time.strftime("%Y-%m-%d %H:%M:%S UTC",
                                     time.gmtime()),
    }
    log(f"PROVENANCE {json.dumps(prov)}")
    t0 = time.time()
    jobs = [d for d in DAYS if not args.only or d in args.only]
    all_rows, all_details, all_mf = [], {}, []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(job_day, d): d for d in jobs}
        for fut in as_completed(futs):
            rows, details, mf_scans = fut.result()
            all_rows.extend(rows)
            all_details.update(details)
            all_mf.extend(mf_scans)
            log(f"DAY DONE {futs[fut] if fut in futs else '?'} "
                f"rows={len(rows)}")
    all_rows.sort(key=lambda r: (r["day"], r["session"], r["condition"],
                                 r["subnetwork"], r["method"]))
    new_path = os.path.join(OUTDIR, "threshold_sweep_new.csv")
    with open(new_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r.get(k) for k in CSV_COLS})
    log(f"WROTE {new_path} rows={len(all_rows)}")
    base_rows = build_baseline_rows()
    log(f"BASELINE rows copied={len(base_rows)}")
    full = all_rows + base_rows
    full.sort(key=lambda r: (r["day"], r["session"], r["condition"],
                             r["subnetwork"], r["method"]))
    full_path = os.path.join(OUTDIR, "threshold_sweep.csv")
    with open(full_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in full:
            w.writerow({k: r.get(k) for k in CSV_COLS})
    log(f"WROTE {full_path} rows={len(full)}")
    with open(os.path.join(OUTDIR, "mf_sd_per_scan.csv"), "w",
              newline="") as f:
        cols = ["day", "session", "condition", "median", "p10", "p90",
                "min", "max", "thr3_value_median", "thr4_value_median",
                "n_removed"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in sorted(all_mf, key=lambda r: (r["day"], r["session"],
                                               r["condition"])):
            w.writerow({k: r.get(k) for k in cols})
    prov["finished_utc"] = time.strftime("%Y-%m-%d %H:%M:%S UTC",
                                         time.gmtime())
    prov["seconds_total"] = time.time() - t0
    prov["n_new_rows"] = len(all_rows)
    prov["n_baseline_rows"] = len(base_rows)
    with open(os.path.join(OUTDIR, "threshold_sweep_details.json"),
              "w") as f:
        json.dump({"provenance": prov, "details": all_details}, f,
                  indent=1, default=str)
    log(f"TOTAL {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
