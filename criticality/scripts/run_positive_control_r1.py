# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""Round 1 driver: fit screen candidates, then full re-run with the winner.

Modes:
  fitscreen -- fit every screen raster in positive_control_r1/screen_rasters/
               (1 seed, critical) with the R1 fit chain.
  full      -- full Path B re-run with --front-end, sigma in {1.0,0.9,1.1} x
               seeds {12345,999,777}: re-synthesise the trace from the saved
               spike raster (same noise seed as round 0), MNE filter,
               fixed preprocessing, same fit chain.

R1 fit-chain changes vs round 0 (run_positive_control.fit_asdf2):
  (i)  alpha is judged against the EXACT finite-range target computed by
       the survival recurrence q_{n+1} = 1 - exp(-q_n), fitted with the
       same MLE over each run's accepted [xmin, xmax] (r1_preprocessing).
       The 2.0 asymptote is recorded but never used for a decision.
       The same correction is computed for tau (exact Borel target).
  (ii) collapse PRIMARY is cutoffs (3,10) (minimum-counts guard: >= 10
       avalanches per duration). Cutoffs (3,2) is still recorded for
       comparison but never used for a decision.
  (iii) every row carries a front_end column naming the rasterizer.

CSV: same columns as positive_control_results.csv plus front_end.
Details JSONs (positive_control_r1/details*/): full fit detail + recovery
metrics + exact targets + kernel info.

Usage on Beast (from scripts/):
  python3 run_positive_control_r1.py --mode fitscreen
  python3 run_positive_control_r1.py --mode full --front-end mp_known100
  python3 run_positive_control_r1.py --mode full --front-end mp_estimated40
Preprocessing names: max, max_prop_thresh, seg_prop_thresh,
findpeaks_prom1.0, findpeaks_prom2.0, mp_known100, mp_known40,
mp_estimated40, wiener_lam1e-3_th0.4 (lam_rel/theta encoded; the fitted
Wiener variant is the screen best, passed explicitly).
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
OUTDIR = os.path.join(BASE, "positive_control_r1")
SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
N_UNITS = 128
T_BINS = 900000
PULSE_SIGMA_MS = 4.0
PULSE_AMP = 6.0
MIN_AVALANCHES = 500
MIN_FIT_POINTS = 100

sys.path.insert(0, os.path.join(BASE, "scripts"))
import run_positive_control as rpc  # noqa: E402  (CSV_COLS, base_row)


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


CSV_COLS = rpc.CSV_COLS + ["front_end"]


# ------------------------------------------------------------------ fit chain
def fit_r1(asdf2, tag, seed, base_row, front_end, recovery=None):
    """R1 fit chain (mirrors rpc.fit_asdf2, with the two R1 fixes)."""
    import ncc_matlab as nm
    import r1_preprocessing as r1
    t0 = time.time()
    row = dict(base_row)
    row["front_end"] = front_end
    detail = {"tag": tag, "seed": seed, "front_end": front_end,
              "recovery": recovery}
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    durations = np.asarray(av["duration"])
    row.update(
        n_avalanches=int(len(sizes)),
        mean_size=float(np.mean(sizes)) if len(sizes) else None,
        max_size=int(np.max(sizes)) if len(sizes) else 0,
        mean_duration_ms=(float(np.mean(durations)) if len(durations)
                          else None),
        max_duration_ms=int(np.max(durations)) if len(durations) else 0,
    )
    detail.update(n_avalanches=int(len(sizes)), mean_size=row["mean_size"],
                  max_size=row["max_size"],
                  mean_duration_ms=row["mean_duration_ms"],
                  max_duration_ms=row["max_duration_ms"])
    br, _sl, brsimple, amp = nm.brestimate(asdf2)
    row.update(brestimate_br=float(br),
               brestimate_brsimple=float(brsimple),
               brestimate_amplitude=float(amp))
    detail["brestimate"] = {"br": float(br), "brsimple": float(brsimple),
                            "amplitude": float(amp)}
    log(f"  {tag}: n_av={len(sizes)} mean_size={row['mean_size']:.2f} "
        f"max_size={row['max_size']} br={br:.3f}")
    if len(sizes) < MIN_AVALANCHES:
        row.update(exponent_not_estimable=True,
                   exponent_reason=f"n_avalanches={len(sizes)}"
                                   f"<{MIN_AVALANCHES}")
        return row, detail

    def run_pl(prop, values):
        res = nm.plparams(values, seed=seed, n_jobs=2)
        log(f"    plparams {prop}: tau={res['tau']:.3f} "
            f"[{res['xmin']},{res['xmax']}] "
            f"search_p={res['tried'][-1][3] if res['tried'] else None} "
            f"final_p={res['p']:.3f} ks={res['ks']:.4f} "
            f"accepted={res['accepted']} tested={res['ranges_tested']}")
        return res

    size_res = run_pl("size", sizes)
    dur_res = run_pl("duration", durations)
    n_fit_size = int(np.count_nonzero(
        (sizes >= size_res["xmin"]) & (sizes <= size_res["xmax"])))
    n_fit_dur = int(np.count_nonzero(
        (durations >= dur_res["xmin"]) & (durations <= dur_res["xmax"])))
    detail["size"] = {k: size_res[k] for k in
                      ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                       "ks", "accepted", "ranges_tested")}
    detail["size_search_p"] = size_res["tried"][-1][3]
    detail["size_n_fit"] = n_fit_size
    detail["duration"] = {k: dur_res[k] for k in
                          ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                           "ks", "accepted", "ranges_tested")}
    detail["duration_search_p"] = dur_res["tried"][-1][3]
    detail["duration_n_fit"] = n_fit_dur
    row.update(size_n_fit=n_fit_size, dur_n_fit=n_fit_dur)
    # (i) exact finite-range targets over the accepted ranges
    alpha_exact = r1.exact_alpha_target(dur_res["xmin"], dur_res["xmax"])
    tau_exact = r1.exact_tau_target(size_res["xmin"], size_res["xmax"])
    detail["exact_targets"] = {
        "alpha_exact": alpha_exact,
        "alpha_err_pct_vs_exact": 100 * (dur_res["tau"] - alpha_exact)
        / alpha_exact,
        "alpha_err_pct_vs_2.0": 100 * (dur_res["tau"] - 2.0) / 2.0,
        "tau_exact": tau_exact,
        "tau_err_pct_vs_exact": 100 * (size_res["tau"] - tau_exact)
        / tau_exact,
        "tau_err_pct_vs_1.5": 100 * (size_res["tau"] - 1.5) / 1.5}
    log(f"    exact targets: alpha_exact={alpha_exact:.3f} "
        f"(fit {dur_res['tau']:.3f}, "
        f"err {detail['exact_targets']['alpha_err_pct_vs_exact']:+.1f}%) "
        f"tau_exact={tau_exact:.3f} (fit {size_res['tau']:.3f}, "
        f"err {detail['exact_targets']['tau_err_pct_vs_exact']:+.1f}%)")
    if n_fit_size < MIN_FIT_POINTS or n_fit_dur < MIN_FIT_POINTS:
        row.update(exponent_not_estimable=True,
                   exponent_reason=(f"n_fit size={n_fit_size} "
                                    f"dur={n_fit_dur}<{MIN_FIT_POINTS}"))
        return row, detail
    row.update(
        tau=float(size_res["tau"]), tau_xmin=int(size_res["xmin"]),
        tau_xmax=int(size_res["xmax"]), tau_p_final=float(size_res["p"]),
        tau_p_search=float(size_res["tried"][-1][3]),
        tau_ks=float(size_res["ks"]),
        tau_sigmaTau=float(size_res["sigmaTau"]),
        tau_accepted=bool(size_res["accepted"]),
        tau_ranges_tested=int(size_res["ranges_tested"]),
        alpha=float(dur_res["tau"]), alpha_xmin=int(dur_res["xmin"]),
        alpha_xmax=int(dur_res["xmax"]), alpha_p_final=float(dur_res["p"]),
        alpha_p_search=float(dur_res["tried"][-1][3]),
        alpha_ks=float(dur_res["ks"]),
        alpha_sigmaTau=float(dur_res["sigmaTau"]),
        alpha_accepted=bool(dur_res["accepted"]),
        alpha_ranges_tested=int(dur_res["ranges_tested"]),
    )
    sgd = nm.avpropvals((sizes, durations), "sizgivdur",
                        durmin=dur_res["xmin"], durmax=dur_res["xmax"])
    pred = ((dur_res["tau"] - 1) / (size_res["tau"] - 1)
            if size_res["tau"] != 1 else float("nan"))
    row.update(
        inv_svz_reg=float(sgd["tau"]),
        inv_svz_reg_se=float(sgd["sigmaTau"]),
        inv_svz_reg_durmin=sgd["durmin"], inv_svz_reg_durmax=sgd["durmax"],
        inv_svz_pred=float(pred),
        exp_rel_pct_diff=float(
            100 * abs(sgd["tau"] - pred) / ((sgd["tau"] + pred) / 2))
        if np.isfinite(pred) else None,
    )
    detail["sizgivdur_reg"] = {"inv_svz": float(sgd["tau"]),
                               "se": float(sgd["sigmaTau"]),
                               "durmin": sgd["durmin"],
                               "durmax": sgd["durmax"],
                               "pred": float(pred)}
    log(f"  {tag}: sizgivdur 1/svz={sgd['tau']:.4f} +- "
        f"{sgd['sigmaTau']:.4f} pred={pred:.4f}")
    # (ii) collapse PRIMARY is cutoffs (3,10); (3,2) recorded for comparison
    prof10, pd10 = nm.avgshapes(av["shape"], av["duration"],
                                "cutoffs", 3, 10)
    detail["shape_collapse_primary_c10"] = {
        "n_profiles": len(prof10), "profile_durations": pd10}
    if len(prof10) >= 2:
        col10 = nm.avshapecollapse(prof10)
        col10_std, col10_vals = nm.avshapecollapsestd(prof10, seed=seed)
        row.update(inv_svz_collapse_c10=float(col10["sigmaNuZInv"]),
                   collapse_error_c10=float(col10["best_error"]),
                   collapse_n_profiles_c10=len(prof10))
        detail["shape_collapse_primary_c10"].update(
            inv_svz=float(col10["sigmaNuZInv"]),
            error=float(col10["best_error"]), std=float(col10_std),
            trial_values=[float(v) for v in col10_vals])
        log(f"  {tag}: collapse PRIMARY c10 1/svz={col10['sigmaNuZInv']:.4f} "
            f"+- {col10_std:.4f} ({len(prof10)} profiles)")
    else:
        row.update(inv_svz_collapse_c10=None, collapse_error_c10=None,
                   collapse_n_profiles_c10=len(prof10))
    profiles, prof_durs = nm.avgshapes(av["shape"], av["duration"],
                                       "cutoffs", 3, 2)
    detail["shape_collapse_32_comparison"] = {
        "n_profiles": len(profiles), "profile_durations": prof_durs}
    if len(profiles) >= 2:
        col = nm.avshapecollapse(profiles)
        row.update(inv_svz_collapse=float(col["sigmaNuZInv"]),
                   collapse_error=float(col["best_error"]),
                   collapse_secondDrv=float(col["secondDrv"]),
                   collapse_std=None,
                   collapse_n_profiles=len(profiles))
        detail["shape_collapse_32_comparison"].update(
            inv_svz=float(col["sigmaNuZInv"]),
            error=float(col["best_error"]),
            secondDrv=float(col["secondDrv"]))
        log(f"  {tag}: collapse (3,2) comparison "
            f"1/svz={col['sigmaNuZInv']:.4f} ({len(profiles)} profiles)")
    else:
        row.update(inv_svz_collapse=None, collapse_error=None,
                   collapse_secondDrv=None, collapse_std=None,
                   collapse_n_profiles=len(profiles))
    detail["seconds"] = time.time() - t0
    log(f"  {tag}: DONE tau={row.get('tau')} alpha={row.get('alpha')} "
        f"({detail['seconds']:.1f}s)")
    return row, detail


# ---------------------------------------------------------------- preprocessings
def apply_front_end(Z, sd, front_end):
    """Return (raster, info). Z is z-scored (128, T); sd is the per-channel
    pre-zscore SD of the filtered trace (needed only for Wiener)."""
    import pipeline
    import r1_preprocessing as r1
    if front_end == "max":
        return pipeline.max_raster(Z, threshold=4.0), {}
    if front_end == "max_prop_thresh":
        return r1.raster_max_prop_thresh(Z), {}
    if front_end == "seg_prop_thresh":
        return r1.raster_seg_prop_thresh(Z), {}
    if front_end.startswith("findpeaks_prom"):
        prom = float(front_end.split("prom")[1])
        return r1.raster_findpeaks(Z, prominence=prom), {"prominence": prom}
    if front_end in ("mp_known100", "mp_known40"):
        kn = np.load(os.path.join(OUTDIR, "kernel_known.npz"))
        s = kn["shape"]
        if front_end == "mp_known40":
            s = s[60:141]
        R, amps, niter = r1.matched_pursuit_raster(Z, s, thr=4.0)
        return R, {"n_iter": int(niter),
                   "amp_median": float(np.median(amps)),
                   "amp_p90": float(np.quantile(amps, 0.90))}
    if front_end in ("mp_known100_refined",
                    "mp_known100_refined_thr3.5",
                    "mp_known100_refined_asym",
                    "mp_known100_refined_asym_thr3.5"):
        import r1_variants as r1v
        thr = 3.5 if front_end.endswith("thr3.5") else 4.0
        asym = "asym" in front_end
        kn = np.load(os.path.join(OUTDIR, "kernel_known.npz"))
        s = kn["shape"]
        R, _ev = r1v.mp_refined_raster(Z, s, thr=thr, split_min=9.0,
                                       asym=asym)
        return R, {"thr": thr, "split_min": 9.0, "asym": asym}
    if front_end == "mp_estimated40_refined_em2":
        # Full EM pipeline, as screened (em2a_asym): v1 kernel from
        # isolated local maxima -> refined MP (asym) -> v2 kernel
        # re-estimated from the refined events -> refined MP (asym).
        import r1_variants as r1v
        import r1_variants2 as r1v2
        s_v1, pk1, n1, dg1 = r1.estimate_kernel(
            Z, thr=4.0, iso_ms=60, half_ms=40)
        _R1, ev1 = r1v.mp_refined_raster(Z, s_v1, thr=4.0, split_min=9.0,
                                         asym=True)
        s_v2, pk2, n2, dg2 = r1v2.estimate_kernel_from_events(Z, ev1)
        R, _ev = r1v.mp_refined_raster(Z, s_v2, thr=4.0, split_min=9.0,
                                       asym=True)
        return R, {"em": {"v1": {"n_windows": n1, "peak_z": pk1},
                          "v2": {"n_windows": n2, "peak_z": pk2}},
                   "thr": 4.0, "split_min": 9.0, "asym": True}
    if front_end == "mp_estimated40_refined":
        import r1_variants as r1v
        s_est, peak_z, n_win, diag = r1.estimate_kernel(
            Z, thr=4.0, iso_ms=60, half_ms=40)
        R, _ev = r1v.mp_refined_raster(Z, s_est, thr=4.0, split_min=9.0)
        return R, {"kernel": {"n_windows": n_win, "peak_z": peak_z,
                              "diag": diag},
                   "thr": 4.0, "split_min": 9.0}
    if front_end == "mp_estimated40":
        s_est, peak_z, n_win, diag = r1.estimate_kernel(
            Z, thr=4.0, iso_ms=60, half_ms=40)
        R, amps, niter = r1.matched_pursuit_raster(Z, s_est, thr=4.0)
        return R, {"kernel": {"n_windows": n_win, "peak_z": peak_z,
                              "diag": diag},
                   "n_iter": int(niter),
                   "amp_median": float(np.median(amps))}
    if front_end.startswith("wiener_"):
        # wiener_lam<lam>_th<theta>, e.g. wiener_lam1e-3_th0.4
        rest = front_end[len("wiener_"):]
        lam_s, th_s = rest.split("_th")
        lam_rel = float(lam_s[len("lam"):])
        theta = float(th_s)
        kn = np.load(os.path.join(OUTDIR, "kernel_known.npz"))
        s = kn["shape"]
        P_ch = kn["peak_raw"] / sd
        R, _ = r1.wiener_raster(Z, s, P_ch, lam_rel=lam_rel, theta=theta)
        return R, {"lam_rel": lam_rel, "theta": theta}
    raise ValueError(f"unknown front_end {front_end!r}")


def cond_name(sigma):
    return ("critical" if sigma == 1.0 else
            "subcritical" if sigma < 1.0 else "supercritical")


# ---------------------------------------------------------------------- jobs
def job_fit_screen(job):
    """job = (front_end, raster_path). Fit a saved screen raster."""
    import ncc_matlab as nm
    import r1_preprocessing as r1
    front_end, rpath = job
    tag = f"screen_{front_end}"
    log(f"START {tag}")
    t0 = time.time()
    R = np.load(rpath)
    Rtrue = np.load(os.path.join(
        BASE, "positive_control", "rasters",
        "sim_s1.0_seed12345_pathB_spike_raster.npy"))
    recovery = r1.recovery_metrics(R, Rtrue)
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", tag)
    row = rpc.base_row("sim", 1.0, 1.5, 2.0, "B", 12345, "critical",
                       "whole128", N_UNITS, "sim_branching_continuous",
                       rpath, "wholebrain_rows", "mne", 4.0,
                       int(R.sum()), T_BINS)
    row, detail = fit_r1(asdf2, tag, 12345, row, front_end, recovery)
    detail["seconds_total"] = time.time() - t0
    return row, detail


def job_full(job):
    """job = (sigma, seed, front_end). Full Path B with the fixed preprocessing."""
    import ncc_matlab as nm
    import pipeline
    import r1_preprocessing as r1
    import sim_branching as sb
    sigma, seed, front_end = job
    tag = f"sim_s{sigma}_seed{seed}_r1_{front_end}"
    log(f"START {tag}")
    t0 = time.time()
    spath = os.path.join(BASE, "positive_control", "rasters",
                         f"sim_s{sigma}_seed{seed}_pathB_spike_raster.npy")
    Rtrue = np.load(spath)
    times, units = sb.raster_to_spike_lists(Rtrue)
    t1 = time.time()
    X = sb.synthesize_continuous(times, units, n_units=N_UNITS, T=T_BINS,
                                 pulse_sigma_ms=PULSE_SIGMA_MS,
                                 pulse_amp=PULSE_AMP, seed=seed)
    del times, units
    log(f"  {tag}: synthesis done ({time.time() - t1:.1f}s)")
    t1 = time.time()
    Xf = pipeline.filter_session_mne(X, zscore=False)
    del X
    sd = Xf.std(axis=1)
    Z = (Xf - Xf.mean(axis=1, keepdims=True)) / sd[:, None]
    del Xf
    log(f"  {tag}: MNE filter done ({time.time() - t1:.1f}s)")
    t1 = time.time()
    R, fe_info = apply_front_end(Z, sd, front_end)
    del Z
    log(f"  {tag}: preprocessing {front_end} done ({time.time() - t1:.1f}s), "
        f"events={int(R.sum())}")
    recovery = r1.recovery_metrics(R, Rtrue)
    del Rtrue
    log(f"  {tag}: recovery recall={recovery['recall']:.3f} "
        f"precision={recovery['precision']:.3f}")
    rpath = os.path.join(OUTDIR, "rasters", f"{tag}.npy")
    os.makedirs(os.path.dirname(rpath), exist_ok=True)
    np.save(rpath, R.astype(np.int8))
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", tag)
    row = rpc.base_row("sim", sigma, 1.5, 2.0, "B", seed,
                       cond_name(sigma), "whole128", N_UNITS,
                       "sim_branching_continuous", rpath,
                       "wholebrain_rows", "mne", 4.0,
                       int(R.sum()), T_BINS)
    row, detail = fit_r1(asdf2, tag, seed, row, front_end, recovery)
    detail["front_end_info"] = fe_info
    detail["seconds_total"] = time.time() - t0
    return row, detail


def run_jobs(jobs, fn, details_subdir, csv_name):
    rows = []
    t_start = time.time()
    os.makedirs(os.path.join(OUTDIR, details_subdir), exist_ok=True)
    with ProcessPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fn, p): p for p in jobs}
        for fut in as_completed(futs):
            p = futs[fut]
            try:
                row, detail = fut.result()
            except Exception as e:
                import traceback
                log(f"FAILED {p}: {e!r}")
                traceback.print_exc()
                continue
            tag = detail["tag"]
            with open(os.path.join(OUTDIR, details_subdir,
                                   f"{tag}.json"), "w") as f:
                json.dump(detail, f, indent=2, default=float)
            rows.append(row)
            log(f"DONE {tag} ({time.time() - t_start:.0f}s elapsed)")
    csv_path = os.path.join(OUTDIR, csv_name)
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for row in sorted(rows, key=lambda r: (str(r["control"]),
                                               str(r["sigma"]),
                                               str(r["front_end"]),
                                               int(r["seed"]))):
            w.writerow({c: row.get(c) for c in CSV_COLS})
    log(f"WROTE {csv_path} ({len(rows)} rows, "
        f"{time.time() - t_start:.0f}s total)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["fitscreen", "full"], required=True)
    ap.add_argument("--front-end", default="mp_known100")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    os.makedirs(os.path.join(OUTDIR, "rasters"), exist_ok=True)
    if args.mode == "fitscreen":
        names = ["a_max", "b_max_prop_thresh", "c_seg_prop_thresh",
                 "d_findpeaks_prom1.0", "d_findpeaks_prom2.0",
                 "e_mp_known100", "e_mp_known40", "f_mp_estimated40",
                 "mp_known100_thr3.0", "mp_known100_thr3.5",
                 "mp_known100_refined", "mp_known100_refined_thr3.5",
                 "mp_known100_refined_asym",
                 "mp_known100_refined_asym_thr3.5",
                 "mp_estimated40_refined",
                 "mp_estimated40_refined_em2a",
                 "mp_estimated40_refined_em2b",
                 "mp_estimated40_refined_em2a_asym"]
        # Wiener best is added from screen_recovery.json if present
        sr = os.path.join(OUTDIR, "screen_recovery.json")
        if os.path.exists(sr):
            wb = json.load(open(sr)).get("wiener_best")
            if wb:
                names.append(wb)
        jobs = [(n, os.path.join(OUTDIR, "screen_rasters", f"{n}.npy"))
                for n in names
                if os.path.exists(os.path.join(OUTDIR, "screen_rasters",
                                               f"{n}.npy"))]
        log(f"FITSCREEN: {len(jobs)} jobs")
        run_jobs(jobs, job_fit_screen, "details_screen",
                 "screen_fit_results.csv")
    else:
        jobs = [(sigma, seed, args.front_end)
                for sigma in SIGMAS for seed in SEEDS]
        log(f"FULL: front_end={args.front_end}, {len(jobs)} jobs")
        run_jobs(jobs, job_full, "details_full",
                 f"positive_control_r1_results_{args.front_end}.csv")
        merge_full_csvs()


def merge_full_csvs():
    """Merge the per-preprocessing full-run CSVs into the single
    positive_control_r1_results.csv (18 rows when both runs are done)."""
    import glob
    parts = sorted(glob.glob(os.path.join(
        OUTDIR, "positive_control_r1_results_*.csv")))
    parts = [p for p in parts
             if not p.endswith("positive_control_r1_results.csv")]
    rows = []
    for p in parts:
        with open(p, newline="") as f:
            rows.extend(list(csv.DictReader(f)))
    if not rows:
        return
    csv_path = os.path.join(OUTDIR, "positive_control_r1_results.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for row in sorted(rows, key=lambda r: (str(r["control"]),
                                               str(r["sigma"]),
                                               str(r["front_end"]),
                                               int(r["seed"]))):
            w.writerow({c: row.get(c) for c in CSV_COLS})
    log(f"MERGED {csv_path} ({len(rows)} rows from {len(parts)} files)")


if __name__ == "__main__":
    main()
