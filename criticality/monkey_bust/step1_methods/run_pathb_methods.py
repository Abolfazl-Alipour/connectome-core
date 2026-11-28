"""Path B alternative detection methods (Worker 1B, Monkey Criticality or Bust, step 1).

Tests THREE established detection methods on the same Path B sims/traces/MNE
filter as run_pathb_new_raster.py, where the Varley threshold+binarize with
coherence (thr 4.0, R 0.75) passes tau but FAILS alpha at criticality
(alpha 1.744-1.762 vs exact 1.526-1.534, +13.7 to +15.4%; recall 0.62).

Methods (established names only; no new terms, no new methods):
 (a) threshold + binarize without coherence: every sample with |Z| >= thr is
     an event. No cross-channel coherence/R step (R omitted). Z is the MNE-
     filtered, per-channel z-scored trace, so thr is in SD units of Z.
 (b) peak detection: scipy.signal.find_peaks on Z (positive peaks only),
     height = thr * SD (Z SD = 1 by z-scoring), distance = 1 sample (1 ms),
     then binarize peak times. Positive-only differs from the baseline
     Varley rule (|x| local maxima); the probe showed the difference is
     nil here (negative lobes never cross threshold).
 (c) matched filter + peak detection: correlate each channel's filtered trace
     with the KNOWN pulse template (Gaussian, sigma 4 ms, amplitude 6.0,
     half-width 12 ms -- the exact pulse used to build the sim; NOT tuned to
     the data), find_peaks on the matched-filter output, binarize peak times.
     Template is symmetric so convolution == correlation.
     Threshold is measured on the matched-filter output's own scale, two
     scale estimators:
       (c-emp) PRIMARY: thr * per-channel empirical SD of the MF output
         (same convention as the baseline, which uses empirical per-channel
         SD of Z). NOTE: this SD is signal-contaminated (median 50.6 vs
         noise-only ~17.6 at criticality), so the threshold rises with rate.
       (c-mad) DIAGNOSTIC: thr * per-channel MAD-based noise SD
         (1.4826 * median |M - median M|), a standard robust noise-scale
         estimator. Same method, different scale estimator; reported
         separately so a scale-estimator failure cannot masquerade as a
         matched-filter failure (or vice versa).
 Also fitted per cell: (truth) the TRUE raster, as the ceiling reference
 (what perfect detection would give under the same fit).

Thresholds: 4.0, 3.0, 2.5 SD on each method's own output scale.
Sims/traces/filter/fit IDENTICAL to baseline: branching sim (sigma
0.9/1.0/1.1, seeds 12345/999/777, N=128, T=900000, lam calibrated),
continuous traces (white noise + Gaussian pulse per spike, 4 ms / 6.0),
pipeline.filter_session_mne (REAL MNE), our_pipeline.fit_row_ours.
Each (sigma, seed) cell generated once, filtered once; all methods x
thresholds run on the same filtered traces in memory. No filtered traces
or detected rasters saved to disk.

Pass bars (per method x threshold):
 (1) Path B gate bar -- critical tau within 10% of 1.5 on all 3 seeds;
     critical alpha within 10% of the finite-range exact target on all 3
     seeds; mean-size 95% CIs non-overlapping across sub/critical/super on
     every seed.
 (2) Program bar (stricter) -- critical alpha within ~5% of the exact
     target AND detected mean size within ~20% of true (reported against
     both TRUE references: the branching-process counts mean and the true
     raster mean size).

Outputs (Beast): monkey_bust/step1_methods/pathb_methods.csv,
  monkey_bust/step1_methods/pathb_methods_details.json,
  monkey_bust/step1_methods/run.log

Usage on Beast (from scripts/):
  nohup python3 ../monkey_bust/step1_methods/run_pathb_methods.py --workers 4 > ../monkey_bust/step1_methods/run.log 2>&1 &
"""
import argparse
import csv
import hashlib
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
OUTDIR = os.path.join(BASE, "monkey_bust", "step1_methods")
SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
N_UNITS = 128
T_BINS = 900000
TARGET_RATE = 0.15
PULSE_SIGMA_MS = 4.0
PULSE_AMP = 6.0
PULSE_HALF_MS = 12
RECORDED_LAM = 0.002168
THRESHOLDS = (4.0, 3.0, 2.5)

# Known pulse template (exact sim pulse; NOT tuned to the data).
_T = np.arange(-PULSE_HALF_MS, PULSE_HALF_MS + 1, dtype=np.float64)
TEMPLATE = (PULSE_AMP * np.exp(-0.5 * (_T / PULSE_SIGMA_MS) ** 2))


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def within_2ms(true_times, det_times):
    """Fraction of true_times with a detected time within 2 ms (same ch)."""
    if len(det_times) == 0 or len(true_times) == 0:
        return 0.0
    idx = np.searchsorted(det_times, true_times)
    ok = np.zeros(len(true_times), dtype=bool)
    lo = np.clip(idx - 1, 0, len(det_times) - 1)
    hi = np.clip(idx, 0, len(det_times) - 1)
    ok |= np.abs(det_times[lo] - true_times) <= 2
    ok |= np.abs(det_times[hi] - true_times) <= 2
    return float(ok.mean())


def mean_avalanche_size(raster):
    """Avalanches = maximal runs of non-empty 1-ms bins. (n_av, mean_size)."""
    active = (raster.sum(axis=0) > 0).astype(np.int8)
    padded = np.concatenate([[0], active, [0]])
    d = np.diff(padded)
    starts = np.flatnonzero(d == 1)
    n_av = len(starts)
    total = int(raster.sum())
    return n_av, (total / n_av if n_av else float("nan"))


def per_channel_metrics(R, true_times, true_units):
    """Mean recall/precision within 2 ms, per channel, over channels
    with at least one true spike (same definition as run_pathb_new_raster)."""
    recs, precs = [], []
    for ch in range(R.shape[0]):
        tt = true_times[true_units == ch]
        dt = np.flatnonzero(R[ch] > 0)
        if len(tt) == 0:
            continue
        recs.append(within_2ms(tt, dt))
        precs.append(within_2ms(dt, tt))
    return float(np.mean(recs)) if recs else float("nan"), \
        float(np.mean(precs)) if precs else float("nan")


def segment_merge_loss(Z, true_times, true_units):
    """1 - distinct mean-crossing segments holding a true spike / true spikes
    (verify_no_max_criteria definition; trace property, raster-independent)."""
    import pipeline
    segs_holding = 0
    total = int(len(true_times))
    for ch in range(Z.shape[0]):
        bounds = pipeline._segments_for_channel(Z[ch])
        tt = true_times[true_units == ch]
        if len(tt) == 0:
            continue
        seg_idx = np.searchsorted(bounds, tt, side="right") - 1
        segs_holding += len(np.unique(seg_idx))
    return 1.0 - segs_holding / total if total else float("nan"), segs_holding


def calibrate_lam():
    import sim_branching as sb
    rng = np.random.default_rng(12345)
    mean_size, _ = sb.mean_avalanche_size(rng, 1.0, n_avalanches=2000)
    lam = TARGET_RATE / mean_size
    log(f"CALIBRATION sigma=1.0 mean_size={mean_size:.2f} "
        f"-> lam={lam:.6f}/ms (recorded {RECORDED_LAM})")
    return lam, mean_size


# ------------------------------------------------------------- detectors
def raster_binarize(Z, thr):
    """(a) Threshold + binarize without coherence: every sample with
    |Z| >= thr is an event. No R step."""
    return (np.abs(Z) >= thr).astype(np.int8)


def raster_find_peaks(Z, thr):
    """(b) Peak detection: scipy find_peaks on Z (positive peaks only),
    height = thr (Z SD = 1), distance = 1 sample (1 ms)."""
    from scipy.signal import find_peaks
    n, T = Z.shape
    R = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        pk, _ = find_peaks(Z[i], height=thr, distance=1)
        R[i, pk] = 1
    return R


def matched_filter_output(Z):
    """(c) Correlate each channel's filtered trace with the known pulse
    template. Template is symmetric, so convolution == correlation."""
    from scipy.signal import fftconvolve
    kern = TEMPLATE.astype(np.float32)
    n, T = Z.shape
    M = np.empty((n, T), dtype=np.float32)
    for i in range(n):
        M[i] = fftconvolve(Z[i], kern, mode="same").astype(np.float32)
    return M


def raster_mf_peaks(M, sd, thr):
    """Peak detection on matched-filter output M with per-channel
    threshold thr * sd[i]."""
    from scipy.signal import find_peaks
    n, T = M.shape
    R = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        pk, _ = find_peaks(M[i], height=thr * sd[i], distance=1)
        R[i, pk] = 1
    return R


def job_run(job):
    """job = (sigma, seed, lam). One cell: sim + traces + filter once,
    then all methods x thresholds in memory. Returns (rows, detail)."""
    import pipeline
    import sim_branching as sb
    import our_pipeline as op

    sigma, seed, lam = job
    tag = f"sim_s{sigma}_seed{seed}_methods"
    log(f"START {tag} lam={lam:.6f}")
    t0 = time.time()
    raster, info = sb.simulate_branching(sigma, n_units=N_UNITS, T=T_BINS,
                                         lam=lam, seed=seed)
    true_spikes = int(raster.sum())
    true_n_av, true_ms_raster = mean_avalanche_size(raster)
    log(f"  {tag}: sim done ({time.time() - t0:.1f}s) "
        f"true_spikes(raster)={true_spikes} raw={info['raw_spike_count']} "
        f"rate={info['event_rate_per_ms']:.4f}/ms cap_hits={info['cap_hits']} "
        f"true_mean_size_counts={info['mean_size_counts']:.2f} "
        f"true_mean_size_raster={true_ms_raster:.2f} true_n_av={true_n_av}")
    times, units = sb.raster_to_spike_lists(raster)
    t1 = time.time()
    X = sb.synthesize_continuous(times, units, n_units=N_UNITS, T=T_BINS,
                                 pulse_sigma_ms=PULSE_SIGMA_MS,
                                 pulse_amp=PULSE_AMP, seed=seed)
    log(f"  {tag}: synthesis done ({time.time() - t1:.1f}s)")
    t1 = time.time()
    import mne
    Z = pipeline.filter_session_mne(X)
    del X
    Z = np.ascontiguousarray(Z, dtype=np.float32)
    log(f"  {tag}: MNE filter done ({time.time() - t1:.1f}s) "
        f"mne={mne.__version__}")
    t1 = time.time()
    seg_ml, segs_holding = segment_merge_loss(Z, times, units)
    log(f"  {tag}: segment merge loss {seg_ml:.3f} "
        f"({segs_holding} segs / {true_spikes} spikes) ({time.time() - t1:.1f}s)")

    # diagnostics: Z value at true spike times (threshold headroom)
    z_at = np.concatenate([Z[ch, times[units == ch]]
                           for ch in range(N_UNITS)
                           if np.any(units == ch)])
    z_med, z_p10, z_p90 = (float(np.median(z_at)),
                           float(np.quantile(z_at, 0.1)),
                           float(np.quantile(z_at, 0.9)))
    log(f"  {tag}: Z at true spikes median={z_med:.2f} p10={z_p10:.2f} "
        f"p90={z_p90:.2f} frac>4={float(np.mean(z_at > 4.0)):.3f}")
    del z_at

    rows, details = [], {}
    common = {
        "sigma": sigma, "seed": seed, "lam_per_ms": lam,
        "true_spikes_raster": true_spikes,
        "true_spikes_raw": int(info["raw_spike_count"]),
        "event_rate_per_ms": float(info["event_rate_per_ms"]),
        "cap_hits": int(info["cap_hits"]),
        "n_seeds": int(info["n_seeds"]),
        "true_mean_size_counts": float(info["mean_size_counts"]),
        "true_mean_size_raster": float(true_ms_raster),
        "true_n_avalanches": int(true_n_av),
        "segment_merge_loss": seg_ml,
        "segments_holding_spikes": int(segs_holding),
        "z_at_true_median": z_med, "z_at_true_p10": z_p10,
        "z_at_true_p90": z_p90,
    }

    def fit_and_row(R, method, thr, scale, thr_value_med,
                    mf_sd_med=None, mf_noise_sd_med=None,
                    mf_at_true_med=None):
        t1 = time.time()
        rec, prec = per_channel_metrics(R, times, units)
        n_av, ms = mean_avalanche_size(R)
        row, detail = op.fit_row_ours(R, seed=seed)
        n_events = int(R.sum())
        log(f"  {tag}: {method} thr={thr} events={n_events} "
            f"recall={rec:.3f} precision={prec:.3f} n_av={n_av} "
            f"mean_size={ms:.2f} tau={row.get('tau')} "
            f"alpha={row.get('alpha')} ({time.time() - t1:.1f}s)")
        res = dict(common)
        res.update({
            "method": method, "threshold_sd": thr,
            "threshold_scale": scale,
            "threshold_value_median": thr_value_med,
            "mf_sd_median": mf_sd_med,
            "mf_noise_sd_median": mf_noise_sd_med,
            "mf_at_true_median": mf_at_true_med,
            "events": n_events,
            "events_per_true": float(n_events / true_spikes),
            "recall_2ms": rec, "precision_2ms": prec,
            "n_avalanches": int(n_av), "mean_size": float(ms),
            "merge_loss_events": 1.0 - float(n_events) / true_spikes,
            "tau": row.get("tau"), "tau_xmin": row.get("tau_xmin"),
            "tau_xmax": row.get("tau_xmax"),
            "tau_p": row.get("tau_p"),
            "tau_exact": row.get("tau_exact"),
            "tau_err_pct_vs_exact": row.get("tau_err_pct_vs_exact"),
            "alpha": row.get("alpha"),
            "alpha_xmin": row.get("alpha_xmin"),
            "alpha_xmax": row.get("alpha_xmax"),
            "alpha_p": row.get("alpha_p"),
            "alpha_exact": row.get("alpha_exact"),
            "alpha_err_pct_vs_exact": row.get("alpha_err_pct_vs_exact"),
            "gamma_reg": row.get("gamma_reg"),
            "gamma_collapse": row.get("gamma_collapse"),
            "collapse_error": row.get("collapse_error"),
            "scaling_pass": row.get("scaling_pass"),
            "scaling_rel_diff": row.get("scaling_rel_diff"),
            # branching parameter sigma (Beggs & Plenz 2003) + MR one-step
            "br_sigma": row.get("br_beggs"),
            "br_mr": row.get("br_mr"),
            "mean_size_ci_lo": row.get("mean_size_ci_lo"),
            "mean_size_ci_hi": row.get("mean_size_ci_hi"),
            "seconds_cell": time.time() - t0,
        })
        rows.append(res)
        details[f"{tag}_{method}_thr{thr}"] = detail
        return res

    # ---- truth ceiling reference (perfect detection, same fit)
    t1 = time.time()
    row_t, det_t = op.fit_row_ours(raster, seed=seed)
    n_av_t, ms_t = mean_avalanche_size(raster)
    log(f"  {tag}: TRUTH events={true_spikes} recall=1.000 precision=1.000 "
        f"n_av={n_av_t} mean_size={ms_t:.2f} tau={row_t.get('tau')} "
        f"alpha={row_t.get('alpha')} ({time.time() - t1:.1f}s)")
    res_t = dict(common)
    res_t.update({
        "method": "truth", "threshold_sd": None,
        "threshold_scale": "n/a (true raster)",
        "threshold_value_median": None,
        "mf_sd_median": None, "mf_noise_sd_median": None,
        "mf_at_true_median": None,
        "events": true_spikes, "events_per_true": 1.0,
        "recall_2ms": 1.0, "precision_2ms": 1.0,
        "n_avalanches": int(n_av_t), "mean_size": float(ms_t),
        "merge_loss_events": 0.0,
        "tau": row_t.get("tau"), "tau_xmin": row_t.get("tau_xmin"),
        "tau_xmax": row_t.get("tau_xmax"), "tau_p": row_t.get("tau_p"),
        "tau_exact": row_t.get("tau_exact"),
        "tau_err_pct_vs_exact": row_t.get("tau_err_pct_vs_exact"),
        "alpha": row_t.get("alpha"), "alpha_xmin": row_t.get("alpha_xmin"),
        "alpha_xmax": row_t.get("alpha_xmax"),
        "alpha_p": row_t.get("alpha_p"),
        "alpha_exact": row_t.get("alpha_exact"),
        "alpha_err_pct_vs_exact": row_t.get("alpha_err_pct_vs_exact"),
        "gamma_reg": row_t.get("gamma_reg"),
        "gamma_collapse": row_t.get("gamma_collapse"),
        "collapse_error": row_t.get("collapse_error"),
        "scaling_pass": row_t.get("scaling_pass"),
        "scaling_rel_diff": row_t.get("scaling_rel_diff"),
        "br_sigma": row_t.get("br_beggs"), "br_mr": row_t.get("br_mr"),
        "mean_size_ci_lo": row_t.get("mean_size_ci_lo"),
        "mean_size_ci_hi": row_t.get("mean_size_ci_hi"),
        "seconds_cell": time.time() - t0,
    })
    rows.append(res_t)
    details[f"{tag}_truth"] = det_t
    del raster

    # ---- (a) threshold + binarize without coherence
    for thr in THRESHOLDS:
        R = raster_binarize(Z, thr)
        fit_and_row(R, "threshold_binarize_no_coherence", thr,
                    "SD of z-scored filtered trace Z (per-channel SD = 1)",
                    float(thr))
        del R

    # ---- (b) peak detection (find_peaks, positive peaks only)
    for thr in THRESHOLDS:
        R = raster_find_peaks(Z, thr)
        fit_and_row(R, "peak_detection_find_peaks", thr,
                    "SD of z-scored filtered trace Z (per-channel SD = 1)",
                    float(thr))
        del R

    # ---- (c) matched filter + peak detection (one MF build per cell)
    t1 = time.time()
    M = matched_filter_output(Z)
    log(f"  {tag}: matched filter build ({time.time() - t1:.1f}s) "
        f"||template||={float(np.linalg.norm(TEMPLATE)):.2f}")
    sd_emp = M.std(axis=1)
    med = np.median(M, axis=1)
    mad = np.median(np.abs(M - med[:, None]), axis=1)
    sd_mad = 1.4826 * mad
    mf_at = np.concatenate([M[ch, times[units == ch]]
                            for ch in range(N_UNITS)
                            if np.any(units == ch)])
    mf_at_med = float(np.median(mf_at))
    log(f"  {tag}: MF output SD(empirical) median={float(np.median(sd_emp)):.2f} "
        f"SD(MAD noise) median={float(np.median(sd_mad)):.2f} "
        f"MF at true spikes median={mf_at_med:.1f}")
    del mf_at
    for thr in THRESHOLDS:
        R = raster_mf_peaks(M, sd_emp, thr)
        fit_and_row(R, "matched_filter_empirical_sd", thr,
                    "per-channel empirical SD of matched-filter output",
                    float(thr * np.median(sd_emp)),
                    mf_sd_med=float(np.median(sd_emp)),
                    mf_noise_sd_med=float(np.median(sd_mad)),
                    mf_at_true_med=mf_at_med)
        del R
    for thr in THRESHOLDS:
        R = raster_mf_peaks(M, sd_mad, thr)
        fit_and_row(R, "matched_filter_mad_sd_DIAGNOSTIC", thr,
                    "per-channel MAD-based noise SD of matched-filter output "
                    "(diagnostic scale estimator)",
                    float(thr * np.median(sd_mad)),
                    mf_sd_med=float(np.median(sd_emp)),
                    mf_noise_sd_med=float(np.median(sd_mad)),
                    mf_at_true_med=mf_at_med)
        del R
    del M, Z
    log(f"DONE {tag} ({time.time() - t0:.0f}s)")
    return rows, details


CSV_COLS = [
    "method", "threshold_sd", "threshold_scale", "threshold_value_median",
    "mf_sd_median", "mf_noise_sd_median", "mf_at_true_median",
    "sigma", "seed", "lam_per_ms", "true_spikes_raster",
    "true_spikes_raw", "event_rate_per_ms", "cap_hits", "n_seeds",
    "true_mean_size_counts", "true_mean_size_raster", "true_n_avalanches",
    "segment_merge_loss", "segments_holding_spikes",
    "z_at_true_median", "z_at_true_p10", "z_at_true_p90",
    "events", "events_per_true", "recall_2ms", "precision_2ms",
    "n_avalanches", "mean_size", "merge_loss_events",
    "tau", "tau_xmin", "tau_xmax", "tau_p", "tau_exact",
    "tau_err_pct_vs_exact",
    "alpha", "alpha_xmin", "alpha_xmax", "alpha_p", "alpha_exact",
    "alpha_err_pct_vs_exact",
    "gamma_reg", "gamma_collapse", "collapse_error",
    "scaling_pass", "scaling_rel_diff", "br_sigma", "br_mr",
    "mean_size_ci_lo", "mean_size_ci_hi", "seconds_cell",
]


def evaluate(results):
    """Pass/fail per (method, threshold) against both bars."""
    out = {}
    methods = sorted({r["method"] for r in results})
    for method in methods:
        for thr in sorted({r["threshold_sd"] for r in results
                           if r["method"] == method
                           and r["threshold_sd"] is not None}):
            rows = [r for r in results
                    if r["method"] == method and r["threshold_sd"] == thr]
            crit = [r for r in rows if r["sigma"] == 1.0]
            tau_pass = bool(crit) and all(
                r["tau"] is not None and abs(r["tau"] - 1.5) / 1.5 <= 0.10
                for r in crit)
            alpha_pass = bool(crit) and all(
                r["alpha_err_pct_vs_exact"] is not None
                and abs(r["alpha_err_pct_vs_exact"]) <= 10.0 for r in crit)
            ci_pass = None
            try:
                ci_pass = True
                for seed in SEEDS:
                    sub = next(r for r in rows
                               if r["sigma"] == 0.9 and r["seed"] == seed)
                    cri = next(r for r in rows
                               if r["sigma"] == 1.0 and r["seed"] == seed)
                    sup = next(r for r in rows
                               if r["sigma"] == 1.1 and r["seed"] == seed)
                    ok = (sub["mean_size_ci_hi"] < cri["mean_size_ci_lo"]
                          and cri["mean_size_ci_hi"] < sup["mean_size_ci_lo"])
                    ci_pass = ci_pass and ok
            except StopIteration:
                ci_pass = None
            prog_alpha = bool(crit) and all(
                r["alpha_err_pct_vs_exact"] is not None
                and abs(r["alpha_err_pct_vs_exact"]) <= 5.0 for r in crit)
            prog_ms_counts = bool(crit) and all(
                abs(r["mean_size"] - r["true_mean_size_counts"])
                / r["true_mean_size_counts"] <= 0.20 for r in crit)
            prog_ms_raster = bool(crit) and all(
                abs(r["mean_size"] - r["true_mean_size_raster"])
                / r["true_mean_size_raster"] <= 0.20 for r in crit)
            scaling_pass = bool(crit) and all(
                bool(r["scaling_pass"]) for r in crit)
            gate = bool(tau_pass and alpha_pass and ci_pass)
            program = bool(prog_alpha and prog_ms_counts)
            out[f"{method}@{thr}"] = {
                "gate_pass": gate, "tau_pass": tau_pass,
                "alpha_pass_10pct": alpha_pass, "ci_pass": ci_pass,
                "program_pass": program,
                "program_alpha_5pct": prog_alpha,
                "program_mean_size_vs_counts_20pct": prog_ms_counts,
                "program_mean_size_vs_raster_20pct": prog_ms_raster,
                "scaling_pass_all_critical": scaling_pass,
                "tau_values": [r["tau"] for r in sorted(
                    crit, key=lambda r: r["seed"])],
                "alpha_values": [r["alpha"] for r in sorted(
                    crit, key=lambda r: r["seed"])],
                "alpha_err_pct_vs_exact": [
                    r["alpha_err_pct_vs_exact"] for r in sorted(
                        crit, key=lambda r: r["seed"])],
                "mean_size_values": [r["mean_size"] for r in sorted(
                    crit, key=lambda r: r["seed"])],
                "recall_values": [r["recall_2ms"] for r in sorted(
                    crit, key=lambda r: r["seed"])],
                "precision_values": [r["precision_2ms"] for r in sorted(
                    crit, key=lambda r: r["seed"])],
            }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset like 1.0:12345 (default: all 9 jobs)")
    args = ap.parse_args()
    sys.path.insert(0, os.path.join(BASE, "scripts"))
    os.makedirs(OUTDIR, exist_ok=True)
    import mne
    lam, mean_size = calibrate_lam()
    prov = {
        "script": os.path.basename(__file__),
        "source_script": "run_pathb_new_raster.py (same sim/traces/filter/fit)",
        "pipeline_py_md5": md5_of(os.path.join(BASE, "scripts",
                                                "pipeline.py")),
        "mne_version": mne.__version__,
        "lam_per_ms": lam, "lam_recorded": RECORDED_LAM,
        "lam_matches_recorded": abs(lam - RECORDED_LAM) < 1e-4,
        "target_rate_per_ms": TARGET_RATE,
        "T_bins": T_BINS, "n_units": N_UNITS,
        "pulse_sigma_ms": PULSE_SIGMA_MS, "pulse_amp": PULSE_AMP,
        "pulse_half_ms": PULSE_HALF_MS,
        "template": "Gaussian sigma 4 ms, amp 6.0, half-width 12 ms "
                    "(exact sim pulse; not tuned)",
        "template_norm": float(np.linalg.norm(TEMPLATE)),
        "thresholds": list(THRESHOLDS),
        "fit": "our_pipeline.fit_row_ours (own fixed-range MLE)",
        "traces_saved": False, "rasters_saved": False,
        "started_utc": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
    }
    log(f"PROVENANCE {json.dumps(prov)}")
    jobs = []
    for sigma in SIGMAS:
        for seed in SEEDS:
            if args.only and f"{sigma}:{seed}" not in args.only:
                continue
            jobs.append((sigma, seed, lam))
    results, details = [], {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(job_run, j): j for j in jobs}
        for fut in as_completed(futs):
            cell_rows, cell_details = fut.result()
            results.extend(cell_rows)
            details.update(cell_details)
            for r in cell_rows:
                log(f"DONE sigma={r['sigma']} seed={r['seed']} "
                    f"method={r['method']} thr={r['threshold_sd']} "
                    f"tau={r['tau']} alpha={r['alpha']} "
                    f"({r['seconds_cell']:.0f}s)")
    results.sort(key=lambda r: (str(r["method"]), str(r["threshold_sd"]),
                                r["sigma"], r["seed"]))
    csv_path = os.path.join(OUTDIR, "pathb_methods.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in results:
            w.writerow({k: r.get(k) for k in CSV_COLS})
    verdict = evaluate(results)
    prov["finished_utc"] = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())
    prov["seconds_total"] = time.time() - t0
    prov["verdict"] = verdict
    with open(os.path.join(OUTDIR, "pathb_methods_details.json"), "w") as f:
        json.dump({"provenance": prov, "verdict": verdict,
                   "details": details}, f, indent=1, default=str)
    log(f"VERDICT {json.dumps(verdict, indent=1)}")
    log(f"WROTE {csv_path}")
    log(f"TOTAL {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
