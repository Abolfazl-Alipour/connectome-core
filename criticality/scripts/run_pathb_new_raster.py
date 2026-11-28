"""Path B positive control RE-RUN with the NEW per-pulse coherence_raster
(Reza order Nov 27 2026: segment-argmax removed from coherence_raster).

Validation re-run, not a new design. Same chain as the recorded Path B
control, only the raster changes:
  branching sim (sigma 0.9/1.0/1.1, seeds 12345/999/777, lam calibrated
  to the recorded drive, T=900000, N=128)
  -> continuous traces (white noise + Gaussian pulse per spike, 4 ms / 6.0)
  -> pipeline.filter_session_mne (REAL MNE on Beast, never the scipy replica)
  -> NEW pipeline.coherence_raster (thr 4.0, R 0.75, per-pulse seeds)
  -> our_pipeline.fit_row_ours (own fixed-range MLE + scaling + collapse)
Same-trace legacy comparison: pipeline.coherence_raster_segmax on the same
filtered traces, fitted the same way. No monkey data (gated). R step kept
(R=0.75); Reza has not decided on dropping it.

Pass bar (same as the round-1 gate, monkey_gate.json):
  critical tau within 10% of 1.5 on all 3 seeds;
  critical alpha within 10% of the finite-range exact target on all 3 seeds;
  mean-size 95% CIs non-overlapping across sub/critical/super on every seed.
Scaling pass (reg vs collapse) reported as a secondary leg.

Outputs (Beast): pathb_new_raster/pathb_new_raster_results.csv,
  pathb_new_raster/pathb_new_raster_details.json,
  pathb_new_raster/rasters/*.npy (new + legacy detected rasters),
  pathb_new_raster/run_pathb_new_raster.log

Usage on Beast (from scripts/):
  nohup python3 run_pathb_new_raster.py > ../pathb_new_raster/run.log 2>&1 &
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
OUTDIR = os.path.join(BASE, "pathb_new_raster")
SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
N_UNITS = 128
T_BINS = 900000
TARGET_RATE = 0.15  # events/ms; lam calibrated the same way as the recorded control
PULSE_SIGMA_MS = 4.0
PULSE_AMP = 6.0
RECORDED_LAM = 0.002168  # from run_positive_control.calibrate_lam()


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
    with at least one true spike (same definition as verify_no_max_criteria)."""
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


def job_run(job):
    """job = (sigma, seed, lam). Returns flat result dict + detail dict."""
    import pipeline
    import sim_branching as sb
    import our_pipeline as op

    sigma, seed, lam = job
    tag = f"sim_s{sigma}_seed{seed}_pathB_new"
    log(f"START {tag} lam={lam:.6f}")
    t0 = time.time()
    raster, info = sb.simulate_branching(sigma, n_units=N_UNITS, T=T_BINS,
                                         lam=lam, seed=seed)
    true_spikes = int(raster.sum())
    log(f"  {tag}: sim done ({time.time() - t0:.1f}s) "
        f"true_spikes(raster)={true_spikes} raw={info['raw_spike_count']} "
        f"rate={info['event_rate_per_ms']:.4f}/ms cap_hits={info['cap_hits']}")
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
    log(f"  {tag}: MNE filter done ({time.time() - t1:.1f}s) "
        f"mne={mne.__version__}")
    t1 = time.time()
    R_new = pipeline.coherence_raster(Z, threshold=4.0, R=0.75)
    log(f"  {tag}: NEW raster done ({time.time() - t1:.1f}s) "
        f"events={int(R_new.sum())}")
    t1 = time.time()
    R_max = pipeline.max_raster(Z, threshold=4.0)
    new_eq_max = bool(np.array_equal(R_new, R_max))
    log(f"  {tag}: max_raster done ({time.time() - t1:.1f}s) "
        f"events={int(R_max.sum())} new==max: {new_eq_max}")
    t1 = time.time()
    R_old = pipeline.coherence_raster_segmax(Z, threshold=4.0, R=0.75)
    log(f"  {tag}: LEGACY segmax raster done ({time.time() - t1:.1f}s) "
        f"events={int(R_old.sum())}")
    t1 = time.time()
    seg_ml, segs_holding = segment_merge_loss(Z, times, units)
    log(f"  {tag}: segment merge loss {seg_ml:.3f} "
        f"({segs_holding} segs / {true_spikes} spikes) ({time.time() - t1:.1f}s)")
    del Z

    # save detected rasters (true raster is exactly regenerable from seed)
    rdir = os.path.join(OUTDIR, "rasters")
    os.makedirs(rdir, exist_ok=True)
    np.save(os.path.join(rdir, f"{tag}_new.npy"), R_new)
    np.save(os.path.join(rdir, f"{tag}_legacy.npy"), R_old)

    def fit_and_metrics(R, label):
        rec, prec = per_channel_metrics(R, times, units)
        n_av, ms = mean_avalanche_size(R)
        row, detail = op.fit_row_ours(R, seed=seed)
        log(f"  {tag}: {label} events={int(R.sum())} recall={rec:.3f} "
            f"precision={prec:.3f} n_av={n_av} mean_size={ms:.2f} "
            f"tau={row.get('tau')} alpha={row.get('alpha')}")
        return row, detail, rec, prec, n_av, ms

    row_new, det_new, rec_new, prec_new, nav_new, ms_new = \
        fit_and_metrics(R_new, "NEW")
    row_old, det_old, rec_old, prec_old, nav_old, ms_old = \
        fit_and_metrics(R_old, "LEGACY")

    res = {
        "sigma": sigma, "seed": seed, "lam_per_ms": lam,
        "true_spikes_raster": true_spikes,
        "true_spikes_raw": int(info["raw_spike_count"]),
        "event_rate_per_ms": float(info["event_rate_per_ms"]),
        "cap_hits": int(info["cap_hits"]),
        "n_seeds": int(info["n_seeds"]),
        "mean_size_counts": float(info["mean_size_counts"]),
        "segment_merge_loss": seg_ml,
        "segments_holding_spikes": int(segs_holding),
        "new_eq_max_raster": new_eq_max,
        "new_events": int(R_new.sum()),
        "new_events_per_true": float(R_new.sum() / true_spikes),
        "new_recall_2ms": rec_new, "new_precision_2ms": prec_new,
        "new_n_avalanches": int(nav_new), "new_mean_size": float(ms_new),
        "new_merge_loss_events": 1.0 - float(R_new.sum()) / true_spikes,
        "new_tau": row_new.get("tau"), "new_tau_xmin": row_new.get("tau_xmin"),
        "new_tau_xmax": row_new.get("tau_xmax"),
        "new_tau_p": row_new.get("tau_p"),
        "new_tau_exact": row_new.get("tau_exact"),
        "new_tau_err_pct_vs_exact": row_new.get("tau_err_pct_vs_exact"),
        "new_alpha": row_new.get("alpha"),
        "new_alpha_xmin": row_new.get("alpha_xmin"),
        "new_alpha_xmax": row_new.get("alpha_xmax"),
        "new_alpha_p": row_new.get("alpha_p"),
        "new_alpha_exact": row_new.get("alpha_exact"),
        "new_alpha_err_pct_vs_exact": row_new.get("alpha_err_pct_vs_exact"),
        "new_gamma_reg": row_new.get("gamma_reg"),
        "new_gamma_collapse": row_new.get("gamma_collapse"),
        "new_collapse_error": row_new.get("collapse_error"),
        "new_scaling_pass": row_new.get("scaling_pass"),
        "new_scaling_rel_diff": row_new.get("scaling_rel_diff"),
        "new_br_beggs": row_new.get("br_beggs"),
        "new_br_mr": row_new.get("br_mr"),
        "new_mean_size_ci_lo": row_new.get("mean_size_ci_lo"),
        "new_mean_size_ci_hi": row_new.get("mean_size_ci_hi"),
        "legacy_events": int(R_old.sum()),
        "legacy_events_per_true": float(R_old.sum() / true_spikes),
        "legacy_recall_2ms": rec_old, "legacy_precision_2ms": prec_old,
        "legacy_n_avalanches": int(nav_old), "legacy_mean_size": float(ms_old),
        "legacy_merge_loss_events": 1.0 - float(R_old.sum()) / true_spikes,
        "legacy_tau": row_old.get("tau"),
        "legacy_alpha": row_old.get("alpha"),
        "legacy_collapse_error": row_old.get("collapse_error"),
        "legacy_scaling_pass": row_old.get("scaling_pass"),
        "legacy_br_beggs": row_old.get("br_beggs"),
        "legacy_br_mr": row_old.get("br_mr"),
        "legacy_mean_size_ci_lo": row_old.get("mean_size_ci_lo"),
        "legacy_mean_size_ci_hi": row_old.get("mean_size_ci_hi"),
        "seconds_total": time.time() - t0,
    }
    detail = {"tag": tag, "sim_info": info,
              "new_fit_detail": det_new, "legacy_fit_detail": det_old}
    return res, detail


CSV_COLS = [
    "sigma", "seed", "lam_per_ms", "true_spikes_raster", "true_spikes_raw",
    "event_rate_per_ms", "cap_hits", "n_seeds", "mean_size_counts",
    "segment_merge_loss", "segments_holding_spikes", "new_eq_max_raster",
    "new_events", "new_events_per_true", "new_recall_2ms",
    "new_precision_2ms", "new_n_avalanches", "new_mean_size",
    "new_merge_loss_events",
    "new_tau", "new_tau_xmin", "new_tau_xmax", "new_tau_p", "new_tau_exact",
    "new_tau_err_pct_vs_exact",
    "new_alpha", "new_alpha_xmin", "new_alpha_xmax", "new_alpha_p",
    "new_alpha_exact", "new_alpha_err_pct_vs_exact",
    "new_gamma_reg", "new_gamma_collapse", "new_collapse_error",
    "new_scaling_pass", "new_scaling_rel_diff", "new_br_beggs", "new_br_mr",
    "new_mean_size_ci_lo", "new_mean_size_ci_hi",
    "legacy_events", "legacy_events_per_true", "legacy_recall_2ms",
    "legacy_precision_2ms", "legacy_n_avalanches", "legacy_mean_size",
    "legacy_merge_loss_events",
    "legacy_tau", "legacy_alpha", "legacy_collapse_error",
    "legacy_scaling_pass", "legacy_br_beggs", "legacy_br_mr",
    "legacy_mean_size_ci_lo", "legacy_mean_size_ci_hi",
    "seconds_total",
]


def evaluate(results):
    """Pass/fail against the round-1 gate bar, NEW raster only.
    Partial runs (smoke test) report tau/alpha on the rows present and
    ci_pass=None when the full seed set is missing."""
    crit = [r for r in results if r["sigma"] == 1.0]
    tau_pass = bool(crit) and all(
        r["new_tau"] is not None and abs(r["new_tau"] - 1.5) / 1.5 <= 0.10
        for r in crit)
    alpha_pass = bool(crit) and all(
        r["new_alpha_err_pct_vs_exact"] is not None
        and abs(r["new_alpha_err_pct_vs_exact"]) <= 10.0 for r in crit)
    ci_pass = None
    try:
        ci_pass = True
        for seed in SEEDS:
            sub = next(r for r in results
                       if r["sigma"] == 0.9 and r["seed"] == seed)
            cri = next(r for r in results
                       if r["sigma"] == 1.0 and r["seed"] == seed)
            sup = next(r for r in results
                       if r["sigma"] == 1.1 and r["seed"] == seed)
            ok = (sub["new_mean_size_ci_hi"] < cri["new_mean_size_ci_lo"]
                  and cri["new_mean_size_ci_hi"] < sup["new_mean_size_ci_lo"])
            ci_pass = ci_pass and ok
    except StopIteration:
        ci_pass = None
    scaling_pass = bool(crit) and all(bool(r["new_scaling_pass"])
                                      for r in crit)
    verdict = "PASS" if (tau_pass and alpha_pass and ci_pass) else (
        "FAIL" if (tau_pass is False or alpha_pass is False
                   or ci_pass is False) else "PARTIAL-RUN")
    return {"verdict": verdict, "tau_pass": tau_pass,
            "alpha_pass": alpha_pass, "ci_pass": ci_pass,
            "scaling_pass_all_critical": scaling_pass,
            "tau_values": [r["new_tau"] for r in sorted(
                crit, key=lambda r: r["seed"])],
            "alpha_values": [r["new_alpha"] for r in sorted(
                crit, key=lambda r: r["seed"])],
            "alpha_err_pct_vs_exact": [r["new_alpha_err_pct_vs_exact"]
                                       for r in sorted(
                                           crit, key=lambda r: r["seed"])]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset like 1.0:12345 (default: all 9 jobs)")
    args = ap.parse_args()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(os.path.join(OUTDIR, "rasters"), exist_ok=True)
    import mne
    lam, mean_size = calibrate_lam()
    prov = {
        "script": os.path.basename(__file__),
        "pipeline_py_md5": md5_of(os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "pipeline.py")),
        "mne_version": mne.__version__,
        "lam_per_ms": lam, "lam_recorded": RECORDED_LAM,
        "lam_matches_recorded": abs(lam - RECORDED_LAM) < 1e-4,
        "target_rate_per_ms": TARGET_RATE,
        "T_bins": T_BINS, "n_units": N_UNITS,
        "pulse_sigma_ms": PULSE_SIGMA_MS, "pulse_amp": PULSE_AMP,
        "threshold": 4.0, "R": 0.75,
        "raster": "pipeline.coherence_raster (per-pulse, Nov 27 2026)",
        "legacy_comparison": "pipeline.coherence_raster_segmax, same traces",
        "fit": "our_pipeline.fit_row_ours (own fixed-range MLE)",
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
            res, detail = fut.result()
            results.append(res)
            details[detail["tag"]] = detail
            log(f"DONE sigma={res['sigma']} seed={res['seed']} "
                f"new_tau={res['new_tau']} new_alpha={res['new_alpha']} "
                f"({res['seconds_total']:.0f}s)")
    results.sort(key=lambda r: (r["sigma"], r["seed"]))
    csv_path = os.path.join(OUTDIR, "pathb_new_raster_results.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in results:
            w.writerow({k: r.get(k) for k in CSV_COLS})
    verdict = evaluate(results)
    prov["finished_utc"] = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())
    prov["seconds_total"] = time.time() - t0
    prov["verdict"] = verdict
    with open(os.path.join(OUTDIR, "pathb_new_raster_details.json"),
              "w") as f:
        json.dump({"provenance": prov, "verdict": verdict,
                   "details": details}, f, indent=1, default=str)
    log(f"VERDICT {json.dumps(verdict)}")
    log(f"WROTE {csv_path}")
    log(f"TOTAL {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
