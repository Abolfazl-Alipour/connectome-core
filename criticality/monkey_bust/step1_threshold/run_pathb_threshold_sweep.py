"""Path B threshold sweep (Worker 1A, Monkey Criticality or Bust, step 1).

Same chain as pathb_new_raster (run_pathb_new_raster.py), only the
coherence_raster threshold varies:
  branching sim (sigma 0.9/1.0/1.1, seeds 12345/999/777, lam calibrated
  to the recorded drive, T=900000, N=128)
  -> continuous traces (white noise + Gaussian pulse per spike, 4 ms / 6.0)
  -> pipeline.filter_session_mne (REAL MNE on Beast, never scipy replica)
  -> pipeline.coherence_raster (thr in {4.0, 3.0, 2.5, 2.0}, R 0.75,
     per-pulse seeds)
  -> our_pipeline.fit_row_ours (own fixed-range MLE + scaling + collapse)
Sim + filtered traces are generated ONCE per (sigma, seed) cell; all four
thresholds are swept in memory; no filtered traces or rasters are saved
(each cell's traces are ~900 MB). Only metrics are written out.

Pass bars, per threshold:
  (1) Path B gate bar: critical tau within 10% of 1.5 on all 3 seeds;
      critical alpha within 10% of the finite-range exact target on all
      3 seeds; mean-size 95% CIs non-overlapping across sub/critical/
      super on every seed.
  (2) Program bar (stricter): critical alpha within ~5% of the
      finite-range exact target AND detected mean size within ~20% of
      the true mean size, on all 3 seeds.

Outputs (Beast): monkey_bust/step1_threshold/pathb_threshold_sweep.csv,
  monkey_bust/step1_threshold/pathb_threshold_sweep_details.json,
  monkey_bust/step1_threshold/run_threshold_sweep.log

Usage on Beast (from scripts/):
  nohup python3 run_pathb_threshold_sweep.py --workers 4 > ../monkey_bust/step1_threshold/run.log 2>&1 &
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
OUTDIR = os.path.join(BASE, "monkey_bust", "step1_threshold")
SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
THRESHOLDS = (4.0, 3.0, 2.5, 2.0)
N_UNITS = 128
T_BINS = 900000
TARGET_RATE = 0.15  # events/ms; lam calibrated the same way as the recorded control
PULSE_SIGMA_MS = 4.0
PULSE_AMP = 6.0
RECORDED_LAM = 0.002168  # from run_positive_control.calibrate_lam()
R_FIXED = 0.75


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
    """job = (sigma, seed, lam). One cell: sim + traces + filter once,
    then sweep all thresholds in memory. Returns (rows, detail)."""
    import pipeline
    import sim_branching as sb
    import our_pipeline as op

    sigma, seed, lam = job
    tag = f"sim_s{sigma}_seed{seed}_thr_sweep"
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
    del raster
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
    seg_ml, segs_holding = segment_merge_loss(Z, times, units)
    log(f"  {tag}: segment merge loss {seg_ml:.3f} "
        f"({segs_holding} segs / {true_spikes} spikes) ({time.time() - t1:.1f}s)")

    rows, details = [], {}
    for thr in THRESHOLDS:
        t1 = time.time()
        R = pipeline.coherence_raster(Z, threshold=thr, R=R_FIXED)
        rec, prec = per_channel_metrics(R, times, units)
        n_av, ms = mean_avalanche_size(R)
        row, detail = op.fit_row_ours(R, seed=seed)
        n_events = int(R.sum())
        del R
        log(f"  {tag}: thr={thr} events={n_events} recall={rec:.3f} "
            f"precision={prec:.3f} n_av={n_av} mean_size={ms:.2f} "
            f"tau={row.get('tau')} alpha={row.get('alpha')} "
            f"({time.time() - t1:.1f}s)")
        res = {
            "threshold": thr, "sigma": sigma, "seed": seed,
            "lam_per_ms": lam,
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
        }
        rows.append(res)
        details[f"{tag}_thr{thr}"] = detail
    del Z
    log(f"DONE {tag} ({time.time() - t0:.0f}s)")
    return rows, details


CSV_COLS = [
    "threshold", "sigma", "seed", "lam_per_ms", "true_spikes_raster",
    "true_spikes_raw", "event_rate_per_ms", "cap_hits", "n_seeds",
    "true_mean_size_counts", "true_mean_size_raster", "true_n_avalanches",
    "segment_merge_loss", "segments_holding_spikes",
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
    """Pass/fail per threshold against both bars."""
    out = {}
    for thr in THRESHOLDS:
        rows = [r for r in results if r["threshold"] == thr]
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
        scaling_pass = bool(crit) and all(bool(r["scaling_pass"])
                                          for r in crit)
        gate_pass = bool(tau_pass and alpha_pass and ci_pass)
        # Program bar (stricter): alpha within 5% of exact AND detected
        # mean size within 20% of true mean size, all 3 critical seeds.
        prog_pass = bool(crit) and all(
            r["alpha_err_pct_vs_exact"] is not None
            and abs(r["alpha_err_pct_vs_exact"]) <= 5.0
            and abs(r["mean_size"] - r["true_mean_size_counts"])
            / r["true_mean_size_counts"] <= 0.20
            for r in crit)
        out[str(thr)] = {
            "gate_bar": "PASS" if gate_pass else "FAIL",
            "tau_pass": tau_pass, "alpha_pass": alpha_pass,
            "ci_pass": ci_pass, "scaling_pass_all_critical": scaling_pass,
            "program_bar": "PASS" if prog_pass else "FAIL",
            "tau_values": [r["tau"] for r in sorted(crit, key=lambda r: r["seed"])],
            "alpha_values": [r["alpha"] for r in sorted(crit, key=lambda r: r["seed"])],
            "alpha_err_pct_vs_exact": [r["alpha_err_pct_vs_exact"]
                                       for r in sorted(crit, key=lambda r: r["seed"])],
            "mean_size_values": [r["mean_size"] for r in sorted(crit, key=lambda r: r["seed"])],
            "true_mean_size_values": [r["true_mean_size_counts"]
                                      for r in sorted(crit, key=lambda r: r["seed"])],
            "recall_values": [r["recall_2ms"] for r in sorted(crit, key=lambda r: r["seed"])],
            "precision_values": [r["precision_2ms"] for r in sorted(crit, key=lambda r: r["seed"])],
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset like 1.0:12345 (default: all 9 jobs)")
    args = ap.parse_args()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    os.makedirs(OUTDIR, exist_ok=True)
    import mne
    lam, mean_size = calibrate_lam()
    prov = {
        "script": os.path.basename(__file__),
        "source_script": "run_pathb_new_raster.py (copied, threshold sweep only)",
        "pipeline_py_md5": md5_of(os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "pipeline.py")),
        "mne_version": mne.__version__,
        "lam_per_ms": lam, "lam_recorded": RECORDED_LAM,
        "lam_matches_recorded": abs(lam - RECORDED_LAM) < 1e-4,
        "target_rate_per_ms": TARGET_RATE,
        "T_bins": T_BINS, "n_units": N_UNITS,
        "pulse_sigma_ms": PULSE_SIGMA_MS, "pulse_amp": PULSE_AMP,
        "thresholds": list(THRESHOLDS), "R": R_FIXED,
        "raster": "pipeline.coherence_raster (per-pulse, Nov 27 2026)",
        "fit": "our_pipeline.fit_row_ours (own fixed-range MLE)",
        "traces_saved": False,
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
                log(f"DONE sigma={r['sigma']} seed={r['seed']} thr={r['threshold']} "
                    f"tau={r['tau']} alpha={r['alpha']} "
                    f"mean_size={r['mean_size']:.2f}")
    results.sort(key=lambda r: (r["threshold"], r["sigma"], r["seed"]))
    csv_path = os.path.join(OUTDIR, "pathb_threshold_sweep.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in results:
            w.writerow({k: r.get(k) for k in CSV_COLS})
    verdict = evaluate(results)
    prov["finished_utc"] = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())
    prov["seconds_total"] = time.time() - t0
    prov["verdict"] = verdict
    with open(os.path.join(OUTDIR, "pathb_threshold_sweep_details.json"),
              "w") as f:
        json.dump({"provenance": prov, "verdict": verdict,
                   "details": details}, f, indent=1, default=str)
    log(f"VERDICT {json.dumps(verdict, indent=1)}")
    log(f"WROTE {csv_path}")
    log(f"TOTAL {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
