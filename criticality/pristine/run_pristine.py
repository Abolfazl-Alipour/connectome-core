"""Pristine branching process (no network, mean-field) at sigma=1.0.

Runs simulate_branching from scripts/sim_branching.py and fits each raster
with the repo's own pipeline (scripts/our_pipeline.py fit_row_ours) plus the
pipeline.py shape_collapse_gamma. One row per (sigma, seed) is appended to
pristine_branching_results.csv as it completes; plot data is saved to
pristine_branching_plotdata.npz for the figure script.
"""
import csv
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from scripts import pipeline as pipeline_mod
from scripts import our_pipeline
from scripts.sim_branching import simulate_branching

OUTDIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(OUTDIR, "pristine_branching_results.csv")
NPZ_PATH = os.path.join(OUTDIR, "pristine_branching_plotdata.npz")

RUNS = [
    (1.0, 12345),
    (1.0, 999),
    (1.0, 777),
    (0.9, 12345),
    (1.1, 12345),
]

COLUMNS = [
    "sigma", "seed", "n_units", "T", "lam",
    "tau", "tau_se", "tau_xmin", "tau_xmax", "tau_p", "tau_accepted",
    "tau_exact", "tau_err_pct_vs_exact",
    "alpha", "alpha_se", "alpha_xmin", "alpha_xmax", "alpha_p",
    "alpha_accepted", "alpha_exact", "alpha_err_pct_vs_exact",
    "gamma_reg", "gamma_reg_se", "gamma_reg_n_points",
    "gamma_collapse", "gamma_collapse_se", "collapse_error",
    "gamma_collapse_pipeline", "gamma_collapse_pipeline_error",
    "gamma_implied", "gamma_implied_se",
    "residual_pct_vs_reg", "residual_pct_vs_collapse",
    "scaling_rel_diff", "scaling_pass",
    "n_avalanches", "mean_size", "mean_size_ci_lo", "mean_size_ci_hi",
    "max_size", "mean_duration_ms", "max_duration_ms",
    "mr", "branching_param_sigma",
    "n_seeds", "cap_hits", "cap_hit_fraction",
    "raw_spike_count", "raster_event_count",
    "exponent_not_estimable", "exponent_reason",
]


def _f(v):
    if v is None:
        return ""
    try:
        if isinstance(v, float) and np.isnan(v):
            return ""
    except TypeError:
        pass
    return v


def run_one(sigma, seed, plotdata):
    t0 = time.time()
    print(f"[{sigma} seed={seed}] simulating ...", flush=True)
    raster, info = simulate_branching(sigma=sigma, n_units=128, T=900000,
                                      lam=0.0033, seed=seed)
    print(f"[{sigma} seed={seed}] sim done in {time.time()-t0:.1f}s: "
          f"n_seeds={info['n_seeds']} cap_hits={info['cap_hits']} "
          f"({info['cap_hit_fraction']:.3f}) raw_spikes={info['raw_spike_count']} "
          f"raster_events={info['raster_event_count']}", flush=True)
    S, T, profiles = pipeline_mod.extract_avalanches(raster)
    print(f"[{sigma} seed={seed}] avalanches in raster: n={len(S)} "
          f"mean_size={np.mean(S) if len(S) else float('nan'):.2f} "
          f"max_size={np.max(S) if len(S) else 0}", flush=True)

    t1 = time.time()
    row, detail = our_pipeline.fit_row_ours(raster, seed=0)
    print(f"[{sigma} seed={seed}] fit_row_ours done in {time.time()-t1:.1f}s: "
          f"tau={row.get('tau')} alpha={row.get('alpha')} "
          f"gamma_reg={row.get('gamma_reg')} "
          f"gamma_collapse={row.get('gamma_collapse')} "
          f"gamma_implied={row.get('gamma_implied')}", flush=True)

    # pipeline.py shape_collapse_gamma (as specified for the collapse panel)
    t2 = time.time()
    try:
        g_pipe, err_pipe, _grid, _errs = pipeline_mod.shape_collapse_gamma(
            profiles, T)
    except Exception as exc:  # noqa: BLE001 - record and continue
        print(f"[{sigma} seed={seed}] shape_collapse_gamma failed: {exc}",
              flush=True)
        g_pipe, err_pipe = float("nan"), float("nan")
    print(f"[{sigma} seed={seed}] shape_collapse_gamma done in "
          f"{time.time()-t2:.1f}s: gamma={g_pipe} error={err_pipe}", flush=True)

    gimp = row.get("gamma_implied")
    greg = row.get("gamma_reg")
    gcol = row.get("gamma_collapse")
    res_reg = (100.0 * abs(gimp - greg) / greg
               if gimp is not None and greg else None)
    res_col = (100.0 * abs(gimp - gcol) / gcol
               if gimp is not None and gcol else None)

    out = {
        "sigma": sigma, "seed": seed, "n_units": 128, "T": 900000,
        "lam": 0.0033,
        "tau": row.get("tau"), "tau_se": row.get("tau_se"),
        "tau_xmin": row.get("tau_xmin"), "tau_xmax": row.get("tau_xmax"),
        "tau_p": row.get("tau_p"), "tau_accepted": row.get("tau_accepted"),
        "tau_exact": row.get("tau_exact"),
        "tau_err_pct_vs_exact": row.get("tau_err_pct_vs_exact"),
        "alpha": row.get("alpha"), "alpha_se": row.get("alpha_se"),
        "alpha_xmin": row.get("alpha_xmin"), "alpha_xmax": row.get("alpha_xmax"),
        "alpha_p": row.get("alpha_p"),
        "alpha_accepted": row.get("alpha_accepted"),
        "alpha_exact": row.get("alpha_exact"),
        "alpha_err_pct_vs_exact": row.get("alpha_err_pct_vs_exact"),
        "gamma_reg": greg, "gamma_reg_se": row.get("gamma_reg_se"),
        "gamma_reg_n_points": row.get("gamma_reg_n_points"),
        "gamma_collapse": gcol,
        "gamma_collapse_se": row.get("gamma_collapse_se"),
        "collapse_error": row.get("collapse_error"),
        "gamma_collapse_pipeline": g_pipe,
        "gamma_collapse_pipeline_error": err_pipe,
        "gamma_implied": gimp,
        "gamma_implied_se": row.get("gamma_implied_se"),
        "residual_pct_vs_reg": res_reg,
        "residual_pct_vs_collapse": res_col,
        "scaling_rel_diff": row.get("scaling_rel_diff"),
        "scaling_pass": row.get("scaling_pass"),
        "n_avalanches": row.get("n_avalanches"),
        "mean_size": row.get("mean_size"),
        "mean_size_ci_lo": row.get("mean_size_ci_lo"),
        "mean_size_ci_hi": row.get("mean_size_ci_hi"),
        "max_size": row.get("max_size"),
        "mean_duration_ms": row.get("mean_duration_ms"),
        "max_duration_ms": row.get("max_duration_ms"),
        "mr": row.get("br_mr"),
        "branching_param_sigma": row.get("br_beggs"),
        "n_seeds": info["n_seeds"], "cap_hits": info["cap_hits"],
        "cap_hit_fraction": info["cap_hit_fraction"],
        "raw_spike_count": info["raw_spike_count"],
        "raster_event_count": info["raster_event_count"],
        "exponent_not_estimable": row.get("exponent_not_estimable"),
        "exponent_reason": row.get("exponent_reason", ""),
    }

    # ---- plot data for this run ----
    key = f"s{sigma}_seed{seed}"
    plotdata[key + "_S"] = np.asarray(S, dtype=np.int64)
    plotdata[key + "_T"] = np.asarray(T, dtype=np.int64)
    for fname in ("tau", "tau_xmin", "tau_xmax", "alpha", "alpha_xmin",
                  "alpha_xmax", "gamma_reg", "gamma_collapse",
                  "gamma_collapse_pipeline", "gamma_implied"):
        v = row.get(fname) if fname != "gamma_collapse_pipeline" else g_pipe
        plotdata[key + "_" + fname] = (
            np.array([float(v)]) if v is not None and not (
                isinstance(v, float) and np.isnan(v)) else np.array([np.nan]))
    # per-duration mean profiles on a 0..1 grid (durations >= 3, >= 10 avs)
    P, Td, w, durs = our_pipeline._profiles_by_duration(
        profiles, T, min_count=10, durmin=3)
    if P is not None:
        plotdata[key + "_P"] = np.asarray(P, dtype=float)
        plotdata[key + "_P_T"] = np.asarray(Td, dtype=float)
        plotdata[key + "_P_w"] = np.asarray(w, dtype=float)
        plotdata[key + "_P_durs"] = np.asarray(durs, dtype=int)
    # collapse error curve from our_pipeline gamma_collapse detail
    gcol_detail = detail.get("gamma_collapse", {})
    if gcol_detail.get("estimable"):
        plotdata[key + "_collapse_error"] = np.array(
            [gcol_detail["error"], gcol_detail["error_m02"],
             gcol_detail["error_p02"]])
    print(f"[{sigma} seed={seed}] total {time.time()-t0:.1f}s", flush=True)
    return out


def main():
    plotdata = {}
    write_header = not os.path.exists(CSV_PATH)
    with open(CSV_PATH, "a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        if write_header:
            writer.writeheader()
        for sigma, seed in RUNS:
            out = run_one(sigma, seed, plotdata)
            writer.writerow({c: _f(out.get(c)) for c in COLUMNS})
            fh.flush()
            np.savez_compressed(NPZ_PATH, **plotdata)
            print(f"[{sigma} seed={seed}] row written to CSV + npz",
                  flush=True)
    print("ALL RUNS DONE", flush=True)


if __name__ == "__main__":
    main()
