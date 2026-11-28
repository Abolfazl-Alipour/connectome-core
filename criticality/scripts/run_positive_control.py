"""Positive control driver (REPORT.md s14).

Runs the FULL monkey pipeline on data where criticality is KNOWN to be
present, and on sub/supercritical controls. Same fit code as
run_core_codefaithful_beast.py: rastertoasdf2 -> avprops -> brestimate ->
plparams (size + duration, seed, n_jobs=2) -> sizgivdur (durmin/durmax
from the duration fit) -> avgshapes cutoffs 3,2 -> avshapecollapse +
avshapecollapsestd. Same minimum-N gates (500 avalanches, 100 fitted
points, 16 channels). Same CSV columns as core_codefaithful_results.csv
plus control columns.

Jobs:
  sim  sigma in {1.0, 0.9, 1.1} x seeds {12345, 999, 777} x paths {A, B}
    A = spike raster direct into rastertoasdf2 (tests avalanche+fit chain)
    B = spikes -> continuous traces (white noise + Gaussian pulses) ->
        pipeline.filter_session_mne -> z-score -> coherence_raster
        thr 4.0 / R 0.75 / 1-ms (tests the FULL preprocessing, same as monkey)
  cbmodel  p = 0.25 (sigma = 4p = 1, critical), seeds {12345, 999},
    n_nodes = n_sub = 144, t = 900000, method = "seed", path A only.
    Cross-check with the toolbox's OWN generator.
  sample  NCC sample_data.mat (expSys CBModel, 100 ch, 300k bins) through
    the same fit chain.

Pass/fail (pre-registered, evaluated in POSITIVE_CONTROL.md, not here):
  tau within 10% of 1.5 AND tau_p_final >= 0.2;
  alpha within 10% of 2.0 AND alpha_p_final >= 0.2;
  inv_svz_reg AND inv_svz_collapse each within 10% of
  pred = (alpha-1)/(tau-1) (20% also reported);
  brestimate within 0.05 of sigma.
  Sub/super must FAIL the tau bar (or be rejected) AND br must track
  sigma (within 0.1).
  Pipeline verdict PASS if critical Path B passes all four bars on
  >= 2 of 3 seeds; PARTIAL if Path A passes but Path B fails
  (preprocessing destroys it); FAIL if Path A fails.

CORRECTION (Nov 26, diagnostics diag/diag2/diag3, before the batch):
  the alpha=2.0 and 1/svz=2.0 targets are the ASYMPTOTIC values of a
  critical Galton-Watson process. The exact survival recurrence
  q_{n+1} = 1 - exp(-q_n) gives the true duration exponent over the
  fitted range: ~1.66 over [2,103], ~1.68 over [2,153], ~1.81 over
  [5,150], reaching 2.0 only at d >~ 200. The pipeline recovers
  1.69-1.76, i.e. it recovers the true finite-range exponent; the
  pre-registered 2.0 target is corrected to the exact-recurrence value
  over each run's accepted [xmin,xmax] (computed in POSITIVE_CONTROL.md,
  independent of the pipeline). Same finite-range correction applies to
  sizgivdur/collapse (effective ~1.5-1.65, not 2.0); those legs are
  judged against the measured-exponent prediction and against each
  other. The collapse is ALSO recorded with cutoffs(3,10)
  (inv_svz_collapse_c10): cutoffs(3,2) degenerates to -1.1 on
  known-critical data because 2-count long-duration profiles game the
  error metric; c10 is the robustness secondary.
  Path B loss mechanism (diag2): trace-level pulse detection is 100%,
  but one mean-crossing segment holds ~3.7 spikes on average
  (merge_loss 0.729) because bursts keep the trace above the mean, so
  the raster collapses bursts to one event per segment. Intrinsic to
  the raster step, not a detection failure; no pulse change fixes it.
  No min_gap is used in the batch (diag A: merging does not cause the
  alpha offset); the driven Poisson-seed process matches the monkey
  data, where merging also occurs.

Usage on Beast (from scripts/):
  python3 run_positive_control.py --mode pilot   # 1 job: sim s1.0 seed12345 path A+B
  python3 run_positive_control.py --mode all     # all 21 jobs, 3 workers
  python3 run_positive_control.py --mode sample  # sample_data only
  python3 run_positive_control.py --mode controls  # cbmodel x2 + sample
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
OUTDIR = os.path.join(BASE, "positive_control")
SAMPLE_MAT = os.path.join(
    BASE, "ncc_matlab_source", "NCCToolboxV1", "sample_data.mat")

SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
N_UNITS = 128
T_BINS = 900000
TARGET_RATE = 0.15  # events/ms, monkey awake-open rate ~0.157
PULSE_SIGMA_MS = 4.0
PULSE_AMP = 6.0
MIN_AVALANCHES = 500
MIN_FIT_POINTS = 100
MIN_N_CHANNELS = 16

CSV_COLS = [
    "control", "sigma", "expected_tau", "expected_alpha", "path", "seed",
    "day", "session", "condition", "kind", "group", "n_channels",
    "raster_source", "raster_path", "method", "filter", "ica", "threshold",
    "n_events", "n_bins", "event_rate_per_ms", "n_avalanches", "mean_size",
    "max_size", "mean_duration_ms", "max_duration_ms",
    "exponent_not_estimable", "exponent_reason",
    "tau", "tau_xmin", "tau_xmax", "tau_p_final", "tau_p_search", "tau_ks",
    "tau_sigmaTau", "tau_accepted", "tau_ranges_tested", "size_n_fit",
    "alpha", "alpha_xmin", "alpha_xmax", "alpha_p_final", "alpha_p_search",
    "alpha_ks", "alpha_sigmaTau", "alpha_accepted", "alpha_ranges_tested",
    "dur_n_fit", "inv_svz_reg", "inv_svz_reg_se", "inv_svz_reg_durmin",
    "inv_svz_reg_durmax", "inv_svz_pred", "exp_rel_pct_diff",
    "inv_svz_collapse", "collapse_error", "collapse_secondDrv",
    "collapse_std", "collapse_n_profiles",
    "inv_svz_collapse_c10", "collapse_error_c10", "collapse_n_profiles_c10",
    "brestimate_br", "brestimate_brsimple", "brestimate_amplitude",
]


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def run_pl(prop, values, seed):
    import ncc_matlab as nm
    res = nm.plparams(values, seed=seed, n_jobs=2)
    search_p = res["tried"][-1][3] if res["tried"] else None
    log(f"    plparams {prop} seed {seed}: tau={res['tau']:.3f} "
        f"[{res['xmin']},{res['xmax']}] search_p={search_p} "
        f"final_p={res['p']:.3f} ks={res['ks']:.4f} "
        f"sigmaTau={res['sigmaTau']:.4f} accepted={res['accepted']} "
        f"tested={res['ranges_tested']}")
    return res


def fit_asdf2(asdf2, tag, seed, base_row):
    """Mirror of run_core_codefaithful_beast.fit_row core (avprops onward)."""
    import ncc_matlab as nm
    t0 = time.time()
    row = dict(base_row)
    detail = {"tag": tag, "seed": seed}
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
    detail.update(n_avalanches=int(len(sizes)),
                  mean_size=row["mean_size"], max_size=row["max_size"],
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
    size_res = run_pl("size", sizes, seed)
    dur_res = run_pl("duration", durations, seed)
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
    profiles, prof_durs = nm.avgshapes(av["shape"], av["duration"],
                                       "cutoffs", 3, 2)
    detail["shape_collapse"] = {"n_profiles": len(profiles),
                                "profile_durations": prof_durs}
    if len(profiles) < 2:
        row.update(inv_svz_collapse=None, collapse_error=None,
                   collapse_secondDrv=None, collapse_std=None,
                   collapse_n_profiles=len(profiles))
    else:
        col = nm.avshapecollapse(profiles)
        col_std, col_vals = nm.avshapecollapsestd(profiles, seed=seed)
        row.update(inv_svz_collapse=float(col["sigmaNuZInv"]),
                   collapse_error=float(col["best_error"]),
                   collapse_secondDrv=float(col["secondDrv"]),
                   collapse_std=float(col_std),
                   collapse_n_profiles=len(profiles))
        detail["shape_collapse"].update(
            inv_svz=float(col["sigmaNuZInv"]),
            error=float(col["best_error"]),
            secondDrv=float(col["secondDrv"]), std=float(col_std),
            trial_values=[float(v) for v in col_vals])
        log(f"  {tag}: collapse 1/svz={col['sigmaNuZInv']:.4f} "
            f"+- {col_std:.4f} ({len(profiles)} profiles)")
        # Secondary collapse (diag3): same shapes but only durations with
        # >= 10 avalanches. cutoffs(3,2) degenerates to -1.1 on
        # known-critical data (error metric gamed by 2-count profiles);
        # the c10 value tests whether the collapse itself recovers.
        prof10, pd10 = nm.avgshapes(av["shape"], av["duration"],
                                    "cutoffs", 3, 10)
        if len(prof10) >= 2:
            col10 = nm.avshapecollapse(prof10)
            row.update(inv_svz_collapse_c10=float(col10["sigmaNuZInv"]),
                       collapse_error_c10=float(col10["best_error"]),
                       collapse_n_profiles_c10=len(prof10))
            detail["shape_collapse"].update(
                inv_svz_c10=float(col10["sigmaNuZInv"]),
                error_c10=float(col10["best_error"]),
                n_profiles_c10=len(prof10))
            log(f"  {tag}: collapse c10 1/svz={col10['sigmaNuZInv']:.4f} "
                f"({len(prof10)} profiles)")
        else:
            row.update(inv_svz_collapse_c10=None, collapse_error_c10=None,
                       collapse_n_profiles_c10=len(prof10))
    detail["seconds"] = time.time() - t0
    log(f"  {tag}: DONE tau={row.get('tau')} alpha={row.get('alpha')} "
        f"({detail['seconds']:.1f}s)")
    return row, detail


def base_row(control, sigma, expected_tau, expected_alpha, path, seed,
             condition, group, n_channels, raster_source, raster_path,
             method, filt, threshold, n_events, n_bins):
    return {
        "control": control, "sigma": sigma, "expected_tau": expected_tau,
        "expected_alpha": expected_alpha, "path": path, "seed": seed,
        "day": "POSCTRL", "session": "Session1", "condition": condition,
        "kind": "positive_control", "group": group,
        "n_channels": int(n_channels), "raster_source": raster_source,
        "raster_path": raster_path, "method": method, "filter": filt,
        "ica": False, "threshold": threshold,
        "n_events": int(n_events), "n_bins": int(n_bins),
        "event_rate_per_ms": (int(n_events) / int(n_bins)) if n_bins else None,
        "n_avalanches": None, "mean_size": None, "max_size": None,
        "mean_duration_ms": None, "max_duration_ms": None,
        "exponent_not_estimable": False, "exponent_reason": "",
        "tau": None, "tau_xmin": None, "tau_xmax": None,
        "tau_p_final": None, "tau_p_search": None, "tau_ks": None,
        "tau_sigmaTau": None, "tau_accepted": None,
        "tau_ranges_tested": None, "size_n_fit": None,
        "alpha": None, "alpha_xmin": None, "alpha_xmax": None,
        "alpha_p_final": None, "alpha_p_search": None, "alpha_ks": None,
        "alpha_sigmaTau": None, "alpha_accepted": None,
        "alpha_ranges_tested": None, "dur_n_fit": None,
        "inv_svz_reg": None, "inv_svz_reg_se": None,
        "inv_svz_reg_durmin": None, "inv_svz_reg_durmax": None,
        "inv_svz_pred": None, "exp_rel_pct_diff": None,
        "inv_svz_collapse": None, "collapse_error": None,
        "collapse_secondDrv": None, "collapse_std": None,
        "collapse_n_profiles": None,
        "inv_svz_collapse_c10": None, "collapse_error_c10": None,
        "collapse_n_profiles_c10": None,
        "brestimate_br": None, "brestimate_brsimple": None,
        "brestimate_amplitude": None,
    }


def cond_name(sigma):
    return ("critical" if sigma == 1.0 else
            "subcritical" if sigma < 1.0 else "supercritical")


def job_sim(job):
    """job = (sigma, seed, path, lam). Returns (row, detail)."""
    import ncc_matlab as nm
    import pipeline
    import sim_branching as sb
    sigma, seed, path, lam = job
    tag = f"sim_s{sigma}_seed{seed}_path{path}"
    log(f"START {tag} lam={lam:.5f}")
    t0 = time.time()
    raster, info = sb.simulate_branching(sigma, n_units=N_UNITS, T=T_BINS,
                                         lam=lam, seed=seed)
    raster_path = os.path.join(OUTDIR, "rasters",
                               f"{tag}_spike_raster.npy")
    os.makedirs(os.path.dirname(raster_path), exist_ok=True)
    np.save(raster_path, raster)
    if path == "A":
        asdf2 = nm.rastertoasdf2(raster, 1, "Sim", "Spikes", tag)
        row = base_row("sim", sigma, 1.5, 2.0, "A", seed,
                       cond_name(sigma), "whole128", N_UNITS, "sim_branching",
                       raster_path, "wholebrain_rows", "none", "",
                       int(raster.sum()), T_BINS)
        row, detail = fit_asdf2(asdf2, tag, seed, row)
        detail["sim_info"] = info
        detail["seconds_total"] = time.time() - t0
        return row, detail
    # Path B: continuous traces -> MNE filter -> coherence raster.
    times, units = sb.raster_to_spike_lists(raster)
    del raster
    t1 = time.time()
    X = sb.synthesize_continuous(times, units, n_units=N_UNITS, T=T_BINS,
                                 pulse_sigma_ms=PULSE_SIGMA_MS,
                                 pulse_amp=PULSE_AMP, seed=seed)
    del times, units
    log(f"  {tag}: synthesis done ({time.time() - t1:.1f}s)")
    t1 = time.time()
    Z = pipeline.filter_session_mne(X)
    del X
    log(f"  {tag}: MNE filter done ({time.time() - t1:.1f}s)")
    t1 = time.time()
    R = pipeline.coherence_raster(Z, threshold=4.0, R=0.75)
    del Z
    log(f"  {tag}: coherence raster done ({time.time() - t1:.1f}s), "
        f"events={int(R.sum())}")
    raster_path_b = os.path.join(OUTDIR, "rasters", f"{tag}_coherence.npy")
    np.save(raster_path_b, R)
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", tag)
    row = base_row("sim", sigma, 1.5, 2.0, "B", seed, cond_name(sigma),
                   "whole128", N_UNITS, "sim_branching_continuous",
                   raster_path_b, "wholebrain_rows", "mne", 4.0,
                   int(R.sum()), T_BINS)
    row, detail = fit_asdf2(asdf2, tag, seed, row)
    detail["sim_info"] = info
    detail["pulse"] = {"sigma_ms": PULSE_SIGMA_MS, "amp": PULSE_AMP}
    detail["seconds_total"] = time.time() - t0
    return row, detail


def job_cbmodel(job):
    """job = (p, seed). Toolbox's own generator, path A."""
    import ncc_matlab as nm
    p, seed = job
    tag = f"cbmodel_p{p}_seed{seed}"
    log(f"START {tag}")
    t0 = time.time()
    asdf2 = nm.cbmodel(p, method="seed", n_nodes=144, t=T_BINS,
                       seed=seed)
    raster, _cb_binsize = nm.asdf2toraster(asdf2)
    raster_path = os.path.join(OUTDIR, "rasters", f"{tag}_raster.npy")
    os.makedirs(os.path.dirname(raster_path), exist_ok=True)
    np.save(raster_path, raster)
    row = base_row("cbmodel", 4 * p, 1.5, 2.0, "A", seed, "critical",
                   "whole144", 144, "cbmodel", raster_path,
                   "wholebrain_rows", "none", "",
                   int(raster.sum()), T_BINS)
    row, detail = fit_asdf2(asdf2, tag, seed, row)
    detail["cbmodel"] = {"p": p, "n_nodes": 144, "n_sub": 144,
                         "method": "seed", "t": T_BINS}
    detail["seconds_total"] = time.time() - t0
    return row, detail


def job_sample(_job):
    """NCC sample_data.mat (expSys CBModel) through the same fit chain."""
    import ncc_matlab as nm
    tag = "sample_data"
    log(f"START {tag}")
    t0 = time.time()
    asdf2 = nm.load_sample_data(SAMPLE_MAT)
    raster, _sample_binsize = nm.asdf2toraster(asdf2)
    raster_path = os.path.join(OUTDIR, "rasters", "sample_data_raster.npy")
    os.makedirs(os.path.dirname(raster_path), exist_ok=True)
    np.save(raster_path, raster)
    row = base_row("sample_data", 1.0, 1.5, 2.0, "A", 12345, "critical",
                   "whole100", 100, "sample_data", raster_path,
                   "wholebrain_rows", "none", "",
                   int(raster.sum()), int(asdf2["nbins"]))
    row, detail = fit_asdf2(asdf2, tag, 12345, row)
    detail["sample_data"] = {"expsys": "CBModel", "dataID": "ModelX",
                             "nchannels": 100, "nbins": 300000}
    detail["seconds_total"] = time.time() - t0
    return row, detail


def calibrate_lam():
    """Drive rate so the sigma=1.0 total event rate is ~TARGET_RATE/ms."""
    import sim_branching as sb
    rng = np.random.default_rng(12345)
    mean_size, _ = sb.mean_avalanche_size(rng, 1.0, n_avalanches=2000)
    lam = TARGET_RATE / mean_size
    log(f"CALIBRATION sigma=1.0 mean_size={mean_size:.2f} "
        f"-> lam={lam:.5f}/ms for target rate {TARGET_RATE}/ms")
    return lam, mean_size


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["pilot", "all", "sample", "sim",
                                       "controls"],
                    default="pilot")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    os.makedirs(os.path.join(OUTDIR, "rasters"), exist_ok=True)
    os.makedirs(os.path.join(OUTDIR, "details"), exist_ok=True)

    lam, mean_size = calibrate_lam()
    with open(os.path.join(OUTDIR, "calibration.json"), "w") as f:
        json.dump({"sigma_calibrated": 1.0, "mean_size_counts": mean_size,
                   "target_rate_per_ms": TARGET_RATE, "lam_per_ms": lam,
                   "n_units": N_UNITS, "T": T_BINS,
                   "pulse_sigma_ms": PULSE_SIGMA_MS, "pulse_amp": PULSE_AMP},
                  f, indent=2)

    jobs = []  # (kind, payload)
    if args.mode == "pilot":
        jobs = [("sim", (1.0, 12345, "A", lam)),
                ("sim", (1.0, 12345, "B", lam))]
    elif args.mode == "sample":
        jobs = [("sample", None)]
    elif args.mode == "sim":
        for sigma in SIGMAS:
            for seed in SEEDS:
                for path in ("A", "B"):
                    jobs.append(("sim", (sigma, seed, path, lam)))
    elif args.mode == "controls":
        for seed in (12345, 999):
            jobs.append(("cbmodel", (0.25, seed)))
        jobs.append(("sample", None))
    elif args.mode == "all":
        for sigma in SIGMAS:
            for seed in SEEDS:
                for path in ("A", "B"):
                    jobs.append(("sim", (sigma, seed, path, lam)))
        for seed in (12345, 999):
            jobs.append(("cbmodel", (0.25, seed)))
        jobs.append(("sample", None))

    log(f"MODE {args.mode}: {len(jobs)} jobs, workers={args.workers}")
    fn = {"sim": job_sim, "cbmodel": job_cbmodel, "sample": job_sample}
    rows, details = [], []
    t_start = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(fn[k], p): (k, p) for k, p in jobs}
        for fut in as_completed(futs):
            k, p = futs[fut]
            try:
                row, detail = fut.result()
            except Exception as e:
                import traceback
                log(f"FAILED {k} {p}: {e!r}")
                traceback.print_exc()
                continue
            tag = detail["tag"]
            with open(os.path.join(OUTDIR, "details", f"{tag}.json"),
                      "w") as f:
                json.dump(detail, f, indent=2, default=float)
            rows.append(row)
            details.append(detail)
            log(f"DONE {tag} ({time.time() - t_start:.0f}s elapsed)")

    csv_path = os.path.join(OUTDIR, "positive_control_results.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for row in sorted(rows, key=lambda r: (str(r["control"]),
                                               str(r["sigma"]),
                                               str(r["path"]),
                                               int(r["seed"]))):
            w.writerow({c: row.get(c) for c in CSV_COLS})
    log(f"WROTE {csv_path} ({len(rows)} rows, "
        f"{time.time() - t_start:.0f}s total)")


if __name__ == "__main__":
    main()
