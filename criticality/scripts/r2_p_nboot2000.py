"""Review-response recomputations 3b + 3c (HOSTILE_REVIEW_R1.md
objection 4 / section 5.1.1, 5.1.3).

3b: headline Path A critical size AND duration p values with
n_boot=2000, each reported WITH its Monte Carlo SE sqrt(p(1-p)/2000).
Bootstrap seed = sim seed per row (the CSV protocol). Plus the
seed-999 size row under bootstrap seeds 777/999/12345 at n_boot=500
(reproducing the reviewer's 0.026/0.032/0.050) and at n_boot=2000
(does the rejection survive the larger bootstrap?).

3c: binarisation attribution. Regenerate Diagnostic A (no-overlap
seeds, 300 ms hard gap, same critical sim seed 12345, capped) and a
cap-free rerun (max_events=20000, same gap), plus the pilot (Poisson
seeds, capped = Path A seed 12345, already covered by 3b). Run the
current full-refit p (n_boot=2000) on sizes and durations of each.
Attribution logic: Diagnostic A removes avalanche MERGING between
seeds; the cap-free rerun additionally removes the 2000-event CAP.
If both still reject sizes, neither merging nor the cap accounts for
the rejection and binarisation (same-unit same-ms collisions inside
avalanches, measured as 1 - raster_events/raw_spikes) is the remaining
candidate by elimination. If A passes, merging was the cause; if only
A-nocap passes, the cap was the cause.

Rasters are saved under our_pipeline_control/diagA_rasters/ with an
info JSON (they were previously generated only in memory).
"""
import hashlib
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline  # noqa: E402
import our_pipeline as op  # noqa: E402
import sim_branching as sb  # noqa: E402

LAM = 0.00217


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _mc_se(p, n):
    return float(math.sqrt(p * (1 - p) / n)) if 0 < p < 1 else 0.0


def _fit_job(job):
    label, S, T, seed, n_boot = job
    out = {"label": label, "boot_seed": seed, "n_boot": n_boot}
    for name, arr in (("size", S), ("duration", T)):
        f = op.fit_powerlaw_ours(arr, seed=seed, n_boot=n_boot)
        out[name] = {"tau": f.get("tau"), "xmin": f.get("xmin"),
                     "xmax": f.get("xmax"), "ks": f.get("ks"),
                     "p_full_refit": f.get("p"),
                     "mc_se": _mc_se(f["p"], n_boot) if f.get("p") is not None else None,
                     "tau_se": f.get("tau_se"), "n_fit": f.get("n_fit"),
                     "p_method": "V2 full refit"}
    return out


def main():
    t0 = time.time()
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    rp = os.path.join(BASE, "positive_control", "rasters")
    # --- 3b inputs: Path A critical spike rasters ---
    pathA = {}
    for seed in (12345, 999, 777):
        R = np.load(os.path.join(
            rp, f"sim_s1.0_seed{seed}_pathA_spike_raster.npy"))
        S, T, _ = pipeline.extract_avalanches(R)
        pathA[seed] = (S, T)
    # --- 3c inputs: regenerate Diagnostic A, A-nocap, pilot info ---
    diag_dir = os.path.join(OUTDIR, "diagA_rasters")
    os.makedirs(diag_dir, exist_ok=True)
    diag_info = {}
    variants = [
        ("diagA_nooverlap_capped", dict(min_gap_ms=300)),
        ("diagA_nooverlap_nocap", dict(min_gap_ms=300, max_events=20000)),
        ("pilot_poisson_capped", dict()),
    ]
    diag_data = {}
    for label, kw in variants:
        rpath = os.path.join(diag_dir, f"{label}.npy")
        if os.path.exists(rpath):
            R = np.load(rpath)
            with open(os.path.join(diag_dir, f"{label}_info.json")) as f:
                info = json.load(f)
            print(f"{label}: loaded saved raster", flush=True)
        else:
            R, info = sb.simulate_branching(1.0, lam=LAM, seed=12345, **kw)
            np.save(rpath, R.astype(np.int8))
            with open(os.path.join(diag_dir, f"{label}_info.json"), "w") as f:
                json.dump(info, f, indent=2, default=float)
            print(f"{label}: regenerated and saved", flush=True)
        S, T, _ = pipeline.extract_avalanches(R)
        diag_data[label] = (S, T)
        diag_info[label] = {
            "n_seeds": info["n_seeds"], "n_avalanches": info["n_avalanches"],
            "cap_hits": info["cap_hits"],
            "cap_hit_fraction": info["cap_hit_fraction"],
            "raw_spike_count": info["raw_spike_count"],
            "raster_event_count": info["raster_event_count"],
            "binarisation_loss_frac": 1.0 - info["raster_event_count"]
            / info["raw_spike_count"],
            "event_rate_per_ms": info["event_rate_per_ms"],
            "mean_size_counts_pre_raster": info["mean_size_counts"],
            "max_size_counts": info["max_size_counts"],
            "n_avalanches_extracted": int(len(S)),
            "mean_size_raster": float(np.mean(S)),
            "max_size_raster": int(np.max(S)),
            "mean_duration_raster": float(np.mean(T)),
            "max_duration_raster": int(np.max(T))}
        print(f"  {label}: raw={info['raw_spike_count']} "
              f"raster={info['raster_event_count']} "
              f"bin_loss={diag_info[label]['binarisation_loss_frac']:.4f} "
              f"cap_hits={info['cap_hits']} "
              f"mean_size={np.mean(S):.2f}", flush=True)
    jobs = []
    for seed in (12345, 999, 777):
        S, T = pathA[seed]
        jobs.append((f"pathA_crit_seed{seed}_size_dur", S, T, seed, 2000))
    # seed-999 sizes under three bootstrap seeds (n_boot 500 and 2000)
    S999, T999 = pathA[999]
    for bs in (777, 12345):
        jobs.append((f"pathA_crit_seed999_bootseed{bs}", S999, T999, bs, 500))
        jobs.append((f"pathA_crit_seed999_bootseed{bs}", S999, T999, bs, 2000))
    jobs.append(("pathA_crit_seed999_bootseed999", S999, T999, 999, 500))
    for label in ("diagA_nooverlap_capped", "diagA_nooverlap_nocap"):
        S, T = diag_data[label]
        jobs.append((label, S, T, 12345, 2000))
    with ProcessPoolExecutor(max_workers=12) as ex:
        results = list(ex.map(_fit_job, jobs))
    for r in results:
        for name in ("size", "duration"):
            d = r[name]
            print(f"{r['label']} {name}: tau={d['tau']:.3f} "
                  f"[{d['xmin']},{d['xmax']}] KS={d['ks']:.4f} "
                  f"p={d['p_full_refit']:.3f} +- {d['mc_se']:.3f} "
                  f"(boot_seed={r['boot_seed']}, n_boot={r['n_boot']})",
                  flush=True)
    out = {"code": "r2_p_nboot2000.py",
           "our_pipeline_sha256_16": code_hash,
           "p_method": "V2 full refit (tau AND xmin re-searched per "
                       "synthetic sample, xmax fixed)",
           "mc_se_formula": "sqrt(p*(1-p)/n_boot)",
           "pathA_nboot2000": [r for r in results
                               if r["label"].startswith("pathA_crit_seed")
                               and r["n_boot"] == 2000
                               and "bootseed" not in r["label"]],
           "seed999_bootseed_dependence": [r for r in results
                                           if "bootseed" in r["label"]],
           "diagA_variants": diag_info,
           "diagA_fits_nboot2000": [r for r in results
                                    if r["label"].startswith("diagA")],
           "seconds": time.time() - t0}
    with open(os.path.join(OUTDIR, "p_nboot2000.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(f"WROTE p_nboot2000.json ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
