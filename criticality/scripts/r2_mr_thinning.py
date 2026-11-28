"""Review-response recomputation 1 (HOSTILE_REVIEW_R1.md objection 9):
MR density-thinning control.

Question: does the MR branching estimate of the sim EM rasters fall to
~0.44 when thinned to the monkey EM event rate, or does it stay near
0.75-0.91? If it falls, the "not comparable" dismissal of monkey MR
0.44 stands; if it stays, monkey 0.44 is a real subcritical signal and
the dismissal is withdrawn.

Method: random event deletion (uniform over events, keep k events) on
the saved transferable-preprocessing EM rasters
(positive_control_r1/rasters/sim_s{sigma}_seed{seed}_r1_mp_estimated40_refined_em2.npy),
sigma 1.0 and 0.9, seeds 12345/999/777. Targets: the four monkey
whole128 EM event counts (10430, 7053, 5606, 5072) and intermediate
densities 0.03 and 0.06 events/ms (27000 and 54000 events per 900k
bins, where the baseline count allows). 5 thinning seeds per
(raster, target). MR and Beggs recomputed with the same estimator as
the monkey rows: pipeline.branching_estimates.

Output: our_pipeline_control/mr_thinning_results.csv (one row per
thinned raster) and mr_thinning_summary.json (means per raster/target
+ baselines + monkey comparison values from the CSV).
"""
import csv
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline  # noqa: E402

SIGMAS = (1.0, 0.9)
SEEDS = (12345, 999, 777)
MONKEY_TARGETS = [10430, 7053, 5606, 5072]  # whole128 EM counts per day
INTERMEDIATE = [54000, 27000]  # 0.06, 0.03 events/ms over 900k bins
N_THIN_SEEDS = 5
N_BINS = 900000


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _thin_job(job):
    sigma, seed, target, thin_seed = job
    path = os.path.join(
        BASE, "positive_control_r1", "rasters",
        f"sim_s{sigma}_seed{seed}_r1_mp_estimated40_refined_em2.npy")
    R = np.load(path)
    n_events = int(R.sum())
    if target >= n_events:
        return {"sigma": sigma, "seed": seed, "target_events": target,
                "thin_seed": thin_seed, "skipped": True,
                "reason": f"target {target} >= baseline {n_events}",
                "baseline_events": n_events}
    ch, tt = np.nonzero(R)
    rng = np.random.default_rng(100000 * thin_seed + 7 * seed
                                + int(sigma * 10))
    keep = rng.choice(len(ch), size=target, replace=False)
    Rt = np.zeros_like(R)
    Rt[ch[keep], tt[keep]] = 1
    beggs, mr, _ = pipeline.branching_estimates(Rt)
    return {"sigma": sigma, "seed": seed, "target_events": target,
            "thin_seed": thin_seed, "skipped": False,
            "baseline_events": n_events,
            "rate_per_ms": target / N_BINS,
            "br_beggs": float(beggs), "br_mr": float(mr)}


def _baseline(sigma, seed):
    path = os.path.join(
        BASE, "positive_control_r1", "rasters",
        f"sim_s{sigma}_seed{seed}_r1_mp_estimated40_refined_em2.npy")
    R = np.load(path)
    beggs, mr, _ = pipeline.branching_estimates(R)
    return {"sigma": sigma, "seed": seed, "n_events": int(R.sum()),
            "n_bins": int(R.shape[1]),
            "rate_per_ms": float(R.sum()) / R.shape[1],
            "br_beggs": float(beggs), "br_mr": float(mr),
            "raster_sha256_16": _hash(path)}


def main():
    t0 = time.time()
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    baselines = [_baseline(s, sd) for s in SIGMAS for sd in SEEDS]
    for b in baselines:
        print(f"BASELINE s{b['sigma']} seed{b['seed']}: "
              f"n={b['n_events']} rate={b['rate_per_ms']:.4f}/ms "
              f"MR={b['br_mr']:.3f} Beggs={b['br_beggs']:.3f}", flush=True)
    jobs = []
    for s in SIGMAS:
        for sd in SEEDS:
            for tgt in MONKEY_TARGETS + INTERMEDIATE:
                for ts in range(N_THIN_SEEDS):
                    jobs.append((s, sd, tgt, ts))
    with ProcessPoolExecutor(max_workers=12) as ex:
        results = list(ex.map(_thin_job, jobs))
    # monkey comparison values from the CSV
    monkey = []
    with open(os.path.join(OUTDIR,
                           "our_pipeline_control_results.csv")) as f:
        for r in csv.DictReader(f):
            if r["control"] == "monkey" and r["group"] == "whole128":
                monkey.append({"day": r["day"], "n_events": int(r["n_events"]),
                               "n_bins": int(r["n_bins"]),
                               "rate_per_ms": float(r["event_rate_per_ms"]),
                               "br_mr": float(r["br_mr"]),
                               "br_beggs": float(r["br_beggs"])})
    csv_path = os.path.join(OUTDIR, "mr_thinning_results.csv")
    fields = ["sigma", "seed", "target_events", "thin_seed", "rate_per_ms",
              "baseline_events", "br_beggs", "br_mr", "skipped", "reason"]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in sorted(results, key=lambda d: (d["sigma"], d["seed"],
                                                d["target_events"],
                                                d["thin_seed"])):
            w.writerow({c: r.get(c, "") for c in fields})
    # summary: mean +- sd of MR per (sigma, seed, target)
    summary = {}
    for s in SIGMAS:
        for sd in SEEDS:
            for tgt in MONKEY_TARGETS + INTERMEDIATE:
                vals = [r["br_mr"] for r in results
                        if r["sigma"] == s and r["seed"] == sd
                        and r["target_events"] == tgt
                        and not r.get("skipped")]
                bvals = [r["br_beggs"] for r in results
                         if r["sigma"] == s and r["seed"] == sd
                         and r["target_events"] == tgt
                         and not r.get("skipped")]
                key = f"s{s}_seed{sd}_target{tgt}"
                if vals:
                    summary[key] = {
                        "mr_mean": float(np.mean(vals)),
                        "mr_sd": float(np.std(vals, ddof=1)),
                        "mr_min": float(np.min(vals)),
                        "mr_max": float(np.max(vals)),
                        "beggs_mean": float(np.mean(bvals)),
                        "n_thin_seeds": len(vals)}
                else:
                    summary[key] = {"skipped": True,
                                    "reason": "target >= baseline events"}
    out = {"code": "r2_mr_thinning.py",
           "our_pipeline_sha256_16": code_hash,
           "estimator": "pipeline.branching_estimates (same as monkey rows)",
           "thinning": "uniform random event deletion, keep k events, "
                       "raster shape preserved (128 x 900000)",
           "monkey_whole128_targets": MONKEY_TARGETS,
           "monkey_whole128_mr": [m["br_mr"] for m in monkey],
           "monkey_rows": monkey,
           "baselines": baselines,
           "summary": summary,
           "seconds": time.time() - t0}
    with open(os.path.join(OUTDIR, "mr_thinning_summary.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    for k, v in summary.items():
        if "skipped" not in v:
            print(f"{k}: MR={v['mr_mean']:.3f}+-{v['mr_sd']:.3f} "
                  f"[{v['mr_min']:.3f},{v['mr_max']:.3f}] "
                  f"Beggs={v['beggs_mean']:.3f}", flush=True)
        else:
            print(f"{k}: SKIPPED ({v['reason']})", flush=True)
    print(f"WROTE {csv_path} and mr_thinning_summary.json "
          f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
