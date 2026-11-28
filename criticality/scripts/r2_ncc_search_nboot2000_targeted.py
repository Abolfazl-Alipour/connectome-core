"""Addendum task 1, targeted pass (REVIEW_RESPONSE_R1.md section 15
caveat 1): re-check the corrected-search winner at n_boot=2000.

Recomputes the V2 full-refit p at n_boot=2000 (boot seed 999, same
protocol as r2_ncc_corrected_search.py: tau AND xmin re-searched per
synthetic sample, xmax fixed) for:
  - the winner [3,44] (rank 188, p500 0.226),
  - every pre-winner candidate (rank < 188) with p500 >= 0.028
    (14 candidates; these are the only ones that could plausibly
    cross 0.2 at n_boot=2000 -- see the binomial note in the output),
  - [2,54] (rank 85, p500 0.002) as the reference,
  - the two post-winner neighbours [2,29] (rank 190) and [4,58]
    (rank 191) for the neighbourhood picture.

The full greedy re-run at n_boot=2000 (r2_ncc_search_nboot2000.py)
is the airtight check; this targeted pass gives the headline answer
fast. Candidate ranges are taken from ncc_corrected_search.json
(the n_boot=500 run) and verified against nm.ranked_support.

Output: our_pipeline_control/ncc_search_nboot2000_targeted.json.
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
import ncc_matlab as nm  # noqa: E402
import pipeline  # noqa: E402
from r2_ncc_corrected_search import v2_p_at_range  # noqa: E402

N_BOOT = 2000
BOOT_SEED = 999
P_CRIT = 0.2


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _mc_se(p, n):
    return float(math.sqrt(p * (1 - p) / n)) if 0 < p < 1 else 0.0


def _job(job):
    rank, xmin, xmax, x, p500 = job
    r = v2_p_at_range(x, xmin, xmax, n_boot=N_BOOT, seed=BOOT_SEED)
    r.update({"rank": int(rank), "xmin": int(xmin), "xmax": int(xmax),
              "p500": float(p500),
              "mc_se2000": _mc_se(r["p_full_refit"], N_BOOT),
              "accepted2000": bool(r["p_full_refit"] >= P_CRIT)})
    return r


def main():
    t0 = time.time()
    with open(os.path.join(OUTDIR, "ncc_corrected_search.json")) as f:
        prev = json.load(f)
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sample_data_raster.npy"))
    _S, T, _ = pipeline.extract_avalanches(R)
    support = nm.ranked_support(T)
    tried500 = {r["rank"]: r for r in prev["tried"]}
    ranks = sorted([r["rank"] for r in tried500.values()
                    if r["rank"] < 188 and r["p_full_refit"] >= 0.028]
                   + [85, 188, 190, 191])
    # Verify each selected range matches the ranked support.
    for rk in ranks:
        lo, hi = support[rk]
        assert (int(lo), int(hi)) == (tried500[rk]["xmin"],
                                      tried500[rk]["xmax"]), rk
    untested_pre = [r for r in tried500.values()
                    if r["rank"] < 188 and r["rank"] not in ranks]
    max_untested_p500 = max(r["p_full_refit"] for r in untested_pre)
    print(f"re-testing {len(ranks)} candidates at n_boot={N_BOOT}: "
          f"{[(tried500[r]['xmin'], tried500[r]['xmax']) for r in ranks]}",
          flush=True)
    print(f"max p500 among {len(untested_pre)} untested pre-winner "
          f"candidates: {max_untested_p500:.3f}", flush=True)
    jobs = [(rk, tried500[rk]["xmin"], tried500[rk]["xmax"], T,
             tried500[rk]["p_full_refit"]) for rk in ranks]
    with ProcessPoolExecutor(max_workers=12) as ex:
        results = list(ex.map(_job, jobs))
    results.sort(key=lambda r: r["rank"])
    for r in results:
        print(f"  rank {r['rank']}: [{r['xmin']},{r['xmax']}] "
              f"alpha={r['tau']:.3f} KS={r['ks_obs']:.4f} "
              f"n_fit={r['n_fit']} p500={r['p500']:.3f} -> "
              f"p2000={r['p_full_refit']:.4f} +- {r['mc_se2000']:.4f} "
              f"{'PASS' if r['accepted2000'] else 'fail'}", flush=True)
    passing = [r for r in results if r["accepted2000"]]
    first_pass = min(passing, key=lambda r: r["rank"]) if passing else None
    out = {
        "code": "r2_ncc_search_nboot2000_targeted.py",
        "our_pipeline_sha256_16": _hash(
            os.path.join(BASE, "scripts", "our_pipeline.py")),
        "ncc_matlab_sha256_16": _hash(
            os.path.join(BASE, "scripts", "ncc_matlab.py")),
        "p_method": "V2 full refit (tau AND xmin re-searched per "
                    "synthetic sample, xmax fixed at candidate xmax)",
        "n_boot": N_BOOT, "boot_seed": BOOT_SEED, "p_crit": P_CRIT,
        "mc_se_formula": "sqrt(p*(1-p)/n_boot)",
        "selection": "winner rank 188 + every pre-winner candidate "
                     "with p500>=0.028 + [2,54] rank 85 + post-winner "
                     "ranks 190,191; ranges from ncc_corrected_search.json, "
                     "verified against nm.ranked_support",
        "n_candidates_retested": len(results),
        "max_p500_among_untested_pre_winner": max_untested_p500,
        "n_untested_pre_winner": len(untested_pre),
        "untested_note": "A candidate with p500<=0.026 has true p "
                         "below ~0.05 with near certainty (if true p "
                         "were 0.2, P(<=13/500) is <1e-30); at "
                         "n_boot=2000 its p concentrates near its true "
                         "value (SE ~0.009 at p=0.2), so it cannot "
                         "reach 0.2. The full re-run "
                         "(r2_ncc_search_nboot2000.py) tests all 192 "
                         "anyway.",
        "results": results,
        "passing_at_nboot2000": passing,
        "first_passing_in_ranked_order": first_pass,
        "winner_at_nboot2000_targeted": first_pass,
        "seconds": time.time() - t0,
    }
    with open(os.path.join(
            OUTDIR, "ncc_search_nboot2000_targeted.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    if first_pass is not None:
        print(f"FIRST PASS at n_boot=2000: rank {first_pass['rank']} "
              f"[{first_pass['xmin']},{first_pass['xmax']}] "
              f"alpha={first_pass['tau']:.3f} "
              f"p={first_pass['p_full_refit']:.4f}", flush=True)
    else:
        print("NO candidate passes at n_boot=2000 in the re-tested set.",
              flush=True)
    print(f"WROTE ncc_search_nboot2000_targeted.json "
          f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
