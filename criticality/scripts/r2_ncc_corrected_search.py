"""Review-response recomputation 2 (HOSTILE_REVIEW_R1.md objection 5):
re-run NCC's greedy (xmin, xmax) support search on the sample durations
with pvcalc replaced by the V2 full-refit bootstrap.

NCC's search (plparams.m, ported in ncc_matlab.ranked_support): all
non-adjacent unique-value pairs, ranked by (log(xmax/xmin) /
log(max ratio))^2 descending = largest log-range first; try in order
until p >= 0.2. The corrected search keeps the ranking and the 0.2
acceptance bar and replaces the p at each candidate with the V2
full-refit bootstrap (tau AND xmin re-searched per synthetic sample,
xmax fixed at the candidate xmax; n_boot=500, seed=999 for every
candidate, the same seed diag_a2.py used for [2,54]).

Candidates are evaluated in ranked batches of 48 in parallel; the
first batch containing a passing candidate stops the search, and the
first passing candidate in ranked order inside that batch is the
selection. This is exactly the sequential greedy outcome, since a
candidate's p does not depend on any other candidate.

Output: our_pipeline_control/ncc_corrected_search.json.
"""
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
import ncc_matlab as nm  # noqa: E402
import our_pipeline as op  # noqa: E402
import pipeline  # noqa: E402

N_BOOT = 500
BOOT_SEED = 999
P_CRIT = 0.2
BATCH = 48
MAX_CANDIDATES = 240


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def v2_p_at_range(x, xmin, xmax, n_boot=N_BOOT, seed=BOOT_SEED):
    """V2 full-refit p for the MLE fit on the fixed range [xmin, xmax]:
    synthetic samples from the fitted truncated law, each re-searching
    xmin (xmax fixed). Same protocol as diag_a2.boot_v2."""
    x = np.asarray(x, dtype=np.int64)
    xf = x[(x >= xmin) & (x <= xmax)]
    n_fit = len(xf)
    tau = pipeline._mle_tau(xf, xmin, xmax)
    ks_obs = pipeline._ks_stat(xf, tau, xmin, xmax)
    rng = np.random.default_rng(seed)
    ks_grid = np.arange(xmin, xmax + 1, dtype=np.float64)
    cnt = 0
    for _ in range(n_boot):
        xs = op._sample_trunc_powerlaw(rng, ks_grid, tau, n_fit)
        fb = op._best_xmin_fit(xs, xmax)
        if fb is not None and fb["ks"] >= ks_obs:
            cnt += 1
    return {"tau": float(tau), "ks_obs": float(ks_obs), "n_fit": int(n_fit),
            "p_full_refit": cnt / n_boot, "n_boot": n_boot}


def _candidate_job(job):
    rank, xmin, xmax, x = job
    r = v2_p_at_range(x, xmin, xmax)
    r.update({"rank": int(rank), "xmin": int(xmin), "xmax": int(xmax),
              "accepted": bool(r["p_full_refit"] >= P_CRIT)})
    return r


def main():
    t0 = time.time()
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sample_data_raster.npy"))
    _S, T, _ = pipeline.extract_avalanches(R)
    support = nm.ranked_support(T)
    print(f"sample durations: n_av={len(T)} max={int(T.max())} "
          f"n_candidates={len(support)}", flush=True)
    rank_254 = None
    for i, (lo, hi) in enumerate(support):
        if int(lo) == 2 and int(hi) == 54:
            rank_254 = i
            break
    print(f"rank of NCC range [2,54]: {rank_254} (0-based) "
          f"of {len(support)}", flush=True)
    print(f"first 10 ranked candidates: "
          f"{[(int(a), int(b)) for a, b in support[:10]]}", flush=True)
    tried = []
    selected = None
    done = 0
    while done < min(MAX_CANDIDATES, len(support)) and selected is None:
        batch = support[done:done + BATCH]
        jobs = [(done + j, int(lo), int(hi), T)
                for j, (lo, hi) in enumerate(batch)]
        with ProcessPoolExecutor(max_workers=12) as ex:
            results = list(ex.map(_candidate_job, jobs))
        for r in results:
            tried.append(r)
            print(f"  rank {r['rank']}: [{r['xmin']},{r['xmax']}] "
                  f"alpha={r['tau']:.3f} KS={r['ks_obs']:.4f} "
                  f"n_fit={r['n_fit']} V2 p={r['p_full_refit']:.3f}",
                  flush=True)
            if r["accepted"] and selected is None:
                selected = r
        done += len(batch)
    out = {"code": "r2_ncc_corrected_search.py",
           "our_pipeline_sha256_16": _hash(
               os.path.join(BASE, "scripts", "our_pipeline.py")),
           "ncc_matlab_sha256_16": _hash(
               os.path.join(BASE, "scripts", "ncc_matlab.py")),
           "p_method": "V2 full refit (tau AND xmin re-searched per "
                       "synthetic sample, xmax fixed at candidate xmax)",
           "n_boot": N_BOOT, "boot_seed": BOOT_SEED, "p_crit": P_CRIT,
           "ranking": "NCC plparams: non-adjacent unique pairs, "
                      "descending (log(xmax/xmin)/log(max ratio))^2",
           "n_candidates_total": int(len(support)),
           "rank_of_ncc_range_2_54": rank_254,
           "n_candidates_tried": len(tried),
           "selected": selected,
           "tried": tried,
           "seconds": time.time() - t0}
    with open(os.path.join(OUTDIR, "ncc_corrected_search.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    if selected is not None:
        print(f"SELECTED rank {selected['rank']}: "
              f"[{selected['xmin']},{selected['xmax']}] "
              f"alpha={selected['tau']:.3f} V2 p={selected['p_full_refit']:.3f}",
              flush=True)
    else:
        print(f"NO candidate accepted in first {len(tried)} ranked "
              f"candidates.", flush=True)
    print(f"WROTE ncc_corrected_search.json ({time.time() - t0:.0f}s)",
          flush=True)


if __name__ == "__main__":
    main()
