"""Addendum task 1, full pass (REVIEW_RESPONSE_R1.md section 15
caveat 1): re-run the WHOLE corrected greedy search at n_boot=2000.

Identical to r2_ncc_corrected_search.py except N_BOOT=2000 (boot
seed 999, same NCC ranking, same V2 full-refit p, same 0.2 bar,
batches of 48 in ranked order, stop at the first passing candidate).
The JSON is rewritten after every batch with "complete": false, so a
killed run keeps its progress; the final write sets "complete": true.

Output: our_pipeline_control/ncc_search_nboot2000_boot12345.json.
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
BOOT_SEED = 12345
P_CRIT = 0.2
BATCH = 48
MAX_CANDIDATES = 240


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _mc_se(p, n):
    return float(math.sqrt(p * (1 - p) / n)) if 0 < p < 1 else 0.0


def _candidate_job(job):
    rank, xmin, xmax, x = job
    r = v2_p_at_range(x, xmin, xmax, n_boot=N_BOOT, seed=BOOT_SEED)
    r.update({"rank": int(rank), "xmin": int(xmin), "xmax": int(xmax),
              "mc_se": _mc_se(r["p_full_refit"], N_BOOT),
              "accepted": bool(r["p_full_refit"] >= P_CRIT)})
    return r


def main():
    t0 = time.time()
    out_path = os.path.join(OUTDIR, "ncc_search_nboot2000_boot12345.json")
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
                  f"n_fit={r['n_fit']} V2 p={r['p_full_refit']:.4f} "
                  f"+- {r['mc_se']:.4f}", flush=True)
            if r["accepted"] and selected is None:
                selected = r
        done += len(batch)
        partial = {
            "code": "r2_ncc_search_nboot2000_boot12345.py",
            "our_pipeline_sha256_16": _hash(
                os.path.join(BASE, "scripts", "our_pipeline.py")),
            "ncc_matlab_sha256_16": _hash(
                os.path.join(BASE, "scripts", "ncc_matlab.py")),
            "p_method": "V2 full refit (tau AND xmin re-searched per "
                        "synthetic sample, xmax fixed at candidate xmax)",
            "n_boot": N_BOOT, "boot_seed": BOOT_SEED, "p_crit": P_CRIT,
            "mc_se_formula": "sqrt(p*(1-p)/n_boot)",
            "ranking": "NCC plparams: non-adjacent unique pairs, "
                       "descending (log(xmax/xmin)/log(max ratio))^2",
            "n_candidates_total": int(len(support)),
            "rank_of_ncc_range_2_54": rank_254,
            "n_candidates_tried": len(tried),
            "selected": selected,
            "tried": tried,
            "complete": False,
            "seconds": time.time() - t0}
        with open(out_path, "w") as f:
            json.dump(partial, f, indent=2, default=float)
        print(f"  [checkpoint: {len(tried)} tried, "
              f"{time.time() - t0:.0f}s elapsed]", flush=True)
    partial["complete"] = True
    partial["seconds"] = time.time() - t0
    with open(out_path, "w") as f:
        json.dump(partial, f, indent=2, default=float)
    if selected is not None:
        print(f"SELECTED rank {selected['rank']}: "
              f"[{selected['xmin']},{selected['xmax']}] "
              f"alpha={selected['tau']:.3f} "
              f"V2 p={selected['p_full_refit']:.4f}", flush=True)
    else:
        print(f"NO candidate accepted in first {len(tried)} ranked "
              f"candidates.", flush=True)
    print(f"WROTE ncc_search_nboot2000_boot12345.json ({time.time() - t0:.0f}s)",
          flush=True)


if __name__ == "__main__":
    main()
