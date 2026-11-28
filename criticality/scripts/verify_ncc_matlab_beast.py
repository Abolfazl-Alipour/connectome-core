"""Seed-sensitivity + independent verification of the Beast MATLAB-port run.

1. Re-run plparams on the Varley raster sizes/durations with two fresh
   seeds (999, 777) to see how much the greedy-search outcome moves.
2. Directly verify the reported ranges: plmle + full pvcalc (threshold=1)
   with fresh seeds.
3. Score the paper-text port's ranges under the MATLAB pvcalc.
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import ncc_matlab as nm

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUT = os.path.join(BASE, "ncc_matlab_runs", "varley_raster", "verification.json")
sizes = np.load(os.path.join(BASE, "ncc_matlab_runs", "varley_raster", "sizes.npy"))
durs = np.load(os.path.join(BASE, "ncc_matlab_runs", "varley_raster", "durations.npy"))
res = {}

for seed in (999, 777):
    t0 = time.time()
    r = nm.plparams(sizes, seed=seed, n_jobs=12)
    res[f"size_seed{seed}"] = {k: r[k] for k in
                               ("tau", "xmin", "xmax", "sigmaTau", "p", "ks",
                                "accepted", "ranges_tested")}
    res[f"size_seed{seed}"]["search_p"] = r["tried"][-1][3]
    res[f"size_seed{seed}"]["elapsed_s"] = round(time.time() - t0, 1)
    print(f"size seed {seed}: tau={r['tau']:.3f} [{r['xmin']},{r['xmax']}] "
          f"p={r['p']:.3f} tested={r['ranges_tested']} "
          f"({time.time() - t0:.0f}s)", flush=True)
    t0 = time.time()
    r = nm.plparams(durs, seed=seed, n_jobs=12)
    res[f"dur_seed{seed}"] = {k: r[k] for k in
                              ("tau", "xmin", "xmax", "sigmaTau", "p", "ks",
                               "accepted", "ranges_tested")}
    res[f"dur_seed{seed}"]["search_p"] = r["tried"][-1][3]
    res[f"dur_seed{seed}"]["elapsed_s"] = round(time.time() - t0, 1)
    print(f"dur seed {seed}: tau={r['tau']:.3f} [{r['xmin']},{r['xmax']}] "
          f"p={r['p']:.3f} tested={r['ranges_tested']} "
          f"({time.time() - t0:.0f}s)", flush=True)

# Direct verification of the reported ranges with fresh seeds.
for label, vals, lo, hi in (("size [8,327]", sizes, 8, 327),
                            ("dur [8,42]", durs, 8, 42),
                            ("size [4,36] paper-port range", sizes, 4, 36),
                            ("dur [4,9] paper-port range", durs, 4, 9)):
    tau = nm.plmle(vals, xmin=float(lo), xmax=float(hi))[0]
    ps = []
    for s in (555, 556):
        p, ks, sig, det = nm.pvcalc(vals, tau, xmin=float(lo), xmax=float(hi),
                                    seed=s)
        ps.append(round(float(p), 3))
    print(f"{label}: plmle tau={tau:.3f} matlab-pvcalc p={ps} "
          f"(threshold=1, seeds 555/556)", flush=True)
    res[label] = {"tau": tau, "p_full_seeds_555_556": ps}

with open(OUT, "w") as f:
    json.dump(res, f, indent=1)
print("wrote", OUT)
