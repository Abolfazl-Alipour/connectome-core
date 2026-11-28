#!/usr/bin/env python3
"""verify_numbers.py -- independently recompute every headline number in
AVALANCHE_METHOD_VALIDATION.md straight from the CSVs (no fits.json).
Run on Beast in the avalanche dir. Prints a table; any MISMATCH vs the
report values must be resolved before the report ships.
"""
import csv
import json
import sys

import numpy as np

sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import our_pipeline  # noqa: E402


def load_cascades(path):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    return rows


def check(prefix, label):
    rows = load_cascades(prefix + "_cascades.csv")
    A = [r for r in rows if r["method"] == "A"]
    B = [r for r in rows if r["method"] == "B"]
    sA = np.array([float(r["size"]) for r in A])
    dA = np.array([int(r["duration"]) for r in A])
    cA = np.array([int(r["capped"]) for r in A])
    distA = np.array([int(r["distinct_spins"]) for r in A])
    dB = np.array([int(r["duration"]) for r in B])
    eB = np.array([float(r["size"]) for r in B])
    rawB = np.array([int(r["raw_size"]) for r in B])
    clu = np.array([int(r["size"]) for r in csv.DictReader(open(prefix + "_clusters.csv"))])
    tau_c = our_pipeline.fit_powerlaw_ours(clu)
    # shape-file cross-check: shape sums and lengths vs the CSV rows
    shapes = {}
    for line in open(prefix + "_shapes.txt"):
        p = line.split()
        shapes.setdefault(p[0], []).append([int(v) for v in p[2:]])
    ok_sum = all(int(sum(s)) == int(float(r["size"]))
                 for s, r in zip(shapes["A"], A))
    ok_len = all(len(s) == int(r["duration"])
                 for s, r in zip(shapes["A"], A))
    ok_sumB = all(int(sum(s)) == int(r["raw_size"])
                  for s, r in zip(shapes["B"], B))
    ok_lenB = all(len(s) == int(r["duration"])
                  for s, r in zip(shapes["B"], B))
    print(f"--- {label} ({prefix}) ---")
    print(f"A n={len(A)} capped={int(cA.sum())} ({cA.mean()*100:.1f}%) "
          f"mean_size={sA.mean():.1f} max_size={int(sA.max())} "
          f"mean_dur={dA.mean():.2f} max_dur={int(dA.max())} "
          f"frac_size1={float((sA == 1).mean()):.4f} mean_distinct={distA.mean():.1f}")
    print(f"A shapes: sum==size {ok_sum}, len==duration {ok_len}; "
          f"B shapes: sum==raw {ok_sumB}, len==duration {ok_lenB}")
    print(f"B n={len(B)} frac_dur1={float((dB == 1).mean()):.3f} "
          f"excess mean={eB.mean():.2f} range=[{eB.min():.2f},{eB.max():.2f}] "
          f"raw mean={rawB.mean():.1f} range=[{int(rawB.min())},{int(rawB.max())}]")
    print(f"C n_clusters={len(clu)} mean={clu.mean():.2f} max={int(clu.max())} "
          f"frac_size1={float((clu == 1).mean()):.4f} "
          f"tau={tau_c.get('tau')} se={tau_c.get('tau_se')} "
          f"xmin={tau_c.get('xmin')} xmax={tau_c.get('xmax')} "
          f"KS={tau_c.get('ks'):.4f} p={tau_c.get('p')}")
    with open(prefix + "_meta.json") as fh:
        m = json.load(fh)
    print(f"meta: baseline_b={m['baseline_b']} sigma_b={m['baseline_sigma_b']} "
          f"t0_rule={m['t0_rule']} n_capped_A={m['n_capped_A']} "
          f"frac_B_1sweep={m['frac_B_1sweep']:.3f}")


if __name__ == "__main__":
    import os
    d = os.path.dirname(os.path.abspath(__file__))
    check(os.path.join(d, "lattice32"), "lattice32 as-specified dE0<=0")
    check(os.path.join(d, "score-152"), "score-152 as-specified dE0<=0")
    check(os.path.join(d, "lattice32-strict-t0"), "lattice32 strict dE0<0")
    check(os.path.join(d, "score-152-strict-t0"), "score-152 strict dE0<0")
