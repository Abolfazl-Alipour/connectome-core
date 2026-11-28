"""Stage-5 matrix: gamma_reg (count>=10, all durations vs dur>=3) x
gamma_collapse (durmin=None vs durmin=3), with SEs and the scaling
check, on Path A critical x3 seeds + sample_data. Decides the collapse
duration floor and whether the spec's scaling check can pass on
known-critical data."""

import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))

import our_pipeline as op
import pipeline


def reg(S, T, durmin=None):
    unq, counts = np.unique(T, return_counts=True)
    keep = counts >= 10
    if durmin is not None:
        keep &= unq >= durmin
    unq, counts = unq[keep], counts[keep]
    means = np.array([S[T == d].mean() for d in unq])
    lx = np.log(unq.astype(float))
    ly = np.log(means)
    w = counts.astype(float)
    X = np.column_stack([np.ones_like(lx), lx])
    W = w / w.sum()
    XtWX = X.T @ (X * W[:, None])
    inv = np.linalg.inv(XtWX)
    beta = inv @ (X.T @ (W * ly))
    resid = ly - X @ beta
    dof = len(unq) - 2
    s2 = float(np.sum(w * resid ** 2) / (w.sum() * dof))
    se = float(np.sqrt(s2 * inv[1, 1]))
    return float(beta[1]), se, len(unq)


def main():
    rp = os.path.join(BASE, "positive_control", "rasters")
    cases = []
    for seed in (12345, 999, 777):
        cases.append((f"PathA s1.0 seed{seed}",
                      os.path.join(rp, f"sim_s1.0_seed{seed}_pathA_spike_raster.npy")))
    cases.append(("sample_data", os.path.join(rp, "sample_data_raster.npy")))
    for label, path in cases:
        R = np.load(path)
        S, T, prof = pipeline.extract_avalanches(R)
        r_all, se_all, n_all = reg(S, T, durmin=None)
        r_3, se_3, n_3 = reg(S, T, durmin=3)
        c_0 = op.gamma_collapse(S, T, prof, seed=12345, durmin=None)
        c_3 = op.gamma_collapse(S, T, prof, seed=12345, durmin=3)
        print(f"{label}:")
        print(f"  reg all-durs: {r_all:.3f} +- {se_all:.3f} (n={n_all}) | "
              f"reg dur>=3: {r_3:.3f} +- {se_3:.3f} (n={n_3})")
        print(f"  coll durmin=None: {c_0['gamma']:.3f} +- {c_0['se']:.3f} "
              f"| coll durmin=3: {c_3['gamma']:.3f} +- {c_3['se']:.3f}")
        for rn, rv, rse in [("reg-all", r_all, se_all), ("reg-d3", r_3, se_3)]:
            for cn, cv in [("coll-None", c_0), ("coll-d3", c_3)]:
                diff = abs(rv - cv["gamma"])
                comb = float(np.sqrt(rse ** 2 + cv["se"] ** 2))
                print(f"    {rn} vs {cn}: diff={diff:.3f} combSE={comb:.3f} "
                      f"diff/SE={diff/comb:.2f} pass={diff <= comb}")


if __name__ == "__main__":
    main()
