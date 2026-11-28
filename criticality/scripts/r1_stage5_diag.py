"""Diagnostic: why do our Stage-5 numbers differ from NCC's on Path A
and sample_data? (1) gamma_reg under different duration sets/weights;
(2) gamma_collapse durmin=None vs durmin=3; (3) KS-vs-xmin curve and
alpha-vs-xmin for sample durations; (4) NCC sizgivdur weights (code)."""

import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))

import ncc_matlab as nm
import our_pipeline as op
import pipeline


def reg_variants(S, T, label):
    unq, counts = np.unique(T, return_counts=True)
    means = np.array([S[T == d].mean() for d in unq])

    def wls(mask, w):
        lx = np.log(unq[mask].astype(float))
        ly = np.log(means[mask])
        ww = w[mask].astype(float)
        X = np.column_stack([np.ones_like(lx), lx])
        W = ww / ww.sum()
        beta = np.linalg.inv(X.T @ (X * W[:, None])) @ (X.T @ (W * ly))
        return beta[1]

    print(f"  {label}: reg count>=10,w=counts: "
          f"{wls(counts >= 10, counts):.3f} | "
          f"reg all,w=counts: {wls(np.ones(len(unq), bool), counts):.3f} | "
          f"reg all,w=uniform: "
          f"{wls(np.ones(len(unq), bool), np.ones(len(unq))):.3f} | "
          f"reg count>=10,w=uniform: "
          f"{wls(counts >= 10, np.ones(len(unq))):.3f} | "
          f"reg dur 4..153,w=counts: "
          f"{wls((unq >= 4) & (unq <= 153), counts):.3f}")
    # duration counts table (first 20 durations)
    print(f"  {label}: durations 1..12 counts: "
          f"{dict(zip(unq[:12].tolist(), counts[:12].tolist()))} "
          f"max dur with count>=10: {unq[counts >= 10].max()}")


def main():
    rp = os.path.join(BASE, "positive_control", "rasters")
    R = np.load(os.path.join(rp, "sim_s1.0_seed12345_pathA_spike_raster.npy"))
    S, T, prof = pipeline.extract_avalanches(R)
    print("== Path A s1.0 seed12345 ==")
    reg_variants(S, T, "PathA")
    g0 = op.gamma_collapse(S, T, prof, seed=12345)
    g3 = op.gamma_collapse(S, T, prof, seed=12345, durmin=3)
    print(f"  collapse durmin=None: {g0['gamma']:.3f} err={g0['error']:.4f} "
          f"se={g0['se']:.3f} nprof={g0['n_profiles']}")
    print(f"  collapse durmin=3: {g3['gamma']:.3f} err={g3['error']:.4f} "
          f"se={g3['se']:.3f} nprof={g3['n_profiles']}")
    print(f"  NCC c10 was 1.612, (3,2) was -1.100")

    Rs = np.load(os.path.join(rp, "sample_data_raster.npy"))
    Ss, Ts, profs = pipeline.extract_avalanches(Rs)
    print("== sample_data ==")
    reg_variants(Ss, Ts, "sample")
    gs0 = op.gamma_collapse(Ss, Ts, profs, seed=12345)
    gs3 = op.gamma_collapse(Ss, Ts, profs, seed=12345, durmin=3)
    print(f"  collapse durmin=None: {gs0['gamma']:.3f} err={gs0['error']:.4f} "
          f"se={gs0['se']:.3f} nprof={gs0['n_profiles']}")
    print(f"  collapse durmin=3: {gs3['gamma']:.3f} err={gs3['error']:.4f} "
          f"se={gs3['se']:.3f} nprof={gs3['n_profiles']}")
    # KS-vs-xmin and alpha-vs-xmin for sample durations
    print("  sample durations: xmin | alpha | KS | n_fit")
    xmax = int(Ts.max())
    for xmin in [1, 2, 3, 4, 5, 8, 10, 15, 20, 25, 30]:
        xf = Ts[Ts >= xmin]
        a = pipeline._mle_tau(xf, xmin, xmax)
        k = pipeline._ks_stat(xf, a, xmin, xmax)
        print(f"    xmin={xmin:2d} alpha={a:.3f} KS={k:.4f} n_fit={len(xf)}")
    # NCC sizgivdur weights: what does sizegivdurwls weight by?
    import inspect
    src = inspect.getsource(nm.avpropvals)
    print("== avpropvals sizgivdur branch ==")
    for line in src.splitlines():
        if "sizgivdur" in line.lower() or "weight" in line.lower() \
                or "wls" in line.lower():
            print("   ", line.strip())


if __name__ == "__main__":
    main()
