"""Follow-up diagnostics:
1. Guarded joint (xmin,xmax) KS-min: xmin 1..40, xmax over unique
   values, constraints xmax/xmin >= 10 (one decade) and n_fit >= 100.
   Applied to sample durations, Path A sizes+durations (3 critical
   seeds), one sub and one super size set. Question: does the guarded
   rule recover NCC's [2,54] (KS 0.0220) on sample durations without
   degenerating to [4,10], and does it keep Path A inside its bars?
2. Uniformity extension: +72 true-law reps (total 96 with diag_ab).
3. Correct (refit) bootstrap p of sample durations at NCC range [2,54]
   and of sample sizes at NCC range [2,610].
"""
import os, sys, json, time
import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline, our_pipeline as op
from r1_preprocessing import exact_alpha_target, exact_tau_target
from diag_ab import boot_variant, one_uniform_rep


def guarded_joint_ksmin(x, label, min_ratio=10.0, min_nfit=100):
    x = np.asarray(x, dtype=np.int64)
    x = x[x >= 1]
    unq = np.unique(x)
    xmax_grid = [int(v) for v in unq if v >= 10]
    best = None
    for xmin in range(1, 41):
        for xmax in xmax_grid:
            if xmax < xmin * min_ratio:
                continue
            xf = x[(x >= xmin) & (x <= xmax)]
            if len(xf) < min_nfit:
                continue
            tau = pipeline._mle_tau(xf, xmin, xmax)
            ks = pipeline._ks_stat(xf, tau, xmin, xmax)
            if best is None or ks < best["ks"]:
                best = {"xmin": xmin, "xmax": xmax, "tau": float(tau),
                        "ks": float(ks), "n_fit": int(len(xf))}
    print(f"  {label}: guarded joint KS-min xmin={best['xmin']} "
          f"xmax={best['xmax']} tau={best['tau']:.3f} KS={best['ks']:.4f} "
          f"n_fit={best['n_fit']}", flush=True)
    return best


def main():
    t0 = time.time()
    rp = os.path.join(BASE, "positive_control", "rasters")
    out = {}
    # 1. guarded joint KS-min
    print("=== guarded joint KS-min (ratio>=10, n_fit>=100) ===", flush=True)
    R = np.load(os.path.join(rp, "sample_data_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    b = guarded_joint_ksmin(T, "sample durations")
    b["exact"] = exact_alpha_target(b["xmin"], b["xmax"])
    b["err_vs_exact"] = 100 * (b["tau"] - b["exact"]) / b["exact"]
    b["err_vs_anchor"] = 100 * (b["tau"] - 1.448) / 1.448
    print(f"    exact={b['exact']:.3f} err_vs_exact={b['err_vs_exact']:+.1f}% "
          f"err_vs_anchor1448={b['err_vs_anchor']:+.1f}%", flush=True)
    out["sample_dur"] = b
    bs = guarded_joint_ksmin(S, "sample sizes")
    bs["exact"] = exact_tau_target(bs["xmin"], bs["xmax"])
    bs["err_vs_exact"] = 100 * (bs["tau"] - bs["exact"]) / bs["exact"]
    bs["err_vs_anchor"] = 100 * (bs["tau"] - 1.408) / 1.408
    print(f"    exact={bs['exact']:.3f} err_vs_exact={bs['err_vs_exact']:+.1f}% "
          f"err_vs_anchor1408={bs['err_vs_anchor']:+.1f}%", flush=True)
    out["sample_size"] = bs
    for seed in (12345, 999, 777):
        R = np.load(os.path.join(rp, f"sim_s1.0_seed{seed}_pathA_spike_raster.npy"))
        S, T, _ = pipeline.extract_avalanches(R)
        g = guarded_joint_ksmin(S, f"PathA crit seed{seed} sizes")
        g["exact"] = exact_tau_target(g["xmin"], g["xmax"])
        out[f"crit{seed}_size"] = g
        g2 = guarded_joint_ksmin(T, f"PathA crit seed{seed} durations")
        g2["exact"] = exact_alpha_target(g2["xmin"], g2["xmax"])
        g2["err_vs_exact"] = 100 * (g2["tau"] - g2["exact"]) / g2["exact"]
        print(f"    exact={g2['exact']:.3f} err_vs_exact={g2['err_vs_exact']:+.1f}%",
              flush=True)
        out[f"crit{seed}_dur"] = g2
    R = np.load(os.path.join(rp, "sim_s0.9_seed12345_pathA_spike_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    out["sub12345_size"] = guarded_joint_ksmin(S, "PathA sub seed12345 sizes")
    R = np.load(os.path.join(rp, "sim_s1.1_seed12345_pathA_spike_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    out["super12345_size"] = guarded_joint_ksmin(S, "PathA super seed12345 sizes")

    # 2. uniformity extension (+72 reps -> 96 total with diag_ab)
    print("=== uniformity extension: 72 more reps ===", flush=True)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(one_uniform_rep,
                          [(100 + r, 200) for r in range(72)]))
    pr = np.array([r["p_refit"] for r in res])
    pn = np.array([r["p_norefit"] for r in res])
    print(f"EXT REFIT p: mean={pr.mean():.3f} frac<0.05={np.mean(pr < 0.05):.3f} "
          f"frac<0.20={np.mean(pr < 0.20):.3f}", flush=True)
    print(f"EXT NO-REFIT p: mean={pn.mean():.3f} frac<0.05={np.mean(pn < 0.05):.3f} "
          f"frac<0.20={np.mean(pn < 0.20):.3f}", flush=True)
    out["uniformity_ext"] = res

    # 3. correct p at NCC ranges on sample data
    print("=== correct (refit) p at NCC ranges, sample data ===", flush=True)
    R = np.load(os.path.join(rp, "sample_data_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    for label, arr, lo, hi in [("durations [2,54]", T, 2, 54),
                               ("sizes [2,610]", S, 2, 610)]:
        xf = arr[(arr >= lo) & (arr <= hi)]
        tau = pipeline._mle_tau(xf, lo, hi)
        p, ks, _ = boot_variant(xf, tau, lo, hi, seed=12345, n_boot=500,
                                refit=True)
        pn, _, _ = boot_variant(xf, tau, lo, hi, seed=12345, n_boot=500,
                                refit=False)
        print(f"  {label}: tau={tau:.3f} KS={ks:.4f} p_refit={p:.3f} "
              f"p_norefit={pn:.3f}", flush=True)
        out[label] = {"tau": tau, "ks": ks, "p_refit": p, "p_norefit": pn}
    with open(os.path.join(BASE, "our_pipeline_control",
                           "diag_c2.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print(f"TOTAL {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
