"""Diag (a2): full-Clauset p — re-search xmin inside the bootstrap.
Variants on Path A critical seed12345 sizes and on synthetic true-law
replicates:
  V0 NCC:     KS_b vs original tau, xmin fixed   (inflated)
  V1 ours:    refit tau_b, xmin fixed            (conservative?)
  V2 Clauset: refit tau_b AND re-search xmin per synthetic sample
Quantifies V1's conservative bias; decides whether V1 stays in the
pipeline as the reported (diagnostic-only) p.
"""
import os, sys, json, time
import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline, our_pipeline as op


def _best_xmin(x, xmax):
    grid_max = min(40, xmax // 4)
    best = None
    for xmin in range(1, grid_max + 1):
        xf = x[x >= xmin]
        if len(xf) < 10:
            continue
        tau = pipeline._mle_tau(xf, xmin, xmax)
        ks = pipeline._ks_stat(xf, tau, xmin, xmax)
        if best is None or ks < best[2]:
            best = (tau, xmin, ks, len(xf))
    return best


def boot_v2(xf, tau, xmin, xmax, seed=0, n_boot=200):
    """V2: each synthetic sample re-searches xmin (xmax fixed at the
    observed max, as in the pipeline) and refits tau."""
    rng = np.random.default_rng(seed)
    ks_grid = np.arange(xmin, xmax + 1, dtype=np.float64)
    ks_obs = pipeline._ks_stat(xf, tau, xmin, xmax)
    cnt = 0
    for _ in range(n_boot):
        xs = op._sample_trunc_powerlaw(rng, ks_grid, tau, len(xf))
        b = _best_xmin(xs, xmax)
        if b is not None and b[2] >= ks_obs:
            cnt += 1
    return cnt / n_boot, ks_obs


def one_v2_rep(args):
    rep, n_boot = args
    rng = np.random.default_rng(2000 + rep)
    ks = np.arange(1, 2001, dtype=np.float64)
    pmf = ks ** (-1.5); pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    x = ks[np.searchsorted(cdf, rng.random(2000))].astype(int)
    f = op.fit_powerlaw_ours(x, seed=12345, n_boot=n_boot)
    xf = x[x >= f["xmin"]]
    p2, _ = boot_v2(xf, f["tau"], f["xmin"], f["xmax"], seed=777,
                    n_boot=n_boot)
    return {"rep": rep, "tau": f["tau"], "xmin": f["xmin"],
            "p_v1": f["p"], "p_v2": p2}


def main():
    t0 = time.time()
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sim_s1.0_seed12345_pathA_spike_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    f = op.fit_powerlaw_ours(S, seed=12345, n_boot=500)
    xf = S[S >= f["xmin"]]
    p2, ks_o = boot_v2(xf, f["tau"], f["xmin"], f["xmax"], seed=999,
                       n_boot=500)
    print(f"PathA sizes: V1 p={f['p']:.3f} V2 p={p2:.3f} KS_obs={ks_o:.4f}",
          flush=True)
    # durations too
    fd = op.fit_powerlaw_ours(T, seed=12345, n_boot=500)
    tf = T[T >= fd["xmin"]]
    p2d, _ = boot_v2(tf, fd["tau"], fd["xmin"], fd["xmax"], seed=999,
                     n_boot=500)
    print(f"PathA durations: V1 p={fd['p']:.3f} V2 p={p2d:.3f}",
          flush=True)
    # sample durations at NCC range [2,54] and sizes [2,610]
    Rs = np.load(os.path.join(BASE, "positive_control", "rasters",
                              "sample_data_raster.npy"))
    Ss, Ts, _ = pipeline.extract_avalanches(Rs)
    for label, arr, lo, hi in [("sample dur [2,54]", Ts, 2, 54),
                               ("sample size [2,610]", Ss, 2, 610)]:
        xa = arr[(arr >= lo) & (arr <= hi)]
        tau = pipeline._mle_tau(xa, lo, hi)
        p2s, _ = boot_v2(xa, tau, lo, hi, seed=999, n_boot=500)
        print(f"{label}: tau={tau:.3f} V2 p={p2s:.3f}", flush=True)
    # uniformity of V2 (24 reps, n_boot=200)
    print("=== V2 uniformity: 24 true-law reps ===", flush=True)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(one_v2_rep, [(r, 200) for r in range(24)]))
    p1 = np.array([r["p_v1"] for r in res])
    p2a = np.array([r["p_v2"] for r in res])
    print(f"V1: mean={p1.mean():.3f} frac<0.05={np.mean(p1 < 0.05):.3f} "
          f"frac<0.20={np.mean(p1 < 0.20):.3f}", flush=True)
    print(f"V2: mean={p2a.mean():.3f} frac<0.05={np.mean(p2a < 0.05):.3f} "
          f"frac<0.20={np.mean(p2a < 0.20):.3f}", flush=True)
    for r in res:
        print(f"  rep{r['rep']:02d} tau={r['tau']:.3f} [{r['xmin']}] "
              f"p_v1={r['p_v1']:.3f} p_v2={r['p_v2']:.3f}", flush=True)
    out = {"pathA_size_v1": f["p"], "pathA_size_v2": p2,
           "pathA_dur_v1": fd["p"], "pathA_dur_v2": p2d,
           "uniformity_v2": res, "seconds": time.time() - t0}
    with open(os.path.join(BASE, "our_pipeline_control",
                           "diag_a2.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print(f"TOTAL {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
