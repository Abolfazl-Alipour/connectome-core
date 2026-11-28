"""Diagnostics (a) p-calibration and (b) sample-anchor alpha range.

(a) Side-by-side bootstraps on Path A critical seed 12345 sizes:
    ours (Clauset: refit tau_b, KS_b vs refit), NCC pvcalc p_crit=1
    (KS_b vs ORIGINAL fitted CDF), and a paired variant of ours with
    KS_b vs the original tau. Plus a uniformity check of our p on
    synthetic true-law data (paired refit vs no-refit p).
(b) Sample durations: KS table over xmin with xmax fixed at observed
    max, KS/tau at NCC's [2,54], and the joint (xmin,xmax) KS minimum.
"""
import os, sys, json, time
import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline, our_pipeline as op
import ncc_matlab as ncc
from r1_preprocessing import exact_alpha_target, exact_tau_target


def boot_variant(xf, tau, xmin, xmax, seed=0, n_boot=500, refit=True):
    """Paired bootstrap: same synthetic samples, KS_b computed either
    against the refitted tau (Clauset, ours) or the original tau
    (NCC pvcalc behaviour). Returns p, KS_obs, taus_b."""
    rng = np.random.default_rng(seed)
    ks_grid = np.arange(xmin, xmax + 1, dtype=np.float64)
    ks_obs = pipeline._ks_stat(xf, tau, xmin, xmax)
    cnt = 0
    taus_b = np.empty(n_boot)
    for b in range(n_boot):
        xs = op._sample_trunc_powerlaw(rng, ks_grid, tau, len(xf))
        if refit:
            tb = pipeline._mle_tau(xs, xmin, xmax)
            kb = pipeline._ks_stat(xs, tb, xmin, xmax)
        else:
            tb = pipeline._mle_tau(xs, xmin, xmax)
            kb = pipeline._ks_stat(xs, tau, xmin, xmax)
        taus_b[b] = tb
        if kb >= ks_obs:
            cnt += 1
    return cnt / n_boot, ks_obs, taus_b


def diag_a():
    print("=== DIAG (a): Path A critical seed12345 sizes ===", flush=True)
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sim_s1.0_seed12345_pathA_spike_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    f = op.fit_powerlaw_ours(S, seed=12345)
    print(f"OURS fit: tau={f['tau']:.4f} [{f['xmin']},{f['xmax']}] "
          f"KS_obs={f['ks']:.4f} p_refit={f['p']:.3f} se={f['tau_se']:.4f} "
          f"n_fit={f['n_fit']}", flush=True)
    xf = S[S >= f["xmin"]]
    # NCC pvcalc, final phase (p_crit=1), same range/tau
    p_ncc, ks_ncc, se_ncc, det = ncc.pvcalc(
        xf, f["tau"], xmin=float(f["xmin"]), xmax=float(f["xmax"]),
        n_samples=500, p_crit=1.0, seed=12345 + 1000003)
    print(f"NCC pvcalc p_crit=1: p={p_ncc:.3f} KS_emp={ks_ncc:.4f} "
          f"sigmaTau={se_ncc} n_done={det['n_done']} "
          f"stop={det['stop_reason']}", flush=True)
    # paired variants, same seed stream as each other
    p_ref, ks_o, _ = boot_variant(xf, f["tau"], f["xmin"], f["xmax"],
                                  seed=999, n_boot=500, refit=True)
    p_noref, _, _ = boot_variant(xf, f["tau"], f["xmin"], f["xmax"],
                                 seed=999, n_boot=500, refit=False)
    print(f"PAIRED boot (seed 999): p_refit={p_ref:.3f} "
          f"p_no-refit(KS vs orig tau)={p_noref:.3f} KS_obs={ks_o:.4f}",
          flush=True)
    # NCC plmle tau at same range (check MLE agreement)
    tau_ncc = ncc.plmle(xf, xmin=float(f["xmin"]), xmax=float(f["xmax"]))[0]
    print(f"plmle tau at same range: {tau_ncc:.4f} (ours {f['tau']:.4f})",
          flush=True)
    # NCC empirical KS via survival definition vs ours (CDF)
    ks = np.arange(f["xmin"], f["xmax"] + 1, dtype=float)
    pdf_x = np.array([np.count_nonzero(xf == k) for k in ks], dtype=float)
    pdf_x /= pdf_x.sum()
    pdf_fit = ks ** (-f["tau"]); pdf_fit /= pdf_fit.sum()
    ks_surv = float(np.max(np.abs((1 - np.cumsum(pdf_x))
                                  - (1 - np.cumsum(pdf_fit)))))
    print(f"KS survival-def (NCC)={ks_surv:.4f} vs KS CDF-def (ours)"
          f"={f['ks']:.4f}", flush=True)
    return {"ours_p": f["p"], "ours_tau": f["tau"], "ours_ks": f["ks"],
            "ncc_p": p_ncc, "ncc_ks": ks_ncc, "paired_refit": p_ref,
            "paired_norefit": p_noref, "ks_surv": ks_surv,
            "plmle_tau": tau_ncc}


def one_uniform_rep(args):
    """One synthetic true-law replicate; paired refit/no-refit p."""
    rep, n_boot = args
    rng = np.random.default_rng(1000 + rep)
    ks = np.arange(1, 2001, dtype=np.float64)
    pmf = ks ** (-1.5); pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    x = ks[np.searchsorted(cdf, rng.random(2000))].astype(int)
    f = op.fit_powerlaw_ours(x, seed=12345, n_boot=n_boot)
    # paired no-refit p on the same fitted range/tau
    xf = x[x >= f["xmin"]]
    p_noref, _, _ = boot_variant(xf, f["tau"], f["xmin"], f["xmax"],
                                 seed=555, n_boot=n_boot, refit=False)
    return {"rep": rep, "tau": f["tau"], "xmin": f["xmin"],
            "xmax": f["xmax"], "p_refit": f["p"], "p_norefit": p_noref}


def diag_a_uniform(n_rep=24, n_boot=200):
    print(f"=== DIAG (a) uniformity: {n_rep} true-law reps, "
          f"n_boot={n_boot} ===", flush=True)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(one_uniform_rep,
                          [(r, n_boot) for r in range(n_rep)]))
    pr = np.array([r["p_refit"] for r in res])
    pn = np.array([r["p_norefit"] for r in res])
    print(f"REFIT p: mean={pr.mean():.3f} frac<0.05={np.mean(pr < 0.05):.3f} "
          f"frac<0.20={np.mean(pr < 0.20):.3f} frac>=0.2={np.mean(pr >= 0.2):.3f}",
          flush=True)
    print(f"NO-REFIT p: mean={pn.mean():.3f} frac<0.05={np.mean(pn < 0.05):.3f} "
          f"frac<0.20={np.mean(pn < 0.20):.3f} frac>=0.2={np.mean(pn >= 0.2):.3f}",
          flush=True)
    for r in res:
        print(f"  rep{r['rep']:02d} tau={r['tau']:.3f} [{r['xmin']},{r['xmax']}] "
              f"p_refit={r['p_refit']:.3f} p_norefit={r['p_norefit']:.3f}",
              flush=True)
    return res


def diag_b():
    print("=== DIAG (b): sample_data durations ===", flush=True)
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sample_data_raster.npy"))
    S, T, _ = pipeline.extract_avalanches(R)
    print(f"n_av={len(S)} durations: max={int(T.max())} "
          f"n_dur>=1={int((T >= 1).sum())}", flush=True)
    xmax_obs = int(T.max())
    print("xmin | n_fit | tau(xmax=127) | KS | exact_alpha | err% ", flush=True)
    table = []
    for xmin in range(1, 41):
        xf = T[T >= xmin]
        if len(xf) < 10:
            continue
        tau = pipeline._mle_tau(xf, xmin, xmax_obs)
        ks = pipeline._ks_stat(xf, tau, xmin, xmax_obs)
        ex = exact_alpha_target(xmin, xmax_obs)
        table.append({"xmin": xmin, "n_fit": int(len(xf)), "tau": tau,
                      "ks": ks, "exact": ex,
                      "err_pct": 100 * (tau - ex) / ex})
        print(f"  {xmin:2d} | {len(xf):5d} | {tau:.3f} | {ks:.4f} | "
              f"{ex:.3f} | {100*(tau-ex)/ex:+.1f}%", flush=True)
    best = min(table, key=lambda r: r["ks"])
    print(f"KS-MIN (xmax fixed {xmax_obs}): xmin={best['xmin']} "
          f"tau={best['tau']:.3f} KS={best['ks']:.4f} "
          f"exact={best['exact']:.3f} err={best['err_pct']:+.1f}%",
          flush=True)
    # NCC range [2,54] under OUR KS definition
    for (lo, hi) in [(2, 54), (2, 127), (3, 127), (1, 127)]:
        xf = T[(T >= lo) & (T <= hi)]
        tau = pipeline._mle_tau(xf, lo, hi)
        ks = pipeline._ks_stat(xf, tau, lo, hi)
        ex = exact_alpha_target(lo, hi)
        print(f"  range [{lo},{hi}]: n_fit={len(xf)} tau={tau:.3f} "
              f"KS={ks:.4f} exact={ex:.3f} err_vs_exact="
              f"{100*(tau-ex)/ex:+.1f}% err_vs_anchor1448="
              f"{100*(tau-1.448)/1.448:+.1f}%", flush=True)
    # joint (xmin,xmax) KS minimum over a coarse xmax grid
    print("joint KS-min search over xmax grid...", flush=True)
    xmax_grid = sorted(set([int(q) for q in
                            np.unique(T)] + [int(np.quantile(T, q))
                                            for q in (0.9, 0.95, 0.98, 0.99)]))
    xmax_grid = [v for v in xmax_grid if v >= 10]
    jbest = None
    for xmin in range(1, 21):
        for xmax in xmax_grid:
            if xmax <= xmin + 3:
                continue
            xf = T[(T >= xmin) & (T <= xmax)]
            if len(xf) < 100:
                continue
            tau = pipeline._mle_tau(xf, xmin, xmax)
            ks = pipeline._ks_stat(xf, tau, xmin, xmax)
            if jbest is None or ks < jbest["ks"]:
                jbest = {"xmin": xmin, "xmax": xmax, "tau": tau,
                         "ks": ks, "n_fit": int(len(xf))}
    print(f"JOINT KS-MIN: xmin={jbest['xmin']} xmax={jbest['xmax']} "
          f"tau={jbest['tau']:.3f} KS={jbest['ks']:.4f} "
          f"n_fit={jbest['n_fit']} exact="
          f"{exact_alpha_target(jbest['xmin'], jbest['xmax']):.3f}",
          flush=True)
    # our full fit on sample durations (what the test sees)
    fd = op.fit_powerlaw_ours(T, seed=12345)
    print(f"OUR full duration fit: alpha={fd['tau']:.3f} "
          f"[{fd['xmin']},{fd['xmax']}] KS={fd['ks']:.4f} p={fd['p']:.3f} "
          f"se={fd['tau_se']:.4f}", flush=True)
    # sizes too, for completeness
    fs = op.fit_powerlaw_ours(S, seed=12345)
    print(f"OUR full size fit: tau={fs['tau']:.3f} "
          f"[{fs['xmin']},{fs['xmax']}] KS={fs['ks']:.4f} p={fs['p']:.3f}",
          flush=True)
    return {"ks_table": table, "ks_min_fixed": best, "joint_best": jbest,
            "our_alpha": fd, "our_tau": fs}


if __name__ == "__main__":
    t0 = time.time()
    a = diag_a()
    uni = diag_a_uniform()
    b = diag_b()
    out = {"diag_a": a, "uniformity": uni, "diag_b": b,
           "seconds": time.time() - t0}
    with open(os.path.join(BASE, "our_pipeline_control",
                           "diag_ab.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print(f"TOTAL {time.time()-t0:.0f}s; wrote our_pipeline_control/diag_ab.json",
          flush=True)
