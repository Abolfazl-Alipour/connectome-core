"""Build the pristine-branching figures from pristine_branching_plotdata.npz.

Figure 1 (pristine_branching.png): 2x2 Beggs-style panels for the pure
branching process (no network) at sigma=1.0, seed 12345:
  (a) size PDF, log-log, empirical points + fitted power-law line
  (b) duration PDF, log-log, empirical points + fitted power-law line
  (c) shape collapse (rescaled mean profiles, inset: raw profiles)
  (d) exponent relation: measured vs implied gamma, textbook gamma=2.0
Figure 2 (pristine_branching_contrast.png): size PDFs at sigma=0.9/1.0/1.1.
All fitted numbers come from the saved npz (repo pipeline fits).
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
NPZ_PATH = os.path.join(OUTDIR, "pristine_branching_plotdata.npz")
FIG1 = os.path.join(OUTDIR, "pristine_branching.png")
FIG2 = os.path.join(OUTDIR, "pristine_branching_contrast.png")

plt.rcParams.update({
    "font.size": 13, "axes.labelsize": 14, "axes.titlesize": 15,
    "xtick.labelsize": 12, "ytick.labelsize": 12,
    "legend.fontsize": 12, "figure.titlesize": 17,
})

D = np.load(NPZ_PATH)


def key(sigma, seed, name):
    return f"s{sigma}_seed{seed}_{name}"


def get1(sigma, seed, name):
    v = D[key(sigma, seed, name)]
    return float(v[0]) if len(v) else float("nan")


def logbinned_pdf(x, nbins=22):
    """Log-spaced binned density. Returns (centers, density, counts)."""
    x = np.asarray(x, dtype=float)
    xmax = x.max()
    edges = np.exp(np.linspace(np.log(1.0), np.log(xmax * 1.05), nbins + 1))
    counts, edges = np.histogram(x, bins=edges)
    widths = np.diff(edges)
    centers = np.sqrt(edges[:-1] * edges[1:])
    density = counts / (len(x) * widths)
    m = counts > 0
    return centers[m], density[m], counts[m]


def fitted_line(kmin, kmax, tau, n_fit, n_total):
    """Discrete truncated power-law density line over [kmin, kmax]."""
    ks = np.arange(kmin, kmax + 1, dtype=float)
    Z = np.sum(ks ** (-tau))
    f = n_fit / n_total
    kk = np.exp(np.linspace(np.log(kmin), np.log(kmax), 200))
    yy = f * kk ** (-tau) / Z
    return kk, yy


def panel_pdf(ax, x, tau, xmin, xmax, n_fit, title, xlabel, color,
              textbook_slope, label, extra=""):
    centers, density, _ = logbinned_pdf(x)
    ax.scatter(centers, density, s=28, color=color, zorder=3, label="data")
    kk, yy = fitted_line(xmin, xmax, tau, n_fit, len(x))
    ax.plot(kk, yy, color="black", lw=2, zorder=4,
            label=f"fit: slope -{tau:.3f}")
    # textbook reference slope (same normalisation at the fit midpoint)
    kmid = np.sqrt(xmin * xmax)
    ymid = np.interp(kmid, kk, yy)
    kt = np.array([xmin, xmax], dtype=float)
    yt = ymid * (kt / kmid) ** (-textbook_slope)
    ax.plot(kt, yt, color="grey", lw=1.5, ls="--", zorder=2,
            label=f"textbook slope -{textbook_slope:.1f}")
    ax.axvline(xmin, color="grey", lw=1, ls=":")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(xlabel); ax.set_ylabel("probability density")
    ax.set_title(title)
    ax.legend(frameon=False, loc="lower left")
    ax.text(0.98, 0.96,
            f"$\\tau$ = {tau:.3f}\n$x_{{min}}$={xmin}, $x_{{max}}$={xmax}\n"
            f"n = {len(x)}{extra}",
            transform=ax.transAxes, ha="right", va="top", fontsize=12)


def main():
    sigma, seed = 1.0, 12345
    S = D[key(sigma, seed, "S")]
    T = D[key(sigma, seed, "T")]
    tau = get1(sigma, seed, "tau"); txmin = int(get1(sigma, seed, "tau_xmin"))
    txmax = int(get1(sigma, seed, "tau_xmax"))
    alpha = get1(sigma, seed, "alpha")
    axmin = int(get1(sigma, seed, "alpha_xmin"))
    axmax = int(get1(sigma, seed, "alpha_xmax"))
    greg = get1(sigma, seed, "gamma_reg")
    gcol = get1(sigma, seed, "gamma_collapse")
    gpipe = get1(sigma, seed, "gamma_collapse_pipeline")
    gimp = get1(sigma, seed, "gamma_implied")
    n_fit_s = int((S >= txmin).sum())
    n_fit_t = int((T >= axmin).sum())
    P = D[key(sigma, seed, "P")]
    P_T = D[key(sigma, seed, "P_T")]
    P_durs = D[key(sigma, seed, "P_durs")]
    cerr = D[key(sigma, seed, "collapse_error")]
    # SEs from the CSV (recomputed here from the stored fit is not possible,
    # so read them from the results CSV)
    import csv
    se = {}
    with open(os.path.join(OUTDIR, "pristine_branching_results.csv")) as fh:
        for row in csv.DictReader(fh):
            if float(row["sigma"]) == 1.0 and int(row["seed"]) == 12345:
                for c in ("tau_se", "alpha_se", "gamma_reg_se",
                          "gamma_collapse_se", "gamma_implied_se"):
                    se[c] = float(row[c]) if row[c] else float("nan")
    res_reg = 100 * abs(gimp - greg) / greg
    res_col = 100 * abs(gimp - gcol) / gcol

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle("Pure branching process (no network), $\\sigma$ = 1.0, "
                 "seed 12345\n"
                 "n = 128 units, T = 900,000 ms, $\\lambda$ = 0.0033/ms, "
                 f"{len(S)} avalanches",
                 y=0.995)
    panel_pdf(axes[0, 0], S, tau, txmin, txmax, n_fit_s,
              "(a) Avalanche size distribution", "avalanche size (events)",
              "#1f77b4", 1.5, "size", extra=f"\nmean size = {S.mean():.1f}")
    panel_pdf(axes[0, 1], T, alpha, axmin, axmax, n_fit_t,
              "(b) Avalanche duration distribution",
              "avalanche duration (ms)", "#d62728", 2.0, "duration",
              extra=f"\nmean duration = {T.mean():.1f} ms")

    # (c) shape collapse
    ax = axes[1, 0]
    grid = np.linspace(0, 1, 50)
    cmap = plt.cm.viridis
    cols = cmap(np.linspace(0.05, 0.95, len(P_durs)))
    for i, d in enumerate(P_durs):
        y = P[i] * (P_T[i] ** (1.0 - gcol))
        ax.plot(grid, y, color=cols[i], lw=1.6,
                label=f"T={int(d)}" if i % 2 == 0 else None)
    ax.set_xlabel("rescaled time  t / T")
    ax.set_ylabel("rescaled activity  s(t) / T$^{\\gamma-1}$")
    ax.set_title(f"(c) Shape collapse, $\\gamma_{{collapse}}$ = {gcol:.2f}\n"
                 f"collapse error = {cerr[0]:.4f}")
    ax.legend(frameon=False, fontsize=10, ncol=2, loc="upper right")
    # inset: raw (uncollapsed) mean profiles fan out by duration
    ins = ax.inset_axes([0.08, 0.55, 0.38, 0.38])
    for i, d in enumerate(P_durs):
        ins.plot(grid, P[i], color=cols[i], lw=1.2)
    ins.set_title("raw profiles (no rescaling)", fontsize=10)
    ins.set_xticks([]); ins.set_yticks([])

    # (d) exponent relation
    ax = axes[1, 1]
    names = ["$\\gamma_{reg}$\n(regression)",
             "$\\gamma_{collapse}$\n(our pipeline)",
             "$\\gamma_{collapse}$\n(pipeline.py)",
             "$\\gamma_{implied}$\n$(\\alpha-1)/(\\tau-1)$"]
    vals = [greg, gcol, gpipe, gimp]
    errs = [se["gamma_reg_se"], se["gamma_collapse_se"], 0.0,
            se["gamma_implied_se"]]
    xpos = np.arange(len(vals))
    ax.errorbar(xpos, vals, yerr=errs, fmt="o", ms=9, capsize=5,
                color="black", zorder=3)
    ax.axhline(2.0, color="grey", lw=1.5, ls="--", label="textbook $\\gamma$=2.0")
    ax.set_xticks(xpos); ax.set_xticklabels(names, fontsize=11)
    ax.set_ylabel("$\\gamma$ = 1/$\\sigma\\nu z$")
    ax.set_ylim(1.2, 2.2)
    ax.set_title("(d) Exponent relation\n"
                 f"residual implied vs reg = {res_reg:.1f}%, "
                 f"vs collapse = {res_col:.1f}%")
    ax.legend(frameon=False, loc="lower left")
    for x, v in zip(xpos, vals):
        ax.text(x, v + 0.07, f"{v:.3f}", ha="center", fontsize=12)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG1, dpi=200)
    print("wrote", FIG1, os.path.getsize(FIG1), "bytes")

    # ---- Figure 2: contrast sigma = 0.9 / 1.0 / 1.1 ----
    fig2, ax2 = plt.subplots(1, 1, figsize=(10, 7))
    colors = {0.9: "#1f77b4", 1.0: "black", 1.1: "#d62728"}
    for sg in (0.9, 1.0, 1.1):
        Sx = D[key(sg, 12345, "S")]
        centers, density, _ = logbinned_pdf(Sx)
        ax2.scatter(centers, density, s=26, color=colors[sg], zorder=3,
                    label=f"$\\sigma$={sg}: mean size {Sx.mean():.1f}, "
                          f"n={len(Sx)}")
        t_x = get1(sg, 12345, "tau")
        if np.isfinite(t_x):
            xmin_x = int(get1(sg, 12345, "tau_xmin"))
            xmax_x = int(get1(sg, 12345, "tau_xmax"))
            nfx = int((Sx >= xmin_x).sum())
            kk, yy = fitted_line(xmin_x, xmax_x, t_x, nfx, len(Sx))
            ax2.plot(kk, yy, color=colors[sg], lw=1.8,
                     ls="-" if sg == 1.0 else "--",
                     label=f"$\\sigma$={sg} fit $\\tau$={t_x:.3f}")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlabel("avalanche size (events)")
    ax2.set_ylabel("probability density")
    ax2.set_title("Pure branching process (no network), seed 12345\n"
                  "only $\\sigma$=1.0 is a straight power law: "
                  "$\\sigma$=0.9 cuts off, $\\sigma$=1.1 piles up at large sizes")
    ax2.legend(frameon=False, loc="lower left", fontsize=11)
    fig2.tight_layout()
    fig2.savefig(FIG2, dpi=200)
    print("wrote", FIG2, os.path.getsize(FIG2), "bytes")


if __name__ == "__main__":
    main()
