#!/usr/bin/env python3
"""Lattice FSS + Marshall collapse for the Ising battery.

Method reference: scripts/ncc.py avshapecollapse (Marshall, Timme et al.
2016) and REPORT.md section 13. The Marshall procedure is the template:
rescale by the fitted exponent, interpolate onto a common 1000-point
grid, collapse error = mean variance / span^2 with span from the
RESCALED curves (scale-invariant). A lattice search of the scaling
exponent is run as a DIAGNOSTIC only; the verdict uses the collapse at
the FITTED exponents (the exponents come from the fits; the collapse
is the check on them).

FSS (lattices, standard Ising units T_std = T_norm*4/N,
chi_std = (N^2/4)*chi_code, Tc_inf = 2.269185 exact):
  - Tc shift: Tc_std(L) - Tc_inf = a * L^(-1/nu).
  - chi_max: chi_std_max ~ L^(gamma/nu); nu = gamma / (gamma/nu).
  - Collapse: chi_std * L^(-gamma/nu) vs t*L^(1/nu);
    |M| * L^(beta/nu) vs t*L^(1/nu), t = (T-Tc_inf)/Tc_inf.
Figures use distinct colours/markers per size (visual standard:
Marshall's figure, a clean master curve). The visual verdict is
judged by eye after the figures are made; the script prints the
numerical error only.

Usage (on the VM, from the ising_control dir):
  python3 collapse_ising.py [--fine-dir DIR]
Writes ising_fss.json, ising_collapse_chi.png, ising_collapse_M.png,
ising_exponent_fits.png.
"""
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
N_POINTS = 1000
TC_INF_STD = 2.0 / np.log(1.0 + np.sqrt(2.0))  # 2.269185, Onsager exact

LATTICES = {"lattice13": 13, "lattice32": 32, "lattice64": 64}
COLORS = {"lattice13": "#1f77b4", "lattice32": "#d62728", "lattice64": "#2ca02c"}
MARKERS = {"lattice13": "o", "lattice32": "s", "lattice64": "^"}


def load_agg(name, fine_dir):
    return pd.read_csv(os.path.join(fine_dir, name + ".fine.agg.csv"))


def to_std(g, N):
    """Convert the aggregated fine data to standard Ising units."""
    out = g.copy()
    out["T_std"] = out["T"] * 4.0 / N
    out["chi_std"] = out["chi"] * (N ** 2 / 4.0)
    out["chi_std_sem"] = out["chi_sem"] * (N ** 2 / 4.0)
    return out


def marshall_collapse_error(xs, ys):
    """Marshall error: interpolate onto a common 1000-pt grid, error =
    mean variance / span^2, span from the RESCALED curves."""
    lo = max(float(np.min(x)) for x in xs)
    hi = min(float(np.max(x)) for x in xs)
    if hi <= lo:
        return np.nan, None, None
    u = np.linspace(lo, hi, N_POINTS)
    Y = np.array([np.interp(u, x, y) for x, y in zip(xs, ys)])
    span = float(Y.max() - Y.min())
    if span <= 0 or not np.isfinite(span):
        return np.nan, u, Y
    return float(np.mean(np.var(Y, axis=0)) / span ** 2), u, Y


def collapse_curves(data, exponent_ratio, inv_nu, which):
    """Build the rescaled (x, y) curves for one observable.

    data: {name: std-unit agg DataFrame}. which='chi' or 'M'.
    Returns (xs, ys) lists.
    """
    xs, ys = [], []
    for name, L in LATTICES.items():
        g = data[name]
        t = (g["T_std"].values - TC_INF_STD) / TC_INF_STD
        x = t * L ** inv_nu
        if which == "chi":
            y = g["chi_std"].values * L ** (-exponent_ratio)
        else:
            y = g["M"].values * L ** (exponent_ratio)  # exponent_ratio=beta/nu
        order = np.argsort(x)
        xs.append(x[order])
        ys.append(y[order])
    return xs, ys


def lattice_search(data, which, ratio_grid, inv_nu_grid):
    """Diagnostic: lattice-search (ratio, 1/nu) minimising Marshall error."""
    best = (np.inf, None, None)
    for ratio in ratio_grid:
        for inv_nu in inv_nu_grid:
            xs, ys = collapse_curves(data, ratio, inv_nu, which)
            err, _, _ = marshall_collapse_error(xs, ys)
            if np.isfinite(err) and err < best[0]:
                best = (err, ratio, inv_nu)
    return best  # (error, ratio, 1/nu)


def main():
    fine_dir = HERE
    exp = pd.read_csv(os.path.join(HERE, "ising_exponents.csv"))
    exp = exp.set_index("network")
    # --- load lattices in standard units
    data = {}
    N_of = {}
    for name, L in LATTICES.items():
        g = load_agg(name, fine_dir)
        N = int(exp.loc[name, "N"])
        N_of[name] = N
        data[name] = to_std(g, N)
    # --- FSS 1: Tc shift (refined Tc, standard units)
    tc_std = {}
    for name, L in LATTICES.items():
        tc_std[L] = float(exp.loc[name, "Tc_fine"]) * 4.0 / N_of[name]
    print("Tc_std(L):", {L: round(v, 4) for L, v in sorted(tc_std.items())},
          " exact Tc_inf =", round(TC_INF_STD, 4))
    shifts = {L: v - TC_INF_STD for L, v in tc_std.items()}
    print("shifts:", {L: round(v, 4) for L, v in sorted(shifts.items())})
    nu_shift = np.nan
    if all(s < 0 for s in shifts.values()) or all(s > 0 for s in shifts.values()):
        Ls = np.array(sorted(shifts), dtype=float)
        ss = np.array([abs(shifts[L]) for L in sorted(shifts)])
        # log|shift| = log|a| - (1/nu) log L
        A = np.vstack([np.ones_like(Ls), -np.log(Ls)]).T
        coef, *_ = np.linalg.lstsq(A, np.log(ss), rcond=None)
        nu_shift = 1.0 / coef[1] if coef[1] > 0 else np.nan
        print(f"Tc-shift fit: 1/nu = {coef[1]:.3f} -> nu = {nu_shift:.3f}")
    else:
        print("Tc-shift fit: NOT measurable (shifts change sign / within Tc "
              "uncertainty); nu from Tc shift is not reported.")
    # --- FSS 2: chi_max ~ L^(gamma/nu)
    chi_max = {}
    for name, L in LATTICES.items():
        chi_max[L] = float(data[name]["chi_std"].max())
    Ls = np.array(sorted(chi_max), dtype=float)
    cm = np.array([chi_max[L] for L in sorted(chi_max)])
    slope, intercept = np.polyfit(np.log(Ls), np.log(cm), 1)
    gamma_nu = float(slope)
    print(f"chi_max FSS: slope gamma/nu = {gamma_nu:.3f} "
          f"(chi_max: { {L: round(chi_max[L], 4) for L in sorted(chi_max)} })")
    # gamma: use the measured gamma_above, averaged over lattices
    # (weighted by 1/se^2), as the reference for nu.
    gam = exp.loc[list(LATTICES.keys()), "gamma_above"]
    gam_se = exp.loc[list(LATTICES.keys()), "gamma_above_se"]
    w = 1.0 / np.maximum(gam_se.values, 1e-6) ** 2
    gamma_ref = float(np.average(gam.values, weights=w))
    nu_chimax = gamma_ref / gamma_nu if gamma_nu > 0 else np.nan
    print(f"gamma (lattice mean, above Tc) = {gamma_ref:.3f} -> "
          f"nu from chi_max = {nu_chimax:.3f}")
    # beta reference (lattice mean).
    bet = exp.loc[list(LATTICES.keys()), "beta"]
    bet_se = exp.loc[list(LATTICES.keys()), "beta_se"]
    wb = 1.0 / np.maximum(bet_se.values, 1e-6) ** 2
    beta_ref = float(np.average(bet.values, weights=wb))
    print(f"beta (lattice mean) = {beta_ref:.3f}")
    inv_nu_fit = 1.0 / nu_chimax if np.isfinite(nu_chimax) and nu_chimax > 0 else np.nan
    # --- Marshall collapse at FITTED exponents (the check)
    results = {"Tc_std": {str(L): tc_std[L] for L in tc_std},
               "Tc_shift": {str(L): shifts[L] for L in shifts},
               "nu_Tc_shift": (None if not np.isfinite(nu_shift) else float(nu_shift)),
               "gamma_nu_chimax": gamma_nu, "gamma_ref": gamma_ref,
               "nu_chimax": (None if not np.isfinite(nu_chimax) else float(nu_chimax)),
               "beta_ref": beta_ref}
    for which, ratio in [("chi", gamma_nu), ("M", beta_ref / nu_chimax)]:
        if not np.isfinite(ratio) or not np.isfinite(inv_nu_fit):
            print(f"{which} collapse: SKIPPED (nu not finite)")
            results[f"collapse_{which}"] = None
            continue
        xs, ys = collapse_curves(data, ratio, inv_nu_fit, which)
        err, u, Y = marshall_collapse_error(xs, ys)
        print(f"{which} collapse at fitted exponents "
              f"(ratio={ratio:.3f}, 1/nu={inv_nu_fit:.3f}): "
              f"Marshall error = {err:.5f}")
        results[f"collapse_{which}"] = {"ratio_fitted": float(ratio),
                                        "inv_nu_fitted": float(inv_nu_fit),
                                        "marshall_error": float(err)}
        # Diagnostic lattice search.
        if which == "chi":
            rg = np.arange(1.0, 2.51, 0.05)
        else:
            rg = np.arange(0.02, 0.51, 0.02)
        ng = np.arange(0.5, 1.51, 0.05)
        berr, bratio, binv = lattice_search(data, which, rg, ng)
        print(f"  diagnostic lattice search: best error={berr:.5f} at "
              f"ratio={bratio:.3f}, 1/nu={binv:.3f}")
        results[f"collapse_{which}"]["diagnostic_best"] = {
            "error": float(berr), "ratio": float(bratio), "inv_nu": float(binv)}
    with open(os.path.join(HERE, "ising_fss.json"), "w") as fh:
        json.dump(results, fh, indent=2)
    print("wrote ising_fss.json")
    # --- Figures
    # Collapse figures (Marshall style: all sizes, distinct colour/marker).
    for which, ratio, title, ylabel in [
            ("chi", gamma_nu, "Susceptibility collapse (lattices)",
             r"$\chi \, L^{-\gamma/\nu}$"),
            ("M", beta_ref / nu_chimax, "Magnetisation collapse (lattices)",
             r"$|M| \, L^{\beta/\nu}$")]:
        if not np.isfinite(ratio) or not np.isfinite(inv_nu_fit):
            continue
        xs, ys = collapse_curves(data, ratio, inv_nu_fit, which)
        fig, ax = plt.subplots(figsize=(7.5, 5.5))
        for (name, L), x, y in zip(LATTICES.items(), xs, ys):
            ax.plot(x, y, color=COLORS[name], marker=MARKERS[name],
                    markersize=6, linestyle="-", linewidth=1.2,
                    label=f"L={L} (N={L * L})", markerfacecolor="none",
                    markeredgewidth=1.2)
        ax.set_xlabel(r"$(T-T_c)\,L^{1/\nu} / T_c$", fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(f"{title}\n"
                     f"ratio={ratio:.3f}, 1/nu={inv_nu_fit:.3f}, "
                     f"Marshall error={results[f'collapse_{which}']['marshall_error']:.5f}",
                     fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fn = os.path.join(HERE, f"ising_collapse_{which}.png")
        fig.savefig(fn, dpi=150)
        plt.close(fig)
        print(f"wrote {fn}")
    # Exponent-fit figures (log-log, lattices). Reference slopes are
    # drawn through the L=32 data point at |t|=0.10 (interpolated);
    # only the SLOPE is the comparison (amplitude is not).
    g32 = data["lattice32"]
    Tc32 = float(exp.loc["lattice32", "Tc_fine"])
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    # |M| vs |t| below Tc
    ax = axes[0]
    for name, L in LATTICES.items():
        g = data[name]
        Tc = float(exp.loc[name, "Tc_fine"])
        t = (Tc - g["T"].values) / Tc
        sel = (t > 0.02) & (t < 0.35)
        ax.errorbar(t[sel], g["M"].values[sel], yerr=g["M_sem"].values[sel],
                    color=COLORS[name], marker=MARKERS[name], markersize=6,
                    linestyle="none", label=f"L={L}", markerfacecolor="none",
                    markeredgewidth=1.2, capsize=2)
    # Reference slopes (amplitude from the L=32 point at |t|=0.10).
    tt = np.logspace(np.log10(0.02), np.log10(0.30), 50)
    t32m = (Tc32 - g32["T"].values) / Tc32
    sel32m = (t32m > 0.02) & (t32m < 0.35)
    amp32m = float(np.interp(0.10, t32m[sel32m], g32["M"].values[sel32m]))
    ax.plot(tt, amp32m * (tt / 0.10) ** beta_ref, "k--", linewidth=1.2,
            label=f"fit beta={beta_ref:.3f} (mean)")
    ax.plot(tt, amp32m * (tt / 0.10) ** 0.125, "k:", linewidth=1.2,
            label="exact beta=1/8")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$(T_c-T)/T_c$", fontsize=12)
    ax.set_ylabel(r"$|M|$", fontsize=12)
    ax.set_title("Magnetisation below Tc", fontsize=11)
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)
    # chi vs |t| above Tc, in STANDARD units so the three lattices share
    # one scale (chi_code is not comparable across sizes: it scales as
    # 1/N^2 times the per-spin susceptibility).
    ax = axes[1]
    for name, L in LATTICES.items():
        g = data[name]
        Tc = float(exp.loc[name, "Tc_fine"])
        t = (g["T"].values - Tc) / Tc
        sel = (t > 0.02) & (t < 0.35)
        ax.errorbar(t[sel], g["chi_std"].values[sel],
                    yerr=g["chi_std_sem"].values[sel],
                    color=COLORS[name], marker=MARKERS[name], markersize=6,
                    linestyle="none", label=f"L={L}", markerfacecolor="none",
                    markeredgewidth=1.2, capsize=2)
    # Reference slopes are drawn through the L=32 data point at t=0.10
    # (interpolated); only the SLOPE is the comparison (amplitude is not).
    g32 = data["lattice32"]
    Tc32 = float(exp.loc["lattice32", "Tc_fine"])
    t32 = (g32["T"].values - Tc32) / Tc32
    sel32 = t32 > 0.02
    amp32 = float(np.interp(0.10, t32[sel32], g32["chi_std"].values[sel32]))
    ax.plot(tt, amp32 * (tt / 0.10) ** (-gamma_ref), "k--", linewidth=1.2,
            label=f"fit gamma={gamma_ref:.3f} (mean)")
    ax.plot(tt, amp32 * (tt / 0.10) ** (-1.75), "k:", linewidth=1.2,
            label="exact gamma=7/4")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$(T-T_c)/T_c$", fontsize=12)
    ax.set_ylabel(r"$\chi$ (per-spin, std units)", fontsize=12)
    ax.set_title("Susceptibility above Tc", fontsize=11)
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fn = os.path.join(HERE, "ising_exponent_fits.png")
    fig.savefig(fn, dpi=150)
    plt.close(fig)
    print(f"wrote {fn}")


if __name__ == "__main__":
    main()
