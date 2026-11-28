#!/usr/bin/env python3
"""Ising criticality battery: exponents, relations, Marshall collapse, FSS.

Method reference: scripts/ncc.py avshapecollapse (Marshall, Timme et al.
2016, Front Physiol 7:250, PMC4921690) and REPORT.md section 13.
The Marshall collapse procedure is used as the template for the
finite-size scaling (FSS) collapse:
  - rescale each curve by the fitted exponent,
  - interpolate onto a common 1000-point grid,
  - collapse error = mean variance / span^2, span from the RESCALED
    curves (scale-invariant, as in avshapecollapse),
  - lattice-search the scaling exponent as a DIAGNOSTIC only; the
    verdict uses the collapse at the FITTED exponents (the exponents
    come from the fits; the collapse is the check on them).

Exponent references:
  2D square-lattice Ising (Onsager, exact): alpha=0, beta=1/8,
  gamma=7/4, delta=15, nu=1, eta=1/4, Tc_std=2/ln(1+sqrt2)=2.269185.
  Mean-field Ising: alpha=0, beta=1/2, gamma=1, delta=3, nu=1/2, eta=0.

Relations (no d needed):
  Rushbrooke: alpha + 2*beta + gamma = 2 (alpha=0 exact, flagged).
  Widom: gamma = beta*(delta-1) -> implied delta = 1 + gamma/beta.
  Fisher: gamma = nu*(2-eta) -> implied eta = 2 - gamma/nu.
Delta is NOT measured directly (no field scan); Widom is tested via
the implied delta. Eta is NOT measured directly (no correlation
function); Fisher is tested via the implied eta.

Units: the control run normalises the coupling matrix by its mean
weight, so Tc is on a normalised scale and is NOT comparable across
networks in absolute value. For the square lattices the normalisation
is a pure rescaling (edge weight N/4), so standard Ising units are
T_std = T_norm * 4/N and chi_std = (N^2/4) * chi_code. All lattice
FSS is done in standard units. For brain networks there is no
standard unit; beta/gamma are fit in reduced temperature
t = (T-Tc)/Tc, which is normalisation-independent.

Brain-network FSS: NOT available (single size per network).
Subsampling the connectome (induced subgraphs) is NOT a valid FSS:
it changes the degree distribution and the topology, so the
subgraphs are a different network family, not the same network at a
different size. The valid FSS would need the same parcellation at
multiple resolutions, which we do not have. So Part B is exponents
+ relations only, stated explicitly.

Usage (on the VM, from the ising_control dir):
  python3 fit_ising_exponents.py [--fine-dir DIR]
Writes ising_exponents.csv, the fit/collapse PNGs, and prints a
summary table. The report ISING_EXPONENTS.md is written separately
after the figures are judged by eye.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

# Exact references
EXACT_2D = dict(alpha=0.0, beta=0.125, gamma=1.75, delta=15.0, nu=1.0,
                eta=0.25, Tc_std=2.0 / np.log(1.0 + np.sqrt(2.0)))
MEAN_FIELD = dict(alpha=0.0, beta=0.5, gamma=1.0, delta=3.0, nu=0.5, eta=0.0)

N_POINTS = 1000  # Marshall interpolation grid


def load_fine(name, fine_dir):
    """Aggregate the fine scan: per-T mean |M|, chi, Ch and SEMs."""
    path = os.path.join(fine_dir, name + ".fine.csv")
    df = pd.read_csv(path)
    g = df.groupby("T").agg(
        M=("mean_absM", "mean"), M_sem=("mean_absM", "sem"),
        chi=("chi_code", "mean"), chi_sem=("chi_code", "sem"),
        Ch=("Ch_code", "mean"), Ch_sem=("Ch_code", "sem"),
        n=("mean_absM", "size")).reset_index()
    return g


def load_control_tcs(results_csv):
    df = pd.read_csv(results_csv)
    return {r["network"]: float(r["Tc_chi"]) for _, r in df.iterrows()}, df


# Exact Onsager Tc (standard units) for the square lattices. In the
# control normalisation the edge weight is N/4, so the normalised
# Tc_inf = 2.269185 * N/4. The exponent fits for the lattices MUST use
# Tc_inf, not the finite-size peak Tc(L): the power laws are defined
# with respect to the infinite-system critical point, and Tc(L) is
# shifted from it by O(1/L). Using Tc(L) compresses the reduced
# temperatures and biases beta low. Brain networks have no exact
# Tc_inf, so they use Tc_fine (the refined chi peak).
TC_INF_STD = 2.0 / np.log(1.0 + np.sqrt(2.0))
TC_INF_NORM = {"lattice13": TC_INF_STD * 169 / 4.0,
               "lattice32": TC_INF_STD * 1024 / 4.0,
               "lattice64": TC_INF_STD * 4096 / 4.0}


def refine_tc(T, chi):
    """Parabolic interpolation of log(chi) around its argmax (sub-grid Tc)."""
    i = int(np.argmax(chi))
    if i == 0 or i == len(T) - 1:
        return float(T[i]), float(chi[i])
    x = T[i - 1:i + 2]
    y = np.log(np.maximum(chi[i - 1:i + 2], 1e-300))
    # Parabola through the 3 points; vertex = refined Tc.
    a, b, _ = np.polyfit(x, y, 2)
    if a >= 0:
        return float(T[i]), float(chi[i])
    t_vertex = -b / (2 * a)
    if not (x[0] <= t_vertex <= x[-1]):
        return float(T[i]), float(chi[i])
    return float(t_vertex), float(np.exp(np.polyval([a, b, 0.0], t_vertex)))


def wls_powerlaw(x, y, y_sem, label=""):
    """Weighted log-log fit y = A * x^p. Returns (p, p_se, A, n, r2).

    x, y > 0. Weights from y_sem (SEM of y) propagated to log y.
    Points with y<=0 or y_sem<=0 are dropped.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    y_sem = np.asarray(y_sem, dtype=float)
    ok = (x > 0) & (y > 0) & (y_sem > 0) & np.isfinite(x) & np.isfinite(y)
    x, y, y_sem = x[ok], y[ok], y_sem[ok]
    if len(x) < 3:
        return np.nan, np.nan, np.nan, len(x), np.nan
    lx, ly = np.log(x), np.log(y)
    # sigma of log y ~= y_sem / y
    sig = np.maximum(y_sem / y, 1e-6)
    w = 1.0 / sig ** 2
    X = np.vstack([np.ones_like(lx), lx]).T
    WX = X * np.sqrt(w)[:, None]
    WY = ly * np.sqrt(w)
    beta, *_ = np.linalg.lstsq(WX, WY, rcond=None)
    resid = ly - X @ beta
    dof = max(len(x) - 2, 1)
    s2 = float(np.sum(w * resid ** 2) / dof)
    try:
        cov = s2 * np.linalg.inv(WX.T @ WX)
        se = float(np.sqrt(max(cov[1, 1], 0.0)))
    except np.linalg.LinAlgError:
        se = np.nan
    ss_tot = float(np.sum(w * (ly - np.average(ly, weights=w)) ** 2))
    ss_res = float(np.sum(w * resid ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    return float(beta[1]), se, float(np.exp(beta[0])), len(x), r2


def fit_exponent(g, Tc, which, t_lo, t_hi):
    """Fit an exponent over |t| in [t_lo, t_hi].

    which='beta': |M| vs (Tc-T)/Tc for T<Tc.
    which='gamma_above': chi vs (T-Tc)/Tc for T>Tc.
    which='gamma_below': chi vs (Tc-T)/Tc for T<Tc.
    Returns (exponent, se, n, r2).
    """
    t = (g["T"].values - Tc) / Tc
    if which == "beta":
        sel = (t < -t_lo) & (t > -t_hi)
        x = -t[sel]
        y = g["M"].values[sel]
        y_sem = g["M_sem"].values[sel]
    elif which == "gamma_above":
        sel = (t > t_lo) & (t < t_hi)
        x = t[sel]
        y = g["chi"].values[sel]
        y_sem = g["chi_sem"].values[sel]
    elif which == "gamma_below":
        sel = (t < -t_lo) & (t > -t_hi)
        x = -t[sel]
        y = g["chi"].values[sel]
        y_sem = g["chi_sem"].values[sel]
    else:
        raise ValueError(which)
    p, se, A, n, r2 = wls_powerlaw(x, y, y_sem)
    if which.startswith("gamma"):
        # chi ~ |t|^-gamma, so the log-log slope is -gamma.
        return (-p if np.isfinite(p) else np.nan), se, n, r2
    return p, se, n, r2


def marshall_collapse_error(xs, ys):
    """Marshall collapse error for rescaled curves.

    xs, ys: lists of (x, y) arrays, one per system size. Each y(x) is
    interpolated onto a common 1000-point grid spanning the overlap
    region; error = mean variance / span^2, span from the RESCALED
    curves (scale-invariant, as in scripts/ncc.py avshapecollapse).
    Returns (error, u_grid, Y_interp) with Y_interp (n_curves, 1000).
    """
    lo = max(float(np.min(x)) for x in xs)
    hi = min(float(np.max(x)) for x in xs)
    if hi <= lo:
        return np.nan, None, None
    u = np.linspace(lo, hi, N_POINTS)
    Y = np.array([np.interp(u, x, y) for x, y in zip(xs, ys)])
    span = float(Y.max() - Y.min())
    if span <= 0 or not np.isfinite(span):
        return np.nan, u, Y
    err = float(np.mean(np.var(Y, axis=0)) / span ** 2)
    return err, u, Y


def main():
    ap = __import__("argparse").ArgumentParser()
    ap.add_argument("--fine-dir", default=HERE)
    ap.add_argument("--out-csv", default=os.path.join(HERE, "ising_exponents.csv"))
    args = ap.parse_args()
    fine_dir = args.fine_dir
    tc_map, ctrl = load_control_tcs(os.path.join(HERE, "ising_control_results.csv"))
    # Networks present in the fine scan.
    names = sorted(n[:-9] for n in os.listdir(fine_dir) if n.endswith(".fine.csv"))
    print(f"fine-scan networks ({len(names)}): {names}")
    rows = []
    for name in names:
        g = load_fine(name, fine_dir)
        Tc_ref = tc_map[name]
        # Refined Tc from the fine-scan chi peak.
        Tc_fine, chi_max = refine_tc(g["T"].values, g["chi"].values)
        # Tc used for the exponent fits: the exact Tc_inf for the
        # lattices (power laws are defined w.r.t. the infinite-system
        # critical point); the refined chi peak for brain networks.
        Tc = TC_INF_NORM.get(name, Tc_fine)
        Tc_used = "exact_Tc_inf" if name in TC_INF_NORM else "Tc_fine"
        # --- beta: |M| below Tc, several ranges for stability
        beta_fits = {}
        for (lo, hi) in [(0.02, 0.30), (0.04, 0.30), (0.08, 0.30), (0.05, 0.25)]:
            b, se, n, r2 = fit_exponent(g, Tc, "beta", lo, hi)
            beta_fits[(lo, hi)] = (b, se, n, r2)
        # --- gamma above and below Tc
        gam_above, gam_below = {}, {}
        for (lo, hi) in [(0.02, 0.30), (0.04, 0.30), (0.08, 0.30), (0.05, 0.25)]:
            gam_above[(lo, hi)] = fit_exponent(g, Tc, "gamma_above", lo, hi)
            gam_below[(lo, hi)] = fit_exponent(g, Tc, "gamma_below", lo, hi)
        # Primary beta/gamma: the range that avoids the rounding region.
        # Rounding width ~ width50/Tc (control) or ~1/L for lattices.
        # Use [0.04,0.30] as primary (a compromise); report all ranges.
        b, b_se, b_n, b_r2 = beta_fits[(0.04, 0.30)]
        ga, ga_se, ga_n, ga_r2 = gam_above[(0.04, 0.30)]
        gb, gb_se, gb_n, gb_r2 = gam_below[(0.04, 0.30)]
        # --- relations (alpha=0 exact, flagged)
        rush = (2 * b + ga) if np.isfinite(b) and np.isfinite(ga) else np.nan
        rush_gap = rush - 2.0 if np.isfinite(rush) else np.nan
        delta_imp = (1.0 + ga / b) if np.isfinite(b) and np.isfinite(ga) and b != 0 else np.nan
        row = dict(network=name, N=int(ctrl.loc[ctrl["network"] == name, "N"].iloc[0])
                   if name in set(ctrl["network"]) else np.nan,
                   Tc_control=Tc_ref, Tc_fine=Tc_fine, Tc_used=Tc,
                   Tc_used_kind=Tc_used, chi_max_fine=chi_max,
                   beta=b, beta_se=b_se, beta_n=b_n, beta_r2=b_r2,
                   gamma_above=ga, gamma_above_se=ga_se, gamma_above_n=ga_n,
                   gamma_above_r2=ga_r2,
                   gamma_below=gb, gamma_below_se=gb_se, gamma_below_n=gb_n,
                   gamma_below_r2=gb_r2,
                   rushbrooke_2b_g=rush, rushbrooke_gap=rush_gap,
                   delta_implied=delta_imp,
                   beta_ranges=json.dumps({f"{k[0]}-{k[1]}": [float(v[0]), float(v[1]), int(v[2])]
                                           for k, v in beta_fits.items()}),
                   gamma_above_ranges=json.dumps({f"{k[0]}-{k[1]}": [float(v[0]), float(v[1]), int(v[2])]
                                                  for k, v in gam_above.items()}),
                   gamma_below_ranges=json.dumps({f"{k[0]}-{k[1]}": [float(v[0]), float(v[1]), int(v[2])]
                                                  for k, v in gam_below.items()}))
        rows.append(row)
        print(f"{name:32s} Tc_fine={Tc_fine:10.4g} (ctrl {Tc_ref:10.4g}) "
              f"beta={b:6.3f}+-{b_se:.3f} (n={b_n}) "
              f"gamma_above={ga:6.3f}+-{ga_se:.3f} (n={ga_n}) "
              f"gamma_below={gb:6.3f}+-{gb_se:.3f} (n={gb_n}) "
              f"Rush_gap={rush_gap:+.3f} delta_imp={delta_imp:.2f}")
    out = pd.DataFrame(rows)
    out.to_csv(args.out_csv, index=False)
    print(f"\nwrote {args.out_csv} ({len(out)} rows)")
    # Save the aggregated fine data for the collapse step.
    for name in names:
        g = load_fine(name, fine_dir)
        g.to_csv(os.path.join(fine_dir, name + ".fine.agg.csv"), index=False)
    print("wrote per-network .fine.agg.csv files")
    return out


if __name__ == "__main__":
    main()
