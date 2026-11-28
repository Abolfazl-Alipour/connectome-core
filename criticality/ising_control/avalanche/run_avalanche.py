#!/usr/bin/env python3
"""run_avalanche.py -- run the Ising avalanche driver and fit the results.

Usage:
    python3 run_avalanche.py --network lattice32 --Tc 580.673823 [--seed 20261128]
                             [--n-cascades 1000] [--decorr-sweeps 200]
                             [--csr PATH] [--out-dir DIR]

The driver (ising_avalanche.c, compiled on first use) equilibrates the Ising
model at T=Tc on the normalized coupling, then runs three avalanche methods:
  A: T=0 relaxation cascade after one forced spin flip (primary).
  B: finite-T excess cascade above the equilibrium flip-rate baseline
     (diagnostic; expected to be degenerate).
  C: geometric clusters of equal-sign spins in equilibrium snapshots.
Fits use the shared pipeline (scripts/our_pipeline.py: fit_powerlaw_ours,
gamma_regression, gamma_collapse) and the NCC toolbox (scripts/ncc.py:
avgshapes, avshapecollapse). Nothing is reimplemented here.

Outputs in --out-dir (default: this directory):
  <network>_cascades.csv, <network>_clusters.csv, <network>_shapes.txt,
  <network>_shapes.npz, <network>_meta.json, <network>_fits.json,
  <network>_methodA.png, <network>_methodC.png
  (<network>_methodB.png only if Method B is non-degenerate.)

Definitions (see ising_avalanche.c header for the full statement):
  - size (A) = total flip events incl. the forced flip; duration (A) =
    number of sweeps with >= 1 flip + 1 for the forced-flip sweep.
  - size (B) = sum of (f_t - b) over the cascade, b = baseline flips/sweep;
    raw_size (B) = sum of f_t. duration (B) = sweeps incl. the terminating
    sweep where f_t <= b.
  - tau = size exponent, alpha = duration exponent, gamma_reg = slope of
    log mean size vs log duration, gamma_collapse = shape-collapse exponent,
    gamma_implied = (alpha-1)/(tau-1), relation residual =
    |gamma_reg - gamma_implied| / gamma_reg.
  - The branching parameter sigma (Beggs & Plenz 2003) is NOT estimated
    here: these are equilibrium Ising cascades, not driven branching
    processes, so a branching ratio has no meaning for Methods A-C.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# scripts/ lives two levels up from ising_control/avalanche/
SCRIPTS_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "scripts"))
sys.path.insert(0, SCRIPTS_DIR)
import our_pipeline  # noqa: E402
import ncc  # noqa: E402

C_SRC = os.path.join(HERE, "ising_avalanche.c")
C_EXE = os.path.join(HERE, "ising_avalanche")
FISHER_TAU = 187.0 / 91.0  # 2D Ising geometric-cluster Fisher exponent


def compile_driver():
    if (not os.path.exists(C_EXE)
            or os.path.getmtime(C_SRC) > os.path.getmtime(C_EXE)):
        subprocess.run(["gcc", "-O3", "-march=native", "-o", C_EXE, C_SRC, "-lm"],
                       check=True)
    return C_EXE


def load_shapes(path):
    """shapes.txt -> {method: list of np arrays (raw flips per sweep)}."""
    out = {"A": [], "B": []}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:
                continue
            out[parts[0]].append(np.array([int(v) for v in parts[2:]],
                                          dtype=np.int64))
    return out


def load_cascades(path):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    return rows


def fit_method_A(sizes, durations, profiles):
    """All Method A fits. sizes/durations: int arrays; profiles: list of arrays."""
    tau = our_pipeline.fit_powerlaw_ours(np.asarray(sizes, dtype=np.int64))
    alpha = our_pipeline.fit_powerlaw_ours(np.asarray(durations, dtype=np.int64))
    greg = our_pipeline.gamma_regression(np.asarray(sizes, dtype=float),
                                         np.asarray(durations, dtype=float))
    gcol = our_pipeline.gamma_collapse(np.asarray(sizes, dtype=float),
                                       np.asarray(durations, dtype=float),
                                       [np.asarray(p, dtype=float) for p in profiles])
    avg = ncc.avgshapes([np.asarray(p, dtype=float) for p in profiles],
                        np.asarray(durations, dtype=int))
    g_ncc, err_ncc, curv, u, mean_curve, _, _ = ncc.avshapecollapse(avg)
    out = {
        "tau_fit": tau, "alpha_fit": alpha,
        "gamma_regression": greg, "gamma_collapse": gcol,
        "ncc_g": None if not np.isfinite(g_ncc) else float(g_ncc),
        "ncc_error": None if not np.isfinite(err_ncc) else float(err_ncc),
        "ncc_curvature": None if not np.isfinite(curv) else float(curv),
        "ncc_n_durations": len(avg),
        "ncc_durations": sorted(int(t) for t in avg),
        "mean_size": float(np.mean(sizes)),
        "mean_size_ci": our_pipeline.mean_size_ci(np.asarray(sizes, dtype=float)),
        "max_size": int(np.max(sizes)),
        "frac_size_1": float(np.mean(np.asarray(sizes) == 1)),
        "mean_duration": float(np.mean(durations)),
        "max_duration": int(np.max(durations)),
    }
    if tau.get("estimable") and alpha.get("estimable"):
        t, a = tau["tau"], alpha["tau"]
        g_imp = (a - 1.0) / (t - 1.0) if t != 1.0 else float("nan")
        out["gamma_implied"] = float(g_imp)
        if greg.get("estimable") and np.isfinite(g_imp) and greg["slope"] != 0:
            out["relation_residual_pct"] = float(
                abs(greg["slope"] - g_imp) / abs(greg["slope"]) * 100.0)
    return out


def ccdf_plot_data(x):
    xs = np.sort(np.asarray(x, dtype=float))
    n = len(xs)
    return xs, 1.0 - np.arange(n) / n


def make_methodA_fig(network, fits, sizes, durations, profiles, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    fig.suptitle(f"{network} -- Method A (T=0 relaxation cascade)", fontsize=13)
    # (1) size CCDF + power-law fit
    ax = axes[0, 0]
    xs, cc = ccdf_plot_data(sizes)
    ax.loglog(xs, cc, ".", ms=3, label="data")
    tau = fits["tau_fit"]
    if tau.get("estimable"):
        xg = np.logspace(np.log10(tau["xmin"]), np.log10(tau["xmax"]), 100)
        # CCDF of truncated power law ~ x^{-(tau-1)} (normalization matched at xmin)
        y0 = float(np.mean(xs >= tau["xmin"]))
        yg = y0 * (xg / tau["xmin"]) ** (-(tau["tau"] - 1.0))
        ax.loglog(xg, yg, "r-", lw=1.5,
                  label=f"fit tau={tau['tau']:.3f} xmin={tau['xmin']} p={tau['p']:.2f}")
    ax.set_xlabel("size S"); ax.set_ylabel("P(>S)")
    ax.set_title("size distribution"); ax.legend(fontsize=8)
    # (2) duration CCDF + fit
    ax = axes[0, 1]
    xs, cc = ccdf_plot_data(durations)
    ax.loglog(xs, cc, ".", ms=3, label="data")
    al = fits["alpha_fit"]
    if al.get("estimable"):
        xg = np.logspace(np.log10(al["xmin"]), np.log10(al["xmax"]), 100)
        y0 = float(np.mean(xs >= al["xmin"]))
        yg = y0 * (xg / al["xmin"]) ** (-(al["tau"] - 1.0))
        ax.loglog(xg, yg, "r-", lw=1.5,
                  label=f"fit alpha={al['tau']:.3f} xmin={al['xmin']} p={al['p']:.2f}")
    ax.set_xlabel("duration T"); ax.set_ylabel("P(>T)")
    ax.set_title("duration distribution"); ax.legend(fontsize=8)
    # (3) mean size vs duration + regression
    ax = axes[1, 0]
    unq, counts = np.unique(durations, return_counts=True)
    keep = counts >= 10
    unq, counts = unq[keep], counts[keep]
    means = np.array([np.mean(np.asarray(sizes)[np.asarray(durations) == d])
                      for d in unq])
    ax.loglog(unq, means, "o", ms=4)
    greg = fits["gamma_regression"]
    if greg.get("estimable"):
        xg = np.logspace(np.log10(unq.min()), np.log10(unq.max()), 50)
        yg = np.exp(greg["intercept"]) * xg ** greg["slope"]
        ax.loglog(xg, yg, "r-", lw=1.5,
                  label=f"gamma_reg={greg['slope']:.3f} +- {greg['se']:.3f}")
    ax.set_xlabel("duration T"); ax.set_ylabel("<S>(T)")
    ax.set_title("mean size vs duration")
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8)
    # (4) NCC shape collapse at best g
    ax = axes[1, 1]
    avg = ncc.avgshapes([np.asarray(p, dtype=float) for p in profiles],
                        np.asarray(durations, dtype=int))
    g = fits["ncc_g"]
    if g is not None and len(avg) >= 3:
        u = np.linspace(0.0, 1.0, 1000)
        for t in sorted(avg):
            prof = avg[t]
            x = np.arange(t) / max(t - 1, 1)
            ip = np.interp(u, x, prof) / (t ** (g - 1.0))
            ax.plot(u, ip, lw=1, label=f"T={t}")
        ax.set_xlabel("t/T"); ax.set_ylabel("shape / T^(g-1)")
        ax.set_title(f"shape collapse, NCC g={g:.3f} err={fits['ncc_error']:.4f}")
        ax.legend(fontsize=7, ncol=2)
    else:
        ax.set_title("shape collapse: not estimable")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


def make_methodC_fig(network, tau_fit, cluster_sizes, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5.5))
    xs, cc = ccdf_plot_data(cluster_sizes)
    ax.loglog(xs, cc, ".", ms=3, label="data")
    if tau_fit.get("estimable"):
        xg = np.logspace(np.log10(tau_fit["xmin"]), np.log10(tau_fit["xmax"]), 100)
        y0 = float(np.mean(xs >= tau_fit["xmin"]))
        yg = y0 * (xg / tau_fit["xmin"]) ** (-(tau_fit["tau"] - 1.0))
        ax.loglog(xg, yg, "r-", lw=1.5,
                  label=f"fit tau={tau_fit['tau']:.3f} xmin={tau_fit['xmin']} "
                        f"p={tau_fit['p']:.2f}")
    xg = np.logspace(np.log10(max(1, xs.min())), np.log10(xs.max()), 50)
    y0 = float(np.mean(xs >= 2))
    ax.loglog(xg, y0 * (xg / 2.0) ** (-(FISHER_TAU - 1.0)), "g--", lw=1.2,
              label=f"Fisher tau=187/91={FISHER_TAU:.3f} (2D Ising)")
    ax.set_xlabel("cluster size"); ax.set_ylabel("P(>size)")
    ax.set_title(f"{network} -- Method C (geometric clusters at Tc)")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--network", required=True)
    ap.add_argument("--Tc", required=True, type=float)
    ap.add_argument("--seed", type=int, default=20261128)
    ap.add_argument("--n-cascades", type=int, default=1000)
    ap.add_argument("--decorr-sweeps", type=int, default=200)
    ap.add_argument("--csr", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--t0-strict", action="store_true",
                    help="Method A diagnostic variant: accept a T=0 flip only on "
                         "strict energy decrease (DeltaE0 < 0) instead of the "
                         "as-specified DeltaE0 <= 0. Labelled in meta/fits.")
    ap.add_argument("--name-suffix", default="",
                    help="appended to the output file stem, e.g. -strict-t0")
    args = ap.parse_args()

    out_dir = args.out_dir or HERE
    os.makedirs(out_dir, exist_ok=True)
    csr = args.csr or os.path.normpath(os.path.join(HERE, "..", f"{args.network}.csr.bin"))
    if not os.path.exists(csr):
        sys.exit(f"CSR file not found: {csr}")
    prefix = os.path.join(out_dir, args.network + args.name_suffix)

    exe = compile_driver()
    cmd = [exe, "--csr", csr, "--T", repr(args.Tc), "--seed", str(args.seed),
           "--n-cascades", str(args.n_cascades),
           "--decorr-sweeps", str(args.decorr_sweeps),
           "--out-prefix", prefix]
    if args.t0_strict:
        cmd.append("--t0-strict")
    print("running:", " ".join(cmd), flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        sys.exit(f"ising_avalanche failed rc={proc.returncode}")
    print(f"driver finished in {time.time() - t0:.1f} s", flush=True)

    with open(prefix + "_meta.json") as fh:
        meta = json.load(fh)
    rows = load_cascades(prefix + "_cascades.csv")
    shapes = load_shapes(prefix + "_shapes.txt")
    # NPZ of the per-sweep profiles (the shapes file the fits need)
    np.savez_compressed(prefix + "_shapes.npz",
                        A_profiles=np.array([np.asarray(p) for p in shapes["A"]],
                                            dtype=object),
                        B_profiles=np.array([np.asarray(p) for p in shapes["B"]],
                                            dtype=object),
                        baseline_b=np.array([meta["baseline_b"]]),
                        baseline_sigma_b=np.array([meta["baseline_sigma_b"]]))

    rowsA = [r for r in rows if r["method"] == "A"]
    rowsB = [r for r in rows if r["method"] == "B"]
    sizesA = np.array([int(float(r["size"])) for r in rowsA])
    durA = np.array([int(r["duration"]) for r in rowsA])
    distA = np.array([int(r["distinct_spins"]) for r in rowsA])
    cappedA = np.array([int(r["capped"]) for r in rowsA])
    start_absM_A = np.array([float(r["start_absM"]) for r in rowsA])
    start_absM_B = np.array([float(r["start_absM"]) for r in rowsB])
    profA = shapes["A"]
    assert len(profA) == len(rowsA), "shape/cascade count mismatch (A)"
    assert all(len(p) == int(r["duration"]) for p, r in zip(profA, rowsA)), \
        "shape length != duration (A)"
    assert all(int(np.sum(p)) == int(float(r["size"]))
               for p, r in zip(profA, rowsA)), "shape sum != size (A)"

    fits = {"network": args.network, "Tc": args.Tc, "meta": meta,
            "t0_rule": meta.get("t0_rule", "unknown"),
            "t0_strict": bool(args.t0_strict)}
    # start-|M| drift check: first vs second half of the run (post-quench
    # re-equilibration diagnostic for the 200-sweep decorr)
    h = len(start_absM_A) // 2
    fits["start_absM_A_first_half_mean"] = float(np.mean(start_absM_A[:h]))
    fits["start_absM_A_second_half_mean"] = float(np.mean(start_absM_A[h:]))
    fits["start_absM_B_first_half_mean"] = float(np.mean(start_absM_B[:h]))
    fits["start_absM_B_second_half_mean"] = float(np.mean(start_absM_B[h:]))

    # ---- Method A ----
    fa = fit_method_A(sizesA, durA, profA)
    fa["frac_capped"] = float(np.mean(cappedA))
    fa["mean_distinct_spins"] = float(np.mean(distA))
    fa["n"] = len(sizesA)
    fits["method_A"] = fa
    make_methodA_fig(args.network, fa, sizesA, durA, profA,
                     prefix + "_methodA.png")

    # ---- Method B ----
    durB = np.array([int(r["duration"]) for r in rowsB])
    sizeB = np.array([float(r["size"]) for r in rowsB])
    rawB = np.array([int(r["raw_size"]) for r in rowsB])
    cappedB = np.array([int(r["capped"]) for r in rowsB])
    frac_1 = float(np.mean(durB == 1))
    fb = {"n": len(rowsB), "frac_duration_1": frac_1,
          "duration_counts": {str(int(d)): int(np.sum(durB == d))
                              for d in np.unique(durB)[:10]},
          "excess_size_min": float(np.min(sizeB)),
          "excess_size_max": float(np.max(sizeB)),
          "excess_size_mean": float(np.mean(sizeB)),
          "raw_size_min": int(np.min(rawB)), "raw_size_max": int(np.max(rawB)),
          "raw_size_mean": float(np.mean(rawB)),
          "frac_capped": float(np.mean(cappedB)),
          "baseline_b": meta["baseline_b"],
          "baseline_sigma_b": meta["baseline_sigma_b"],
          "degenerate": bool(frac_1 > 0.9)}
    if not fb["degenerate"]:
        # Excess sizes are fractional and can be <= 0, so the power-law fit
        # (integer sizes >= 1) is run on the RAW total flips instead.
        fb["tau_fit_raw"] = our_pipeline.fit_powerlaw_ours(rawB)
        fb["alpha_fit"] = our_pipeline.fit_powerlaw_ours(durB)
        fb["gamma_regression"] = our_pipeline.gamma_regression(
            rawB.astype(float), durB.astype(float))
        fb["gamma_collapse"] = our_pipeline.gamma_collapse(
            rawB.astype(float), durB.astype(float),
            [np.asarray(p, dtype=float) - meta["baseline_b"]
             for p in shapes["B"]])
    fits["method_B"] = fb

    # ---- Method C ----
    clu_sizes, clu_signs = [], []
    with open(prefix + "_clusters.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            clu_sizes.append(int(r["size"]))
            clu_signs.append(int(r["sign"]))
    clu_sizes = np.array(clu_sizes)
    tau_c = our_pipeline.fit_powerlaw_ours(clu_sizes)
    fc = {"tau_fit": tau_c, "n_clusters": len(clu_sizes),
          "mean_size": float(np.mean(clu_sizes)),
          "max_size": int(np.max(clu_sizes)),
          "frac_size_1": float(np.mean(clu_sizes == 1)),
          "n_snapshots": int(meta["n_snapshots"]),
          "fisher_tau_2d": FISHER_TAU}
    if tau_c.get("estimable"):
        fc["tau_minus_fisher"] = float(tau_c["tau"] - FISHER_TAU)
        fc["tau_within_se_of_fisher"] = bool(
            abs(tau_c["tau"] - FISHER_TAU) <= 2.0 * tau_c.get("tau_se", np.nan)
            if np.isfinite(tau_c.get("tau_se", np.nan)) else False)
    fits["method_C"] = fc
    make_methodC_fig(args.network, tau_c, clu_sizes, prefix + "_methodC.png")

    with open(prefix + "_fits.json", "w") as fh:
        json.dump(fits, fh, indent=2, default=float)

    print(json.dumps({
        "network": args.network, "Tc": args.Tc,
        "method_A_tau": fa["tau_fit"].get("tau"),
        "method_A_alpha": fa["alpha_fit"].get("tau"),
        "method_A_gamma_reg": (fa["gamma_regression"].get("slope")
                               if fa["gamma_regression"].get("estimable") else None),
        "method_A_gamma_collapse": (fa["gamma_collapse"].get("gamma")
                                    if fa["gamma_collapse"].get("estimable") else None),
        "method_A_gamma_implied": fa.get("gamma_implied"),
        "method_A_relation_residual_pct": fa.get("relation_residual_pct"),
        "method_A_ncc_g": fa["ncc_g"], "method_A_ncc_error": fa["ncc_error"],
        "method_A_mean_size": fa["mean_size"], "method_A_max_size": fa["max_size"],
        "method_A_frac_size_1": fa["frac_size_1"],
        "method_A_frac_capped": fa["frac_capped"],
        "method_B_degenerate": fb["degenerate"],
        "method_B_frac_duration_1": frac_1,
        "method_C_tau": tau_c.get("tau"),
        "method_C_tau_se": tau_c.get("tau_se"),
        "method_C_fisher": FISHER_TAU,
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
