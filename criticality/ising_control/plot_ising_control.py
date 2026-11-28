#!/usr/bin/env python3
"""Plot Ising control results: susceptibility chi(T) and |M|(T) per network.

Reads each network's <name>.full.csv (per-realization chi_code, Ch_code,
mean_absM) from the ising_control dir, averages across the 5 realizations,
and plots chi_paper = N^2 * chi_code vs T (MAMI paper definition, M = sum)
and mean |M| vs T. Marks Tc_chi (argmax chi) with a vertical line and shades
the Tc range (min/max of Tc_chi, Tc_Ch, Tc_chi_fluct from the summary JSON).
For the square lattices, marks the exact Onsager Tc on the normalized scale
(2.269 / mean_weight) as a reference.
"""
import json
import math
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["real-1014", "score-152", "config-152", "lattice-degmatch-169",
         "lattice13", "lattice32", "lattice64",
         "yeo_Visual", "yeo_Somatomotor", "yeo_Dorsal_Attention",
         "yeo_Salience_Ventral_Attention", "yeo_Limbic",
         "yeo_Control_Frontoparietal", "yeo_Default_Mode", "yeo_Subcortex",
         "budapest_v30_1000", "budapest_scale5_dm186"]
LABELS = {
    "real-1014": "real-1014 (N=1014)", "score-152": "s-core (N=152)",
    "config-152": "config-152 (N=152)",
    "lattice-degmatch-169": "lattice-degmatch (N=169)",
    "lattice13": "lattice 13x13 (N=169)", "lattice32": "lattice 32x32 (N=1024)",
    "lattice64": "lattice 64x64 (N=4096)",
    "yeo_Visual": "Yeo Visual (N=162)", "yeo_Somatomotor": "Yeo Somatomotor (N=194)",
    "yeo_Dorsal_Attention": "Yeo Dorsal Attn (N=122)",
    "yeo_Salience_Ventral_Attention": "Yeo Ventral Attn (N=121)",
    "yeo_Limbic": "Yeo Limbic (N=60)",
    "yeo_Control_Frontoparietal": "Yeo FPN (N=129)",
    "yeo_Default_Mode": "Yeo Default Mode (N=212)",
    "yeo_Subcortex": "Yeo Subcortex (N=14)",
    "budapest_v30_1000": "Budapest v30 (N=480)",
    "budapest_scale5_dm186": "Budapest Scale5 (N=1058)",
}
ONSAGER = 2.0 / math.log(1.0 + math.sqrt(2.0))  # 2.269..., J=1 unnormalized


def load_network(name):
    df = pd.read_csv(os.path.join(HERE, name + ".full.csv"))
    with open(os.path.join(HERE, name + ".full.summary.json")) as fh:
        summ = json.load(fh)
    return df, summ


def panel_chi(ax, name):
    df, summ = load_network(name)
    n = int(summ["N"])
    g = df.groupby("T").agg(chi_mean=("chi_code", "mean"),
                            chi_sem=("chi_code", lambda s: s.std(ddof=1) / np.sqrt(len(s))),
                            absm_mean=("mean_absM", "mean"))
    T = g.index.values.astype(float)
    chi_paper = g["chi_mean"].values * n * n
    chi_sem_paper = g["chi_sem"].values * n * n
    ax.errorbar(T, chi_paper, yerr=chi_sem_paper, marker="o", ms=4, lw=1.2,
                capsize=2, color="#1f77b4")
    ax.axvline(summ["Tc_chi"], color="#d62728", ls="--", lw=1.2, label=f"Tc_chi={summ['Tc_chi']:.0f}")
    lo, hi = summ["Tc_range_lo"], summ["Tc_range_hi"]
    if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
        ax.axvspan(lo, hi, color="#d62728", alpha=0.12)
    if name.startswith("lattice") and name[7:].isdigit():
        ons = ONSAGER / summ["mean_weight"]
        ax.axvline(ons, color="#2ca02c", ls=":", lw=1.2, label=f"Onsager={ons:.0f}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(LABELS[name], fontsize=9)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7, loc="best", frameon=False)


def panel_mag(ax, name):
    df, summ = load_network(name)
    g = df.groupby("T").agg(absm_mean=("mean_absM", "mean"),
                            absm_sem=("mean_absM", lambda s: s.std(ddof=1) / np.sqrt(len(s))))
    T = g.index.values.astype(float)
    ax.errorbar(T, g["absm_mean"].values, yerr=g["absm_sem"].values,
                marker="o", ms=4, lw=1.2, capsize=2, color="#9467bd")
    ax.axvline(summ["Tc_chi"], color="#d62728", ls="--", lw=1.2)
    ax.set_xscale("log")
    ax.set_title(LABELS[name], fontsize=9)
    ax.set_ylim(-0.05, 1.05)
    ax.tick_params(labelsize=8)


def make_grid(panel_fn, outfile, ylabel):
    n = len(ORDER)
    ncols = 4
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.0 * nrows))
    axes = np.asarray(axes).ravel()
    for ax, name in zip(axes, ORDER):
        panel_fn(ax, name)
    for ax in axes[len(ORDER):]:
        ax.axis("off")
    for i, ax in enumerate(axes):
        if i % ncols == 0:
            ax.set_ylabel(ylabel, fontsize=9)
        if i >= (nrows - 1) * ncols:
            ax.set_xlabel("T (normalized scale)", fontsize=9)
    fig.suptitle(ylabel + " vs T — Ising control, all 17 branching networks "
                 "(5 realizations, 40,000 sweeps; red dashed = Tc_chi, "
                 "shaded = Tc range chi/Ch/fluct)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(HERE, outfile), dpi=150)
    print("wrote", outfile)


if __name__ == "__main__":
    make_grid(panel_chi, "ising_chi_vs_T.png", "chi_paper = N^2 Var(mean spin)/T")
    make_grid(panel_mag, "ising_mag_vs_T.png", "|M| (mean |spin|)")
