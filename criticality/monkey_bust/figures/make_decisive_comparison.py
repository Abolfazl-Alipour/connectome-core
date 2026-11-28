#!/usr/bin/env python3
"""Decisive-comparison figure for MONKEY_CRITICALITY_OR_BUST.md.
All numbers are means recomputed from the step 2/3 CSVs by verify_headlines.py
(monkey_bust/verify_headlines.py); ranges are the min-max across rows.
No new computation: values below are transcribed from verify_headlines.log."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# (label, tau, tau_lo, tau_hi, MR, MR_lo, MR_hi, mean_size, ms_lo, ms_hi)
rows = [
    ("Full-1014\nsigma=1.0", 1.196, 1.142, 1.295, 0.958, 0.957, 0.960, 75.97, 74.75, 77.33),
    ("Subsampled-128\nsigma=1.0", 1.440, 1.350, 1.495, 0.808, 0.773, 0.829, 18.50, 14.27, 21.66),
    ("Subsampled-128\nsigma=0.9", 1.902, 1.766, 2.089, 0.629, 0.559, 0.670, 3.84, 3.05, 4.40),
    ("Monkey awake\nMF 3.0 (best)", 2.516, 2.315, 2.851, 0.409, 0.311, 0.499, 1.84, 1.54, 2.13),
    ("Monkey awake\nVarley 4.0", 2.411, 2.213, 2.803, 0.420, 0.309, 0.515, 2.03, 1.64, 2.40),
]
labels = [r[0] for r in rows]
colors = ["#2c7fb8", "#2c7fb8", "#7fcdbb", "#d73027", "#fc8d59"]
x = np.arange(len(rows))

fig, axes = plt.subplots(1, 3, figsize=(14, 4.8))
# tau
ax = axes[0]
vals = [r[1] for r in rows]
lo = [r[1] - r[2] for r in rows]
hi = [r[3] - r[1] for r in rows]
ax.bar(x, vals, yerr=[lo, hi], capsize=4, color=colors)
ax.axhline(1.5, color="k", linestyle="--", linewidth=1)
ax.text(4.45, 1.56, "critical tau = 1.5", ha="right", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8, rotation=30, ha='right')
ax.set_ylabel("tau (size exponent)")
ax.set_title("Size exponent tau\n(steeper = further from critical)")
ax.set_ylim(0, 3.2)
# MR
ax = axes[1]
vals = [r[4] for r in rows]
lo = [r[4] - r[5] for r in rows]
hi = [r[6] - r[4] for r in rows]
ax.bar(x, vals, yerr=[lo, hi], capsize=4, color=colors)
ax.axhline(1.0, color="k", linestyle="--", linewidth=1)
ax.text(4.45, 1.02, "critical MR = 1.0", ha="right", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8, rotation=30, ha='right')
ax.set_ylabel("MR (one-step branching ratio)")
ax.set_title("Branching ratio MR\n(lower = more subcritical)")
ax.set_ylim(0, 1.15)
# mean size, log scale
ax = axes[2]
vals = [r[7] for r in rows]
lo = [r[7] - r[8] for r in rows]
hi = [r[9] - r[7] for r in rows]
ax.bar(x, vals, yerr=[lo, hi], capsize=4, color=colors)
ax.set_yscale("log")
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8, rotation=30, ha='right')
ax.set_ylabel("Mean avalanche size (log scale)")
ax.set_title("Mean avalanche size\n(smaller = further from critical)")
ax.set_ylim(1, 120)
for a in axes:
    a.grid(axis="y", alpha=0.3)
fig.suptitle("Decisive comparison: monkey awake (whole128) vs matched subsampling ladder",
             fontsize=11)
fig.tight_layout(rect=[0, 0.10, 1, 0.94])
out = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/figures/fig_decisive_comparison.png"
fig.savefig(out, dpi=150)
print("wrote", out)
