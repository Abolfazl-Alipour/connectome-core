import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

CSV = "/home/hatch/workspace/connectome-neurotycho/mr_percondition/mr_results.csv"
OUT = "/home/hatch/workspace/connectome-neurotycho/mr_percondition/MR_BY_CONDITION.png"

CONDS = ["awake_open", "awake_closed", "anesthetized", "recovery_closed", "recovery_open"]
COND_LABELS = ["Awake\nopen", "Awake\nclosed", "Anesthetized", "Recovery\nclosed", "Recovery\nopen"]
SUBS = ["whole128", "FPN-noPCC", "FTN-noPCC"]
SUB_LABELS = {"whole128": "Whole 128", "FPN-noPCC": "FPN, no PCC", "FTN-noPCC": "FTN, no PCC"}
COLORS = {"whole128": "#1f4e79", "FPN-noPCC": "#2e8b74", "FTN-noPCC": "#d07b2d"}

rows = list(csv.DictReader(open(CSV)))


def collect(col):
    d = {}
    for r in rows:
        key = (r["condition"], r["subnetwork"])
        v = r[col]
        d.setdefault(key, []).append(float(v) if v not in ("nan", "NaN", "") else None)
    return d


mr = collect("mr")
beggs = collect("beggs")

fig, axes = plt.subplots(2, 1, figsize=(11, 8.2), sharex=True)
fig.suptitle("MR estimator and branching parameter σ by condition and subnetwork",
             fontsize=13, fontweight="bold", y=0.98)
fig.text(0.5, 0.94,
         "Per-condition ICA cleaning, rules-only removal, new per-pulse raster. "
         "Each box is 4 days. Dots are the 4 days.",
         ha="center", fontsize=9.5, color="#444444")

n_cond = len(CONDS)
width = 0.24
offsets = {"whole128": -width, "FPN-noPCC": 0.0, "FTN-noPCC": width}

panels = [
    (axes[0], mr, "MR slope", 1.0, (0.0, 0.68),
     "A. MR slope (Wilting-Priesemann). Critical is 1.0. All values sit well below it."),
    (axes[1], beggs, "Branching parameter σ", 1.0, (0.88, 1.32),
     "B. Branching parameter σ (Beggs & Plenz 2003). Critical is 1.0. All values sit above it."),
]

for ax, dataset, ylabel, ref, ylim, title in panels:
    ax.set_title(title, fontsize=10.5, loc="left", pad=8)
    ax.set_xlim(-0.6, n_cond - 0.4)
    ax.set_ylim(*ylim)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.axhline(ref, color="#999999", linestyle="--", linewidth=1) if ylim[0] <= ref <= ylim[1] else None
    if ylim[0] <= ref <= ylim[1]:
        ax.text(n_cond - 0.45, ref + 0.02 * (ylim[1] - ylim[0]),
                "critical = 1.0", fontsize=8.5, color="#666666", ha="right", va="bottom")
    else:
        ax.text(0.99, 0.97, "critical = 1.0 is above this scale",
                transform=ax.transAxes, fontsize=8.5, color="#666666",
                ha="right", va="top")
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for ci, cond in enumerate(CONDS):
        for sub in SUBS:
            vals = [v for v in dataset.get((cond, sub), []) if v is not None]
            x = ci + offsets[sub]
            if len(vals) >= 2:
                ax.boxplot([vals], positions=[x], widths=width * 0.72,
                           patch_artist=True, showfliers=False,
                           medianprops=dict(color="black", linewidth=1.4),
                           whiskerprops=dict(color=COLORS[sub], linewidth=1.1),
                           capprops=dict(color=COLORS[sub], linewidth=1.1),
                           boxprops=dict(facecolor=COLORS[sub], alpha=0.25,
                                        edgecolor=COLORS[sub], linewidth=1.1))
            elif len(vals) == 1:
                ax.plot([x], vals, marker="D", color=COLORS[sub], markersize=6)
            rng = np.random.default_rng(7)
            for v in vals:
                ax.plot(x + rng.uniform(-0.07, 0.07), v, marker="o",
                        color=COLORS[sub], markersize=6.5,
                        markeredgecolor="white", markeredgewidth=0.8, zorder=5)
            if len(vals) == 0:
                ax.text(x, ylim[0] + 0.03 * (ylim[1] - ylim[0]), "n/a",
                        ha="center", va="bottom", fontsize=8,
                        color=COLORS[sub], rotation=90)

axes[1].set_xticks(range(n_cond))
axes[1].set_xticklabels(COND_LABELS, fontsize=10)
legend_handles = [Patch(facecolor=COLORS[s], edgecolor=COLORS[s], alpha=0.45,
                        label=SUB_LABELS[s]) for s in SUBS]
axes[0].legend(handles=legend_handles, loc="upper left", fontsize=9.5, frameon=False,
               bbox_to_anchor=(0.0, 1.02))

fig.text(0.5, 0.015,
         "Note: 0802 anesthetized FPN and FTN have no MR value (raster too sparse:\n"
         "308 and 154 events; estimator needs 3 distinct activity levels). "
         "PF anesthetized rasters are sparse in the raw data, not from cleaning.",
         ha="center", va="bottom", fontsize=8.5, color="#555555")
plt.tight_layout(rect=[0, 0.03, 1, 0.93])
plt.savefig(OUT, dpi=180)
print("saved", OUT)
