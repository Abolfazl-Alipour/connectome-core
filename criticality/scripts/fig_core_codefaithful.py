"""Figure: tau by network under the code-faithful NCC fit.

Source: outputs/core_codefaithful_results.csv (seed 12345 primary rows;
seed-spread rows for FPN-noPCC / FTN-noPCC only). Three panels:
awake-open (4 days), propofol (2 days), ketamine (2 days). Dashed line
is the Varley Table 1 mean tau for that condition (awake 2.739;
propofol 2.297; ketamine 2.225, the single 813KT target value: the
719KT ketamine Table 1 row is a duplicate of its awake row and has no
target). POST-WALL-8 and VIS-CONTROL-11 carry no exponents (N < 16)
and are not plotted. Day means are in the report table, not on the
plot, to keep the points readable.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = "/home/hatch/workspace/connectome-neurotycho/outputs/core_codefaithful_results.csv"
OUT = "/home/hatch/workspace/connectome-neurotycho/figures/tau_by_network_codefaithful.png"

GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC", "PHZ-DISJOINT",
          "GNW-DISJOINT", "FTN-noPCC-noHV"]
GLABEL = ["whole128", "FPN\n34", "FTN\n34", "PHZ\n38", "GNW\n35",
          "FTN-noHV\n26"]
DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
DAY_COLOR = {"20120719KT": "#1b6ca8", "20120730PF": "#c0392b",
             "20120802PF": "#1e8449", "20120813KT": "#7d3c98"}
DAY_MARK = {"20120719KT": "o", "20120730PF": "s",
            "20120802PF": "D", "20120813KT": "^"}
T1 = {"awake": 2.739, "propofol": 2.297, "ketamine": 2.225}
YLIM = {"awake": (1.7, 3.0), "propofol": (1.7, 3.0), "ketamine": (1.6, 4.6)}

c = pd.read_csv(CSV)
p = c[(c.kind == "primary") & (c.seed == 12345)]
s = c[(c.kind.isin(["primary", "seed_spread"])) &
      (c.group.isin(["FPN-noPCC", "FTN-noPCC"]))]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.0), sharey=False)
for ax, cond in zip(axes, ["awake", "propofol", "ketamine"]):
    sub = p[p.condition == cond]
    for xi, g in enumerate(GROUPS):
        gsub = sub[sub.group == g]
        for _, r in gsub.iterrows():
            ax.plot(xi, r.tau, marker=DAY_MARK[r.day], ms=8,
                    color=DAY_COLOR[r.day], mec="white", mew=0.7,
                    linestyle="none", zorder=3)
        if g in ("FPN-noPCC", "FTN-noPCC"):
            sp = s[(s.condition == cond) & (s.group == g)]
            for day, d in sp.groupby("day"):
                lo, hi = d.tau.min(), d.tau.max()
                ax.plot([xi, xi], [lo, hi], color="black",
                        lw=1.8, solid_capstyle="round", zorder=4)
        if len(gsub):
            m = gsub.tau.mean()
            ax.plot([xi - 0.30, xi + 0.30], [m, m], color="black",
                    lw=2.4, zorder=4)
    ax.axhline(T1[cond], color="#888888", lw=1.4, ls="--", zorder=1)
    ax.text(-0.45, T1[cond] + 0.04, f"Table 1 mean {T1[cond]:.3f}",
            ha="left", va="bottom", fontsize=8, color="#555555")
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels(GLABEL, fontsize=9)
    ax.set_xlim(-0.55, 5.55)
    ax.set_ylim(*YLIM[cond])
    ax.set_ylabel("tau (size exponent)", fontsize=10)
    ax.set_title({"awake": "awake-open (4 days)",
                  "propofol": "propofol (2 days)",
                  "ketamine": "ketamine (2 days)"}[cond], fontsize=11)
    ax.grid(axis="y", color="#e5e5e5", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    if cond == "ketamine":
        ax.annotate("FPN 719KT tau 4.306\n[8,50], n_fit 151",
                    xy=(1, 4.306), xytext=(2.7, 4.15),
                    fontsize=8.5, color="#c0392b",
                    arrowprops=dict(arrowstyle="->", color="#c0392b",
                                    lw=1.2))
handles = [plt.Line2D([], [], marker=DAY_MARK[d], color=DAY_COLOR[d],
                      linestyle="none", markersize=8, label=d)
           for d in DAYS]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9,
           frameon=False, bbox_to_anchor=(0.5, -0.005))
fig.suptitle("Size exponent tau by network, code-faithful NCC fit "
             "(scripts/ncc_matlab.py, seed 12345)",
             fontsize=12, y=0.98)
fig.text(0.5, -0.055,
         "Points: one day each. Black tick: mean across days (values in REPORT.md section 9). "
         "Black bars on FPN/FTN: min-max tau across seeds 12345/999/777 (max spread 0.008).",
         ha="center", fontsize=9, color="#444444")
fig.text(0.5, -0.095,
         "20120730PF awake uses Varley's compiled raster; all other rows use our MNE port raster. "
         "Whole-brain tau seed spread on 0730PF awake is 1.82-2.07 (head-to-head, 3 seeds).",
         ha="center", fontsize=9, color="#444444")
fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.20,
                    wspace=0.28)
fig.savefig(OUT, dpi=180, bbox_inches="tight")
print("wrote", OUT)
