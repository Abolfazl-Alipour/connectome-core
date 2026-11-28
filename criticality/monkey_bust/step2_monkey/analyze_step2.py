"""Step 2 analysis + plots (Worker 2). Reads threshold_sweep.csv and
produces whole128_means.csv, per-subnetwork means, event-count table,
and three figures (tau, MR, mean size vs method, box + day dots per
subnetwork). All headline numbers are computed here from the CSV, never
hand-typed into the report.
"""
import csv
import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "monkey_bust", "step2_monkey")

METHOD_ORDER = ["varley_4.0_baseline", "varley_2.5",
                "matched_filter_empirical_sd_3.0",
                "matched_filter_empirical_sd_4.0"]
METHOD_SHORT = {"varley_4.0_baseline": "Varley 4.0\n(baseline)",
                "varley_2.5": "Varley 2.5",
                "matched_filter_empirical_sd_3.0": "Matched filter\n3.0 SD",
                "matched_filter_empirical_sd_4.0": "Matched filter\n4.0 SD"}
GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]
METRICS = ["tau", "alpha", "br_mr", "br_beggs", "mean_size",
           "gamma_collapse", "scaling_rel_diff", "n_events",
           "n_avalanches", "mean_duration_ms"]
DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
DAY_COLORS = {"20120719KT": "#1f77b4", "20120730PF": "#ff7f0e",
              "20120802PF": "#2ca02c", "20120813KT": "#d62728"}
AWAKE = ("awake_open", "awake_closed")


def fnum(v):
    try:
        return float(v) if v not in ("", None) else np.nan
    except (TypeError, ValueError):
        return np.nan


def main():
    path = os.path.join(OUTDIR, "threshold_sweep.csv")
    rows = list(csv.DictReader(open(path)))
    print(f"rows={len(rows)}")
    for m in METHOD_ORDER:
        n = sum(1 for r in rows if r["method"] == m)
        print(f"  {m}: {n} rows")
        for g in GROUPS:
            print(f"    {g}: "
                  f"{sum(1 for r in rows if r['method'] == m and r['subnetwork'] == g)}")
    missing = [r for r in rows if r["missing"] == "1"]
    print(f"missing cells: {len(missing)}")
    for r in missing:
        print(f"  MISSING {r['day']} {r['condition']} {r['subnetwork']} "
              f"{r['method']}: {r['missing_reason']}")

    # ---- smoke cross-check: 20120813KT awake_open whole128 MF 3.0
    chk = [r for r in rows if r["day"] == "20120813KT"
           and r["condition"] == "awake_open"
           and r["subnetwork"] == "whole128"
           and r["method"] == "matched_filter_empirical_sd_3.0"][0]
    print("SMOKE CHECK 0813 awake_open whole128 MF3.0: "
          f"tau={chk['tau']} (smoke 2.851033323667723) "
          f"alpha={chk['alpha']} (smoke 2.926045788903621) "
          f"br_mr={chk['br_mr']} (smoke 0.31658926249303365) "
          f"mean_size={chk['mean_size']} (smoke 1.5976653003029764) "
          f"n_events={chk['n_events']} (smoke 17929)")
    assert abs(float(chk["tau"]) - 2.851033323667723) < 1e-9
    assert abs(float(chk["alpha"]) - 2.926045788903621) < 1e-9
    assert int(chk["n_events"]) == 17929

    # ---- means tables: all scans + awake-only, per method x subnetwork
    out_rows = []
    for scope, sel in (("all20", lambda r: True),
                       ("awake8", lambda r: r["condition"] in AWAKE)):
        for g in GROUPS:
            for m in METHOD_ORDER:
                sub = [r for r in rows if r["subnetwork"] == g
                       and r["method"] == m and sel(r)]
                d = {"scope": scope, "subnetwork": g, "method": m,
                     "n_cells": len(sub)}
                for met in METRICS:
                    vals = np.array([fnum(r[met]) for r in sub])
                    d[f"{met}_mean"] = float(np.nanmean(vals))
                    d[f"{met}_n"] = int(np.sum(~np.isnan(vals)))
                    d[f"{met}_sd"] = float(np.nanstd(vals, ddof=1)) \
                        if np.sum(~np.isnan(vals)) > 1 else np.nan
                    d[f"{met}_min"] = float(np.nanmin(vals))
                    d[f"{met}_max"] = float(np.nanmax(vals))
                out_rows.append(d)
    means_path = os.path.join(OUTDIR, "means_by_method.csv")
    cols = ["scope", "subnetwork", "method", "n_cells"]
    for met in METRICS:
        cols += [f"{met}_mean", f"{met}_n", f"{met}_sd", f"{met}_min",
                 f"{met}_max"]
    with open(means_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for d in out_rows:
            w.writerow({k: d.get(k) for k in cols})
    print(f"WROTE {means_path} rows={len(out_rows)}")

    # ---- headline: whole128, all 20 scans
    print("\n== whole128 means, all 20 scans ==")
    for m in METHOD_ORDER:
        d = next(r for r in out_rows if r["scope"] == "all20"
                 and r["subnetwork"] == "whole128" and r["method"] == m)
        print(f"  {m}: tau={d['tau_mean']:.3f} alpha={d['alpha_mean']:.3f} "
              f"MR={d['br_mr_mean']:.3f} mean_size={d['mean_size_mean']:.3f} "
              f"gamma_collapse={d['gamma_collapse_mean']:.3f} "
              f"scaling_rel_diff={d['scaling_rel_diff_mean']:.3f} "
              f"n_events={d['n_events_mean']:.0f}")
    print("\n== whole128 means, awake only (8 scans) ==")
    for m in METHOD_ORDER:
        d = next(r for r in out_rows if r["scope"] == "awake8"
                 and r["subnetwork"] == "whole128" and r["method"] == m)
        print(f"  {m}: tau={d['tau_mean']:.3f} alpha={d['alpha_mean']:.3f} "
              f"MR={d['br_mr_mean']:.3f} mean_size={d['mean_size_mean']:.3f} "
              f"gamma_collapse={d['gamma_collapse_mean']:.3f} "
              f"scaling_rel_diff={d['scaling_rel_diff_mean']:.3f} "
              f"n_events={d['n_events_mean']:.0f}")

    # ---- event counts per method (whole128): mean events/scan + ratio
    print("\n== events per scan, whole128 (mean over 20 scans) ==")
    base_ev = None
    for m in METHOD_ORDER:
        d = next(r for r in out_rows if r["scope"] == "all20"
                 and r["subnetwork"] == "whole128" and r["method"] == m)
        if m == "varley_4.0_baseline":
            base_ev = d["n_events_mean"]
        print(f"  {m}: {d['n_events_mean']:.0f} events/scan "
              f"(ratio vs baseline {d['n_events_mean']/base_ev:.2f}x)")

    # ---- per-condition whole128 means (awake_open / awake_closed /
    #      anesthetized / recovery) for the report
    print("\n== whole128 tau/MR/mean_size by condition (mean over 4 days) ==")
    for cond in ["awake_open", "awake_closed", "anesthetized",
                 "recovery_closed", "recovery_open"]:
        for m in METHOD_ORDER:
            sub = [r for r in rows if r["subnetwork"] == "whole128"
                   and r["method"] == m and r["condition"] == cond]
            tau = np.nanmean([fnum(r["tau"]) for r in sub])
            mr_ = np.nanmean([fnum(r["br_mr"]) for r in sub])
            ms = np.nanmean([fnum(r["mean_size"]) for r in sub])
            print(f"  {cond} {m}: tau={tau:.2f} MR={mr_:.3f} "
                  f"mean_size={ms:.2f}")

    # ---- plots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for metric, ylabel, fname in (
            ("tau", "tau (size exponent)", "fig_tau_vs_method.png"),
            ("br_mr", "MR, one-step (Wilting-Priesemann)",
             "fig_mr_vs_method.png"),
            ("mean_size", "mean avalanche size",
             "fig_meansize_vs_method.png")):
        fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
        for ax, g in zip(axes, GROUPS):
            xs, vals_by_day = [], {d: [] for d in DAYS}
            for mi, m in enumerate(METHOD_ORDER):
                sub = [r for r in rows if r["subnetwork"] == g
                       and r["method"] == m]
                vals = [fnum(r[metric]) for r in sub]
                xs.append(mi)
                ax.boxplot([vals], positions=[mi], widths=0.45,
                           showfliers=False, patch_artist=True,
                           boxprops=dict(facecolor="#dddddd",
                                         color="#555555"),
                           medianprops=dict(color="black"),
                           whiskerprops=dict(color="#555555"),
                           capprops=dict(color="#555555"))
                for r, v in zip(sub, vals):
                    if np.isnan(v):
                        continue
                    ax.plot(mi + np.random.default_rng(
                        hash(r["day"]) % 2**32).uniform(-0.16, 0.16),
                        v, "o", ms=4.5,
                        color=DAY_COLORS[r["day"]], alpha=0.85)
            ax.set_xticks(range(len(METHOD_ORDER)))
            ax.set_xticklabels([METHOD_SHORT[m] for m in METHOD_ORDER],
                               fontsize=8)
            ax.set_title(g, fontsize=10)
            ax.grid(axis="y", alpha=0.3)
        axes[0].set_ylabel(ylabel, fontsize=10)
        fig.suptitle(f"{ylabel} vs detection method (20 scans, dots = "
                     f"one scan, colour = day)", fontsize=11)
        handles = [plt.Line2D([0], [0], marker="o", color="w",
                              markerfacecolor=c, markersize=7, label=d)
                   for d, c in DAY_COLORS.items()]
        fig.legend(handles=handles, loc="lower center", ncol=4,
                   fontsize=8, frameon=False)
        fig.tight_layout(rect=[0, 0.06, 1, 0.95])
        fig.savefig(os.path.join(OUTDIR, fname), dpi=150)
        plt.close(fig)
        print(f"WROTE {os.path.join(OUTDIR, fname)}")
    print("ANALYSIS DONE")


if __name__ == "__main__":
    main()
