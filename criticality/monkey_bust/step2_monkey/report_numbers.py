"""Step 2 report numbers: FPN/FTN means, duration stats, per-scan event
counts. Reads threshold_sweep.csv + whole128_means.csv. Run on Beast.
"""
import csv
import numpy as np

OUT = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step2_monkey"
rows = list(csv.DictReader(open(f"{OUT}/threshold_sweep.csv")))
means = list(csv.DictReader(open(f"{OUT}/means_by_method.csv")))

print("== FPN / FTN means, all 20 scans ==")
for d in means:
    if d["scope"] == "all20" and d["subnetwork"] != "whole128":
        g = d["gamma_collapse_mean"]
        print("%s %s: tau=%.3f alpha=%.3f MR=%.3f mean_size=%.3f "
              "gamma=%s (n=%s) events=%.0f" % (
                  d["subnetwork"], d["method"], float(d["tau_mean"]),
                  float(d["alpha_mean"]), float(d["br_mr_mean"]),
                  float(d["mean_size_mean"]),
                  ("%.3f" % float(g)) if g not in ("", "nan") else "n/a",
                  d["gamma_collapse_n"], float(d["n_events_mean"])))
print()
print("== awake-only FPN/FTN tau/MR/mean_size ==")
for d in means:
    if d["scope"] == "awake8" and d["subnetwork"] != "whole128":
        print("%s %s: tau=%.3f alpha=%.3f MR=%.3f mean_size=%.3f "
              "events=%.0f" % (
                  d["subnetwork"], d["method"], float(d["tau_mean"]),
                  float(d["alpha_mean"]), float(d["br_mr_mean"]),
                  float(d["mean_size_mean"]),
                  float(d["n_events_mean"])))
print()
print("== duration stats whole128 (new methods only) ==")
for m in ["varley_2.5", "matched_filter_empirical_sd_3.0",
          "matched_filter_empirical_sd_4.0"]:
    sub = [r for r in rows if r["method"] == m
           and r["subnetwork"] == "whole128"]
    md = np.array([float(r["mean_duration_ms"]) for r in sub
                   if r["mean_duration_ms"] != ""])
    mx = np.array([float(r["max_duration_ms"]) for r in sub
                   if r["max_duration_ms"] != ""])
    ms = np.array([float(r["max_size"]) for r in sub
                   if r["max_size"] != ""])
    print("%s: mean_duration=%.2f ms (range %.2f..%.2f), "
          "max_duration mean=%.0f ms, max_size mean=%.0f" % (
              m, np.mean(md), md.min(), md.max(), np.mean(mx),
              np.mean(ms)))
print()
print("== events per scan, whole128, per condition (mean over 4 days) ==")
for cond in ["awake_open", "awake_closed", "anesthetized",
             "recovery_closed", "recovery_open"]:
    line = [cond]
    for m in ["varley_4.0_baseline", "varley_2.5",
              "matched_filter_empirical_sd_3.0",
              "matched_filter_empirical_sd_4.0"]:
        sub = [r for r in rows if r["method"] == m
               and r["subnetwork"] == "whole128"
               and r["condition"] == cond]
        ev = np.mean([float(r["n_events"]) for r in sub])
        line.append("%s=%.0f" % (m.split("_")[0] if m.startswith("varley")
                                 else m.split("_")[0][:2] + m.split("_")[2],
                                 ev))
    print("  " + " | ".join(line))
print()
print("== MF 4.0 event counts whole128: min/max scan ==")
for m in ["matched_filter_empirical_sd_4.0",
          "matched_filter_empirical_sd_3.0", "varley_2.5"]:
    sub = [r for r in rows if r["method"] == m
           and r["subnetwork"] == "whole128"]
    ev = np.array([float(r["n_events"]) for r in sub])
    print("%s: min=%.0f max=%.0f mean=%.0f" % (m, ev.min(), ev.max(),
                                               ev.mean()))
print()
print("== anesthetized scans: Varley 2.5 tau range whole128 ==")
sub = [r for r in rows if r["method"] == "varley_2.5"
       and r["subnetwork"] == "whole128"
       and r["condition"] == "anesthetized"]
for r in sub:
    print("  %s tau=%s alpha=%s MR=%s mean_size=%s events=%s" % (
        r["day"], r["tau"], r["alpha"], r["br_mr"], r["mean_size"],
        r["n_events"]))
