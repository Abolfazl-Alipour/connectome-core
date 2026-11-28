"""Final SDs for the step-2 report table (whole128)."""
import csv

OUT = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step2_monkey"
means = list(csv.DictReader(open(f"{OUT}/means_by_method.csv")))
for scope in ["all20", "awake8"]:
    print("== whole128 %s: mean (SD) [min..max] ==" % scope)
    for d in means:
        if d["scope"] == scope and d["subnetwork"] == "whole128":
            print("%s: tau=%.3f (%.3f) [%.2f..%.2f] alpha=%.3f (%.3f) "
                  "MR=%.3f (%.3f) mean_size=%.3f (%.3f) "
                  "gamma=%.3f (n=%s) rel_diff=%.3f (n=%s) "
                  "events=%.0f (%.0f)" % (
                      d["method"], float(d["tau_mean"]),
                      float(d["tau_sd"]), float(d["tau_min"]),
                      float(d["tau_max"]), float(d["alpha_mean"]),
                      float(d["alpha_sd"]), float(d["br_mr_mean"]),
                      float(d["br_mr_sd"]), float(d["mean_size_mean"]),
                      float(d["mean_size_sd"]),
                      float(d["gamma_collapse_mean"])
                      if d["gamma_collapse_mean"] not in ("", "nan")
                      else float("nan"),
                      d["gamma_collapse_n"],
                      float(d["scaling_rel_diff_mean"])
                      if d["scaling_rel_diff_mean"] not in ("", "nan")
                      else float("nan"),
                      d["scaling_rel_diff_n"],
                      float(d["n_events_mean"]),
                      float(d["n_events_sd"])))
