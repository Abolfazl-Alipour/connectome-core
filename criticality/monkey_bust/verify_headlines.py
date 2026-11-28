#!/usr/bin/env python3
"""Recompute headline numbers for MONKEY_CRITICALITY_OR_BUST.md from the
step 1/2/3 CSVs. Read-only; prints grouped means/ranges. Run on Beast from
/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust."""
import csv, statistics as st

B = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust"

def load(p):
    with open(B + "/" + p) as fh:
        return list(csv.DictReader(fh))

def f(x):
    return float(x)

def show(title, rows, cols):
    print("\n== " + title + " (n=" + str(len(rows)) + ") ==")
    for c in cols:
        vals = [f(r[c]) for r in rows if r[c] not in ("", None)]
        if not vals:
            print("  " + c + ": EMPTY")
            continue
        print("  " + c + ": mean=%.4f range=[%.4f, %.4f] n=%d" % (st.mean(vals), min(vals), max(vals), len(vals)))

s1a = load("step1_threshold/pathb_threshold_sweep.csv")
for thr in sorted(set(r["threshold"] for r in s1a), key=float):
    rows = [r for r in s1a if r["threshold"] == thr]
    show("1A thr=" + thr + " SD (all sigma)", rows,
         ["recall_2ms", "precision_2ms", "segment_merge_loss", "tau",
          "alpha_err_pct_vs_exact", "mean_size", "true_mean_size_raster",
          "br_mr", "scaling_rel_diff"])
    crit = [r for r in rows if r["sigma"] == "1.0"]
    show("1A thr=" + thr + " SD sigma=1.0 only", crit,
         ["recall_2ms", "tau", "alpha_err_pct_vs_exact", "mean_size",
          "true_mean_size_raster", "br_mr"])
    sub = [r for r in rows if r["sigma"] == "0.9"]
    show("1A thr=" + thr + " SD sigma=0.9 only", sub, ["alpha", "tau", "mean_size"])

s1b = load("step1_methods/pathb_methods.csv")
for meth in sorted(set(r["method"] for r in s1b)):
    for tsd in sorted(set(r["threshold_sd"] for r in s1b if r["method"] == meth),
                      key=lambda x: float(x) if x else 0):
        rows = [r for r in s1b if r["method"] == meth and r["threshold_sd"] == tsd]
        if not rows:
            continue
        show("1B " + meth + " thr=" + tsd, rows,
             ["recall_2ms", "precision_2ms", "tau", "alpha_err_pct_vs_exact",
              "mean_size", "true_mean_size_raster", "br_mr", "z_at_true_median"])
        crit = [r for r in rows if r["sigma"] == "1.0"]
        if crit:
            show("1B " + meth + " thr=" + tsd + " sigma=1.0 only", crit,
                 ["recall_2ms", "precision_2ms", "tau",
                  "alpha_err_pct_vs_exact", "mean_size",
                  "true_mean_size_raster", "br_mr"])
truth = [r for r in s1b if r["method"] == "truth" and r["sigma"] == "1.0"]
show("1B truth sigma=1.0", truth,
     ["tau", "alpha_err_pct_vs_exact", "mean_size", "true_mean_size_raster", "br_mr"])
for meth in ["matched_filter_empirical_sd", "threshold_binarize_no_coherence",
             "peak_detection_find_peaks"]:
    vals = [f(r["z_at_true_median"]) for r in s1b if r["method"] == meth]
    print("1B " + meth + " z_at_true_median overall median=%.2f range=[%.2f,%.2f]" % (st.median(vals), min(vals), max(vals)))

s2 = load("step2_monkey/threshold_sweep.csv")
for meth in ["varley_4.0_baseline", "varley_2.5",
             "matched_filter_empirical_sd_3.0", "matched_filter_empirical_sd_4.0"]:
    for cond in ["awake", "awake_closed", "awake_open", "anesthetized", "recovery_closed", "recovery_open"]:
        if cond == "awake":
            rows = [r for r in s2 if r["method"] == meth and r["subnetwork"] == "whole128"
                    and r["condition"].startswith("awake")]
        else:
            rows = [r for r in s2 if r["method"] == meth and r["subnetwork"] == "whole128"
                    and r["condition"] == cond]
        if rows:
            show("2 " + meth + " whole128 " + cond, rows,
                 ["tau", "alpha", "br_mr", "mean_size", "n_events", "scaling_rel_diff"])
    rows = [r for r in s2 if r["method"] == meth and r["subnetwork"] == "FPN-noPCC"
            and r["condition"].startswith("awake")]
    show("2 " + meth + " FPN-noPCC awake", rows, ["tau", "alpha", "br_mr", "mean_size"])
mf = [r for r in s2 if r["method"] == "matched_filter_empirical_sd_3.0"]
vals = sorted(set(f(r["mf_sd_median"]) for r in mf))
print("\n2 MF3.0 mf_sd_median distinct per-scan values: min=%.2f max=%.2f n_distinct=%d" % (min(vals), max(vals), len(vals)))
rows = [r for r in s2 if r["method"] == "varley_2.5" and r["subnetwork"] == "whole128"
        and r["condition"].startswith("awake")]
ev = [f(r["n_events"]) for r in rows]
print("2 varley_2.5 whole128 awake n_events mean=%.0f range=[%.0f,%.0f]" % (st.mean(ev), min(ev), max(ev)))
rows = [r for r in s2 if r["method"] == "matched_filter_empirical_sd_4.0" and r["subnetwork"] == "whole128"
        and r["condition"] == "anesthetized"]
ev = [f(r["n_events"]) for r in rows]
print("2 MF4.0 whole128 anesthetized n_events mean=%.0f range=[%.0f,%.0f]" % (st.mean(ev), min(ev), max(ev)))

s3 = load("step3_subsampling/subsampling_control.csv")
for mode in ["full", "subset"]:
    for sig in ["0.9", "1.0", "1.1"]:
        rows = [r for r in s3 if r["mode"] == mode and r["sigma_target"] == sig]
        show("3 " + mode + " sigma=" + sig, rows,
             ["own_tau", "own_alpha", "own_br_mr", "own_mean_size",
              "own_alpha_err_pct_vs_exact", "own_tau_err_pct_vs_exact",
              "scaling_dist_mf"])
print("\n3 full-1014 seeds: " + str(sorted(set(r["seed"] for r in s3 if r["mode"] == "full"))))
print("3 subset seeds: " + str(sorted(set(r["seed"] for r in s3 if r["mode"] == "subset"))))
print("3 subset ids: " + str(sorted(set(r["subset_id"] for r in s3 if r["mode"] == "subset"))))
