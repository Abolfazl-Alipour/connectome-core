#!/usr/bin/env python3
"""Analysis for step 3: seed means, monkey/Allen verification, comparison
table. Pure CSV math; reads the monkey and Allen CSVs read-only.
Prints the numbers the report is built from. Run after run_subsampling.py.
"""
import csv, math, statistics as st

NT = "/home/reza/zfs-1tb/connectome-neurotycho"
BM = "/home/reza/zfs-1tb/connectome-matrix/synthetic/branching"
AL = "/home/reza/zfs-1tb/connectome-allen"
OUT = NT + "/monkey_bust/step3_subsampling"

def fnum(v):
    try:
        return float(v) if v not in ("", None) else None
    except (TypeError, ValueError):
        return None

def summ(vals):
    v = [x for x in vals if x is not None]
    if not v:
        return "n=0"
    return "mean %.4f  min %.4f  max %.4f  sd %.4f  n=%d" % (
        st.mean(v), min(v), max(v), (st.stdev(v) if len(v) > 1 else 0.0), len(v))

def mf_dist(t, a):
    return abs((a - 1) - 2.0 * (t - 1)) / math.sqrt(5.0) if (t and a) else None

def mf_pos(t, a):
    return ((t - 1) + 2.0 * (a - 1)) / math.sqrt(5.0) if (t and a) else None

def line_dist_slope(t, a, s):
    return abs((a - 1) - s * (t - 1)) / math.sqrt(1 + s * s) if (t and a) else None

# ---- 1. subsampling control CSV ----
rows = list(csv.DictReader(open(OUT + "/subsampling_control.csv")))
print("CSV rows:", len(rows), " errors:", sum(1 for r in rows if r["error"]))
print("regen_verified False count:",
      sum(1 for r in rows if r["regen_verified"] not in ("True", True, "")))
print("repro maxdiff nonzero:",
      [r["repro_vs_r1_maxdiff"] for r in rows
       if r["repro_vs_r1_maxdiff"] not in ("", "0.0", 0.0)])
MET = ["own_tau", "own_alpha", "own_br_mr", "own_br_beggs", "own_mean_size",
       "own_gamma_collapse", "own_collapse_error", "exp_rel_resid",
       "scaling_dist_mf", "scaling_pos_mf", "own_n_avalanches",
       "own_gamma_reg"]
for mode, sid_filter in (("full", lambda r: r["mode"] == "full"),
                         ("rand128", lambda r: r["subset_id"].startswith("rand128")),
                         ("score152_ref", lambda r: r["subset_id"] == "score152_ref")):
    for sig in (0.9, 1.0, 1.1):
        sel = [r for r in rows if sid_filter(r) and float(r["sigma_target"]) == sig]
        print(f"\n== {mode} sigma={sig} n_cells={len(sel)} ==")
        for m in MET:
            print(f"  {m:20s} {summ([fnum(r[m]) for r in sel])}")
        # per-subset means (rand128 only): spread of subset means
        if mode == "rand128":
            for m in ("own_tau", "own_mean_size", "own_br_mr"):
                per = []
                for ss in sorted(set(r["subset_id"] for r in sel)):
                    vals = [fnum(r[m]) for r in sel
                            if r["subset_id"] == ss and fnum(r[m]) is not None]
                    if vals:
                        per.append(st.mean(vals))
                if per:
                    print(f"  per-subset-mean {m:14s} mean %.4f min %.4f max %.4f"
                          % (st.mean(per), min(per), max(per)))

# ---- 2. monkey whole128 (read-only) ----
af = list(csv.DictReader(open(NT + "/mr_percondition/avalanche_fits.csv")))
mr = list(csv.DictReader(open(NT + "/mr_percondition/mr_results.csv")))
mrmap = {(r["day"], r["condition"]): r for r in mr if r["subnetwork"] == "whole128"}
w = [r for r in af if r["subnetwork"] == "whole128"]
for label, sel in (("monkey whole128 AWAKE (8)", [r for r in w if r["condition"].startswith("awake")]),
                   ("monkey whole128 ALL (20)", w)):
    print(f"\n== {label} ==")
    print("  tau          ", summ([fnum(r["tau"]) for r in sel]))
    print("  alpha        ", summ([fnum(r["alpha"]) for r in sel]))
    print("  mean_size    ", summ([fnum(r["mean_size"]) for r in sel]))
    print("  gamma_coll   ", summ([fnum(r["gamma_collapse"]) for r in sel]))
    print("  collapse_err ", summ([fnum(r["collapse_error"]) for r in sel]))
    print("  MR           ", summ([fnum(mrmap[(r["day"], r["condition"])]["mr"]) for r in sel]))
    print("  beggs        ", summ([fnum(mrmap[(r["day"], r["condition"])]["beggs"]) for r in sel]))
    print("  n_av         ", summ([fnum(r["n_avalanches"]) for r in sel]))
    ds = [mf_dist(fnum(r["tau"]), fnum(r["alpha"])) for r in sel]
    print("  scaling_dist_MF", summ(ds))
    print("  scaling_pos_MF ", summ([mf_pos(fnum(r["tau"]), fnum(r["alpha"])) for r in sel]))
    er = []
    for r in sel:
        t, a, g = fnum(r["tau"]), fnum(r["alpha"]), fnum(r["regression_slope"])
        if t and a and g:
            er.append(abs((a - 1) / (t - 1) - g) / g)
    print("  exp_rel_resid", summ(er))
    for r in sel:
        print("    %s %-16s tau=%.3f alpha=%.3f distMF=%.3f mr=%s mean=%s" % (
            r["day"], r["condition"], fnum(r["tau"]), fnum(r["alpha"]),
            mf_dist(fnum(r["tau"]), fnum(r["alpha"])),
            mrmap[(r["day"], r["condition"])]["mr"][:6], r["mean_size"][:5]))

# ---- 3. Allen verification (read-only) ----
ar = list(csv.DictReader(open(AL + "/allen_region_results.csv")))
q = [r for r in ar if r["tau"] and r["alpha"]]
print("\n== Allen allen_region_results.csv: quotable rows:", len(q), "of", len(ar), " ==")
print("  stored scaling_dist (slope 1.218):",
      summ([fnum(r["scaling_dist"]) for r in q]))
print("  recomputed MF dist (slope 2.0):  ",
      summ([mf_dist(fnum(r["tau"]), fnum(r["alpha"])) for r in q]))
print("  recomputed slope-1.218 dist (check vs stored):",
      summ([line_dist_slope(fnum(r["tau"]), fnum(r["alpha"]), 1.218) for r in q]))
cited = ["VISl", "VISal", "VISam", "VISp", "VIShigher", "THAL", "VISrl"]
for r in q:
    if r["region"] in cited:
        print("    %s %-8s tau=%s alpha=%s stored=%.3f MF=%.3f" % (
            r["region"], r["window"], r["tau"][:6], r["alpha"][:6],
            fnum(r["scaling_dist"]), mf_dist(fnum(r["tau"]), fnum(r["alpha"]))))
print("\nANALYSIS DONE")
