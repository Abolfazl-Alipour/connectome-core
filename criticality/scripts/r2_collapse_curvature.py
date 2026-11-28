"""Review-response recomputations 4d + 5b (HOSTILE_REVIEW_R1.md
objections 7, 1 / section 5.3.4, 5.3.5).

4d: collapse-curvature criterion. From our_pipeline_control_results.csv
collapse_error / collapse_err_m02 / collapse_err_p02 (our (3,10)
collapse): ratio = min(err at gamma+-0.2) / err at the minimum.
Criterion (set from the measured separation, stated before applying):
IDENTIFIED iff min ratio >= 1.5. Measured: critical and subcritical
rows 1.84-2.41 (error doubles); supercritical transferable-EM rows
1.01-1.02 (flat); supercritical known-kernel 1.28-1.37; supercritical
Path A 1.22-1.28. The 1.5 bar separates the two groups with margin on
both sides (super max 1.37 < 1.5 < 1.84 sub/critical min). Rows failing
it are marked collapse UNIDENTIFIED (gamma value reported, not a
measurement). Scaling stays DESCRIPTIVE: it gates nothing (validation
bars record scaling pass for critical rows only; monkey_gate.json has
no scaling bar), so 8/9 must not be quoted as a pass rate.
Spot-check: recompute gamma_collapse on one super transferable row
(seed 999) and one critical transferable row (seed 12345) from the
rasters and compare error / err+-0.2 against the CSV.

5b: pin down the ncc_collapse column. Recompute BOTH NCC collapse
values -- cutoffs(3,2) [inv_svz_collapse] and cutoffs(3,10) [c10,
inv_svz_collapse_c10] -- with ncc_matlab.avgshapes + avshapecollapse
on one super row (transferable EM, seed 777) and one critical row
(transferable EM, seed 12345), and compare against the source NCC
table (positive_control_r1_results_mp_estimated40_refined_em2.csv)
and against our CSV's ncc_collapse column. ncc_cmp() in
run_our_pipeline_control.py maps ncc_collapse <- inv_svz_collapse_c10;
this recomputation tests that mapping (the -1.10 on super estimated
rows is the known-degenerate (3,2) value -- the question is whether
c10 is ALSO -1.10 there, or something else).

Output: our_pipeline_control/collapse_curvature.csv,
our_pipeline_control/collapse_curvature.json (4d + spot check),
our_pipeline_control/ncc_collapse_check.json (5b).
"""
import csv
import hashlib
import json
import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import ncc_matlab as nm  # noqa: E402
import our_pipeline as op  # noqa: E402
import pipeline  # noqa: E402

CURVATURE_BAR = 1.5


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _f(v):
    try:
        return float(v) if v not in (None, "") else None
    except (TypeError, ValueError):
        return None


def main():
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    csv_path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    with open(csv_path) as f:
        rows = list(csv.DictReader(f))
    out_rows = []
    for r in rows:
        e = _f(r.get("collapse_error"))
        m = _f(r.get("collapse_err_m02"))
        p = _f(r.get("collapse_err_p02"))
        if None in (e, m, p) or e == 0:
            continue
        ratio_min = min(m, p) / e
        out_rows.append({
            "control": r["control"], "sigma": r["sigma"],
            "path": r["path"], "seed": r["seed"],
            "front_end": r["front_end"], "group": r["group"],
            "gamma_collapse": r.get("inv_svz_collapse"),
            "collapse_error": e,
            "collapse_err_m02": m, "collapse_err_p02": p,
            "err_m02_ratio": round(m / e, 3),
            "err_p02_ratio": round(p / e, 3),
            "min_ratio": round(ratio_min, 3),
            "curvature_bar": CURVATURE_BAR,
            "collapse_identified": bool(ratio_min >= CURVATURE_BAR),
        })
    curv_csv = os.path.join(OUTDIR, "collapse_curvature.csv")
    with open(curv_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    # group summaries
    def _grp(key):
        vals = [o["min_ratio"] for o in out_rows if key(o)]
        return {"n": len(vals), "min": min(vals), "max": max(vals)} if vals else {}
    groups = {
        "critical_all": _grp(lambda o: o["sigma"] == "1.0"
                             and o["control"] == "sim"),
        "subcritical_all": _grp(lambda o: o["sigma"] == "0.9"),
        "supercritical_transferable_em": _grp(
            lambda o: o["sigma"] == "1.1" and "estimated40" in o["front_end"]),
        "supercritical_known_kernel": _grp(
            lambda o: o["sigma"] == "1.1" and "known100" in o["front_end"]),
        "supercritical_pathA": _grp(
            lambda o: o["sigma"] == "1.1" and o["front_end"] == "pathA_spike"),
        "monkey": _grp(lambda o: o["control"] == "monkey"),
    }
    # spot-check recompute of gamma_collapse on two transferable rows
    spot = {}
    for sigma, seed in ((1.1, 999), (1.0, 12345)):
        R = np.load(os.path.join(
            BASE, "positive_control_r1", "rasters",
            f"sim_s{sigma}_seed{seed}_r1_mp_estimated40_refined_em2.npy"))
        S, T, prof = pipeline.extract_avalanches(R)
        g = op.gamma_collapse(S, T, prof, seed=seed)
        crow = [o for o in out_rows
                if o["sigma"] == str(sigma) and o["seed"] == str(seed)
                and o["front_end"] == "mp_estimated40_refined_em2"][0]
        spot[f"s{sigma}_seed{seed}"] = {
            "gamma_recomputed": round(g["gamma"], 3),
            "gamma_csv": float(crow["gamma_collapse"]),
            "error_recomputed": round(g["error"], 4),
            "error_csv": crow["collapse_error"],
            "err_m02_recomputed": round(g["error_m02"], 4),
            "err_m02_csv": crow["collapse_err_m02"],
            "err_p02_recomputed": round(g["error_p02"], 4),
            "err_p02_csv": crow["collapse_err_p02"],
            "min_ratio_recomputed": round(
                min(g["error_m02"], g["error_p02"]) / g["error"], 3),
            "min_ratio_csv": crow["min_ratio"]}
        print(f"SPOT s{sigma} seed{seed}: gamma {g['gamma']:.3f} vs CSV "
              f"{crow['gamma_collapse']}, err {g['error']:.4f} vs "
              f"{crow['collapse_error']}, min_ratio "
              f"{spot[f's{sigma}_seed{seed}']['min_ratio_recomputed']:.3f} "
              f"vs {crow['min_ratio']}", flush=True)
    curv = {"code": "r2_collapse_curvature.py (part 4d)",
            "our_pipeline_sha256_16": code_hash,
            "criterion": "collapse IDENTIFIED iff "
                         "min(err(gamma-0.2), err(gamma+0.2)) / err(gamma) "
                         ">= 1.5; otherwise UNIDENTIFIED (value reported, "
                         "not a measurement)",
            "criterion_basis": "measured separation: super max 1.37 < 1.5 "
                               "< 1.84 sub/critical min",
            "scaling_gates_anything": False,
            "scaling_note": "scaling is DESCRIPTIVE (recorded for critical "
                            "rows only in validation bars; no scaling bar in "
                            "monkey_gate.json). 8/9 must not be quoted as a "
                            "pass rate.",
            "group_min_ratios": groups,
            "n_unidentified": sum(1 for o in out_rows
                                  if not o["collapse_identified"]),
            "unidentified_rows": [(o["sigma"], o["front_end"], o["seed"],
                                   o["min_ratio"]) for o in out_rows
                                  if not o["collapse_identified"]],
            "spot_check": spot}
    with open(os.path.join(OUTDIR, "collapse_curvature.json"), "w") as f:
        json.dump(curv, f, indent=2, default=float)
    # ---- 5b: NCC (3,2) vs c10 recomputation ----
    src_path = os.path.join(
        BASE, "positive_control_r1",
        "positive_control_r1_results_mp_estimated40_refined_em2.csv")
    src = {}
    with open(src_path) as f:
        for r in csv.DictReader(f):
            src[(r["sigma"], r["seed"])] = r
    check = {"code": "r2_collapse_curvature.py (part 5b)",
             "our_pipeline_sha256_16": code_hash,
             "mapping_under_test": "run_our_pipeline_control.ncc_cmp: "
                                  "ncc_collapse <- inv_svz_collapse_c10 "
                                  "(cutoffs 3,10); inv_svz_collapse is "
                                  "cutoffs (3,2)",
             "rows": []}
    for sigma, seed in ((1.1, 777), (1.0, 12345)):
        R = np.load(os.path.join(
            BASE, "positive_control_r1", "rasters",
            f"sim_s{sigma}_seed{seed}_r1_mp_estimated40_refined_em2.npy"))
        asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", "check5b")
        av = nm.avprops(asdf2)
        prof32, _ = nm.avgshapes(av["shape"], av["duration"], "cutoffs", 3, 2)
        col32 = nm.avshapecollapse(prof32)
        prof10, _ = nm.avgshapes(av["shape"], av["duration"], "cutoffs", 3, 10)
        col10 = nm.avshapecollapse(prof10)
        srow = src[(str(sigma), str(seed))]
        orow = [r for r in rows if r["sigma"] == str(sigma)
                and r["seed"] == str(seed)
                and r["front_end"] == "mp_estimated40_refined_em2"][0]
        entry = {
            "sigma": sigma, "seed": seed, "front_end": "mp_estimated40_refined_em2",
            "ncc_32_recomputed": round(float(col32["sigmaNuZInv"]), 3),
            "ncc_32_in_source_csv": float(srow["inv_svz_collapse"]),
            "ncc_32_n_profiles": len(prof32),
            "ncc_c10_recomputed": round(float(col10["sigmaNuZInv"]), 3),
            "ncc_c10_in_source_csv": float(srow["inv_svz_collapse_c10"]),
            "ncc_c10_n_profiles": len(prof10),
            "our_csv_ncc_collapse": float(orow["ncc_collapse"]),
            "our_csv_ours_collapse": float(orow["inv_svz_collapse"]),
            "ncc_collapse_equals_c10": bool(
                abs(float(orow["ncc_collapse"])
                    - float(srow["inv_svz_collapse_c10"])) < 1e-9),
            "ncc_collapse_equals_32": bool(
                abs(float(orow["ncc_collapse"])
                    - float(srow["inv_svz_collapse"])) < 1e-9),
        }
        check["rows"].append(entry)
        print(f"5b s{sigma} seed{seed}: NCC(3,2) recomputed "
              f"{entry['ncc_32_recomputed']} vs source "
              f"{entry['ncc_32_in_source_csv']}; NCC c10 recomputed "
              f"{entry['ncc_c10_recomputed']} vs source "
              f"{entry['ncc_c10_in_source_csv']}; our CSV ncc_collapse "
              f"{entry['our_csv_ncc_collapse']}", flush=True)
    with open(os.path.join(OUTDIR, "ncc_collapse_check.json"), "w") as f:
        json.dump(check, f, indent=2, default=float)
    print(f"WROTE collapse_curvature.csv/json, ncc_collapse_check.json; "
          f"{curv['n_unidentified']} unidentified rows", flush=True)


if __name__ == "__main__":
    main()
