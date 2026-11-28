#!/usr/bin/env python3
"""Ising (spin) model as a positive control for criticality on the complex
networks used in the branching run (BRANCHING_CONNECTOME_R1).

Reuses the round-1 Tc locator engine (tc_locator/scripts/metropolis_connectome.py
+ metropolis_core.c) by import; does not edit it. New networks only; the
weighted-matrix Tc values in TC_LOCATOR_R1.md (full-1014, s-core, DMN, FPN)
are for the WEIGHTED connectome and do not apply here, because the branching
run uses BINARY edge lists. Every network below is therefore scanned fresh
on its binary adjacency.

Networks (17): the 8 Yeo induced subgraphs, real-1014 (binary degree-matched),
s-core 152 (binary), config-152, lattice-degmatch-169, square lattices
L=13/32/64 (periodic, degree 4), Budapest v30 (1000 edges) and Budapest
Scale5 (thresholded, mean degree 18.6).

Protocol (MAMI / paper, via run_scan_fast):
  - Normalization: MAMI convention, normalize_connectome (mean weight over
    all node pairs, zeros included). Tc is on the normalized scale; absolute
    Tc is NOT comparable across networks (mean row sum scales with N).
    Compare widths/shapes, not Tc points.
  - Pilot: 3 realizations, 2000 sweeps, log grid 0.05x-1.5x the mean-field
    Tc estimate (largest eigenvalue), 8 points. Brackets the peak.
  - Full: 5 realizations, 40000 sweeps, store every sweep, burn-in 500k
    flips (N<=250) or 5M flips (N>250, same rule as tc_locator R1 full-1014).
    Grid: pilot peak x [0.3,0.45,0.6,0.75,0.85,0.95,1.0,1.05,1.15,1.3,1.5,1.8,2.2].
  - Summary: summarize_scan (Tc_chi, Tc_Ch, Tc_chi_fluct, width50/80 chi and
    Ch, curvature). Tc is quoted as the RANGE bounded by the chi, Ch and
    fluctuation-chi peaks, never as a single point where they disagree.
  - chi definition: chi_code = Var(mean spin)/T exactly as the MAMI code
    outputs it; chi_paper = N^2 * chi_code (M is the sum in the paper, the
    mean in the code). Tc (argmax) is identical either way.
  - Same seed_base (20261127) for every network.

Usage (on Beast, from the ising_control dir):
  python3 run_ising_control.py [--networks NAME,...] [--skip-full]
Writes per-network CSV + summary JSON + run meta, and appends to
ising_control_results.csv. Progress is logged to stdout and to run.log.
"""
import argparse
import csv
import json
import os
import sys
import time
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# Beast paths (this script runs on Beast; the VM mirror is synced after).
TC = "/home/reza/zfs-1tb/connectome-neurotycho/tc_locator/scripts"
SYN = "/home/reza/zfs-1tb/connectome-matrix/synthetic"
BRANCH_NET = os.path.join(SYN, "branching", "networks")
sys.path.insert(0, TC)
sys.path.insert(0, SYN)
from metropolis_connectome import (  # noqa: E402
    mean_field_tc_estimate, normalize_connectome, run_scan_fast, summarize_scan)
from synth_common import square_lattice_2d  # noqa: E402

SEED_BASE = 20261127

# name -> loader spec. kind "file": binary edge CSV (node_i,node_j).
# kind "square": periodic 2D lattice with side L.
NETWORKS = {
    "real-1014": dict(kind="file", path=os.path.join(SYN, "real_degree_matched_1014_edges.csv"), n=1014),
    "score-152": dict(kind="file", path=os.path.join(SYN, "score_induced_152_edges.csv"), n=152),
    "config-152": dict(kind="file", path=os.path.join(SYN, "configmodel_score_degseq_152_edges.csv"), n=152),
    "lattice-degmatch-169": dict(kind="file", path=os.path.join(SYN, "lattice_degmatch_169_edges.csv"), n=169),
    "lattice13": dict(kind="square", L=13),
    "lattice32": dict(kind="square", L=32),
    "lattice64": dict(kind="square", L=64),
    "yeo_Visual": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Visual_edges.csv"), n=162),
    "yeo_Somatomotor": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Somatomotor_edges.csv"), n=194),
    "yeo_Dorsal_Attention": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Dorsal_Attention_edges.csv"), n=122),
    "yeo_Salience_Ventral_Attention": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Salience_Ventral_Attention_edges.csv"), n=121),
    "yeo_Limbic": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Limbic_edges.csv"), n=60),
    "yeo_Control_Frontoparietal": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Control_Frontoparietal_edges.csv"), n=129),
    "yeo_Default_Mode": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Default_Mode_edges.csv"), n=212),
    "yeo_Subcortex": dict(kind="file", path=os.path.join(BRANCH_NET, "yeo_Subcortex_edges.csv"), n=14),
    "budapest_v30_1000": dict(kind="file", path=os.path.join(BRANCH_NET, "budapest_v30_1000_edges.csv"), n=480),
    "budapest_scale5_dm186": dict(kind="file", path=os.path.join(BRANCH_NET, "budapest_scale5_dm186_edges.csv"), n=1058),
}

FULL_FACTORS = [0.3, 0.45, 0.6, 0.75, 0.85, 0.95, 1.0, 1.05, 1.15, 1.3, 1.5, 1.8, 2.2]


def robust_mean_field_Tc(Cn):
    """Largest-magnitude eigenvalue of the normalized coupling matrix.

    The locator's power-iteration estimate can return a NEGATIVE value (or a
    wrong magnitude) on bipartite graphs such as square lattices, because the
    spectrum is symmetric (+lam, -lam) and the iteration oscillates instead
    of converging. That produced a NaN pilot grid for lattice32 (lam=-185.7).
    Use scipy eigsh (largest magnitude) which handles bipartite graphs; fall
    back to abs() of the power-iteration value.
    """
    try:
        from scipy import sparse
        from scipy.sparse.linalg import eigsh
        Cs = sparse.csr_matrix(Cn)
        vals = eigsh(Cs, k=1, which="LM", return_eigenvectors=False, maxiter=2000, tol=1e-6)
        lam = float(abs(vals[0]))
        if lam > 0 and np.isfinite(lam):
            return lam
    except Exception:
        pass
    lam = mean_field_tc_estimate(Cn)
    return float(abs(lam))


def load_adj(spec):
    """Binary symmetric adjacency (N,N), zero diagonal, from spec."""
    if spec["kind"] == "square":
        adj_list, _coords = square_lattice_2d(spec["L"], periodic=True)
        # square_lattice_2d returns a neighbor list (one list per node),
        # not a matrix; build the dense binary adjacency.
        n = len(adj_list)
        adj = np.zeros((n, n), dtype=np.float64)
        for i, nbrs in enumerate(adj_list):
            for j in nbrs:
                adj[i, int(j)] = 1.0
        np.fill_diagonal(adj, 0.0)
        return adj
    n = spec["n"]
    adj = np.zeros((n, n), dtype=np.float64)
    with open(spec["path"]) as fh:
        for row in csv.DictReader(fh):
            i, j = int(row["node_i"]), int(row["node_j"])
            adj[i, j] = 1.0
            adj[j, i] = 1.0
    np.fill_diagonal(adj, 0.0)
    return adj


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_network(name, outdir, skip_full=False):
    """Pilot + full scan for one network. Returns the summary dict."""
    spec = NETWORKS[name]
    t_start = time.time()
    log(f"=== {name} ===")
    adj = load_adj(spec)
    n = adj.shape[0]
    n_edges = int(adj.sum() // 2)
    mean_deg = float(adj.sum() / n)
    log(f"N={n} E={n_edges} mean_deg={mean_deg:.3f}")
    Cn, mean_w = normalize_connectome(adj)
    lam = robust_mean_field_Tc(Cn)
    log(f"mean_w={mean_w:.6g} edge_w={1.0/mean_w:.4g} mean-field Tc~{lam:.4g}")
    burn = 500000 if n <= 250 else 5000000
    # ---- pilot: log grid 0.05x-1.5x lam, 8 points, 3 real, 2000 sweeps
    pilot_grid = [float(x) for x in np.exp(np.linspace(np.log(0.05 * lam), np.log(1.5 * lam), 8))]
    log(f"pilot grid: {[round(x, 3) for x in pilot_grid]}")
    pilot_csv = os.path.join(outdir, name + ".pilot.csv")
    rows_p = run_scan_fast(Cn, name, pilot_grid, pilot_csv, n_real=3, n_sweeps=2000,
                           burn_flips=burn, seed_base=SEED_BASE,
                           build_dir=TC)
    summ_p = summarize_scan(rows_p)
    pilot_peak = summ_p["Tc_chi"]
    log(f"pilot: Tc_chi={pilot_peak} chi_peak_code={summ_p['chi_peak_code']:.4g} "
        f"Tc_Ch={summ_p['Tc_Ch']} Tc_fluct={summ_p['Tc_chi_fluct']}")
    # If the pilot peak sits on a grid edge, the bracket failed; widen and redo.
    tries = 0
    while pilot_peak in (pilot_grid[0], pilot_grid[-1]) and tries < 2:
        tries += 1
        lo = pilot_grid[0] / 5.0 if pilot_peak == pilot_grid[0] else pilot_grid[0]
        hi = pilot_grid[-1] * 5.0 if pilot_peak == pilot_grid[-1] else pilot_grid[-1]
        pilot_grid = [float(x) for x in np.exp(np.linspace(np.log(lo), np.log(hi), 8))]
        log(f"pilot peak on grid edge; widening to {[round(x, 3) for x in pilot_grid]}")
        rows_p = run_scan_fast(Cn, name, pilot_grid, pilot_csv, n_real=3, n_sweeps=2000,
                               burn_flips=burn, seed_base=SEED_BASE, build_dir=TC)
        summ_p = summarize_scan(rows_p)
        pilot_peak = summ_p["Tc_chi"]
        log(f"pilot retry {tries}: Tc_chi={pilot_peak}")
    if skip_full:
        result = {"network": name, "N": n, "E": n_edges, "mean_degree": mean_deg,
                  "mean_weight": mean_w, "mean_field_Tc": lam,
                  "pilot_Tc_chi": pilot_peak, "pilot_grid": pilot_grid,
                  "burn_flips": burn, "elapsed_s": round(time.time() - t_start, 1)}
        with open(os.path.join(outdir, name + ".pilot.summary.json"), "w") as fh:
            json.dump(result, fh, indent=2)
        return result
    # ---- full: fine grid around pilot peak, 5 real, 40000 sweeps
    full_grid = sorted({round(pilot_peak * f, 6) for f in FULL_FACTORS})
    log(f"full grid ({len(full_grid)} pts): {[round(x, 3) for x in full_grid]}")
    full_csv = os.path.join(outdir, name + ".full.csv")
    rows_f = run_scan_fast(Cn, name, full_grid, full_csv, n_real=5, n_sweeps=40000,
                           burn_flips=burn, seed_base=SEED_BASE, build_dir=TC)
    summ_f = summarize_scan(rows_f)
    # chi_paper peak = N^2 * chi_code peak (M is the sum in the paper).
    chi_peak_paper = summ_f["chi_peak_code"] * n * n
    result = {
        "network": name, "N": n, "E": n_edges, "mean_degree": mean_deg,
        "mean_weight": mean_w, "mean_field_Tc": lam,
        "Tc_chi": summ_f["Tc_chi"], "chi_peak_code": summ_f["chi_peak_code"],
        "chi_peak_paper": chi_peak_paper,
        "Tc_Ch": summ_f["Tc_Ch"], "Ch_peak_code": summ_f["Ch_peak_code"],
        "Ch_peak_textbook": summ_f["Ch_peak_code"] / 4.0,
        "Tc_chi_fluct": summ_f["Tc_chi_fluct"],
        "chi_fluct_peak_code": summ_f["chi_fluct_peak_code"],
        "Tc_range_lo": min(summ_f["Tc_chi"], summ_f["Tc_Ch"], summ_f["Tc_chi_fluct"]),
        "Tc_range_hi": max(summ_f["Tc_chi"], summ_f["Tc_Ch"], summ_f["Tc_chi_fluct"]),
        "width50_chi": summ_f["width_50"], "width80_chi": summ_f["width_80"],
        "width50_Ch": summ_f["width_50_Ch"], "width80_Ch": summ_f["width_80_Ch"],
        "width50_chi_fluct": summ_f["width_50_chi_fluct"],
        "width80_chi_fluct": summ_f["width_80_chi_fluct"],
        "curvature_normalized": summ_f["curvature_normalized"],
        "pilot_Tc_chi": pilot_peak, "full_grid": full_grid,
        "n_real": 5, "n_sweeps": 40000, "burn_flips": burn,
        "seed_base": SEED_BASE, "elapsed_s": round(time.time() - t_start, 1),
    }
    with open(os.path.join(outdir, name + ".full.summary.json"), "w") as fh:
        json.dump(result, fh, indent=2)
    w50 = result["width50_chi"]
    w50s = f"{w50['width_over_Tc']:.2f}" if w50 is not None else "None"
    log(f"FULL {name}: Tc_chi={result['Tc_chi']} Tc_Ch={result['Tc_Ch']} "
        f"Tc_fluct={result['Tc_chi_fluct']} range={result['Tc_range_lo']}-{result['Tc_range_hi']} "
        f"width50/Tc={w50s} "
        f"elapsed={result['elapsed_s']}s")
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--networks", default=None,
                    help="comma-separated names; default all 17")
    ap.add_argument("--skip-full", action="store_true",
                    help="pilot only (bracket Tc, no full scan)")
    ap.add_argument("--outdir", default=HERE)
    args = ap.parse_args()
    names = [n.strip() for n in args.networks.split(",")] if args.networks else list(NETWORKS)
    for nm in names:
        assert nm in NETWORKS, f"unknown network {nm}"
    os.makedirs(args.outdir, exist_ok=True)
    combined = os.path.join(args.outdir, "ising_control_results.csv")
    have_header = os.path.exists(combined)
    for nm in names:
        try:
            res = run_network(nm, args.outdir, skip_full=args.skip_full)
        except Exception:
            log(f"ERROR {nm}:\n{traceback.format_exc()}")
            with open(os.path.join(args.outdir, "errors.log"), "a") as fh:
                fh.write(f"{nm}\n{traceback.format_exc()}\n")
            continue
        # append one row to the combined CSV
        row = {k: (json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in res.items()}
        with open(combined, "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()))
            if not have_header:
                w.writeheader()
                have_header = True
            w.writerow(row)
        log(f"saved {nm} -> {combined}")
    log("DONE")


if __name__ == "__main__":
    main()
