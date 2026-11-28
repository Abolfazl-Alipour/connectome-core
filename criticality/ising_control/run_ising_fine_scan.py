#!/usr/bin/env python3
"""Fine T-scan near Tc for the Ising criticality battery.

Builds on the control run (ising_control_results.csv Tc_chi). For each
network, scans a fine grid in reduced temperature t = (T-Tc)/Tc around
Tc_chi, so beta (|M| ~ |t|^beta, T<Tc) and gamma (chi ~ |t|^-gamma, T>Tc)
can be fit cleanly, and so the lattice FSS/collapse has dense data.

Two inits: T < Tc uses init="ordered" (all +1), which avoids the frozen-
domain trap that random init + short burn hits at low T (control run:
lattice32 |M|=0.707 at t=-0.7, lattice64 |M| non-monotonic below Tc).
T >= Tc uses init="random". The two halves are merged into one CSV.

Burn-in is scaled up vs the control run, because critical slowing down
(tau ~ L^z, z~2.17) makes the control burn (5M flips = 1220 sweeps at
N=4096) far too short near Tc for lattice64.

Usage (on Beast, from the ising_control dir):
  python3 run_ising_fine_scan.py [--networks NAME,...] [--outdir DIR]
Writes {name}.fine.csv per network (21 T points x 5 realizations).
Skips a network if its .fine.csv already exists.
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TC = "/home/reza/zfs-1tb/connectome-neurotycho/tc_locator/scripts"
sys.path.insert(0, TC)
sys.path.insert(0, HERE)
from metropolis_connectome import run_scan_fast  # noqa: E402
from run_ising_control import NETWORKS, load_adj, normalize_connectome  # noqa: E402

SEED_BASE = 20261127

# Reduced-temperature grid (21 points). Denser near Tc.
T_GRID = [-0.30, -0.25, -0.20, -0.16, -0.12, -0.09, -0.06, -0.04, -0.025,
          -0.015, 0.0,
          0.015, 0.025, 0.04, 0.06, 0.09, 0.12, 0.16, 0.20, 0.25, 0.30]

# network -> (n_sweeps, burn_flips). Lattices get longer runs (critical
# slowing down). Brain networks keep the control protocol, with a burn bump
# for the two largest.
SCAN_SETTINGS = {
    "lattice13": (40000, 5_000_000),
    "lattice32": (100000, 20_000_000),
    "lattice64": (100000, 25_000_000),
    "real-1014": (40000, 10_000_000),
    "budapest_scale5_dm186": (40000, 10_000_000),
}

DEFAULT_SETTINGS = (40000, 500_000)   # N<=250 control burn
DEFAULT_SETTINGS_LARGE = (40000, 5_000_000)  # N>250 control burn


def settings_for(name, n):
    if name in SCAN_SETTINGS:
        return SCAN_SETTINGS[name]
    return DEFAULT_SETTINGS_LARGE if n > 250 else DEFAULT_SETTINGS


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_fine(name, outdir, tc_chi):
    """Fine scan for one network. Returns the merged row list."""
    spec = NETWORKS[name]
    adj = load_adj(spec)
    n = adj.shape[0]
    n_sweeps, burn = settings_for(name, n)
    # T grid from reduced temperature
    T_all = sorted({round(tc_chi * (1.0 + t), 6) for t in T_GRID})
    T_lo = [T for T in T_all if T < tc_chi]
    T_hi = [T for T in T_all if T >= tc_chi]
    log(f"=== {name} === N={n} Tc_ref={tc_chi:.4g} "
        f"sweeps={n_sweeps} burn={burn} Tpts={len(T_all)} "
        f"({len(T_lo)} lo + {len(T_hi)} hi)")
    Cn, mean_w = normalize_connectome(adj)
    rows = []
    # Below Tc: ordered init (avoids frozen domains).
    if T_lo:
        lo_csv = os.path.join(outdir, name + ".fine_lo.csv")
        r = run_scan_fast(Cn, name, T_lo, lo_csv, n_real=5,
                          n_sweeps=n_sweeps, burn_flips=burn,
                          seed_base=SEED_BASE, build_dir=TC, init="ordered")
        rows.extend(r)
        log(f"  lo done ({len(T_lo)} T, ordered init)")
    # At/above Tc: random init.
    if T_hi:
        hi_csv = os.path.join(outdir, name + ".fine_hi.csv")
        r = run_scan_fast(Cn, name, T_hi, hi_csv, n_real=5,
                          n_sweeps=n_sweeps, burn_flips=burn,
                          seed_base=SEED_BASE, build_dir=TC, init="random")
        rows.extend(r)
        log(f"  hi done ({len(T_hi)} T, random init)")
    # Merge into one CSV, sorted by T then realization.
    rows.sort(key=lambda r: (r["T"], r["realization"]))
    out_csv = os.path.join(outdir, name + ".fine.csv")
    cols = ["network", "T", "G", "realization", "chi_code", "varM_mean",
            "Ch_code", "varE_code", "mean_M", "mean_absM", "mean_E_code",
            "lag1_M", "lag1_E", "n_samples", "chi_code_h1", "chi_code_h2",
            "Ch_code_h1", "Ch_code_h2", "mean_absM_h1", "mean_absM_h2"]
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    meta = {"network": name, "N": n, "Tc_ref": tc_chi, "T_grid_t": T_GRID,
            "n_sweeps": n_sweeps, "burn_flips": burn, "n_real": 5,
            "seed_base": SEED_BASE, "init": "ordered below Tc, random at/above",
            "n_rows": len(rows)}
    with open(os.path.join(outdir, name + ".fine.meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    log(f"  saved {out_csv} ({len(rows)} rows)")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--networks", default=None,
                    help="comma-separated names; default all fine-scan networks")
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--results-csv",
                    default=os.path.join(HERE, "ising_control_results.csv"))
    args = ap.parse_args()
    # Tc_ref from the control run.
    tc = {}
    with open(args.results_csv) as fh:
        for row in csv.DictReader(fh):
            tc[row["network"]] = float(row["Tc_chi"])
    # Default network list: the 3 lattices + brain networks with a
    # well-localised peak. Subcortex (N=14) excluded: too small for a bulk Tc.
    default_names = [
        "lattice13", "lattice32", "lattice64",
        "real-1014", "score-152", "config-152", "lattice-degmatch-169",
        "budapest_v30_1000", "budapest_scale5_dm186",
        "yeo_Visual", "yeo_Somatomotor", "yeo_Dorsal_Attention",
        "yeo_Salience_Ventral_Attention", "yeo_Default_Mode",
        "yeo_Limbic", "yeo_Control_Frontoparietal",
    ]
    names = ([n.strip() for n in args.networks.split(",")]
             if args.networks else default_names)
    for nm in names:
        assert nm in NETWORKS, f"unknown network {nm}"
        assert nm in tc, f"no Tc_chi for {nm} in {args.results_csv}"
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()
    for nm in names:
        out_csv = os.path.join(args.outdir, nm + ".fine.csv")
        if os.path.exists(out_csv):
            log(f"SKIP {nm} (already exists: {out_csv})")
            continue
        try:
            run_fine(nm, args.outdir, tc[nm])
        except Exception:
            import traceback
            log(f"ERROR {nm}:\n{traceback.format_exc()}")
            with open(os.path.join(args.outdir, "fine_errors.log"), "a") as fh:
                fh.write(f"{nm}\n{traceback.format_exc()}\n")
    log(f"DONE in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
