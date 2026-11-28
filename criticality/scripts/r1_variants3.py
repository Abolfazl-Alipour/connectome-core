# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""R1 step 2d: final screen variants before the full run.

- mp_known100_refined_asym_thr3.5: asymmetric splits at the lower
  threshold (thr 3.5 beat thr 4.0 for symmetric refined: 0.706 vs 0.695).
- mp_estimated40_refined_em2a_asym: EM round-2 kernel + asymmetric
  splits (the best transferable combination: the one that can go to
  monkey data).
Outputs: screen_rasters/<name>.npy, variants3_recovery.json (merged into
screen_recovery.json), variants3.log.
"""

import json
import os
import sys
import time

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
OUT = os.path.join(BASE, "positive_control_r1")

import ncc_matlab as nm
import r1_preprocessing as r1
import r1_variants as r1v
from r1_variants2 import estimate_kernel_from_events


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def mean_size(R):
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", "variants3")
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    return {"n_avalanches": int(len(sizes)),
            "mean_size": float(np.mean(sizes)) if len(sizes) else None}


def record(name, R, Rtrue, out):
    rec = r1.recovery_metrics(R, Rtrue)
    rec.update(mean_size(R))
    out[name] = rec
    log(f"{name}: n_det={rec['n_det']} recall={rec['recall']:.3f} "
        f"precision={rec['precision']:.3f} mean_size={rec['mean_size']:.2f}")
    np.save(os.path.join(OUT, "screen_rasters", f"{name}.npy"),
            R.astype(np.int8))
    return rec


def main():
    t0 = time.time()
    Z = np.load(os.path.join(OUT, "Z_s1.0_seed12345.npy")).astype(np.float64)
    Rtrue = np.load(os.path.join(
        BASE, "positive_control", "rasters",
        "sim_s1.0_seed12345_pathB_spike_raster.npy"))
    kn = np.load(os.path.join(OUT, "kernel_known.npz"))
    s_known = kn["shape"]
    k2a = np.load(os.path.join(OUT, "kernel_estimated_v2a.npz"))
    s_v2a = k2a["shape"]
    out = {}

    t1 = time.time()
    R, _ev = r1v.mp_refined_raster(Z, s_known, thr=3.5, split_min=9.0,
                                   asym=True)
    record("mp_known100_refined_asym_thr3.5", R, Rtrue, out)
    log(f"  asym thr3.5 took {time.time()-t1:.1f}s")

    t1 = time.time()
    R, _ev = r1v.mp_refined_raster(Z, s_v2a, thr=4.0, split_min=9.0,
                                   asym=True)
    record("mp_estimated40_refined_em2a_asym", R, Rtrue, out)
    log(f"  em2a asym took {time.time()-t1:.1f}s")

    with open(os.path.join(OUT, "variants3_recovery.json"), "w") as f:
        json.dump(out, f, indent=2)
    sp = os.path.join(OUT, "screen_recovery.json")
    if os.path.exists(sp):
        merged = json.load(open(sp))
        merged.update(out)
        json.dump(merged, open(sp, "w"), indent=2)
    log(f"DONE ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()
