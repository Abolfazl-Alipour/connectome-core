# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""Diagnostic: MP amplitude stats per kernel + toy result from variants log."""
import json
import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
import r1_preprocessing as r1

d = json.load(open(os.path.join(BASE, "positive_control_r1",
                                "variants_recovery.json")))
print("TOY greedy:", d["toy_refined"]["greedy"])
print("TOY refined:", d["toy_refined"]["refined"])

Z = np.load(os.path.join(BASE, "positive_control_r1",
                         "Z_s1.0_seed12345.npy")).astype(np.float64)
kn = np.load(os.path.join(BASE, "positive_control_r1", "kernel_known.npz"))
s_known = kn["shape"]
ke = np.load(os.path.join(BASE, "positive_control_r1",
                          "kernel_estimated.npz"))
s_est = ke["shape"]
for name, s in [("known100", s_known), ("known40", s_known[60:141]),
                ("est40", s_est)]:
    _, ev = r1.mp_events_per_channel(Z, s, 4.0)
    amps = np.array([a for ch in ev for _, a in ch])
    iso = []
    for ch in ev:
        tt = np.array([t for t, _ in ch])
        for j, (t, a) in enumerate(ch):
            if len(tt) == 1 or np.min(np.abs(np.delete(tt, j) - t)) > 60:
                iso.append(a)
    iso = np.array(iso)
    print(f"{name}: n_ev={len(amps)} amp median={np.median(amps):.2f} "
          f"p25={np.quantile(amps, 0.25):.2f} p75={np.quantile(amps, 0.75):.2f} "
          f"frac>=9={np.mean(amps >= 9):.3f} frac>=11={np.mean(amps >= 11):.3f}")
    print(f"   isolated: n={len(iso)} median={np.median(iso):.2f} "
          f"p10={np.quantile(iso, 0.10):.2f} p90={np.quantile(iso, 0.90):.2f}")
