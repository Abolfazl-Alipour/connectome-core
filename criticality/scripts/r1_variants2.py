# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""R1 step 2c: asymmetric splits + EM kernel re-estimation.

1. Asymmetric splits (r1_variants, asym=True): split candidates are all
   (t-d1, t+d2) with d1, d2 in 1..5. Toy test first: the 5 ms pair at
   3500/3505 about midpoint 3502 needs offsets -2/+3.
2. EM kernel: re-estimate the pulse kernel from the REFINED event list
   (windows aligned at deconvolved event times, isolated events with
   amplitude in the single-pulse band), then re-run refined MP with the
   improved kernel. This is the step that could close the known-vs-
   estimated gap (screen: refined known 0.695 vs refined estimated 0.529)
   and is the only kernel path that transfers to monkey data.
   Two v2 sources are tested: events from refined-MP-with-v1-kernel and
   events from plain-MP-with-v1-kernel.
Outputs: positive_control_r1/screen_rasters/<name>.npy,
variants2_recovery.json (merged into screen_recovery.json), variants2.log.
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


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def estimate_kernel_from_events(Z, events, half_ms=40, iso_ms=60,
                                amp_lo=4.5, amp_hi=8.0):
    """Average trace windows aligned at DECONVOLVED event times (not at
    local maxima: no peak-picking bias). Keep events with no neighbour
    within iso_ms on the same channel and amplitude in [amp_lo, amp_hi]
    (the single-pulse band; the isolated-pulse median is ~6.1 in z).
    Returns (s peak-normalised, peak_z, n_windows, diag)."""
    n_ch, T = Z.shape
    wins = []
    for ch in range(n_ch):
        ev = events[ch]
        tt = np.array([t for t, _ in ev])
        for j, (t, a) in enumerate(ev):
            if not (amp_lo <= a <= amp_hi):
                continue
            if len(tt) > 1 and np.min(np.abs(np.delete(tt, j) - t)) <= iso_ms:
                continue
            if t < half_ms or t >= T - half_ms:
                continue
            wins.append(Z[ch, t - half_ms:t + half_ms + 1])
    if not wins:
        raise ValueError("estimate_kernel_from_events: no windows")
    W = np.array(wins)
    avg = W.mean(axis=0)
    avg = avg - np.median(np.concatenate([avg[:5], avg[-5:]]))
    peak_z = float(np.max(avg))
    s = avg / peak_z
    return s, peak_z, len(wins), {"amp_lo": amp_lo, "amp_hi": amp_hi,
                                  "iso_ms": iso_ms}


def mean_size(R):
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", "variants2")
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
    ke = np.load(os.path.join(OUT, "kernel_estimated.npz"))
    s_est_v1 = ke["shape"]
    out = {}

    # ---- toy test: asymmetric split must hit 3500/3505 exactly ----
    toy = np.zeros((1, 5000))
    toy[0, 2500 - 100:2500 + 101] += 13.0 * s_known
    toy[0, 3500 - 100:3500 + 101] += 13.0 * s_known
    toy[0, 3505 - 100:3505 + 101] += 13.0 * s_known
    _, ev0 = r1.mp_events_per_channel(toy, s_known, 4.0)
    ev = r1v.refine_channel(toy[0], s_known, 4.0, ev0[0], split_min=9.0,
                            asym=True)
    log(f"TOY asym: greedy={ev0[0]} refined={[(t, round(a, 2)) for t, a in ev]}")
    out["toy_asym"] = {"greedy": ev0[0],
                       "refined": [(int(t), float(a)) for t, a in ev]}

    # ---- asymmetric splits, known kernel ----
    t1 = time.time()
    R, _ev = r1v.mp_refined_raster(Z, s_known, thr=4.0, split_min=9.0,
                                   asym=True)
    record("mp_known100_refined_asym", R, Rtrue, out)
    log(f"  asym known took {time.time()-t1:.1f}s")

    # ---- EM round 2a: v2 kernel from refined-MP-with-v1 events ----
    Rref, ev_ref = r1v.mp_refined_raster(Z, s_est_v1, thr=4.0, split_min=9.0)
    s_v2a, pk2a, n2a, dg2a = estimate_kernel_from_events(Z, ev_ref)
    corr_a = float(np.corrcoef(s_known[60:141], s_v2a)[0, 1])
    log(f"EM v2a: n_windows={n2a} peak_z={pk2a:.2f} corr_with_known={corr_a:.4f} "
        f"(v1 corr was 0.9966)")
    np.savez(os.path.join(OUT, "kernel_estimated_v2a.npz"),
             shape=s_v2a, peak_z=pk2a, n_windows=n2a)
    out["em_v2a_kernel"] = {"n_windows": n2a, "peak_z": pk2a,
                            "corr_with_known": corr_a}
    t1 = time.time()
    R, _ev = r1v.mp_refined_raster(Z, s_v2a, thr=4.0, split_min=9.0)
    record("mp_estimated40_refined_em2a", R, Rtrue, out)
    log(f"  em2a refined took {time.time()-t1:.1f}s")

    # ---- EM round 2b: v2 kernel from plain-MP-with-v1 events ----
    _, ev_plain = r1.mp_events_per_channel(Z, s_est_v1, 4.0)
    s_v2b, pk2b, n2b, dg2b = estimate_kernel_from_events(Z, ev_plain)
    corr_b = float(np.corrcoef(s_known[60:141], s_v2b)[0, 1])
    log(f"EM v2b: n_windows={n2b} peak_z={pk2b:.2f} corr_with_known={corr_b:.4f}")
    np.savez(os.path.join(OUT, "kernel_estimated_v2b.npz"),
             shape=s_v2b, peak_z=pk2b, n_windows=n2b)
    out["em_v2b_kernel"] = {"n_windows": n2b, "peak_z": pk2b,
                            "corr_with_known": corr_b}
    t1 = time.time()
    R, _ev = r1v.mp_refined_raster(Z, s_v2b, thr=4.0, split_min=9.0)
    record("mp_estimated40_refined_em2b", R, Rtrue, out)
    log(f"  em2b refined took {time.time()-t1:.1f}s")

    with open(os.path.join(OUT, "variants2_recovery.json"), "w") as f:
        json.dump(out, f, indent=2)
    sp = os.path.join(OUT, "screen_recovery.json")
    if os.path.exists(sp):
        merged = json.load(open(sp))
        merged.update(out)
        json.dump(merged, open(sp, "w"), indent=2)
    log(f"DONE ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()
