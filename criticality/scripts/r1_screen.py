# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""R1 step 2: screen fix candidates on ONE seed (critical sigma 1.0, seed 12345).

All candidates are applied to the SAME shared filtered trace
(positive_control_r1/Z_s1.0_seed12345.npy). For each candidate: event
recovery fraction (within 2 ms, same channel, vs the saved spike raster),
false-positive fraction, event count, and mean avalanche size (avprops,
no fit). Fits run in the next script (r1_fit_screen.py) on the survivors.

Candidates: (a) max, (b) max_prop_thresh, (c) seg_prop_thresh,
(d) findpeaks prom 1.0 / 2.0, (e) mp_known (full +-100 ms and +-40 ms
templates), (e-w) wiener grid, (f) mp_estimated (+-40 ms template).
Outputs: positive_control_r1/screen_recovery.json,
screen_rasters/*.npy, screen.log.
"""

import json
import os
import sys
import time

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
OUT = os.path.join(BASE, "positive_control_r1")
os.makedirs(os.path.join(OUT, "screen_rasters"), exist_ok=True)

import ncc_matlab as nm
import pipeline
import r1_preprocessing as r1


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def mean_size(R):
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", "screen")
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    durs = np.asarray(av["duration"])
    return {"n_avalanches": int(len(sizes)),
            "mean_size": float(np.mean(sizes)) if len(sizes) else None,
            "max_size": int(np.max(sizes)) if len(sizes) else 0,
            "mean_duration": float(np.mean(durs)) if len(durs) else None}


def record(name, R, Rtrue, out):
    rec = r1.recovery_metrics(R, Rtrue)
    rec.update(mean_size(R))
    out[name] = rec
    log(f"{name}: n_det={rec['n_det']} recall={rec['recall']:.3f} "
        f"precision={rec['precision']:.3f} mean_size={rec['mean_size']:.2f} "
        f"n_av={rec['n_avalanches']}")
    np.save(os.path.join(OUT, "screen_rasters", f"{name}.npy"),
            R.astype(np.int8))
    return rec


def main():
    t0 = time.time()
    Z = np.load(os.path.join(OUT, "Z_s1.0_seed12345.npy")).astype(np.float64)
    sd = np.load(os.path.join(OUT, "sd_s1.0_seed12345.npy"))
    Rtrue = np.load(os.path.join(
        BASE, "positive_control", "rasters",
        "sim_s1.0_seed12345_pathB_spike_raster.npy"))
    kn = np.load(os.path.join(OUT, "kernel_known.npz"))
    s_known = kn["shape"]
    P_ch = kn["P_ch"]
    ke = np.load(os.path.join(OUT, "kernel_estimated.npz"))
    s_est = ke["shape"]
    out = {}

    # (a) max_raster
    t1 = time.time()
    record("a_max", pipeline.max_raster(Z, threshold=4.0), Rtrue, out)
    log(f"  (a) took {time.time()-t1:.1f}s")

    # (b) max + propagation with threshold check
    t1 = time.time()
    record("b_max_prop_thresh", r1.raster_max_prop_thresh(Z), Rtrue, out)
    log(f"  (b) took {time.time()-t1:.1f}s")

    # (c) segment + propagation with threshold check
    t1 = time.time()
    record("c_seg_prop_thresh", r1.raster_seg_prop_thresh(Z), Rtrue, out)
    log(f"  (c) took {time.time()-t1:.1f}s")

    # (d) find_peaks, prominence 1.0 and 2.0
    for prom in (1.0, 2.0):
        t1 = time.time()
        record(f"d_findpeaks_prom{prom}",
               r1.raster_findpeaks(Z, prominence=prom), Rtrue, out)
        log(f"  (d prom {prom}) took {time.time()-t1:.1f}s")

    # (e) matched pursuit, known kernel, full +-100 ms template
    t1 = time.time()
    Rmp, amps, niter = r1.matched_pursuit_raster(Z, s_known, thr=4.0)
    rec = record("e_mp_known100", Rmp, Rtrue, out)
    rec["n_mp_iter"] = int(niter)
    rec["amp_median"] = float(np.median(amps))
    rec["amp_p90"] = float(np.quantile(amps, 0.90))
    log(f"  (e mp100) took {time.time()-t1:.1f}s amps median={rec['amp_median']:.2f} p90={rec['amp_p90']:.2f}")

    # (e) matched pursuit, known kernel truncated to +-40 ms (fair vs (f))
    s_known40 = s_known[60:141]  # 201-long, centre 100 -> +-40 ms
    t1 = time.time()
    Rmp40, amps40, _ = r1.matched_pursuit_raster(Z, s_known40, thr=4.0)
    rec = record("e_mp_known40", Rmp40, Rtrue, out)
    rec["amp_median"] = float(np.median(amps40))
    log(f"  (e mp40) took {time.time()-t1:.1f}s")

    # (f) matched pursuit, estimated kernel (+-40 ms)
    t1 = time.time()
    Rmpe, ampse, _ = r1.matched_pursuit_raster(Z, s_est, thr=4.0)
    rec = record("f_mp_estimated40", Rmpe, Rtrue, out)
    rec["amp_median"] = float(np.median(ampse))
    log(f"  (f) took {time.time()-t1:.1f}s")

    # (e-w) Wiener grid (known kernel, full +-100 ms), batched FFT
    best = None
    for lam_rel in (1e-4, 1e-3, 1e-2, 1e-1):
        for theta in (0.3, 0.4, 0.5):
            t1 = time.time()
            Rw, _ = r1.wiener_raster(Z, s_known, P_ch,
                                    lam_rel=lam_rel, theta=theta)
            rec = r1.recovery_metrics(Rw, Rtrue)
            rec.update(mean_size(Rw))
            key = f"e-wiener_lam{lam_rel}_th{theta}"
            out[key] = rec
            log(f"{key}: n_det={rec['n_det']} recall={rec['recall']:.3f} "
                f"precision={rec['precision']:.3f} mean_size={rec['mean_size']:.2f} "
                f"({time.time()-t1:.1f}s)")
            f1 = (2 * rec["recall"] * rec["precision"]
                  / (rec["recall"] + rec["precision"]))
            if best is None or f1 > best[0]:
                best = (f1, key, Rw)
    np.save(os.path.join(OUT, "screen_rasters", f"{best[1]}.npy"),
            best[2].astype(np.int8))
    out["wiener_best"] = best[1]
    log(f"Wiener best: {best[1]} F1={best[0]:.3f}")
    # Varley reference (round 0) recovery, for the table
    Rref = np.load(os.path.join(
        BASE, "positive_control", "rasters",
        "sim_s1.0_seed12345_pathB_coherence.npy"))
    rec = r1.recovery_metrics(Rref, Rtrue)
    rec.update(mean_size(Rref))
    out["ref_varley_pathB"] = rec
    log(f"ref_varley_pathB: n_det={rec['n_det']} recall={rec['recall']:.3f} "
        f"precision={rec['precision']:.3f} mean_size={rec['mean_size']:.2f}")

    with open(os.path.join(OUT, "screen_recovery.json"), "w") as f:
        json.dump(out, f, indent=2)
    log(f"DONE ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()
