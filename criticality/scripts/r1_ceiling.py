# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""R1 step 1: theoretical ceiling + build the single shared filtered trace.

1. From the saved spike rasters (critical 1.0, sub 0.9, super 1.1, 3 seeds
   each): same-unit ISI distribution, overall and within the same
   avalanche. Two equal Gaussian pulses (sigma 4 ms) sum to a unimodal
   hump when separated by < 2*sigma = 8 ms, so no threshold / local-max
   method can separate those spikes in principle. The same bound is
   recomputed with the effective post-filter pulse width.
2. Build the ONE shared filtered trace for the screen: critical sigma 1.0
   seed 12345, re-synthesised from the saved spike raster with the round-0
   synthesis (seed=12345), MNE filter + z-score. Save Z (float32) and the
   per-channel pre-zscore SDs (needed to put the known kernel in z units).
3. Measure the known effective kernel and the data-estimated kernel;
   self-test the matched-filter alignment on a toy trace.
Outputs: positive_control_r1/ceiling.json, Z_s1.0_seed12345.npy,
sd_s1.0_seed12345.npy, kernel_known.npz, kernel_estimated.npz,
ceiling.log.
"""

import json
import os
import sys
import time

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
OUT = os.path.join(BASE, "positive_control_r1")
os.makedirs(OUT, exist_ok=True)

import pipeline
import r1_preprocessing as r1
import sim_branching as sb


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def main():
    t0 = time.time()
    res = {}

    # ---- 1. ISI ceiling on all 9 saved spike rasters ----
    res["isi"] = {}
    for sigma in (1.0, 0.9, 1.1):
        for seed in (12345, 999, 777):
            tag = f"s{sigma}_seed{seed}"
            p = os.path.join(BASE, "positive_control", "rasters",
                             f"sim_{tag}_pathB_spike_raster.npy")
            R = np.load(p)
            c = r1.isi_ceiling(R)
            res["isi"][tag] = c
            log(f"ISI {tag}: n={c['n_spikes']} "
                f"nn<=2ms same-av={c['frac_nn_le_2ms_same_av']:.3f} "
                f"nn<=5ms={c['frac_nn_le_5ms_same_av']:.3f} "
                f"nn<=8ms={c['frac_nn_le_8ms_same_av']:.3f} "
                f"nn<=12ms={c['frac_nn_le_12ms_same_av']:.3f} "
                f"in-cluster8={c['frac_in_cluster8']:.3f}")
            del R

    # ---- 2. shared filtered trace, critical seed 12345 ----
    tag = "s1.0_seed12345"
    Rp = os.path.join(BASE, "positive_control", "rasters",
                      f"sim_{tag}_pathB_spike_raster.npy")
    Rtrue = np.load(Rp)
    times, units = sb.raster_to_spike_lists(Rtrue)
    log(f"spike raster {tag}: {int(Rtrue.sum())} events")
    t1 = time.time()
    X = sb.synthesize_continuous(times, units, n_units=128, T=900000,
                                 pulse_sigma_ms=4.0, pulse_amp=6.0,
                                 seed=12345)
    del times, units
    log(f"synthesis done ({time.time() - t1:.1f}s)")
    # filter WITHOUT z-score first so we keep the per-channel SDs
    Xf = pipeline.filter_session_mne(X, zscore=False)
    del X
    sd = Xf.std(axis=1)
    Z = (Xf - Xf.mean(axis=1, keepdims=True)) / sd[:, None]
    del Xf
    log(f"MNE filter done ({time.time() - t1:.1f}s); "
        f"per-channel filtered SD median={float(np.median(sd)):.3f} "
        f"range=[{float(sd.min()):.3f},{float(sd.max()):.3f}]")
    np.save(os.path.join(OUT, "Z_s1.0_seed12345.npy"),
            Z.astype(np.float32))
    np.save(os.path.join(OUT, "sd_s1.0_seed12345.npy"), sd)
    res["z_sd"] = {"median": float(np.median(sd)),
                   "min": float(sd.min()), "max": float(sd.max())}
    # true-spike peak heights in z units (diagnostic B replication)
    pk = []
    for ch in range(128):
        tt = np.flatnonzero(Rtrue[ch] > 0)
        pk.append(np.abs(Z[ch][tt]))
    pk = np.concatenate(pk)
    res["true_peak_z"] = {"median": float(np.median(pk)),
                          "p10": float(np.quantile(pk, 0.10)),
                          "p90": float(np.quantile(pk, 0.90))}
    log(f"true spike |z| at spike time: median={res['true_peak_z']['median']:.2f} "
        f"p10={res['true_peak_z']['p10']:.2f}")

    # ---- 3. known kernel ----
    s_known, peak_raw, e_frac = r1.known_kernel_shape(half_ms=100)
    P_ch = peak_raw / sd  # isolated pulse peak in z units, per channel
    np.savez(os.path.join(OUT, "kernel_known.npz"),
             shape=s_known, peak_raw=peak_raw, P_ch=P_ch,
             energy_frac_in_window=e_frac)
    fwhm = r1.kernel_fwhm_ms(s_known)
    res["kernel_known"] = {
        "peak_raw": peak_raw, "P_ch_median": float(np.median(P_ch)),
        "P_ch_range": [float(P_ch.min()), float(P_ch.max())],
        "energy_frac_in_+-100ms": e_frac,
        "fwhm_ms": float(fwhm),
        "sigma_eff_ms": float(fwhm / 2.354820045),
        "unimodal_threshold_ms": float(2 * fwhm / 2.354820045),
        "len_ms": int(len(s_known))}
    log(f"known kernel: peak_raw={peak_raw:.2f} P_ch median={np.median(P_ch):.2f} "
        f"FWHM={fwhm:.1f} ms sigma_eff={fwhm/2.35482:.2f} ms "
        f"unimodal threshold={2*fwhm/2.35482:.2f} ms energy_frac={e_frac:.4f}")

    # ---- 4. estimated kernel (from the trace itself) ----
    s_est, peak_z, n_win, diag = r1.estimate_kernel(
        Z, thr=4.0, iso_ms=60, half_ms=40)
    np.savez(os.path.join(OUT, "kernel_estimated.npz"),
             shape=s_est, peak_z=peak_z, n_windows=n_win)
    # correlation between estimated and known shapes over +-40 ms
    sl = slice(100 - 40, 100 + 41)
    corr = float(np.corrcoef(s_known[sl], s_est)[0, 1])
    res["kernel_estimated"] = {"n_windows": n_win, "peak_z": peak_z,
                               "median_peak_z": diag["median_peak_z"],
                               "fwhm_ms": float(r1.kernel_fwhm_ms(s_est)),
                               "corr_with_known_+-40ms": corr,
                               "len_ms": int(len(s_est))}
    log(f"estimated kernel: n_windows={n_win} peak_z={peak_z:.2f} "
        f"FWHM={r1.kernel_fwhm_ms(s_est):.1f} ms corr_with_known={corr:.3f}")

    # ---- 5. matched-filter alignment self-test ----
    toy = np.zeros((1, 5000))
    # single isolated pulse: known shape scaled to peak 13, at t=2500
    toy[0, 2500 - 100:2500 + 101] += 13.0 * s_known
    # pair 5 ms apart at t=3500 and 3505
    toy[0, 3500 - 100:3500 + 101] += 13.0 * s_known
    toy[0, 3505 - 100:3505 + 101] += 13.0 * s_known
    Rm, amps, _ = r1.matched_pursuit_raster(toy, s_known, thr=4.0)
    det = np.flatnonzero(Rm[0] > 0).tolist()
    res["mp_selftest"] = {"detected": det, "amplitudes": [round(float(a), 2)
                                                          for a in amps]}
    log(f"MP self-test: detected={det} amps={[round(float(a),2) for a in amps]} "
        f"(expect ~[2500, 3500, 3505] with amps ~13)")
    del Rtrue, Z

    with open(os.path.join(OUT, "ceiling.json"), "w") as f:
        json.dump(res, f, indent=2)
    log(f"DONE ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()
