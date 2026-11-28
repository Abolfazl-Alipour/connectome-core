"""Verify the per-pulse coherence_raster (Reza order 2026-11-27: remove the
segment-argmax / max criteria) against the legacy segment-argmax raster on
the pulse sim (sigma 1.0 critical, seed 12345), same chain as the positive
control: branching sim -> continuous traces (white noise + Gaussian pulses)
-> filter -> z-score -> raster.

Filter is a scipy replication of the documented MNE settings in
pipeline.filter_session_mne (FIR 1-120 Hz Hamming zero-phase + notch at
50/100/150/200/250 Hz), because MNE is not installed on this VM. Both
rasters run on the SAME filtered traces, so the old-vs-new comparison is
exact; only the absolute merge-loss number may shift slightly vs the
MNE-filtered control (recorded 0.729).

T=200000 bins (not 900000) to fit VM memory; float32 throughout.
Metrics: true spikes, detected events, merge loss (1 - segments/spikes),
recall/precision within 2 ms on the same channel, mean avalanche size,
and whether the new raster equals max_raster (propagation adds nothing).
"""
import os
import sys
import time

import numpy as np
from scipy import signal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline
import sim_branching as sb

T = 150000
SIGMA = 1.0
SEED = 12345
LAM = 0.002168  # calibrated lam from run_positive_control.calibrate_lam()


def scipy_filter_mne_replica(X, fs=1000):
    """FIR 1-120 Hz Hamming zero-phase + notch 50/100/150/200/250 Hz."""
    X = np.ascontiguousarray(X, dtype=np.float32)
    taps = signal.firwin(501, [1.0, 120.0], pass_zero=False, fs=fs,
                         window="hamming")
    Xf = signal.filtfilt(taps, [1.0], X, axis=1).astype(np.float32)
    for f0 in (50, 100, 150, 200, 250):
        b, a = signal.iirnotch(f0, Q=30.0, fs=fs)
        Xf = signal.filtfilt(b, a, Xf, axis=1).astype(np.float32)
    mu = Xf.mean(axis=1, keepdims=True)
    sd = Xf.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return ((Xf - mu) / sd).astype(np.float32)


def within_2ms(true_times, det_times):
    """Fraction of true_times with a detected time within 2 ms (same ch)."""
    if len(det_times) == 0:
        return 0.0
    idx = np.searchsorted(det_times, true_times)
    ok = np.zeros(len(true_times), dtype=bool)
    lo = np.clip(idx - 1, 0, len(det_times) - 1)
    hi = np.clip(idx, 0, len(det_times) - 1)
    ok |= np.abs(det_times[lo] - true_times) <= 2
    ok |= np.abs(det_times[hi] - true_times) <= 2
    return float(ok.mean())


def mean_avalanche_size(raster):
    """Avalanches = maximal runs of non-empty 1-ms bins. Returns
    (n_avalanches, mean_size)."""
    active = (raster.sum(axis=0) > 0).astype(np.int8)
    padded = np.concatenate([[0], active, [0]])
    d = np.diff(padded)
    starts = np.flatnonzero(d == 1)
    ends = np.flatnonzero(d == -1)
    sizes = raster.sum(axis=0)
    n_av = len(starts)
    total = int(raster.sum())
    # mean size = total events / n_avalanches
    return n_av, (total / n_av if n_av else float("nan"))


def main():
    t0 = time.time()
    raster, info = sb.simulate_branching(SIGMA, n_units=128, T=T, lam=LAM,
                                         seed=SEED)
    true_spikes = int(raster.sum())
    print(f"sim done {time.time()-t0:.1f}s true_spikes={true_spikes}", flush=True)
    times, units = sb.raster_to_spike_lists(raster)
    del raster
    t1 = time.time()
    X = sb.synthesize_continuous(times, units, n_units=128, T=T,
                                 pulse_sigma_ms=4.0, pulse_amp=6.0, seed=SEED)
    print(f"synthesis done {time.time()-t1:.1f}s", flush=True)
    del times, units
    X = X.astype(np.float32)
    t1 = time.time()
    Z = scipy_filter_mne_replica(X)
    del X
    print(f"filter+zscore done {time.time()-t1:.1f}s", flush=True)

    t1 = time.time()
    R_old = pipeline.coherence_raster_segmax(Z, threshold=4.0, R=0.75)
    print(f"legacy segmax raster done {time.time()-t1:.1f}s "
          f"events={int(R_old.sum())}", flush=True)
    t1 = time.time()
    R_new = pipeline.coherence_raster(Z, threshold=4.0, R=0.75)
    print(f"new per-pulse raster done {time.time()-t1:.1f}s "
          f"events={int(R_new.sum())}", flush=True)
    t1 = time.time()
    R_max = pipeline.max_raster(Z, threshold=4.0)
    print(f"max_raster done {time.time()-t1:.1f}s events={int(R_max.sum())} "
          f"new==max_raster: {bool(np.array_equal(R_new, R_max))}", flush=True)

    # true spike times per channel (re-simulate lists from the saved raster
    # is not possible after del, so rebuild from R_old comparison: use the
    # spike lists via a second cheap simulate is wasteful; instead recover
    # true spikes from the sim info is not stored, so recompute recall from
    # the segment counts below using the original raster rebuilt quickly.
    # Simpler: re-run simulate (fast, ~seconds) to get the spike raster.
    raster2, _ = sb.simulate_branching(SIGMA, n_units=128, T=T, lam=LAM,
                                       seed=SEED)
    times2, units2 = sb.raster_to_spike_lists(raster2)
    del raster2

    def per_channel_metrics(R, label):
        recs, precs = [], []
        for ch in range(128):
            tt = times2[units2 == ch]
            dt = np.flatnonzero(R[ch] > 0)
            if len(tt) == 0:
                continue
            recs.append(within_2ms(tt, dt))
            precs.append(within_2ms(dt, tt))
        n_av, ms = mean_avalanche_size(R)
        print(f"{label}: events={int(R.sum())} recall_2ms={np.mean(recs):.3f} "
              f"precision_2ms={np.mean(precs):.3f} n_avalanches={n_av} "
              f"mean_size={ms:.2f}", flush=True)

    # merge loss (old definition): distinct mean-crossing segments holding
    # a true spike, over true spikes.
    segs_holding = 0
    for ch in range(128):
        bounds = pipeline._segments_for_channel(Z[ch])
        tt = times2[units2 == ch]
        if len(tt) == 0:
            continue
        seg_idx = np.searchsorted(bounds, tt, side="right") - 1
        segs_holding += len(np.unique(seg_idx))
    merge_loss = 1.0 - segs_holding / true_spikes
    print(f"merge_loss (segments holding spikes): {merge_loss:.3f} "
          f"({segs_holding} segments / {true_spikes} spikes)", flush=True)

    per_channel_metrics(R_old, "LEGACY segmax")
    per_channel_metrics(R_new, "NEW per-pulse")
    print(f"total {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
