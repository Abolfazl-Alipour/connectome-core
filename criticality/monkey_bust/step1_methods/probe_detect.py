"""Probe (Worker 1B): one Path B cell, all detection methods, metrics only (no fit).
Validates detection code + MF scales before the full fitted run.
Cell: sigma=1.0, seed=12345. Same sim/traces/MNE filter as run_pathb_new_raster.py.
"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
N_UNITS, T_BINS = 128, 900000
LAM = 0.002167990345216329
PULSE_SIGMA_MS, PULSE_AMP = 4.0, 6.0

def log(m): print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)

def within_2ms(tt, dt):
    if len(dt)==0 or len(tt)==0: return 0.0
    idx = np.searchsorted(dt, tt)
    ok = np.zeros(len(tt), dtype=bool)
    lo = np.clip(idx-1, 0, len(dt)-1); hi = np.clip(idx, 0, len(dt)-1)
    ok |= np.abs(dt[lo]-tt) <= 2; ok |= np.abs(dt[hi]-tt) <= 2
    return float(ok.mean())

def mean_avalanche_size(raster):
    active = (raster.sum(axis=0) > 0).astype(np.int8)
    padded = np.concatenate([[0], active, [0]])
    d = np.diff(padded); starts = np.flatnonzero(d==1)
    n_av = len(starts); total = int(raster.sum())
    return n_av, (total/n_av if n_av else float("nan"))

def per_channel_metrics(R, times, units):
    recs, precs = [], []
    for ch in range(R.shape[0]):
        tt = times[units==ch]; dt = np.flatnonzero(R[ch]>0)
        if len(tt)==0: continue
        recs.append(within_2ms(tt, dt)); precs.append(within_2ms(dt, tt))
    return float(np.mean(recs)), float(np.mean(precs))

def report(name, R, times, units, true_ms_counts):
    t0=time.time()
    rec, prec = per_channel_metrics(R, times, units)
    n_av, ms = mean_avalanche_size(R)
    log(f"  {name}: events={int(R.sum())} ev/true={R.sum()/len(times):.3f} "
        f"recall={rec:.3f} precision={prec:.3f} n_av={n_av} mean_size={ms:.2f} "
        f"(true_counts={true_ms_counts:.1f}) ({time.time()-t0:.1f}s)")
    return rec, prec, n_av, ms

import sim_branching as sb, pipeline
sigma, seed = 1.0, 12345
t0=time.time()
raster, info = sb.simulate_branching(sigma, n_units=N_UNITS, T=T_BINS, lam=LAM, seed=seed)
true_spikes = int(raster.sum())
true_n_av, true_ms_raster = mean_avalanche_size(raster)
log(f"sim done {time.time()-t0:.1f}s true={true_spikes} true_mean_counts={info['mean_size_counts']:.2f} true_mean_raster={true_ms_raster:.2f} true_n_av={true_n_av}")
times, units = sb.raster_to_spike_lists(raster)
t1=time.time()
X = sb.synthesize_continuous(times, units, n_units=N_UNITS, T=T_BINS, pulse_sigma_ms=PULSE_SIGMA_MS, pulse_amp=PULSE_AMP, seed=seed)
log(f"synthesis {time.time()-t1:.1f}s")
t1=time.time()
Z = pipeline.filter_session_mne(X); del X
Z = np.ascontiguousarray(Z, dtype=np.float32)
log(f"MNE filter {time.time()-t1:.1f}s Z dtype={Z.dtype} per-ch SD median={np.median(Z.std(axis=1)):.4f}")
report("TRUTH", raster, times, units, info['mean_size_counts'])
del raster

# ---- (a) threshold + binarize without coherence: every |Z|>=thr sample is an event
for thr in (4.0, 3.0, 2.5):
    t1=time.time()
    R = (np.abs(Z) >= thr).astype(np.int8)
    log(f"(a) binarize thr={thr} build {time.time()-t1:.1f}s")
    report(f"(a) binarize thr={thr}", R, times, units, info['mean_size_counts'])
    del R

# ---- (b) peak detection: find_peaks on Z, positive peaks only
from scipy.signal import find_peaks
for thr in (4.0, 3.0, 2.5):
    t1=time.time()
    R = np.zeros((N_UNITS, T_BINS), dtype=np.int8)
    for i in range(N_UNITS):
        pk, _ = find_peaks(Z[i], height=thr, distance=1)
        R[i, pk] = 1
    log(f"(b) find_peaks thr={thr} build {time.time()-t1:.1f}s")
    report(f"(b) find_peaks thr={thr}", R, times, units, info['mean_size_counts'])
    del R

# ---- (c) matched filter + peak detection
from scipy.signal import fftconvolve
t = np.arange(-12, 13, dtype=np.float64)
kern = (PULSE_AMP*np.exp(-0.5*(t/PULSE_SIGMA_MS)**2))
log(f"template: Gaussian sigma={PULSE_SIGMA_MS}ms amp={PULSE_AMP} half-width=12ms taps={len(kern)} ||kern||={np.linalg.norm(kern):.2f}")
t1=time.time()
M = np.empty((N_UNITS, T_BINS), dtype=np.float32)
for i in range(N_UNITS):
    M[i] = fftconvolve(Z[i], kern.astype(np.float32), mode="same")
log(f"matched filter build {time.time()-t1:.1f}s M dtype={M.dtype}")
sd_emp = M.std(axis=1)
med = np.median(M, axis=1)
mad = np.median(np.abs(M - med[:, None]), axis=1)
sd_mad = 1.4826*mad
log(f"MF output: per-ch SD(empirical) median={np.median(sd_emp):.2f} | SD(MAD noise) median={np.median(sd_mad):.2f} | theoretical noise SD=||kern||*~0.88={np.linalg.norm(kern)*0.88:.2f}")
# MF value at true spike times (diagnostic: where do true pulses sit vs threshold?)
t1=time.time()
mf_at_true = []
for ch in range(N_UNITS):
    tt = times[units==ch]
    if len(tt): mf_at_true.append(M[ch, tt])
mf_at_true = np.concatenate(mf_at_true)
log(f"MF at true spikes: median={np.median(mf_at_true):.1f} p10={np.quantile(mf_at_true,0.1):.1f} p90={np.quantile(mf_at_true,0.9):.1f} ({time.time()-t1:.1f}s)")
for thr in (4.0, 3.0, 2.5):
    log(f"  thr={thr}: empirical thr_value median={thr*np.median(sd_emp):.1f} frac true MF above={np.mean(mf_at_true > thr*np.median(sd_emp)):.3f} | MAD thr_value median={thr*np.median(sd_mad):.1f} frac true above={np.mean(mf_at_true > thr*np.median(sd_mad)):.3f}")
for label, sd in (("c-emp", sd_emp), ("c-mad", sd_mad)):
    for thr in (4.0, 3.0, 2.5):
        t1=time.time()
        R = np.zeros((N_UNITS, T_BINS), dtype=np.int8)
        for i in range(N_UNITS):
            pk, _ = find_peaks(M[i], height=thr*sd[i], distance=1)
            R[i, pk] = 1
        log(f"({label}) MF+peaks thr={thr} build {time.time()-t1:.1f}s thr_value_med={thr*np.median(sd):.1f}")
        report(f"({label}) MF+peaks thr={thr}", R, times, units, info['mean_size_counts'])
        del R
log(f"PROBE DONE total {time.time()-t0:.0f}s")
