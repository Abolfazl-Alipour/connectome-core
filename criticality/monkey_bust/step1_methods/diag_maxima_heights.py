import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import sim_branching as sb, pipeline
LAM = 0.002167990345216329
raster, info = sb.simulate_branching(1.0, n_units=128, T=900000, lam=LAM, seed=12345)
times, units = sb.raster_to_spike_lists(raster)
X = sb.synthesize_continuous(times, units, n_units=128, T=900000, pulse_sigma_ms=4.0, pulse_amp=6.0, seed=12345)
Z = pipeline.filter_session_mne(X); del X
Z = np.ascontiguousarray(Z, dtype=np.float32)
# Z value at true spike times
z_at = np.concatenate([Z[ch, times[units==ch]] for ch in range(128)])
print(f"Z at true spikes: median={np.median(z_at):.2f} p10={np.quantile(z_at,0.1):.2f} p25={np.quantile(z_at,0.25):.2f} p75={np.quantile(z_at,0.75):.2f} p90={np.quantile(z_at,0.9):.2f} frac>4={np.mean(z_at>4):.3f} frac>3={np.mean(z_at>3):.3f} frac>2.5={np.mean(z_at>2.5):.3f}")
# local maxima heights of Z (positive) and |Z|
from scipy.signal import argrelextrema
allmax = []
for i in range(128):
    xi = Z[i]
    cand = np.where((xi[1:-1] > xi[:-2]) & (xi[1:-1] >= xi[2:]))[0] + 1
    allmax.append(xi[cand])
allmax = np.concatenate(allmax)
print(f"local maxima of Z: n={len(allmax)} median={np.median(allmax):.2f} p90={np.quantile(allmax,0.9):.2f} p99={np.quantile(allmax,0.99):.2f} p99.9={np.quantile(allmax,0.999):.2f}")
for t in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0):
    print(f"  maxima > {t}: {np.sum(allmax>t)} ({np.mean(allmax>t)*100:.3f}%)")
# |Z| maxima
allmax_abs = []
for i in range(128):
    xi = np.abs(Z[i])
    cand = np.where((xi[1:-1] > xi[:-2]) & (xi[1:-1] >= xi[2:]))[0] + 1
    allmax_abs.append(xi[cand])
allmax_abs = np.concatenate(allmax_abs)
print(f"local maxima of |Z|: n={len(allmax_abs)}")
for t in (2.5, 3.0, 4.0):
    print(f"  |Z| maxima > {t}: {np.sum(allmax_abs>t)}")
# negative minima depth
allmin = []
for i in range(128):
    xi = Z[i]
    cand = np.where((xi[1:-1] < xi[:-2]) & (xi[1:-1] <= xi[2:]))[0] + 1
    allmin.append(xi[cand])
allmin = np.concatenate(allmin)
print(f"local minima of Z: n={len(allmin)} median={np.median(allmin):.2f} frac<-2.5={np.mean(allmin<-2.5):.4f} frac<-4={np.mean(allmin<-4):.5f}")
