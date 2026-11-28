import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import sim_branching as sb, pipeline
LAM = 0.002167990345216329
raster, info = sb.simulate_branching(1.0, n_units=128, T=900000, lam=LAM, seed=12345)
times, units = sb.raster_to_spike_lists(raster)
# same-channel ISI distribution
isi_all = []
frac_with_neighbor = {}
for ch in range(128):
    tt = np.sort(times[units==ch])
    if len(tt) > 1:
        isi_all.append(np.diff(tt))
isi_all = np.concatenate(isi_all)
print(f"same-channel ISI: n={len(isi_all)} median={np.median(isi_all):.0f}ms p25={np.quantile(isi_all,0.25):.0f} frac<=2ms={np.mean(isi_all<=2):.3f} frac<=5={np.mean(isi_all<=5):.3f} frac<=10={np.mean(isi_all<=10):.3f} frac<=25={np.mean(isi_all<=25):.3f} frac<=50={np.mean(isi_all<=50):.3f} frac<=100={np.mean(isi_all<=100):.3f}")
nsp = len(times)
for w in (2,5,10,25,50,100):
    cnt = 0
    for ch in range(128):
        tt = np.sort(times[units==ch])
        if len(tt)>1:
            d = np.diff(tt)
            cnt += int(np.sum(d<=w))  # spikes whose NEXT same-channel spike is within w ms
    print(f"  spikes with a same-channel successor within {w}ms: {cnt} ({cnt/nsp:.3f})")
# true avalanche durations
a = raster.sum(axis=0).astype(np.int32); nz = a>0
d = np.diff(np.concatenate([[0], nz.view(np.int8), [0]]))
starts = np.where(d==1)[0]; ends = np.where(d==-1)[0]
T = ends-starts
print(f"true avalanche durations: median={np.median(T):.0f}ms mean={np.mean(T):.1f} p90={np.quantile(T,0.9):.0f} max={T.max()}")
# isolated filtered pulse shape: spikes with no same-channel neighbor within +-200 ms
X = sb.synthesize_continuous(times, units, n_units=128, T=900000, pulse_sigma_ms=4.0, pulse_amp=6.0, seed=12345)
Z = pipeline.filter_session_mne(X); del X
Z = np.ascontiguousarray(Z, dtype=np.float32)
iso_idx = []
for ch in range(128):
    tt = np.sort(times[units==ch])
    if len(tt)==0: continue
    ok = np.ones(len(tt), dtype=bool)
    ok[1:] &= (np.diff(tt) > 200)
    ok[:-1] &= (np.diff(tt) > 200)
    for t in tt[ok]:
        if 300 <= t < 900000-300: iso_idx.append((ch, t))
print(f"isolated spikes (no same-ch neighbor +-200ms): {len(iso_idx)}")
segs = np.array([Z[ch, t-300:t+300] for ch, t in iso_idx[:2000]])
avg = segs.mean(axis=0)
print("avg isolated filtered pulse (t=-300..299, every 10ms):")
for off in range(-300, 300, 10):
    print(f"  t={off:+4d}ms: {avg[off+300]:+.3f}")
print(f"  peak={avg.max():.2f} at t={np.argmax(avg)-300}ms; width above 4: {np.sum(avg>4)}ms; above 2: {np.sum(avg>2)}ms; above 1: {np.sum(avg>1)}ms; above 0.5: {np.sum(avg>0.5)}ms")
# how far is the nearest detected peak (>4) from each true spike?
from scipy.signal import find_peaks
det = []
for i in range(128):
    pk, _ = find_peaks(Z[i], height=4.0, distance=1)
    det.append(pk)
import collections
dist_hist = collections.Counter()
for ch in range(128):
    tt = np.sort(times[units==ch]); dt = det[ch]
    if len(dt)==0 or len(tt)==0: continue
    idx = np.searchsorted(dt, tt)
    for j, t in enumerate(tt):
        cands = []
        if idx[j] < len(dt): cands.append(abs(dt[idx[j]]-t))
        if idx[j] > 0: cands.append(abs(dt[idx[j]-1]-t))
        dist_hist[min(cands) if cands else 999] += 1
tot = sum(dist_hist.values())
cum2 = sum(v for k,v in dist_hist.items() if k<=2)/tot
cum5 = sum(v for k,v in dist_hist.items() if k<=5)/tot
cum10 = sum(v for k,v in dist_hist.items() if k<=10)/tot
cum25 = sum(v for k,v in dist_hist.items() if k<=25)/tot
print(f"nearest-peak distance: <=2ms {cum2:.3f} <=5ms {cum5:.3f} <=10ms {cum10:.3f} <=25ms {cum25:.3f}")
for k in sorted(dist_hist)[:12]:
    print(f"  dist={k}ms: {dist_hist[k]}")
