import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import sim_branching as sb
LAM = 0.002167990345216329
for sigma, seed in ((1.0,12345),(1.0,999),(1.0,777),(0.9,12345),(1.1,12345)):
    raster, info = sb.simulate_branching(sigma, n_units=128, T=900000, lam=LAM, seed=seed)
    times, units = sb.raster_to_spike_lists(raster)
    isi_all = []
    for ch in range(128):
        tt = np.sort(times[units==ch])
        if len(tt) > 1: isi_all.append(np.diff(tt))
    isi_all = np.concatenate(isi_all)
    nsp = len(times)
    succ = {}
    for w in (2,5,10,25):
        cnt = 0
        for ch in range(128):
            tt = np.sort(times[units==ch])
            if len(tt)>1: cnt += int(np.sum(np.diff(tt)<=w))
        succ[w] = cnt/nsp
    a = raster.sum(axis=0).astype(np.int32); nz = a>0
    d = np.diff(np.concatenate([[0], nz.view(np.int8), [0]]))
    starts = np.where(d==1)[0]; ends = np.where(d==-1)[0]
    T = ends-starts; S = np.array([a[s:e].sum() for s,e in zip(starts,ends)])
    print(f"sigma={sigma} seed={seed}: spikes={nsp} ISI med={np.median(isi_all):.0f}ms frac<=2={np.mean(isi_all<=2):.3f} <=5={np.mean(isi_all<=5):.3f} <=10={np.mean(isi_all<=10):.3f} <=25={np.mean(isi_all<=25):.3f} | succ-within: {succ} | aval dur med={np.median(T):.0f} mean={np.mean(T):.1f} p90={np.quantile(T,0.9):.0f} | size med={np.median(S):.0f}")
