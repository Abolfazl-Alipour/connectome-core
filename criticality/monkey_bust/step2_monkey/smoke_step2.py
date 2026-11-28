"""Step 2 smoke test (Worker 2): one real monkey scan, all three new detectors.

Checks, on 20120813KT Session1 awake_open:
 1. max_raster(Zc, 4.0) == saved baseline raster (mr_percondition/rasters/
    20120813KT_Session1_awake_open_percond_thr4.0.npy), exact equality.
    This proves coherence_raster == max_raster on real data (the
    propagation step in pipeline.coherence_raster only re-sets entries
    max_raster already set; see its docstring).
 2. coherence_raster(Zc, 2.5, 0.75) vs max_raster(Zc, 2.5): equality + timing.
 3. Matched filter (sim template EXACT: Gaussian sigma 4 ms, amp 6.0,
    half-width 12 ms; NOT tuned to monkey data): per-channel empirical SD
    of the MF output, event counts at 3.0 and 4.0 SD.
 4. fit_row_ours(seed=0) whole128 for each new raster: tau/alpha/MR/mean size.
"""
import os
import sys
import time

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
os.chdir(BASE)

import pipeline  # noqa: E402
import our_pipeline as op  # noqa: E402
import run_mr_percondition as mr  # noqa: E402
from scipy.signal import fftconvolve, find_peaks  # noqa: E402

_T = np.arange(-12, 13, dtype=np.float64)
TEMPLATE = 6.0 * np.exp(-0.5 * (_T / 4.0) ** 2)


def matched_filter_output(Z):
    kern = TEMPLATE.astype(np.float32)
    n, T = Z.shape
    M = np.empty((n, T), dtype=np.float32)
    for i in range(n):
        M[i] = fftconvolve(Z[i], kern, mode="same").astype(np.float32)
    return M


def raster_mf_peaks(M, sd, thr):
    n, T = M.shape
    R = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        pk, _ = find_peaks(M[i], height=thr * sd[i], distance=1)
        R[i, pk] = 1
    return R


def main():
    day, sess, cond = "20120813KT", "Session1", "awake_open"
    t0 = time.time()
    days = mr.load_day_zip(os.path.join(BASE, "data", mr.DAY_FILES[day]))
    dd = days[sess]
    Zfull = pipeline.filter_session_mne(dd["X"], fs=1000, zscore=True)
    print(f"filtered {Zfull.shape} ({time.time()-t0:.0f}s)", flush=True)
    a = int(dd["conditions"]["AwakeEyesOpened-Start"])
    b = int(dd["conditions"]["AwakeEyesOpened-End"])
    pick = mr.load_pick(day, cond)
    removed = [int(c) for c in pick["components_removed"]]
    fit, _ = mr.load_fit(day, sess, cond)
    Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
    del Zfull
    print(f"segment {Zseg.shape} removed={removed}", flush=True)
    mean_ = fit["mean_"]
    S = (Zseg.T - mean_) @ fit["components_"].T
    if removed:
        S[:, np.asarray(removed, dtype=int)] = 0.0
    Zc = (S @ fit["mixing_"].T + mean_).T
    del S, Zseg
    Zc = np.ascontiguousarray(Zc, dtype=np.float64)
    print(f"Zc {Zc.shape} per-ch SD median={np.median(Zc.std(axis=1)):.3f} "
          f"({time.time()-t0:.0f}s)", flush=True)

    # 1. max_raster(4.0) vs saved baseline raster
    base = np.load(os.path.join(
        BASE, "mr_percondition", "rasters",
        f"{day}_{sess}_{cond}_percond_thr4.0.npy"))
    t1 = time.time()
    Rmax4 = pipeline.max_raster(Zc, threshold=4.0)
    print(f"max_raster 4.0: events={int(Rmax4.sum())} "
          f"baseline events={int(base.sum())} "
          f"equal={bool(np.array_equal(Rmax4, base))} ({time.time()-t1:.0f}s)",
          flush=True)
    del Rmax4

    # 2. coherence(2.5) vs max_raster(2.5)
    t1 = time.time()
    Rcoh25 = pipeline.coherence_raster(Zc, threshold=2.5, R=0.75)
    t_coh = time.time() - t1
    print(f"coherence_raster 2.5: events={int(Rcoh25.sum())} ({t_coh:.0f}s)",
          flush=True)
    t1 = time.time()
    Rmax25 = pipeline.max_raster(Zc, threshold=2.5)
    print(f"max_raster 2.5: events={int(Rmax25.sum())} "
          f"equal={bool(np.array_equal(Rmax25, Rcoh25))} "
          f"({time.time()-t1:.0f}s)", flush=True)
    del Rcoh25

    # 3. matched filter
    t1 = time.time()
    M = matched_filter_output(Zc)
    print(f"MF build ({time.time()-t1:.0f}s) template_norm="
          f"{float(np.linalg.norm(TEMPLATE)):.2f}", flush=True)
    sd_emp = M.std(axis=1)
    print(f"MF SD(empirical) per-channel: median={float(np.median(sd_emp)):.2f} "
          f"p10={float(np.quantile(sd_emp, 0.1)):.2f} "
          f"p90={float(np.quantile(sd_emp, 0.9)):.2f} "
          f"min={float(sd_emp.min()):.2f} max={float(sd_emp.max()):.2f}",
          flush=True)
    for thr in (3.0, 4.0):
        t1 = time.time()
        R = raster_mf_peaks(M, sd_emp, thr)
        print(f"MF {thr} SD: events={int(R.sum())} ({time.time()-t1:.0f}s)",
              flush=True)
        t1 = time.time()
        row, _ = op.fit_row_ours(R, seed=0)
        print(f"  whole128 fit: tau={row.get('tau')} alpha={row.get('alpha')} "
              f"br_mr={row.get('br_mr')} br_beggs={row.get('br_beggs')} "
              f"mean_size={row.get('mean_size')} n_av={row.get('n_avalanches')} "
              f"gamma_collapse={row.get('gamma_collapse')} "
              f"scaling_rel_diff={row.get('scaling_rel_diff')} "
              f"xmin_tau={row.get('tau_xmin')} xmin_alpha={row.get('alpha_xmin')} "
              f"({time.time()-t1:.0f}s)", flush=True)
        del R
    del M

    # Varley 2.5 whole128 fit
    t1 = time.time()
    row, _ = op.fit_row_ours(Rmax25, seed=0)
    print(f"Varley 2.5 whole128 fit: tau={row.get('tau')} "
          f"alpha={row.get('alpha')} br_mr={row.get('br_mr')} "
          f"br_beggs={row.get('br_beggs')} mean_size={row.get('mean_size')} "
          f"n_av={row.get('n_avalanches')} "
          f"gamma_collapse={row.get('gamma_collapse')} "
          f"scaling_rel_diff={row.get('scaling_rel_diff')} "
          f"xmin_tau={row.get('tau_xmin')} xmin_alpha={row.get('alpha_xmin')} "
          f"({time.time()-t1:.0f}s)", flush=True)
    print(f"SMOKE TOTAL {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
