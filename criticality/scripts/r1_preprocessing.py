# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""Round 1 preprocessing fixes for the positive control (REPORT.md s14 / PREPROCESSING_FIX_R1.md).

Deviation from Varley, by design: Varley's coherence_raster takes ONE event
per mean-crossing segment (the segment argmax) and propagates to correlated
channels with NO threshold check on the propagated channel. On known-critical
simulated data that rule collapses ~3.7 spikes into one segment (merge loss
0.729) and then adds unchecked propagated events (only 57.2% of final events
within 2 ms of a true spike). The Varley-faithful raster is kept as the
reference (positive_control/rasters/*_pathB_coherence.npy, round 0).

Candidates (screened on critical sigma=1.0, seed 12345, same filtered trace):
  (a) max_raster            -- pipeline.max_raster, local maxima >= thr, no propagation
  (b) max_prop_thresh       -- (a) seeds + propagation WITH threshold check on k
  (c) seg_prop_thresh       -- segment rule + propagation WITH threshold check on k
  (d) findpeaks             -- scipy find_peaks on |x|, height=thr, prominence
  (e) mp_known              -- matched-filter deconvolution (matching pursuit /
                               CLEAN) with the KNOWN effective kernel: Gaussian
                               pulse (sigma 4 ms, amp 6) composed with the MNE
                               filter impulse response. Wiener frequency-domain
                               deconvolution with the same kernel is run as a
                               raster-level comparison inside (e).
  (f) mp_estimated          -- same as (e) but the kernel is ESTIMATED from
                               isolated excursions in the trace itself (the
                               version that can transfer to monkey data).

Kernel convention: shape s(t) is peak-normalised to 1; P_ch is the isolated
pulse peak height in z-scored units on channel ch. Matched-filter amplitude
estimates are then in z units and the acceptance threshold is the same 4.0
as the raster threshold. All pulses in the forward model are positive, so
detection is positive-only (the |x| rules in (a)-(d) also admit negative
noise peaks; that asymmetry is reported, not hidden).
"""

import numpy as np
from scipy import signal as _signal
from scipy.optimize import minimize_scalar as _minimize_scalar
from scipy.special import gammaln as _gammaln

import pipeline

THR = 4.0
R_PROP = 0.75


# ------------------------------------------------------------------ kernels
def known_kernel_shape(half_ms=100):
    """Effective pulse kernel: Gaussian pulse (sigma 4 ms, amp 6, +-12 ms)
    passed through the MNE filter chain (no z-score). Returns (s, peak_raw)
    where s is peak-normalised to 1 over [-half_ms, +half_ms] and peak_raw
    is the un-normalised peak in raw filtered units. Also returns the
    fraction of kernel energy inside the window."""
    import pipeline as _pl
    T = 200001
    centre = T // 2
    t = np.arange(-12, 13, dtype=np.float64)
    pulse = 6.0 * np.exp(-0.5 * (t / 4.0) ** 2)
    x = np.zeros((1, T), dtype=np.float64)
    x[0, centre - 12:centre + 13] = pulse
    xf = _pl.filter_session_mne(x, zscore=False)
    k = xf[0]
    lo, hi = centre - half_ms, centre + half_ms + 1
    win = k[lo:hi]
    peak_raw = float(np.max(win))
    s = win / peak_raw
    e_in = float(np.sum(win ** 2))
    e_tot = float(np.sum(k ** 2))
    return s, peak_raw, e_in / e_tot


def estimate_kernel(Z, thr=4.0, iso_ms=60, half_ms=40, min_peak=4.0,
                    max_peak=30.0):
    """Estimate the pulse kernel from isolated excursions in the trace Z.
    A local maximum >= thr is isolated if no other local maximum >= thr
    lies within +-iso_ms on the same channel. Windows +-half_ms around
    isolated peaks are averaged (sign: positive peaks only). Returns
    (s, peak_z, n_windows, diag) with s peak-normalised to 1."""
    n_ch, T = Z.shape
    wins = []
    for ch in range(n_ch):
        x = Z[ch]
        cand = np.flatnonzero((x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:])) + 1
        cand = cand[(x[cand] >= min_peak) & (x[cand] <= max_peak)]
        if len(cand) == 0:
            continue
        # isolated: neighbour candidate at distance > iso_ms on both sides
        d = np.diff(cand)
        keep = np.ones(len(cand), dtype=bool)
        keep[1:] &= d > iso_ms
        keep[:-1] &= d > iso_ms
        iso = cand[keep]
        iso = iso[(iso >= half_ms) & (iso < T - half_ms)]
        for p in iso:
            wins.append(x[p - half_ms:p + half_ms + 1])
    if not wins:
        raise ValueError("estimate_kernel: no isolated excursions found")
    W = np.array(wins)
    avg = W.mean(axis=0)
    # remove any DC offset from the window edges
    avg = avg - np.median(np.concatenate([avg[:5], avg[-5:]]))
    peak_z = float(np.max(avg))
    s = avg / peak_z
    diag = {"n_windows": int(len(wins)),
            "peak_z": peak_z,
            "mean_peak_z": float(np.mean([np.max(w) for w in wins])),
            "median_peak_z": float(np.median([np.max(w) for w in wins]))}
    return s, peak_z, len(wins), diag


def kernel_fwhm_ms(s, fs=1000):
    """FWHM of the main lobe (samples around the peak where s >= 0.5)."""
    pk = int(np.argmax(s))
    lo = pk
    while lo > 0 and s[lo - 1] >= 0.5:
        lo -= 1
    hi = pk
    while hi < len(s) - 1 and s[hi + 1] >= 0.5:
        hi += 1
    return (hi - lo + 1) * 1000.0 / fs


# ------------------------------------------------------- candidates (a)-(d)
def raster_max(Z, thr=THR, channels=None):
    return pipeline.max_raster(Z, threshold=thr, channels=channels)


def _propagate(Z, seed_raster, thr=THR, R=R_PROP):
    """Add Varley propagation to a seed raster, WITH a threshold check on
    the propagated channel k: k only gets an event at its segment argmax if
    |x_k| there >= thr. Propagation windows are the seed channel's
    mean-crossing segments (same windows coherence_raster uses)."""
    n, T = Z.shape
    mu = Z.mean(axis=1)
    sd = Z.std(axis=1)
    thr_arr = mu + thr * sd
    out = seed_raster.astype(np.int8).copy()
    for i in range(n):
        xi = Z[i]
        bounds = pipeline._segments_for_channel(xi)
        seeds_i = np.flatnonzero(seed_raster[i] > 0)
        if len(seeds_i) == 0:
            continue
        for s_idx in range(len(bounds) - 1):
            a, b = int(bounds[s_idx]), int(bounds[s_idx + 1])
            L = b - a
            if L < 2:
                continue
            if not np.any((seeds_i >= a) & (seeds_i < b)):
                continue
            seg = xi[a:b]
            if np.max(np.abs(seg)) < thr_arr[i]:
                continue
            S = Z[:, a:b]
            Sm = S.mean(axis=1, keepdims=True)
            Ss = S.std(axis=1, keepdims=True)
            Ss[Ss == 0] = 1.0
            Zs = (S - Sm) / Ss
            r = (Zs @ Zs[i]) / L
            r[i] = 0.0
            for k in np.where(r > R)[0]:
                jk = int(np.argmax(np.abs(S[k])))
                if abs(S[k][jk]) >= thr_arr[k]:
                    out[k, a + jk] = 1
    return out


def raster_max_prop_thresh(Z, thr=THR, R=R_PROP):
    """(b) local-maxima seeds + propagation WITH threshold check on k."""
    return _propagate(Z, pipeline.max_raster(Z, threshold=thr), thr=thr, R=R)


def raster_seg_prop_thresh(Z, thr=THR, R=R_PROP):
    """(c) segment rule (one event per above-threshold segment at argmax)
    + propagation WITH threshold check on k. Isolates the propagation
    effect: same seeds as Varley, only the unchecked propagation is fixed."""
    n, T = Z.shape
    mu = Z.mean(axis=1)
    sd = Z.std(axis=1)
    thr_arr = mu + thr * sd
    seed = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        xi = Z[i]
        bounds = pipeline._segments_for_channel(xi)
        for s_idx in range(len(bounds) - 1):
            a, b = int(bounds[s_idx]), int(bounds[s_idx + 1])
            if b - a < 2:
                continue
            seg = xi[a:b]
            j = int(np.argmax(np.abs(seg)))
            if abs(seg[j]) >= thr_arr[i]:
                seed[i, a + j] = 1
    return _propagate(Z, seed, thr=thr, R=R)


def raster_findpeaks(Z, thr=THR, prominence=1.0):
    """(d) scipy find_peaks on |x| with height and prominence criteria."""
    n, T = Z.shape
    mu = Z.mean(axis=1)
    sd = Z.std(axis=1)
    thr_arr = mu + thr * sd
    out = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        pk, _ = _signal.find_peaks(np.abs(Z[i]), height=thr_arr[i],
                                   prominence=prominence)
        out[i, pk] = 1
    return out


# ------------------------------------------- (e)/(f) matched-filter (CLEAN)
def _greedy_events(x, s, thr, max_events=20000):
    """Greedy matched-filter (CLEAN) loop on one 1-D array x (caller pads
    if edge handling is wanted). Returns (events, resid) with events a
    list of (position, amplitude) in x coordinates and resid the residual
    after subtracting all events. The matched-filter output
    c(t) = <resid, s> / ||s||^2 is updated locally after each subtraction
    via the autocorrelation of s."""
    s = np.asarray(s, dtype=np.float64)
    L = len(s)
    half = L // 2
    s2 = float(np.sum(s ** 2))
    ac = np.correlate(s, s, mode="full") / s2  # index lag + (L-1)
    n = len(x)
    resid = np.array(x, dtype=np.float64, copy=True)
    c = _signal.fftconvolve(resid, s[::-1], mode="same") / s2
    events = []
    while len(events) < max_events:
        p = int(np.argmax(c))
        a = float(c[p])
        if a < thr:
            break
        events.append((p, a))
        lo = max(0, p - half)
        hi = min(n, p + half + 1)
        s_lo = lo - (p - half)
        s_hi = s_lo + (hi - lo)
        resid[lo:hi] -= a * s[s_lo:s_hi]
        clo = max(0, p - (L - 1))
        chi = min(n, p + (L - 1) + 1)
        lags = np.arange(clo, chi) - p
        c[clo:chi] -= a * ac[lags + (L - 1)]
        c[p] = -np.inf
    return events, resid


def mp_events_per_channel(Z, shape, thr=THR):
    """Matched pursuit per channel. Returns (raster int8, events) with
    events a list (per channel) of sorted [(t, amplitude)] lists."""
    s = np.asarray(shape, dtype=np.float64)
    half = len(s) // 2
    n, T = Z.shape
    out = np.zeros((n, T), dtype=np.int8)
    all_events = []
    for ch in range(n):
        xp = np.concatenate([np.zeros(half), Z[ch], np.zeros(half)])
        ev, _ = _greedy_events(xp, s, thr)
        ev = sorted((p - half, a) for p, a in ev if 0 <= p - half < T)
        for t, _a in ev:
            out[ch, t] = 1
        all_events.append(ev)
    return out, all_events


def matched_pursuit_raster(Z, shape, thr=THR, max_events_per_ch=20000):
    """Iterative matched-filter deconvolution (CLEAN algorithm) per channel.

    shape: peak-normalised kernel s (peak 1), odd length, centred.
    c(t) = <residual, s> / ||s||^2 is the amplitude estimate in z units.
    Repeatedly take argmax c, record an event if c >= thr, subtract
    a*s from the residual and update c locally via the autocorrelation
    of s. Returns (raster int8, amplitudes array, n_iter_total)."""
    s = np.asarray(shape, dtype=np.float64)
    assert len(s) % 2 == 1, "kernel must have odd length"
    n, T = Z.shape
    out = np.zeros((n, T), dtype=np.int8)
    amps = []
    n_iter = 0
    for ch in range(n):
        xp = np.concatenate([np.zeros(len(s) // 2), Z[ch],
                             np.zeros(len(s) // 2)])
        ev, _ = _greedy_events(xp, s, thr, max_events_per_ch)
        for p, a in ev:
            t = p - len(s) // 2
            if 0 <= t < T:
                out[ch, t] = 1
                amps.append(a)
        n_iter += len(ev)
    return out, np.array(amps), n_iter


def wiener_raster(Z, shape, P_ch, lam_rel=1e-3, theta=0.4):
    """Frequency-domain Wiener deconvolution with the known kernel, batched
    over channels. shape s peak-normalised; P_ch per-channel peak height
    in z units, so kernel_ch = P_ch * s. theta is the detection threshold
    on the deconvolved (impulse-amplitude) signal, where 1.0 = one full
    pulse. Returns raster int8."""
    s = np.asarray(shape, dtype=np.float64)
    n, T = Z.shape
    # kernel in time domain, zero-padded to T, centred at index 0 (FFT form)
    k = np.zeros(T)
    half = len(s) // 2
    k[:half + 1] = s[half:]
    k[T - half:] = s[:half]
    Hs = np.fft.rfft(k)  # (F,)
    P = np.asarray(P_ch, dtype=np.float64)[:, None]  # (n,1)
    H = P * Hs[None, :]  # (n,F)
    lam = lam_rel * np.max(np.abs(H) ** 2, axis=1, keepdims=True)
    Zf = np.fft.rfft(Z, axis=1)
    Shat = np.fft.irfft(np.conj(H) * Zf / (np.abs(H) ** 2 + lam),
                        n=T, axis=1)
    out = np.zeros((n, T), dtype=np.int8)
    mid = (Shat[:, 1:-1] > Shat[:, :-2]) & (Shat[:, 1:-1] >= Shat[:, 2:]) \
        & (Shat[:, 1:-1] >= theta)
    out[:, 1:-1] = mid.astype(np.int8)
    return out, Shat


# ------------------------------------------------------------- recovery
def recovery_metrics(R, true_raster, tol=2):
    """Match detected events to true spikes on the same channel within
    +-tol ms (greedy two-pointer, each event used at most once).
    Returns dict with recall, precision, fp fraction, counts."""
    R = np.asarray(R)
    Tt = np.asarray(true_raster)
    n_true = int(Tt.sum())
    n_det = int(R.sum())
    matched = 0
    for ch in range(R.shape[0]):
        tt = np.flatnonzero(Tt[ch] > 0)
        dd = np.flatnonzero(R[ch] > 0)
        d = 0
        for t in tt:
            while d < len(dd) and dd[d] < t - tol:
                d += 1
            if d < len(dd) and dd[d] <= t + tol:
                matched += 1
                d += 1
    return {"n_true": n_true, "n_det": n_det, "matched": int(matched),
            "recall": matched / n_true if n_true else float("nan"),
            "precision": matched / n_det if n_det else float("nan"),
            "fp_frac": 1.0 - matched / n_det if n_det else float("nan")}


# ------------------------------------------------- exact finite-range targets
_q_cache = {}


def _duration_pmf(n_max):
    """Exact critical Galton-Watson duration pmf: q_1 = 1,
    q_{n+1} = 1 - exp(-q_n); P(duration = n) = q_n - q_{n+1}."""
    if n_max in _q_cache:
        return _q_cache[n_max]
    q = 1.0
    pmf = np.empty(n_max, dtype=np.float64)
    for n in range(1, n_max + 1):
        q_next = 1.0 - np.exp(-q)
        pmf[n - 1] = q - q_next
        q = q_next
    _q_cache[n_max] = pmf
    return pmf


def _mle_from_weights(ks, w):
    """Discrete truncated power-law MLE given weights w over values ks."""
    ks = np.asarray(ks, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    w = w / w.sum()
    logk = np.log(ks)

    def nll(a):
        Z = np.sum(ks ** (-a))
        return -float(np.sum(w * (-a * logk - np.log(Z))))

    res = _minimize_scalar(nll, bounds=(1.05, 8.0), method="bounded",
                           options={"xatol": 1e-4})
    return float(res.x)


def exact_alpha_target(xmin, xmax):
    """Finite-range duration exponent: fit the exact recurrence
    distribution with the same MLE over [xmin, xmax]."""
    pmf = _duration_pmf(xmax)
    ks = np.arange(xmin, xmax + 1)
    return _mle_from_weights(ks, pmf[xmin - 1:xmax])


def exact_tau_target(xmin, xmax):
    """Finite-range size exponent: fit the exact critical Borel size
    distribution P(S=n) = n^(n-1) e^-n / n! with the same MLE."""
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    logpmf = (ks - 1) * np.log(ks) - ks - _gammaln(ks + 1)
    w = np.exp(logpmf - logpmf.max())
    return _mle_from_weights(ks, w)


# ------------------------------------------------------------- ISI ceiling
def isi_ceiling(raster, asdf2_av=None):
    """Same-unit inter-spike-interval analysis on a binary spike raster.
    Returns fractions of spikes whose nearest same-unit neighbour is
    within 1/2/5/8/12 ms, overall and restricted to neighbours inside
    the same avalanche (avalanches = maximal runs of non-empty bins).
    Also the fraction of spikes in same-unit clusters (consecutive gaps
    < 8 ms) and the same-unit same-ms binarisation loss is reported by
    the caller from sim info."""
    import ncc_matlab as nm
    n_ch, T = raster.shape
    out = {}
    gaps_all = []
    nn_all = []
    nn_same_av = []
    n_spikes = 0
    n_in_cluster8 = 0
    # avalanche windows from avprops (times are 1-based in asdf2)
    asdf2 = nm.rastertoasdf2(raster, 1, "Sim", "Spikes", "ceiling")
    av = nm.avprops(asdf2)
    # avalanche time windows: rebuild from the pooled event times
    pooled = np.flatnonzero(raster.sum(axis=0) > 0)  # 0-based bins
    # runs of consecutive non-empty bins
    brk = np.where(np.diff(pooled) > 1)[0]
    starts = np.concatenate([[pooled[0]], pooled[brk + 1]])
    ends = np.concatenate([pooled[brk], [pooled[-1]]])
    av_id = np.full(T, -1, dtype=np.int64)
    for i, (a, b) in enumerate(zip(starts, ends)):
        av_id[a:b + 1] = i
    for ch in range(n_ch):
        tt = np.flatnonzero(raster[ch] > 0)
        n_spikes += len(tt)
        if len(tt) < 2:
            continue
        g = np.diff(tt)
        gaps_all.append(g)
        nn = np.minimum(np.concatenate([[10 ** 9], g]),
                        np.concatenate([g, [10 ** 9]]))
        nn_all.append(nn)
        # nearest neighbour restricted to same avalanche: for each spike,
        # distance to previous/next spike on same unit with same av_id
        prev_same = np.full(len(tt), 10 ** 9)
        next_same = np.full(len(tt), 10 ** 9)
        av_tt = av_id[tt]
        for j in range(1, len(tt)):
            if av_tt[j] == av_tt[j - 1]:
                prev_same[j] = tt[j] - tt[j - 1]
        for j in range(len(tt) - 1):
            if av_tt[j] == av_tt[j + 1]:
                next_same[j] = tt[j + 1] - tt[j]
        nn_same_av.append(np.minimum(prev_same, next_same))
        # cluster membership: spike in a run of consecutive gaps < 8 ms
        in_cl = np.zeros(len(tt), dtype=bool)
        in_cl[:-1] |= g < 8
        in_cl[1:] |= g < 8
        n_in_cluster8 += int(in_cl.sum())
    gaps_all = np.concatenate(gaps_all) if gaps_all else np.array([])
    nn_all = np.concatenate(nn_all) if nn_all else np.array([])
    nn_same_av = (np.concatenate(nn_same_av)
                  if nn_same_av else np.array([]))
    for lag in (1, 2, 5, 8, 12):
        out[f"frac_nn_le_{lag}ms_all"] = float(np.mean(nn_all <= lag))
        out[f"frac_nn_le_{lag}ms_same_av"] = float(
            np.mean(nn_same_av <= lag))
        out[f"frac_gap_le_{lag}ms"] = float(np.mean(gaps_all <= lag))
    out["n_spikes"] = int(n_spikes)
    out["frac_in_cluster8"] = float(n_in_cluster8 / max(n_spikes, 1))
    out["n_avalanches"] = int(len(starts))
    return out
