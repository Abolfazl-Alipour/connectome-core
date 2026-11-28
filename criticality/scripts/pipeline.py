"""NeuroTycho avalanche pipeline - faithful Python re-implementation of
Varley et al. 2020 (PLoS Comput Biol 16:e1008418, PMC7785236), extended to
per-subnetwork analysis.

Varley pipeline (Methods + shipped S1 Scripts s002.tar.gz, recovered via
Europe PMC supplementaryFiles):
  1. make_arrays.py: stack ECoG_ch1..128 (.mat var ECoGData_chN) -> (128, T);
     Condition.mat -> {label: index}. fs = 1000 Hz.
  2. filter (filter_data.py is MISSING from the tarball; Methods text):
     MNE 0.19.2, low-pass 120 Hz, high-pass 1 Hz, notch 50 Hz + harmonics
     to 250 Hz, FIR, run twice forward/backward (zero phase), no downsample,
     then per-channel z-score (mean/SD removed).
     REVISION (hostile review 2026-11-26, fix2): PRIMARY filter is now MNE
     (mne 1.13.2 on Beast, filter_data l_freq=1, h_freq=120, method='fir',
     phase='zero', fir_window='hamming'; notch_filter 50/100/150/200/250,
     method='fir', phase='zero'). This is the closest available
     realisation of Varley's MNE 0.19.2 call; it is NOT identical to
     0.19.2 and that must be stated wherever the numbers are quoted.
     The old scipy FIR (1001 taps, Hamming, filtfilt) + IIR notch is kept
     as filter_session_scipy for a sensitivity run only, and is superseded
     as the primary filter.
  3. ICA by hand in EEGLAB (~4 comps removed avg): NOT reproducible
     (no script, no component labels). Varley's hand-picked components are
     unpublished and unrecoverable; do NOT attempt to reproduce them.
     REVISION (fix2): automated, pre-registered FastICA (see apply_ica)
     run as a sensitivity analysis (ICA on vs ICA off, both reported).
     Primary run is ICA off, MNE filter. The old claim that "contrasts
     are internally valid" from identical processing is FALSE as stated
     when artefact rates differ by state; it is withdrawn here.
  4. cuts: awake_open = X[:, AwakeEyesOpened-Start : AwakeEyesOpened-End];
     anes = X[:, Anesthetized-Start : Anesthetized-End]. (10 min each.)
  5. raster: coherence_raster(X, threshold=4, R=0.75) from avalanches.pyx:
     segments = intervals between consecutive mean-crossings of a channel;
     if max|segment| >= mean + 4*SD -> event at the segment argmax;
     for every other channel k, Pearson r(segment_i, segment_k) > 0.75 ->
     event at k's segment argmax (NO threshold check on k).
     DEVIATION: vectorised numpy implementation of the same rule
     (Cython loop is O(segments x channels) with scipy pearsonr per pair;
     identical math, Pearson via z-scored dot product).
  6. avalanches: NCC Toolbox (MATLAB, not available here). Re-implemented:
     avalanches = maximal runs of non-empty 1-ms bins; S = total events in
     run; T = run length in bins. Exponents by discrete doubly-truncated
     power-law MLE with KS-minimising (xmin, xmax) + parametric-bootstrap p
     (Clauset-style, as in NCC avpropvals). <S>(T) by log-log regression.
     Shape collapse by profile rescaling (Friedman/Marshall method).
     Branching: branching parameter sigma (Beggs & Plenz 2003) + Wilting-Priesemann MR estimator.

Naming: tau = size exponent, alpha = duration exponent,
1/sigma-nu-z = <S>(T) exponent. NOTE: Varley's Table 1 "Sigma Nu Z" column
is 1/sigma-nu-z (a scaling exponent), NOT the branching parameter.
Branching parameter is reported separately as sigma_branch / sigma_MR.
"""
import numpy as np
from scipy import signal, stats
from scipy.special import zeta as _hurwitz_zeta


# ---------------------------------------------------------------- load
def load_day_zip(zip_path):
    """Return {session_name: {'X': (128,T) float32, 'conditions': {label: index},
    'labels': [...], 'time': array}} for one NeuroTycho day zip."""
    import zipfile, io
    from scipy.io import loadmat
    out = {}
    zf = zipfile.ZipFile(zip_path)
    # FIX (2026-11-25 18:35 PT, verified): session key is the FULL folder
    # path (top/SessionN); using only the top folder collapsed all 3
    # sessions into one and kept only Session3 (Recovery).
    sessions = sorted({'/'.join(n.split('/')[:-1]) for n in zf.namelist() if n.endswith('Condition.mat')})
    for sess in sessions:
        names = {n.split('/')[-1]: n for n in zf.namelist() if n.startswith(sess + '/')}
        cond = loadmat(io.BytesIO(zf.read(names['Condition.mat'])))
        labels = [str(x[0]) for x in cond['ConditionLabel'].flatten()]
        index = cond['ConditionIndex'].flatten().astype(int)
        ctime = cond['ConditionTime'].flatten()
        conds = {}
        for lab, ix in zip(labels, index):
            conds[lab] = int(ix)
        chans = []
        for c in range(1, 129):
            m = loadmat(io.BytesIO(zf.read(names[f'ECoG_ch{c}.mat'])))
            chans.append(m[f'ECoGData_ch{c}'].flatten().astype(np.float64))
        X = np.vstack(chans).astype(np.float32)
        out[sess.split('/')[-1]] = {'X': X, 'conditions': conds, 'labels': labels,
                     'index': index, 'time': ctime,
                     'T': X.shape[1], 'fs': 1000}
    return out


def cut_segment(X, conds, start_label, end_label):
    return X[:, conds[start_label]:conds[end_label]]


# ---------------------------------------------------------------- filter
def filter_session_scipy(X, fs=1000, zscore=True):
    """SUPERSEDED sensitivity filter only (fix2): 1-120 Hz FIR bandpass
    (1001 taps, filtfilt, zero phase) + 50 Hz harmonic IIR notches
    (filtfilt), then per-channel z-score if zscore. Returns float64 (n,T).
    Do NOT use as the primary filter; see filter_session_mne."""
    X = X.astype(np.float64)
    nyq = fs / 2
    taps = signal.firwin(1001, [1.0 / nyq, 120.0 / nyq], pass_zero=False)
    Xf = signal.filtfilt(taps, [1.0], X, axis=1)
    for f0 in (50, 100, 150, 200, 250):
        b, a = signal.iirnotch(f0, Q=30, fs=fs)
        Xf = signal.filtfilt(b, a, Xf, axis=1)
    if not zscore:
        return Xf
    mu = Xf.mean(axis=1, keepdims=True); sd = Xf.std(axis=1, keepdims=True)
    return (Xf - mu) / sd


def filter_session_mne(X, fs=1000, zscore=True):
    """PRIMARY filter (fix2, Varley-faithful): MNE filter_data, l_freq=1,
    h_freq=120, method='fir', phase='zero', fir_window='hamming', then
    MNE notch_filter at 50/100/150/200/250 Hz, method='fir', phase='zero',
    then per-channel z-score if zscore. Returns float64 (n,T).
    MNE here is 1.13.2, not Varley's 0.19.2; state that with the numbers."""
    import mne
    X = np.ascontiguousarray(X.astype(np.float64))
    Xf = mne.filter.filter_data(X, sfreq=fs, l_freq=1.0, h_freq=120.0,
                                method='fir', phase='zero',
                                fir_window='hamming', verbose=False)
    Xf = mne.filter.notch_filter(Xf, Fs=fs, freqs=[50, 100, 150, 200, 250],
                                 method='fir', phase='zero', verbose=False)
    if not zscore:
        return np.ascontiguousarray(Xf)
    mu = Xf.mean(axis=1, keepdims=True); sd = Xf.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (Xf - mu) / sd


def filter_session(X, fs=1000, zscore=True):
    """Backwards-compatible alias: the PRIMARY (MNE) filter. Old callers
    that relied on the scipy filter must call filter_session_scipy."""
    return filter_session_mne(X, fs=fs, zscore=zscore)


def zscore_rows(Z):
    """Per-channel z-score over the rows given (used for the within-segment
    z-score sensitivity: filter without z-score, then z-score each cut)."""
    Z = np.asarray(Z, dtype=np.float64)
    mu = Z.mean(axis=1, keepdims=True); sd = Z.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (Z - mu) / sd


def apply_ica(Z, seed=0, fit_n=100000, max_iter=500):
    """Automated, pre-registered ICA sensitivity (fix2, hostile review 1.4).
    FastICA(n_components=128, random_state=seed) fitted on a random
    subsample of `fit_n` time points (speed: fitting on ~1e6 points is
    prohibitively slow; the unmixing matrix is applied to the full data,
    so the transform is exact given the fitted matrix). Reject a component
    if (a) its kurtosis is in the top 4 components AND its power above
    100 Hz exceeds its power below 30 Hz, or (b) its max 1-s peak-to-peak
    amplitude exceeds 5x the median component max 1-s peak-to-peak.
    Returns (Z_clean, info dict with rejected indices and diagnostics).
    Raises on failure; the caller must catch it, log it, and fall back to
    no-ICA for that segment (never silently skip the segment)."""
    from sklearn.decomposition import FastICA
    from scipy.stats import kurtosis
    Z = np.ascontiguousarray(np.asarray(Z, dtype=np.float64))
    n_ch, T = Z.shape
    rng = np.random.default_rng(seed)
    idx = rng.choice(T, size=min(fit_n, T), replace=False) if T > fit_n else np.arange(T)
    ica = FastICA(n_components=n_ch, random_state=seed, max_iter=max_iter,
                  tol=1e-4, whiten='unit-variance')
    import warnings
    from sklearn.exceptions import ConvergenceWarning
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always', ConvergenceWarning)
        ica.fit(Z[:, idx].T)
    converged = not any(issubclass(w.category, ConvergenceWarning) for w in caught)
    S = ica.transform(Z.T).T  # (128, T) sources
    # kurtosis on the fit subsample (cheap, representative)
    Ssub = S[:, idx]
    kurt = kurtosis(Ssub, axis=1)
    top4 = set(np.argsort(kurt)[-4:].tolist())
    # power ratio: FFT on a 60 s window (first 60k samples, or all if shorter)
    w = min(60000, T)
    spec = np.abs(np.fft.rfft(S[:, :w], axis=1)) ** 2
    freqs = np.fft.rfftfreq(w, d=1.0 / 1000.0)
    lo = spec[:, freqs < 30].sum(axis=1)
    hi = spec[:, freqs > 100].sum(axis=1)
    hi_gt_lo = hi > lo
    # peak-to-peak per 1-s window
    nwin = T // 1000
    if nwin >= 1:
        Sw = S[:, :nwin * 1000].reshape(n_ch, nwin, 1000)
        ptp = (Sw.max(axis=2) - Sw.min(axis=2)).max(axis=1)
    else:
        ptp = S.max(axis=1) - S.min(axis=1)
    med_ptp = float(np.median(ptp))
    big_amp = ptp > 5.0 * med_ptp
    rejected = sorted(i for i in range(n_ch)
                      if (i in top4 and bool(hi_gt_lo[i])) or bool(big_amp[i]))
    S_clean = S.copy()
    S_clean[rejected, :] = 0.0
    Z_clean = ica.inverse_transform(S_clean.T).T
    info = dict(rejected=rejected, n_rejected=len(rejected),
                kurt_top4=sorted(top4), med_ptp=med_ptp,
                fit_n=int(len(idx)), max_iter=max_iter,
                converged=bool(converged))
    return np.ascontiguousarray(Z_clean), info


# ---------------------------------------------------------------- raster
def _segments_for_channel(x):
    """Mean-crossing segment boundaries [start, end) for one z-scored channel."""
    m = x.mean()
    above = x > m
    cross = np.where(np.diff(above.astype(np.int8)) != 0)[0] + 1
    bounds = np.concatenate([[0], cross, [len(x)]])
    return bounds


def coherence_raster_segmax(Z, threshold=4.0, R=0.75, channels=None):
    """LEGACY segment-argmax raster (pre-2026-11-27). One event per
    mean-crossing segment at the segment argmax; propagation to
    correlated channels with NO threshold check on k. Merge loss
    0.729 on the pulse sim (113,020 spikes -> 30,656 segments, 3.7
    spikes per segment); only 57.2% of final events within 2 ms of a
    true spike. Replaced 2026-11-27 by Reza order ("remove the max
    criteria") with coherence_raster (per-pulse). Kept for comparison
    only; do not use for new runs."""
    if channels is None:
        channels = np.arange(Z.shape[0])
    Z = Z[channels]
    n, T = Z.shape
    mu = Z.mean(axis=1); sd = Z.std(axis=1)
    thr = mu + threshold * sd
    raster = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        xi = Z[i]
        bounds = _segments_for_channel(xi)
        for s in range(len(bounds) - 1):
            a, b = int(bounds[s]), int(bounds[s + 1])
            L = b - a
            if L < 2:
                continue
            seg = xi[a:b]
            j = int(np.argmax(np.abs(seg)))
            if abs(seg[j]) < thr[i]:
                continue
            p = a + j
            raster[i, p] = 1
            # propagate to correlated channels on the SAME segment window
            S = Z[:, a:b]
            Sm = S.mean(axis=1, keepdims=True)
            Ss = S.std(axis=1, keepdims=True); Ss[Ss == 0] = 1.0
            Zs = (S - Sm) / Ss
            z_seed = Zs[i]
            # Zs is standardised with population std (np.std, ddof=0), so
            # Zs @ z_seed = L * r_pearson. Denominator is L, not L-1:
            # dividing by L-1 inflated r by L/(L-1) (2x for L=2) and the
            # buggy code could report r > 1. Verified 2026-11-26 against
            # scipy pearsonr on a real segment (r/(L-1)=1.070 vs true 0.963).
            denom = L
            r = (Zs @ z_seed) / denom
            r[i] = 0.0
            for k in np.where(r > R)[0]:
                jk = int(np.argmax(np.abs(S[k])))
                raster[k, a + jk] = 1
    return raster


def coherence_raster(Z, threshold=4.0, R=0.75, channels=None):
    """Coherence raster, PER-PULSE (Reza order 2026-11-27: remove the
    segment-argmax / max criteria). Z: (n_ch, T) z-scored. channels:
    row indices to use (default all). Returns binary raster
    (n_used, T) int8.
    Seeds: EVERY local maximum of |x| >= mean + threshold*SD
    (max_raster). No one-event-per-segment collapse, so a burst
    contributes one event per pulse instead of one event at the
    largest pulse. Propagation: for each seed segment window, every
    other channel k with Pearson r > R gets k's OWN above-threshold
    local maxima inside that window -- never k's argmax, and never an
    event where k crosses no threshold. Every event in the output is
    therefore a real above-threshold pulse on its own channel.
    NOTE: with per-pulse seeds the propagation adds nothing beyond
    the seeds (every above-threshold pulse on k is already a seed),
    which is the point: under the old rule the R step's only output
    was invented events. The gate is kept in code so the R=0.75 rule
    stays visible and auditable; dropping the R step entirely is a
    separate call."""
    if channels is None:
        channels = np.arange(Z.shape[0])
    Z = Z[channels]
    n, T = Z.shape
    mu = Z.mean(axis=1); sd = Z.std(axis=1)
    thr = mu + threshold * sd
    # seeds: per-pulse local maxima above threshold (no segment collapse)
    raster = max_raster(Z, threshold=threshold, channels=None)
    # propagation: R-gated, per-pulse, threshold-checked on k
    for i in range(n):
        xi = Z[i]
        bounds = _segments_for_channel(xi)
        seeds_i = np.flatnonzero(raster[i] > 0)
        if len(seeds_i) == 0:
            continue
        for s in range(len(bounds) - 1):
            a, b = int(bounds[s]), int(bounds[s + 1])
            L = b - a
            if L < 2:
                continue
            if not np.any((seeds_i >= a) & (seeds_i < b)):
                continue
            S = Z[:, a:b]
            Sm = S.mean(axis=1, keepdims=True)
            Ss = S.std(axis=1, keepdims=True); Ss[Ss == 0] = 1.0
            Zs = (S - Sm) / Ss
            z_seed = Zs[i]
            denom = L
            r = (Zs @ z_seed) / denom
            r[i] = 0.0
            for k in np.where(r > R)[0]:
                # k's own above-threshold local maxima inside this
                # window; raster[k] already holds them (max_raster),
                # so this copies them in -- it never invents an event.
                pk = np.flatnonzero(raster[k, a:b] > 0)
                raster[k, a + pk] = 1
    return raster


def max_raster(Z, threshold=4.0, channels=None):
    """Threshold-only raster: event at local maxima with |x| >= mean+4*SD.
    (Varley max_raster, no coherence propagation.)"""
    if channels is None:
        channels = np.arange(Z.shape[0])
    Z = Z[channels]
    n, T = Z.shape
    mu = Z.mean(axis=1); sd = Z.std(axis=1)
    thr = mu + threshold * sd
    raster = np.zeros((n, T), dtype=np.int8)
    for i in range(n):
        xi = Z[i]
        # local maxima of |x| : peak of x or trough of x
        cand = np.where((np.abs(xi[1:-1]) > np.abs(xi[:-2])) &
                        (np.abs(xi[1:-1]) >= np.abs(xi[2:])))[0] + 1
        cand = cand[np.abs(xi[cand]) >= thr[i]]
        raster[i, cand] = 1
    return raster


def jitter_raster(R, rng, sd_ms=500.0):
    """Varley jitter null (randomizeasdf2, Gaussian SD 500 ms): shift every
    event in the binary raster by an independent N(0, sd_ms) sample, clip
    to [0, T), rebuild a binary raster (collisions collapse to 1).
    Returns an int8 raster of the same shape."""
    R = np.asarray(R)
    coords = np.argwhere(R > 0)
    if len(coords) == 0:
        return R.copy()
    shifts = np.round(rng.normal(0.0, sd_ms, size=len(coords))).astype(int)
    new_t = np.clip(coords[:, 1] + shifts, 0, R.shape[1] - 1)
    Rj = np.zeros_like(R)
    Rj[coords[:, 0], new_t] = 1
    return Rj


# NCC COMPLEXITY: NOT IMPLEMENTED in this pipeline, by explicit decision
# (fix2). Varley's strongest drug discriminator was NCC `complexity`
# (Tononi-Sporns-Edelman integrated information, 10^3 samples). The NCC
# Toolbox MATLAB source is unavailable (zip link dead, 404), and the
# Marshall paper text does not specify the subset-entropy computation
# precisely enough to re-implement it as a validated port. Writing a
# from-scratch "complexity" from the paper text would produce numbers
# that look like Varley's measure but are not it. That would be faking
# it. The measure is therefore NOT computed, and its absence is stated
# as a limit in REPORT.md section 8. Do not add a complexity column
# unless it is implemented from a verified source and validated on
# synthetic data with a known ground truth.

# ---------------------------------------------------------------- avalanches
def extract_avalanches(raster):
    """Return sizes S (total events), durations T (bins), profiles (list of
    per-bin event-count arrays). 1 ms bins, no rebinning (Varley)."""
    a = raster.sum(axis=0).astype(np.int32)
    nz = a > 0
    # run boundaries
    d = np.diff(np.concatenate([[0], nz.view(np.int8), [0]]))
    starts = np.where(d == 1)[0]; ends = np.where(d == -1)[0]
    S = np.array([a[s:e].sum() for s, e in zip(starts, ends)], dtype=np.int64)
    T = np.array([e - s for s, e in zip(starts, ends)], dtype=np.int64)
    profiles = [a[s:e].astype(float) for s, e in zip(starts, ends)]
    return S, T, profiles


def _disc_loglik(tau, n, slog, xmin, xmax):
    # loglik = -n*log(sum_{k=xmin}^{xmax} k^-tau) - tau*sum(log x);
    # slog = sum(log x) is precomputed once per sample (it does not depend on tau).
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    Z = np.sum(ks ** (-tau))
    return -n * np.log(Z) - tau * slog


def _mle_tau(x, xmin, xmax):
    from scipy.optimize import minimize_scalar
    xf = np.asarray(x, dtype=np.float64)
    slog = float(np.sum(np.log(xf))); n = len(xf)
    res = minimize_scalar(lambda t: -_disc_loglik(t, n, slog, xmin, xmax),
                          bounds=(1.05, 8.0), method='bounded',
                          options={'xatol': 1e-4})
    return float(res.x)


def _ks_stat(x, tau, xmin, xmax):
    xs = np.sort(x)
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    pmf = ks ** (-tau); pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    # empirical CDF on the fitted range
    emp = np.searchsorted(xs, ks, side='right') / len(xs)
    return float(np.max(np.abs(cdf - emp)))


def fit_truncated_powerlaw(x, xmin_grid=None, xmax_frac_grid=None, n_boot=200, seed=0):
    """Discrete doubly-truncated power-law MLE (Clauset-style).
    Grid-search (xmin, xmax) minimising KS; tau by MLE at each grid point.
    p = parametric bootstrap: fraction of synthetic samples (drawn from the
    fitted law, same n) whose refit KS (tau only, xmin/xmax fixed) >= observed KS.
    Returns dict(tau, xmin, xmax, ks, p, n, n_fit)."""
    x = np.asarray(x, dtype=np.int64)
    x = x[x >= 1]
    n = len(x)
    xmax_obs = int(x.max())
    if xmin_grid is None:
        xmin_grid = list(range(1, min(41, xmax_obs)))
    xmax_grid = sorted({xmax_obs} | {int(np.quantile(x, q)) for q in (0.999, 0.995, 0.99, 0.98, 0.95)})
    xmax_grid = [v for v in xmax_grid if v >= 10]
    best = None
    for xmin in xmin_grid:
        xf = x[x >= xmin]
        if len(xf) < 50:
            continue
        for xmax in xmax_grid:
            if xmax <= xmin + 3:
                continue
            tau = _mle_tau(xf, xmin, xmax)
            ks = _ks_stat(xf, tau, xmin, xmax)
            if best is None or ks < best['ks']:
                best = dict(tau=tau, xmin=xmin, xmax=xmax, ks=ks, n_fit=len(xf))
    if best is None:
        return dict(tau=np.nan, xmin=np.nan, xmax=np.nan, ks=np.nan, p=np.nan, n=n, n_fit=0)
    rng = np.random.default_rng(seed)
    ks_list = np.arange(best['xmin'], best['xmax'] + 1, dtype=np.float64)
    pmf = ks_list ** (-best['tau']); pmf /= pmf.sum()
    cnt = 0
    for _ in range(n_boot):
        xs = rng.choice(ks_list, size=best['n_fit'], p=pmf)
        tau_b = _mle_tau(xs, best['xmin'], best['xmax'])
        ks_b = _ks_stat(xs, tau_b, best['xmin'], best['xmax'])
        if ks_b >= best['ks']:
            cnt += 1
    best['p'] = cnt / n_boot
    best['n'] = n
    return best


def mean_size_vs_duration(S, T, min_count=5):
    """Log-log regression of <S>(T) on T. Returns (slope 1/sigma-nu-z,
    intercept, n_points, T_vals, Smean_vals)."""
    df = {}
    for s, t in zip(S, T):
        df.setdefault(int(t), []).append(int(s))
    Ts = np.array(sorted(df)); Sm = np.array([np.mean(df[t]) for t in Ts])
    cnt = np.array([len(df[t]) for t in Ts])
    m = cnt >= min_count
    Ts, Sm = Ts[m], Sm[m]
    if len(Ts) < 3:
        return np.nan, np.nan, len(Ts), Ts, Sm
    slope, intercept, *_ = stats.linregress(np.log(Ts), np.log(Sm))
    return float(slope), float(intercept), len(Ts), Ts, Sm


def branching_estimates(raster):
    """Branching parameter sigma (Beggs & Plenz 2003) and Wilting-Priesemann MR estimator.
    a_t = events per 1-ms bin. Branching parameter sigma: mean over within-avalanche bins of
    a_{t+1}/a_t (a_t>0). MR: slope of E[a_{t+1}|a_t] vs a_t (binned means,
    regression through origin on bin means weighted by counts)."""
    a = raster.sum(axis=0).astype(float)
    nz = a > 0
    # Beggs: only bins inside avalanches (t and t+1 both in an avalanche run)
    inside = nz[:-1] & nz[1:]
    ratios = a[1:][inside] / a[:-1][inside]
    sigma_beggs = float(np.mean(ratios)) if len(ratios) else np.nan
    # MR estimator
    vals = {}
    for t in range(len(a) - 1):
        if a[t] > 0:
            vals.setdefault(a[t], []).append(a[t + 1])
    xs = np.array(sorted(vals)); ys = np.array([np.mean(vals[v]) for v in xs])
    ws = np.array([len(vals[v]) for v in xs], dtype=float)
    if len(xs) >= 3:
        slope = float(np.sum(ws * xs * ys) / np.sum(ws * xs * xs))
    else:
        slope = np.nan
    return sigma_beggs, slope, int(inside.sum())


def shape_collapse_gamma(profiles, durations, gamma_grid=None):
    """Profile rescaling collapse (Friedman et al. 2012 method).
    Average profile for duration T scales as <s(t|T)> = T^(1/sigma-nu-z - 1)
    * F(t/T) (Varley: gamma = 1/sigma-nu-z - 1). So rescaling
    y = s(t) / T^(g-1) collapses profiles when g = 1/sigma-nu-z.
    Returns (best 1/sigma-nu-z, collapse_error, grid, errors)."""
    if gamma_grid is None:
        gamma_grid = np.arange(0.5, 2.51, 0.05)
    from collections import defaultdict
    by_T = defaultdict(list)
    for p, t in zip(profiles, durations):
        by_T[int(t)].append(p)
    Ts = sorted(t for t, ps in by_T.items() if len(ps) >= 10)
    if len(Ts) < 3:
        return np.nan, np.nan, gamma_grid, np.full_like(gamma_grid, np.nan, dtype=float)
    avg = {t: np.mean(by_T[t], axis=0) for t in Ts}
    grid = np.linspace(0, 1, 50)
    errs = []
    for g in gamma_grid:
        interp = []
        for t in Ts:
            y = avg[t] / (t ** (g - 1))
            x = np.arange(t) / max(t - 1, 1)
            interp.append(np.interp(grid, x, y))
        interp = np.array(interp)
        errs.append(float(np.mean(np.var(interp, axis=0))))
    errs = np.array(errs)
    i = int(np.argmin(errs))
    return float(gamma_grid[i]), float(errs[i]), gamma_grid, errs
