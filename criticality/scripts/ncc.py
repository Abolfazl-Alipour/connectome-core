"""NCC Toolbox port (Marshall, Timme et al., Front. Physiol. 2016;7:250,
PMC4921690) - doubly truncated discrete power-law MLE (plmle / pvcalc /
plparams), weighted size-given-duration fit (sizegivdurwls), and automated
shape collapse (avgshapes / avshapecollapse / avshapecollapsestd).

Ported from the paper text (Sections 3.2, 3.4, 4.2, 4.4). The NCC Toolbox
MATLAB zip link on the author's software page is dead (404 on 2026-11-26),
so the exact .m source could not be read; every rule below is the one the
paper states, and any choice the paper leaves open is marked CHOICE.

Method, per Marshall et al.:
  * Cuts before fitting: drop values < 4 and values with < 20 occurrences
    (Section 3.2). Same cuts as the shape collapse (Section 4.2).
  * plmle: PMF f(x) = A(alpha, xmin, xmax) * x^-alpha, A = 1/sum(k^-alpha).
    Log-likelihood per sample (Eq. 12):
    l(alpha) = -log(sum_{k=xmin}^{xmax} k^-alpha) - alpha * mean(log x).
    Lattice search: alpha in [1,5] step 0.1, refine +-step at step/10,
    three rounds, precision 1e-3.
  * pvcalc: N_PLM = 500 model data sets drawn from the fitted law over the
    fit range; p = fraction with KS >= KS of the real data. Accept if
    p >= p_thresh = 0.2. Early stop: halt if P(Binomial, success prob 0.2)
    of ever reaching p >= 0.2 falls below 0.1%.
  * plparams: if the full cut range is rejected, search successively
    smaller ranges in the log sense, range = log(xmax)/log(xmin); the
    largest accepted range is reported.
  * sizegivdurwls: weighted least squares on log durations vs log mean
    sizes, weights = number of avalanches of that duration; only durations
    inside the fitted duration range, with the 4 / 20 cuts. Error from the
    weighted least-squares covariance (lscov equivalent).
  * avgshapes: average profile per duration, durations >= 4 with >= 20
    occurrences.
  * avshapecollapse: scale each average profile to length 1 (t/T),
    linearly interpolate at 1000 points, variance across profiles at each
    point, error = mean variance / span^2, span = max - min of the
    RESCALED profiles at that scaling parameter (CHOICE: a fixed raw span
    makes the error trivially minimal at large g, because rescaling
    crushes every profile toward zero while the denominator stays fixed;
    the rescaled span keeps the error scale-invariant, so the minimum
    measures shape alignment). Lattice search of the scaling parameter
    g = 1/sigma nu z in [1,5] to 1e-3 (the paper writes "1 <= gamma <= 5"; the code
    parameter is 1/sigma nu z, rescaled as T^(g-1), because Eq. 15 gives
    gamma_profile = 1/sigma nu z - 1 and the paper's own example finds
    1/sigma nu z = 1.498, i.e. gamma_profile = 0.498, outside [1,5] - so
    the [1,5] lattice must be on 1/sigma nu z itself). Then a quadratic
    fit of the collapsed mean curve and the mean absolute curvature
    (Eq. 16).
  * avshapecollapsestd: bootstrap (resample avalanches, redo collapse),
    standard deviation of the collapse exponent over trials.
  * Branching parameter sigma: NOT in the NCC paper text under the name
    brestimate (no match in PMC4921690); reported here by the branching parameter sigma (Beggs & Plenz 2003)
    and the Wilting-Priesemann MR estimator from pipeline.py.
    Both are standard; neither claims to be the NCC brestimate.

Naming: tau = size exponent, alpha = duration exponent,
1/sigma-nu-z = <S>(T) exponent (scaling exponent, NOT the branching
parameter). Varley Table 1 "Sigma Nu Z" is 1/sigma-nu-z.
"""
import numpy as np
from scipy import stats

P_THRESH = 0.2      # Marshall Sec. 3.2: accept if p >= 0.2
N_MODELS = 500      # Marshall Sec. 3.2: N_PLM = 500
MIN_VAL = 4         # cuts: values < 4 dropped
MIN_OCC = 20        # cuts: values with < 20 occurrences dropped
N_POINTS = 1000     # shape-collapse interpolation points


# ------------------------------------------------------------------ plmle
def _loglik_grid(alpha_grid, slog_mean, xmin, xmax):
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    Z = np.sum(ks[None, :] ** (-alpha_grid[:, None]), axis=1)
    return -np.log(Z) - alpha_grid * slog_mean


def lattice_mle(x, xmin, xmax):
    """MLE exponent for a doubly truncated discrete power law on [xmin, xmax]
    by the Marshall lattice search ([1,5] step 0.1, refine to 1e-3).
    x: samples already restricted to [xmin, xmax]."""
    xf = np.asarray(x, dtype=np.float64)
    xf = xf[(xf >= xmin) & (xf <= xmax)]
    if len(xf) == 0:
        return np.nan
    slog_mean = float(np.mean(np.log(xf)))
    lo, hi, step = 1.0, 5.0, 0.1
    best = np.nan
    for _ in range(3):
        grid = np.arange(lo, hi + 1e-12, step)
        ll = _loglik_grid(grid, slog_mean, xmin, xmax)
        i = int(np.argmax(ll))
        best = float(grid[i])
        lo = max(1.0, best - step)
        hi = min(5.0, best + step)
        step /= 10.0
    return best


def ks_stat(x, alpha, xmin, xmax):
    """Kolmogorov-Smirnov statistic between data restricted to [xmin, xmax]
    and the fitted doubly truncated power law."""
    xs = np.sort(np.asarray(x, dtype=np.float64))
    xs = xs[(xs >= xmin) & (xs <= xmax)]
    if len(xs) == 0:
        return np.nan
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    pmf = ks ** (-alpha)
    pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    emp = np.searchsorted(xs, ks, side='right') / len(xs)
    return float(np.max(np.abs(cdf - emp)))


def apply_cuts(x, min_val=MIN_VAL, min_occ=MIN_OCC):
    """Marshall Sec. 3.2 cuts. The cuts define the fit RANGE: xmin is the
    smallest value >= min_val with >= min_occ occurrences, xmax the
    largest value with >= min_occ occurrences, and the fit uses ALL data
    inside [xmin, xmax]. CHOICE: taking only the values that individually
    pass the occurrence cut would leave holes in the range (a value with
    19 counts dropped while a larger value with 21 counts is kept) and
    bias the MLE upward; the cuts set the range, the range holds the data."""
    x = np.asarray(x, dtype=np.int64)
    vals, counts = np.unique(x, return_counts=True)
    ok = [(int(v), int(c)) for v, c in zip(vals, counts) if v >= min_val and c >= min_occ]
    if not ok:
        return np.array([], dtype=np.int64), np.nan, np.nan
    xmin = min(v for v, _ in ok)
    xmax = max(v for v, _ in ok)
    xf = x[(x >= xmin) & (x <= xmax)]
    return xf, xmin, xmax


def _draw_truncated_powerlaw(rng, n, alpha, xmin, xmax):
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    pmf = ks ** (-alpha)
    pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    u = rng.random(n)
    return ks[np.searchsorted(cdf, u)]


def pvcalc(x, alpha, xmin, xmax, n_models=N_MODELS, seed=0):
    """p-value for a fitted doubly truncated power law (Marshall Sec. 3.2).
    Returns (p, ks_real, n_done, early_stop)."""
    xf = np.asarray(x, dtype=np.int64)
    xf = xf[(xf >= xmin) & (xf <= xmax)]
    n = len(xf)
    ks_real = ks_stat(xf, alpha, xmin, xmax)
    if n == 0 or not np.isfinite(ks_real):
        return np.nan, ks_real, 0, False
    rng = np.random.default_rng(seed)
    need = int(np.ceil(P_THRESH * n_models))
    succ = 0
    done = 0
    early = False
    while done < n_models:
        batch = min(50, n_models - done)
        for _ in range(batch):
            xs = _draw_truncated_powerlaw(rng, n, alpha, xmin, xmax)
            a_b = lattice_mle(xs, xmin, xmax)
            if ks_stat(xs, a_b, xmin, xmax) >= ks_real:
                succ += 1
        done += batch
        # Early stop: P(reaching `need` successes | prob 0.2) < 0.001 ?
        rem = n_models - done
        if rem > 0 and stats.binom.sf(need - succ - 1, rem, P_THRESH) < 0.001:
            early = True
            break
    return succ / done, ks_real, done, early


def plparams(x, max_candidates=25, n_models=N_MODELS, seed=0):
    """Marshall plparams: largest log-range accepted as a truncated power
    law (p >= 0.2). Returns dict(alpha, xmin, xmax, ks, p, n, n_fit,
    accepted, ranges_tested)."""
    x = np.asarray(x, dtype=np.int64)
    x = x[x >= 1]
    n = len(x)
    xf, xmin0, xmax0 = apply_cuts(x)
    if len(xf) < 50:
        return dict(alpha=np.nan, xmin=np.nan, xmax=np.nan, ks=np.nan, p=np.nan,
                    n=n, n_fit=len(xf), accepted=False, ranges_tested=0)
    # Full cut range first.
    alpha = lattice_mle(xf, xmin0, xmax0)
    p, ks, _, _ = pvcalc(xf, alpha, xmin0, xmax0, n_models=n_models, seed=seed)
    if p >= P_THRESH:
        return dict(alpha=alpha, xmin=xmin0, xmax=xmax0, ks=ks, p=p, n=n,
                    n_fit=len(xf), accepted=True, ranges_tested=1)
    # Successively smaller log-ranges, largest first.
    vals = np.unique(xf)
    cands = set()
    for lo in vals[:12]:
        for hi in vals[-12:]:
            if hi > lo and np.sum((xf >= lo) & (xf <= hi)) >= 50:
                cands.add((int(lo), int(hi)))
    cands.discard((xmin0, xmax0))
    ordered = sorted(cands, key=lambda c: np.log(c[1]) / np.log(c[0]), reverse=True)
    tested = 1
    for xmin, xmax in ordered[:max_candidates]:
        sub = xf[(xf >= xmin) & (xf <= xmax)]
        a = lattice_mle(sub, xmin, xmax)
        p2, ks2, _, _ = pvcalc(sub, a, xmin, xmax, n_models=n_models, seed=seed + 1)
        tested += 1
        if p2 >= P_THRESH:
            return dict(alpha=a, xmin=xmin, xmax=xmax, ks=ks2, p=p2, n=n,
                        n_fit=len(sub), accepted=True, ranges_tested=tested)
    return dict(alpha=alpha, xmin=xmin0, xmax=xmax0, ks=ks, p=p, n=n,
                n_fit=len(xf), accepted=False, ranges_tested=tested)


# ------------------------------------------------------- size given duration
def sizegivdurwls(S, T, dur_xmin, dur_xmax, min_occ=MIN_OCC, min_dur=MIN_VAL):
    """Weighted least squares of log <S>(T) on log T (Marshall Sec. 3.2 /
    Fig. 5). Only durations in [dur_xmin, dur_xmax] with >= min_occ
    occurrences and >= min_dur. Returns (slope 1/sigma-nu-z, stderr,
    n_points, T_vals, Smean_vals)."""
    S = np.asarray(S, dtype=np.float64)
    T = np.asarray(T, dtype=np.int64)
    from collections import defaultdict
    d = defaultdict(list)
    for s, t in zip(S, T):
        d[int(t)].append(float(s))
    Ts, Sm, cnt = [], [], []
    for t in sorted(d):
        if t < max(min_dur, dur_xmin) or t > dur_xmax:
            continue
        if len(d[t]) < min_occ:
            continue
        Ts.append(t)
        Sm.append(float(np.mean(d[t])))
        cnt.append(len(d[t]))
    Ts = np.array(Ts, dtype=float)
    Sm = np.array(Sm, dtype=float)
    cnt = np.array(cnt, dtype=float)
    if len(Ts) < 3:
        return np.nan, np.nan, len(Ts), Ts, Sm
    X = np.log(Ts)
    Y = np.log(Sm)
    W = cnt
    Xm = np.vstack([np.ones_like(X), X]).T
    WX = Xm * np.sqrt(W)[:, None]
    WY = Y * np.sqrt(W)
    beta, *_ = np.linalg.lstsq(WX, WY, rcond=None)
    resid = Y - Xm @ beta
    dof = max(len(Ts) - 2, 1)
    s2 = float(np.sum(W * resid ** 2) / dof)
    cov = s2 * np.linalg.inv(WX.T @ WX)
    return float(beta[1]), float(np.sqrt(cov[1, 1])), len(Ts), Ts, Sm


# ------------------------------------------------------------ shape collapse
def avgshapes(profiles, durations, min_dur=MIN_VAL, min_occ=MIN_OCC):
    """Mean avalanche profile per duration (Marshall Sec. 4.2).
    Returns {T: mean profile array} for T >= min_dur with >= min_occ
    avalanches."""
    from collections import defaultdict
    by_T = defaultdict(list)
    for p, t in zip(profiles, durations):
        by_T[int(t)].append(np.asarray(p, dtype=float))
    return {t: np.mean(ps, axis=0) for t, ps in by_T.items()
            if t >= min_dur and len(ps) >= min_occ}


def _interp_profiles(avg, n_points=N_POINTS):
    u = np.linspace(0.0, 1.0, n_points)
    Ts = sorted(avg)
    interp = {}
    for t in Ts:
        prof = avg[t]
        x = np.arange(t) / max(t - 1, 1)
        interp[t] = np.interp(u, x, prof)
    return u, Ts, interp


def avshapecollapse(avg, n_points=N_POINTS):
    """Automated shape collapse (Marshall Sec. 4.2). g = 1/sigma-nu-z,
    rescaling y = profile / T^(g-1), lattice g in [1,5] to 1e-3.
    Returns (g, error, mean_abs_curvature, u, collapsed_mean_curve,
    error_grid, g_grid)."""
    if len(avg) < 3:
        return (np.nan, np.nan, np.nan, None, None, None, None)
    u, Ts, interp = _interp_profiles(avg, n_points)
    # Span is computed on the RESCALED profiles at each g: with a fixed
    # raw span, the error is trivially minimised by large g (rescaling
    # crushes every profile toward zero while the denominator stays
    # fixed). The rescaled span keeps the error scale-invariant, so the
    # minimum measures shape alignment, not magnitude.

    def collapse_error(g):
        Y = np.array([interp[t] / (t ** (g - 1.0)) for t in Ts])
        span = float(Y.max() - Y.min())
        if span <= 0:
            return np.inf, Y
        return float(np.mean(np.var(Y, axis=0)) / span ** 2), Y

    lo, hi, step = 1.0, 5.0, 0.1
    best_g, best_err, best_Y = np.nan, np.inf, None
    grids, errs = [], []
    for _ in range(3):
        grid = np.arange(lo, hi + 1e-12, step)
        for g in grid:
            e, Y = collapse_error(float(g))
            grids.append(float(g))
            errs.append(e)
            if e < best_err:
                best_err, best_g, best_Y = e, float(g), Y
        lo = max(1.0, best_g - step)
        hi = min(5.0, best_g + step)
        step /= 10.0
    mean_curve = best_Y.mean(axis=0)
    # Quadratic fit of the collapsed mean curve; mean |curvature| (Eq. 16).
    a2, a1, _ = np.polyfit(u, mean_curve, 2)
    fp = 2 * a2 * u + a1
    fpp = 2 * a2
    curv = float(np.mean(np.abs(fpp) / (1 + fp ** 2) ** 1.5))
    return best_g, best_err, curv, u, mean_curve, np.array(errs), np.array(grids)


def avshapecollapsestd(profiles, durations, n_trials=20, seed=0,
                       min_dur=MIN_VAL, min_occ=MIN_OCC):
    """Bootstrap std of the shape-collapse exponent (Marshall Sec. 4.4)."""
    profiles = list(profiles)
    durations = np.asarray(durations)
    n = len(durations)
    rng = np.random.default_rng(seed)
    gs = []
    for _ in range(n_trials):
        idx = rng.integers(0, n, size=n)
        avg = avgshapes([profiles[i] for i in idx], durations[idx],
                        min_dur=min_dur, min_occ=min_occ)
        g, _, _, _, _, _, _ = avshapecollapse(avg)
        if np.isfinite(g):
            gs.append(g)
    if len(gs) < 2:
        return np.nan, gs
    return float(np.std(gs, ddof=1)), gs


# ------------------------------------------------------------------ branching
def branching_estimates(raster):
    """Branching parameter sigma (Beggs & Plenz 2003) + Wilting-Priesemann MR estimator (from
    pipeline.py; the NCC paper text does not name its branching function)."""
    from pipeline import branching_estimates as _be
    return _be(raster)
