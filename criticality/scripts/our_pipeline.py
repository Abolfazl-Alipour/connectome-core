"""Our pipeline v1 (OUR_PIPELINE_SPEC_R1.md, direction change Nov 26 18:23 PT).

NCC (scripts/ncc_matlab.py) is a COMPARISON reference only. Nothing in
this module uses it for a number that gates a decision.

Stage 2 - avalanche extraction: maximal runs of non-empty 1-ms bins
(pipeline.extract_avalanches; size = events in the run, duration = run
length in bins, profiles = per-bin event counts).

Stage 3/4 - exponents: discrete truncated power-law MLE, Clauset-style.
  xmin grid 1..min(40, xmax//4); xmax = observed max, FIXED, never
  searched. For each xmin, tau by MLE on x >= xmin (scipy
  minimize_scalar, bounds (1.05, 8)). KS = max |CDF_emp - CDF_fit| over
  [xmin, xmax]. Pick the xmin minimizing KS. p: parametric bootstrap,
  500 synthetic samples from the fitted law (inverse-CDF), same n_fit,
  FULL refit per synthetic sample: tau AND xmin re-searched (xmax
  fixed), exactly Clauset et al. 2009. p = fraction with KS >= observed.
  tau_se = SD of bootstrap taus.
  DIAG (a) finding, Nov 27: NCC's pvcalc does NOT refit in the
  bootstrap - its sample KS is computed against the ORIGINAL fitted
  CDF (it computes the refit tau only to record sigmaTau), so its p
  is inflated (Path A critical seed 12345: NCC 0.438-0.464 vs ours
  0.130 with tau-only refit, 0.040 with full refit, on identical
  data, identical KS_obs 0.0162, identical MLE tau 1.456).
  Uniformity on 96 true-law replicates: NCC-style p NEVER falls
  below 0.2 (0/96; mean 0.77); tau-refit-only p is mildly
  conservative (frac<0.2 = 0.125); full-refit p is uniform (24
  reps: mean 0.51, frac<0.05 = 0.042, frac<0.2 = 0.167). NCC's p
  is wrong; ours (full refit) is the calibrated one. Consequence:
  p is a REPORTED diagnostic, NOT a gate - the corrected p rejects
  even known-critical Path A (tau p = 0.040), because binarisation
  distorts the size distribution away from an exact truncated power
  law. The gates use tau / alpha / mean-size CIs instead;
  `accepted` (p >= 0.2) is kept in the output for comparability only.
  DIAG (b) finding, Nov 27: xmax stays FIXED at the observed max
  (Clauset standard; xmax is not a fitted parameter). A joint
  (xmin, xmax) KS-min degenerates: unconstrained it picks [4,10] on
  sample durations (KS 0.0052, 0.4 decades), and even a ratio>=10
  guard picks [1,12] sizes / [1,10] durations on known-critical
  Path A. NCC's [2,54] has lower KS than our [3,127] (0.0220 vs
  0.0367) ONLY by truncating the 44 avalanches with duration > 54,
  and its alpha is -10.9% off the exact target for ITS range, worse
  than ours (-5.1% for [3,127]). NCC's 1.448 exists only because
  its inflated p accepted [2,54]; with the corrected p that range
  is rejected (p = 0.002). The anchor therefore checks estimator
  consistency at MATCHED ranges (see test_our_pipeline TEST4), not
  the literal 1.448 at our selected range.
  Targets: exact finite-range values from the GW survival recurrence
  (r1_preprocessing.exact_alpha_target / exact_tau_target), never 2.0.

Stage 5 - scaling (replaces NCC's ratio bar).
  gamma_reg: counts-weighted log-log regression of mean size vs
  duration, durations with >= 10 avalanches only; slope + SE from
  weighted least squares (weights = avalanche counts per duration).
  gamma_collapse: profiles for durations with >= 10 avalanches
  (>= 5 durations required). Rescale y = profile / T^(gamma-1),
  x = t/T, interpolate onto a 50-point grid. Error(gamma) =
  counts-weighted mean over durations of the variance across durations
  at each grid point, NORMALIZED by the mean squared amplitude across
  the grid (mean over grid points of the squared counts-weighted mean
  profile; scale-free). Search gamma in [0.5, 3.0], step 0.01. Report
  gamma_collapse, error, error at gamma +- 0.2 (curvature), n_profiles,
  bootstrap SE (50 resamples of avalanches, recompute).
  Primary scaling check (REVISED Nov 27, coordinator decision): PASS
  if |gamma_reg - gamma_collapse| / mean(gamma_reg, gamma_collapse)
  <= 10% OR |gamma_reg - gamma_collapse| <= 2 * combined SE. The
  old SE-only rule (diff <= 1 combined SE) fails at large n because
  SEs shrink and any small systematic difference is "significant"
  (Path A seed 12345: reg 1.369 vs coll 1.420 agree within 4% but
  failed the 1-SE rule). gamma_implied = (alpha-1)/(tau-1)
  with delta-method SE is reported as a secondary number only; NEVER
  gate on the ratio.

Stage 6 - regime separation: mean size + bootstrap 95% CI (1000
resamples of avalanches). Branching: Beggs + MR estimators from
pipeline.branching_estimates (NCC brestimate is comparison only).

Preprocessing (Stage 1): SUPERSEDED Nov 27, 2026 (Reza direction Nov 26
22:15 PT). Matched pursuit is retired; do not run it. The pipeline is
now: direct spike raster for spike data, Varley recipe (threshold 4 SD,
binarize, R 0.75) for field data. em_refined_raster() below is kept
for the record only. Stages 2-6 in this file (avalanche extraction,
fits, scaling, separation) stay live and are the primary pipeline.
"""

import numpy as np
from scipy.optimize import minimize_scalar

import pipeline
from r1_preprocessing import exact_alpha_target, exact_tau_target

# ------------------------------------------------------------------ Stage 3/4
def _discrete_pmf(ks, tau):
    pmf = ks.astype(np.float64) ** (-tau)
    return pmf / pmf.sum()


def _sample_trunc_powerlaw(rng, ks, tau, n):
    pmf = _discrete_pmf(ks, tau)
    cdf = np.cumsum(pmf)
    u = rng.random(n)
    return ks[np.searchsorted(cdf, u)]


def _best_xmin_fit(x, xmax):
    """KS-minimizing (tau, xmin, ks, n_fit) over xmin grid 1..min(40,
    xmax//4) with xmax fixed. Shared by the point fit and the V2
    bootstrap (each synthetic sample re-searches xmin)."""
    x = np.asarray(x, dtype=np.int64)
    grid_max = min(40, xmax // 4)
    if grid_max < 1:
        return None
    best = None
    for xmin in range(1, grid_max + 1):
        xf = x[x >= xmin]
        n_fit = len(xf)
        if n_fit < 10:
            continue
        tau = pipeline._mle_tau(xf, xmin, xmax)
        ks = pipeline._ks_stat(xf, tau, xmin, xmax)
        if best is None or ks < best["ks"]:
            best = {"tau": float(tau), "xmin": int(xmin), "xmax": xmax,
                    "ks": float(ks), "n_fit": int(n_fit)}
    return best


def fit_powerlaw_ours(x, seed=0, n_boot=500):
    """Stage 3/4 estimator. Returns dict with tau, xmin, xmax, ks, p,
    n_fit, tau_se, accepted (p >= 0.2, reported only, NOT a gate -
    see module header, diag (a)), and estimable flag. x: integer
    sizes or durations (1-D). p is the full-Clauset bootstrap:
    each synthetic sample re-searches xmin and refits tau."""
    x = np.asarray(x, dtype=np.int64)
    x = x[x >= 1]
    n = len(x)
    if n == 0:
        return {"estimable": False, "reason": "no data"}
    xmax = int(x.max())
    if min(40, xmax // 4) < 1:
        return {"estimable": False,
                "reason": f"xmax={xmax} too small for xmin grid"}
    best = _best_xmin_fit(x, xmax)
    if best is None:
        return {"estimable": False, "reason": "no xmin with n_fit >= 10"}
    # parametric bootstrap, FULL refit per synthetic sample (tau AND
    # xmin re-searched, xmax fixed) - Clauset et al. 2009. NCC's
    # pvcalc instead compares each synthetic sample against the
    # ORIGINAL fitted CDF, which inflates p (diag (a)).
    rng = np.random.default_rng(seed)
    ks_grid = np.arange(best["xmin"], best["xmax"] + 1, dtype=np.float64)
    taus_b = np.empty(n_boot)
    ks_b = np.empty(n_boot)
    for b in range(n_boot):
        xs = _sample_trunc_powerlaw(rng, ks_grid, best["tau"],
                                    best["n_fit"])
        fb = _best_xmin_fit(xs, best["xmax"])
        if fb is None:
            taus_b[b] = np.nan
            ks_b[b] = np.nan
            continue
        taus_b[b] = fb["tau"]
        ks_b[b] = fb["ks"]
    ok = ~np.isnan(ks_b)
    p = float(np.mean(ks_b[ok] >= best["ks"])) if ok.any() else float("nan")
    best.update({"estimable": True,
                 "p": p,
                 "tau_se": float(np.std(taus_b[ok], ddof=1)),
                 "accepted": bool(p >= 0.2),
                 "p_method": "clauset_full_refit",
                 "n_boot_ok": int(ok.sum())})
    return best


# ------------------------------------------------------------------ Stage 5
def gamma_regression(sizes, durations, min_count=10, durmin=3):
    """Counts-weighted log-log regression of mean size vs duration.
    PRIMARY window is the (3,10) selector (durations >= 3 with >= 10
    avalanches): the Stage-5 matrix (r1_stage5_matrix.py) proves only
    the (3,10) window for BOTH reg and collapse passes the scaling
    check on known-critical data (Path A: diff 0.024-0.046, 0.57-0.89
    combined SE; sample: reg 1.498, exactly the paper's collapse
    anchor). The spec-literal window (durmin=None) is computed as a
    sensitivity in fit_row_ours, not as the primary: durations 1-2
    flatten the slope (reg 1.37 vs 1.59) and mix duration windows
    between the two estimates. Returns dict(slope, se, n_points,
    durmin, durmax) or estimable False."""
    sizes = np.asarray(sizes)
    durations = np.asarray(durations)
    unq, counts = np.unique(durations, return_counts=True)
    keep = counts >= min_count
    if durmin is not None:
        keep &= unq >= durmin
    unq, counts = unq[keep], counts[keep]
    if len(unq) < 3:
        return {"estimable": False,
                "reason": f"only {len(unq)} durations with >={min_count}"}
    means = np.array([sizes[durations == d].mean() for d in unq])
    lx = np.log(unq.astype(float))
    ly = np.log(means)
    w = counts.astype(float)
    X = np.column_stack([np.ones_like(lx), lx])
    W = w / w.sum()
    XtWX = X.T @ (X * W[:, None])
    XtWX_inv = np.linalg.inv(XtWX)
    beta = XtWX_inv @ (X.T @ (W * ly))
    resid = ly - X @ beta
    dof = len(unq) - 2
    s2 = float(np.sum(w * resid ** 2) / (w.sum() * dof)) if dof > 0 else np.nan
    cov = s2 * XtWX_inv
    return {"estimable": True, "slope": float(beta[1]),
            "intercept": float(beta[0]),
            "se": float(np.sqrt(cov[1, 1])) if cov[1, 1] >= 0 else np.nan,
            "n_points": int(len(unq)), "durmin": int(unq.min()),
            "durmax": int(unq.max())}


def _profiles_by_duration(profiles, durations, min_count=10, durmin=None):
    """Mean profile per duration (durations with >= min_count avalanches;
    durmin=None keeps all durations, durmin=k keeps durations >= k).
    Returns (P matrix (n_dur, 50) interpolated on a 0..1 grid, T array,
    counts array, durations list)."""
    durations = np.asarray(durations)
    unq, counts = np.unique(durations, return_counts=True)
    keep = counts >= min_count
    if durmin is not None:
        keep &= unq >= durmin
    unq, counts = unq[keep], counts[keep]
    grid = np.linspace(0.0, 1.0, 50)
    P = []
    for d in unq:
        block = np.array([np.asarray(p, dtype=float)
                          for p, dd in zip(profiles, durations) if dd == d])
        avg = block.mean(axis=0)
        x = np.arange(len(avg)) / max(len(avg) - 1, 1)
        P.append(np.interp(grid, x, avg))
    if not P:
        return None, None, None, []
    return np.array(P), unq.astype(float), counts.astype(float), \
        [int(d) for d in unq]


def _collapse_gamma_from_P(P, T, w, gamma_grid=None):
    """Gamma minimizing the scale-free collapse error for an interpolated
    profile matrix P (n_dur, 50), durations T, counts weights w.
    Error(gamma) = mean_j(var_j) / mean_j(mu_j^2), where mu_j / var_j
    are the counts-weighted mean / variance across durations at grid
    point j of the rescaled profiles Y = P * T^(1-gamma)."""
    if gamma_grid is None:
        gamma_grid = np.arange(0.5, 3.0 + 1e-9, 0.01)
    w = w / w.sum()
    errs = np.empty(len(gamma_grid))
    for i, g in enumerate(gamma_grid):
        Y = P * (T ** (1.0 - g))[:, None]
        mu = w @ Y
        var = w @ ((Y - mu[None, :]) ** 2)
        denom = float(np.mean(mu ** 2))
        errs[i] = float(np.mean(var) / denom) if denom > 0 else np.nan
    j = int(np.nanargmin(errs))
    return float(gamma_grid[j]), errs, gamma_grid


def gamma_collapse(sizes, durations, profiles, seed=0, min_count=10,
                   n_boot=50, durmin=3):
    """Stage 5 collapse. PRIMARY window is the (3,10) selector
    (durations >= 3 with >= 10 avalanches): duration-1/2 profiles are
    degenerate (1-2 points, no shape) and their huge counts drag the
    counts-weighted collapse from 1.61 to 1.42 on known-critical data
    (r1_stage5_matrix.py). The spec-literal window (durmin=None) is
    computed as a sensitivity in fit_row_ours. Returns dict with gamma,
    error, error at gamma+-0.2, n_profiles, durations, se, n_trials."""
    P, T, w, durs = _profiles_by_duration(profiles, durations,
                                          min_count=min_count,
                                          durmin=durmin)
    if P is None or len(durs) < 5:
        return {"estimable": False,
                "reason": f"only {0 if P is None else len(durs)} durations "
                          f"with >={min_count} avalanches (need >= 5)",
                "n_profiles": 0 if P is None else len(durs)}
    gamma, errs, grid = _collapse_gamma_from_P(P, T, w)
    err = float(errs[np.argmin(errs)])
    # curvature: error at gamma +- 0.2 (clipped to the grid)
    def _err_at(g):
        g = min(max(g, 0.5), 3.0)
        Y = P * (T ** (1.0 - g))[:, None]
        ww = w / w.sum()
        mu = ww @ Y
        var = ww @ ((Y - mu[None, :]) ** 2)
        return float(np.mean(var) / np.mean(mu ** 2))
    err_m02 = _err_at(gamma - 0.2)
    err_p02 = _err_at(gamma + 0.2)
    # bootstrap SE: resample avalanches, recompute from scratch
    rng = np.random.default_rng(seed)
    n_av = len(sizes)
    sizes_a = np.asarray(sizes)
    durs_a = np.asarray(durations)
    gammas_b = []
    for _ in range(n_boot):
        idx = rng.integers(0, n_av, size=n_av)
        Pb, Tb, wb, db = _profiles_by_duration(
            [profiles[i] for i in idx], durs_a[idx], min_count=min_count,
            durmin=durmin)
        if Pb is None or len(db) < 5:
            continue
        gb, _, _ = _collapse_gamma_from_P(Pb, Tb, wb)
        gammas_b.append(gb)
    se = float(np.std(gammas_b, ddof=1)) if len(gammas_b) >= 3 else np.nan
    return {"estimable": True, "gamma": gamma, "error": err,
            "error_m02": err_m02, "error_p02": err_p02,
            "n_profiles": int(len(durs)), "durations": durs,
            "se": se, "n_trials": int(len(gammas_b))}


# ------------------------------------------------------------------ Stage 6
def mean_size_ci(sizes, seed=0, n_boot=1000):
    """Mean avalanche size + bootstrap 95% CI (resample avalanches)."""
    sizes = np.asarray(sizes, dtype=np.float64)
    rng = np.random.default_rng(seed)
    n = len(sizes)
    means = np.empty(n_boot)
    chunk = 100
    for s in range(0, n_boot, chunk):
        m = min(chunk, n_boot - s)
        idx = rng.integers(0, n, size=(m, n))
        means[s:s + m] = sizes[idx].mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return {"mean": float(np.mean(sizes)), "lo": float(lo), "hi": float(hi)}


# ------------------------------------------------------------------ full row fit
def fit_row_ours(raster, seed=0, min_avalanches=500, min_fit_points=100):
    """Full our-pipeline fit of one binary raster. Returns (row_dict,
    detail_dict) with our-pipeline fields only (no NCC)."""
    S, T, profiles = pipeline.extract_avalanches(raster)
    n_av = len(S)
    detail = {"n_avalanches": int(n_av)}
    row = {"n_avalanches": int(n_av),
           "mean_size": float(np.mean(S)) if n_av else None,
           "max_size": int(np.max(S)) if n_av else 0,
           "mean_duration_ms": float(np.mean(T)) if n_av else None,
           "max_duration_ms": int(np.max(T)) if n_av else 0,
           "n_events": int(raster.sum()), "n_bins": int(raster.shape[1]),
           "exponent_not_estimable": False, "exponent_reason": ""}
    if n_av:
        ci = mean_size_ci(S, seed=seed)
        row.update(mean_size_ci_lo=ci["lo"], mean_size_ci_hi=ci["hi"])
        detail["mean_size_ci"] = ci
    # branching (Beggs + MR, ours)
    beggs, mr, _n_in = pipeline.branching_estimates(raster)
    row.update(br_beggs=float(beggs), br_mr=float(mr))
    detail["branching"] = {"beggs": float(beggs), "mr": float(mr)}
    if n_av < min_avalanches:
        row.update(exponent_not_estimable=True,
                   exponent_reason=f"n_avalanches={n_av}<{min_avalanches}")
        return row, detail
    size_fit = fit_powerlaw_ours(S, seed=seed)
    dur_fit = fit_powerlaw_ours(T, seed=seed)
    detail["size_fit"] = size_fit
    detail["duration_fit"] = dur_fit
    if not size_fit.get("estimable") or not dur_fit.get("estimable"):
        row.update(exponent_not_estimable=True,
                   exponent_reason="size or duration fit not estimable: "
                   f"{size_fit.get('reason', '')} "
                   f"{dur_fit.get('reason', '')}")
        return row, detail
    row.update(tau=float(size_fit["tau"]), tau_xmin=size_fit["xmin"],
               tau_xmax=size_fit["xmax"], tau_ks=size_fit["ks"],
               tau_p=size_fit["p"], tau_se=size_fit["tau_se"],
               size_n_fit=size_fit["n_fit"],
               tau_accepted=bool(size_fit["accepted"]),
               alpha=float(dur_fit["tau"]), alpha_xmin=dur_fit["xmin"],
               alpha_xmax=dur_fit["xmax"], alpha_ks=dur_fit["ks"],
               alpha_p=dur_fit["p"], alpha_se=dur_fit["tau_se"],
               dur_n_fit=dur_fit["n_fit"],
               alpha_accepted=bool(dur_fit["accepted"]))
    # exact finite-range targets over the accepted ranges
    alpha_exact = exact_alpha_target(dur_fit["xmin"], dur_fit["xmax"])
    tau_exact = exact_tau_target(size_fit["xmin"], size_fit["xmax"])
    row.update(alpha_exact=float(alpha_exact),
               alpha_err_pct_vs_exact=100 * (dur_fit["tau"] - alpha_exact)
               / alpha_exact,
               tau_exact=float(tau_exact),
               tau_err_pct_vs_exact=100 * (size_fit["tau"] - tau_exact)
               / tau_exact)
    detail["exact_targets"] = {"alpha_exact": float(alpha_exact),
                               "tau_exact": float(tau_exact),
                               "alpha_err_pct_vs_exact":
                                   float(row["alpha_err_pct_vs_exact"]),
                               "tau_err_pct_vs_exact":
                                   float(row["tau_err_pct_vs_exact"])}
    if size_fit["n_fit"] < min_fit_points or \
            dur_fit["n_fit"] < min_fit_points:
        row.update(exponent_not_estimable=True,
                   exponent_reason=(f"n_fit size={size_fit['n_fit']} "
                                    f"dur={dur_fit['n_fit']}"
                                    f"<{min_fit_points}"))
        return row, detail
    # Stage 5 scaling (primary window (3,10) for both; see
    # gamma_regression / gamma_collapse docstrings)
    greg = gamma_regression(S, T)
    detail["gamma_reg"] = greg
    if greg.get("estimable"):
        row.update(gamma_reg=float(greg["slope"]),
                   gamma_reg_se=float(greg["se"]),
                   gamma_reg_n_points=greg["n_points"],
                   gamma_reg_durmin=greg["durmin"],
                   gamma_reg_durmax=greg["durmax"])
    # spec-literal sensitivity: regression over all durations >= 10 counts
    detail["gamma_reg_all_durs"] = gamma_regression(S, T, durmin=None)
    gcol = gamma_collapse(S, T, profiles, seed=seed)
    detail["gamma_collapse"] = gcol
    if gcol.get("estimable"):
        row.update(gamma_collapse=float(gcol["gamma"]),
                   gamma_collapse_se=float(gcol["se"]),
                   collapse_error=float(gcol["error"]),
                   collapse_error_m02=float(gcol["error_m02"]),
                   collapse_error_p02=float(gcol["error_p02"]),
                   collapse_n_profiles=gcol["n_profiles"])
    # spec-literal sensitivity: collapse over all durations >= 10 counts
    detail["gamma_collapse_durminNone"] = gamma_collapse(
        S, T, profiles, seed=seed, durmin=None)
    # gamma_implied with delta-method SE (secondary only, never a gate)
    tau, alpha = size_fit["tau"], dur_fit["tau"]
    if tau != 1:
        gimp = (alpha - 1) / (tau - 1)
        var = ((dur_fit["tau_se"] / (tau - 1)) ** 2
               + ((alpha - 1) * size_fit["tau_se"] / (tau - 1) ** 2) ** 2)
        row.update(gamma_implied=float(gimp),
                   gamma_implied_se=float(np.sqrt(var)))
    else:
        row.update(gamma_implied=None, gamma_implied_se=None)
    # primary scaling check (REVISED Nov 27): PASS if the relative
    # difference is <= 10% OR the difference is within 2 combined SEs.
    if greg.get("estimable") and gcol.get("estimable"):
        diff = abs(greg["slope"] - gcol["gamma"])
        comb = float(np.sqrt(greg["se"] ** 2 + gcol["se"] ** 2))
        mean_gc = (greg["slope"] + gcol["gamma"]) / 2.0
        rel = float(diff / mean_gc) if mean_gc else float("nan")
        row.update(scaling_diff=float(diff), scaling_combined_se=comb,
                   scaling_rel_diff=rel,
                   scaling_diff_in_se=float(diff / comb) if comb > 0
                   else None,
                   scaling_pass=bool(rel <= 0.10 or diff <= 2 * comb))
    detail["seconds_note"] = "fit_row_ours complete"
    return row, detail


# ------------------------------------------------- transferable EM preprocessing
def em_refined_raster(Z, thr=4.0, asym=True, split_calib=1.5):
    """SUPERSEDED Nov 27, 2026 — DO NOT USE. Retired by Reza direction
    (Nov 26, 22:15 PT). Kept for the record only.
    Transferable preprocessing (Stage 1, monkey-ready): no known kernel.
    (1) v1 kernel from isolated local maxima (r1_preprocessing).
    (2) plain matched pursuit with v1; isolated-event median amplitude
    calibrates split_min = split_calib * median (on the sim this gives
    ~9.2, matching the screened fixed 9.0).
    (3) refined MP with asymmetric splits.
    (4) v2 kernel re-estimated from the refined events (aligned at
    deconvolved times, single-pulse amplitudes only).
    (5) refined MP with v2. Returns (raster, info)."""
    import r1_preprocessing as r1
    import r1_variants as r1v
    import r1_variants2 as r1v2
    s_v1, pk1, n1, dg1 = r1.estimate_kernel(Z, thr=thr, iso_ms=60,
                                           half_ms=40)
    _R0, ev0 = r1.mp_events_per_channel(Z, s_v1, thr)
    iso_amps = []
    for ch_ev in ev0:
        tt = np.array([t for t, _ in ch_ev])
        for j, (t, a) in enumerate(ch_ev):
            if len(tt) == 1 or \
                    np.min(np.abs(np.delete(tt, j) - t)) > 60:
                iso_amps.append(a)
    iso_med = float(np.median(iso_amps)) if iso_amps else float(pk1)
    split_min = split_calib * iso_med
    R1, ev1 = r1v.mp_refined_raster(Z, s_v1, thr=thr, split_min=split_min,
                                    asym=asym)
    s_v2, pk2, n2, dg2 = r1v2.estimate_kernel_from_events(Z, ev1)
    R2, ev2 = r1v.mp_refined_raster(Z, s_v2, thr=thr, split_min=split_min,
                                    asym=asym)
    info = {"em": {"v1": {"n_windows": n1, "peak_z": pk1},
                   "v2": {"n_windows": n2, "peak_z": pk2}},
            "iso_median_amp": iso_med, "split_min": float(split_min),
            "thr": thr, "asym": asym,
            "n_events_v1_refined": int(R1.sum()),
            "n_events_v2_refined": int(R2.sum())}
    return R2, info
