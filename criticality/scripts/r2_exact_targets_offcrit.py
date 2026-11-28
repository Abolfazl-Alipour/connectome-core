"""Review-response recomputations 4a + 4b + 4c (HOSTILE_REVIEW_R1.md
objections 5.3, 6, 12).

4a: exact finite-range targets for OFF-CRITICALITY branching
(sigma 0.9 subcritical, sigma 1.1 supercritical) with the same GW
recurrence / MLE-from-weights machinery as the critical targets
(r1_preprocessing.exact_alpha_target / exact_tau_target):
  duration pmf: q_1 = 1, q_{n+1} = 1 - exp(-sigma * q_n),
    P(duration = n) = q_n - q_{n+1}   (survival recurrence; sigma=1
    reduces exactly to the critical version).
  size pmf (Borel(sigma)): P(S=n) = exp(-sigma*n) * (sigma*n)^(n-1)
    / n!   (sigma=1 reduces exactly to the critical Borel law used
    for the tau target).
  NOTE on sigma=1.1: the Borel(1.1) law is defective (finite total
  mass < 1; the missing mass is the runaway-avalanche probability).
  The "exact target" reported here is the MLE of the finite-range
  law restricted to [xmin, xmax], i.e. the same truncated-MLE
  functional applied to the defective law's finite part. It is the
  correct comparator for a truncated fit on that range, not a claim
  that supercritical sizes follow a power law.
Recomputes alpha/tau error columns for every off-criticality row in
our_pipeline_control_results.csv against its OWN-sigma target, and
writes exact_targets_offcrit.csv (the corrected table; the main CSV's
off-criticality err% columns are superseded by it -- see
REVIEW_RESPONSE_R1.md).

4b: full passing alpha span for the exact-target bar on sample
durations: xmin 1..10, MLE alpha at each xmin with xmax fixed at the
observed max (127), exact target, err%, pass/fail at the 10% bar.

4c: alpha-bar justification. Bootstrap SEs (alpha_se = tau_se of the
duration fit) for the 6 critical preprocessing rows, from the CSV; the
10% bar in SE units; which rows fail at a 5% bar; and the seed-999
transferable near miss (+9.23%) recomputed at xmin 1 vs xmin 3
(MLE + exact target at each xmin, xmax fixed at 134).

Output: our_pipeline_control/exact_targets_offcrit.csv,
our_pipeline_control/alpha_bar.json (4b + 4c).
"""
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline  # noqa: E402
from r1_preprocessing import _duration_pmf, _mle_from_weights  # noqa: E402
from r1_preprocessing import exact_alpha_target, exact_tau_target  # noqa: E402


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _duration_pmf_sigma(n_max, sigma):
    """GW duration pmf for general sigma: q_1=1,
    q_{n+1} = 1 - exp(-sigma*q_n); P(n) = q_n - q_{n+1}."""
    q = 1.0
    pmf = np.empty(n_max, dtype=np.float64)
    for n in range(1, n_max + 1):
        q_next = 1.0 - math.exp(-sigma * q)
        pmf[n - 1] = q - q_next
        q = q_next
    return pmf


def exact_alpha_target_sigma(sigma, xmin, xmax):
    pmf = _duration_pmf_sigma(xmax, sigma)
    ks = np.arange(xmin, xmax + 1)
    return _mle_from_weights(ks, pmf[xmin - 1:xmax])


def exact_tau_target_sigma(sigma, xmin, xmax):
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    logpmf = -sigma * ks + (ks - 1) * np.log(sigma * ks) \
        - np.array([math.lgamma(k + 1) for k in ks])
    w = np.exp(logpmf - logpmf.max())
    return _mle_from_weights(ks, w)


def _sanity():
    # sigma=1 must reproduce the critical targets exactly.
    for (lo, hi) in [(3, 127), (2, 54), (1, 134), (2, 103)]:
        assert abs(exact_alpha_target_sigma(1.0, lo, hi)
                   - exact_alpha_target(lo, hi)) < 1e-9
    for (lo, hi) in [(2, 610), (1, 1878), (3, 222), (1, 803)]:
        assert abs(exact_tau_target_sigma(1.0, lo, hi)
                   - exact_tau_target(lo, hi)) < 1e-9
    print("sanity: sigma=1.0 targets reproduce critical values", flush=True)


def main():
    _sanity()
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    csv_path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    with open(csv_path) as f:
        rows = list(csv.DictReader(f))
    out_rows = []
    for r in rows:
        try:
            sigma = float(r["sigma"])
        except (TypeError, ValueError):
            continue
        if sigma == 1.0 or r["control"] == "monkey":
            continue
        if r.get("tau") in (None, "") or r.get("alpha") in (None, ""):
            continue
        tau, alpha = float(r["tau"]), float(r["alpha"])
        txmin, txmax = int(r["tau_xmin"]), int(r["tau_xmax"])
        axmin, axmax = int(r["alpha_xmin"]), int(r["alpha_xmax"])
        tau_ex = exact_tau_target_sigma(sigma, txmin, txmax)
        alpha_ex = exact_alpha_target_sigma(sigma, axmin, axmax)
        out_rows.append({
            "control": r["control"], "sigma": sigma, "path": r["path"],
            "seed": r["seed"], "front_end": r["front_end"],
            "group": r["group"],
            "tau_fitted": tau, "tau_xmin": txmin, "tau_xmax": txmax,
            "tau_exact_own_sigma": round(tau_ex, 4),
            "tau_err_pct_vs_own_sigma": round(100 * (tau - tau_ex) / tau_ex, 2),
            "tau_err_pct_vs_critical_target_old": r.get("tau_err_pct_vs_exact"),
            "alpha_fitted": alpha, "alpha_xmin": axmin, "alpha_xmax": axmax,
            "alpha_exact_own_sigma": round(alpha_ex, 4),
            "alpha_err_pct_vs_own_sigma": round(100 * (alpha - alpha_ex) / alpha_ex, 2),
            "alpha_err_pct_vs_critical_target_old": r.get("alpha_err_pct_vs_exact"),
        })
    out_csv = os.path.join(OUTDIR, "exact_targets_offcrit.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    for r in out_rows:
        print(f"s{r['sigma']} {r['front_end']} seed{r['seed']}: "
              f"tau {r['tau_fitted']:.3f} vs own {r['tau_exact_own_sigma']:.3f} "
              f"({r['tau_err_pct_vs_own_sigma']:+.1f}%, old "
              f"{r['tau_err_pct_vs_critical_target_old']}%) | alpha "
              f"{r['alpha_fitted']:.3f} vs own "
              f"{r['alpha_exact_own_sigma']:.3f} "
              f"({r['alpha_err_pct_vs_own_sigma']:+.1f}%, old "
              f"{r['alpha_err_pct_vs_critical_target_old']}%)", flush=True)
    # ---- 4b: sample durations, xmin 1..10, xmax fixed 127 ----
    R = np.load(os.path.join(BASE, "positive_control", "rasters",
                             "sample_data_raster.npy"))
    _S, T, _ = pipeline.extract_avalanches(R)
    xmax_obs = int(T.max())
    span = []
    for xmin in range(1, 11):
        xf = T[T >= xmin]
        a = pipeline._mle_tau(xf, xmin, xmax_obs)
        ex = exact_alpha_target_sigma(1.0, xmin, xmax_obs)
        err = 100 * (a - ex) / ex
        span.append({"xmin": xmin, "xmax": xmax_obs, "n_fit": int(len(xf)),
                     "alpha_fitted": round(float(a), 4),
                     "alpha_exact_target": round(float(ex), 4),
                     "err_pct": round(float(err), 2),
                     "passes_10pct_bar": bool(abs(err) <= 10)})
        print(f"sample dur xmin={xmin}: alpha={a:.3f} exact={ex:.3f} "
              f"err={err:+.1f}% pass10={abs(err) <= 10}", flush=True)
    alphas = [s["alpha_fitted"] for s in span]
    span_summary = {"xmin_range": [1, 10], "xmax": xmax_obs,
                    "alpha_fitted_min": min(alphas),
                    "alpha_fitted_max": max(alphas),
                    "alpha_span": round(max(alphas) - min(alphas), 3),
                    "n_pass_10pct": sum(s["passes_10pct_bar"] for s in span),
                    "n_total": len(span)}
    # ---- 4c: alpha bar in SE units + seed-999 xmin 1 vs 3 ----
    crit_fe = [r for r in rows if r["control"] == "sim"
               and r["sigma"] == "1.0" and r["path"] == "B"]
    se_rows = []
    for r in crit_fe:
        a_se = float(r["alpha_sigmaTau"])
        a_ex = float(r["alpha"]) / (1 + float(r["alpha_err_pct_vs_exact"]) / 100)
        bar10 = 0.10 * a_ex
        se_rows.append({"front_end": r["front_end"], "seed": r["seed"],
                        "alpha": float(r["alpha"]),
                        "alpha_exact_critical": round(a_ex, 4),
                        "alpha_se": a_se,
                        "err_pct_vs_exact": float(r["alpha_err_pct_vs_exact"]),
                        "bar10_in_se": round(bar10 / a_se, 2),
                        "bar5_in_se": round(0.05 * a_ex / a_se, 2),
                        "fails_5pct_bar": bool(abs(float(r["alpha_err_pct_vs_exact"])) > 5)})
    # seed-999 transferable: MLE + exact at xmin 1 vs 3, xmax fixed 134
    R = np.load(os.path.join(
        BASE, "positive_control_r1", "rasters",
        "sim_s1.0_seed999_r1_mp_estimated40_refined_em2.npy"))
    _S, T, _ = pipeline.extract_avalanches(R)
    xmax999 = 134
    xmin_cmp = []
    for xmin in (1, 3):
        xf = T[T >= xmin]
        # restrict to xmax as the fit does (data above xmax: none, xmax is max)
        a = pipeline._mle_tau(xf, xmin, xmax999)
        ex = exact_alpha_target_sigma(1.0, xmin, xmax999)
        xmin_cmp.append({"xmin": xmin, "xmax": xmax999,
                         "n_fit": int(len(xf)),
                         "alpha_fitted": round(float(a), 4),
                         "alpha_exact_target": round(float(ex), 4),
                         "err_pct": round(float(100 * (a - ex) / ex), 2)})
        print(f"seed999 transferable xmin={xmin}: alpha={a:.3f} "
              f"exact={ex:.3f} err={100 * (a - ex) / ex:+.2f}%", flush=True)
    out = {"code": "r2_exact_targets_offcrit.py",
           "our_pipeline_sha256_16": code_hash,
           "sigma_1_1_note": "Borel(1.1) is defective (finite mass < 1); "
                             "the exact target is the truncated-MLE of the "
                             "finite part over [xmin, xmax].",
           "n_offcrit_rows": len(out_rows),
           "sample_alpha_span_xmin1_10": span,
           "sample_alpha_span_summary": span_summary,
           "alpha_bar_se_rows": se_rows,
           "alpha_bar_summary": {
               "alpha_se_range": [min(s["alpha_se"] for s in se_rows),
                                  max(s["alpha_se"] for s in se_rows)],
               "bar10_in_se_range": [min(s["bar10_in_se"] for s in se_rows),
                                     max(s["bar10_in_se"] for s in se_rows)],
               "n_fail_5pct_bar": sum(s["fails_5pct_bar"] for s in se_rows),
               "n_total": len(se_rows)},
           "seed999_transferable_xmin1_vs_3": xmin_cmp,
           "seed999_xmin_shift_points": round(
               xmin_cmp[0]["err_pct"] - xmin_cmp[1]["err_pct"], 2)}
    with open(os.path.join(OUTDIR, "alpha_bar.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(f"WROTE {out_csv} ({len(out_rows)} rows) and alpha_bar.json",
          flush=True)


if __name__ == "__main__":
    main()
