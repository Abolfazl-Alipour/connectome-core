"""Review-response recomputation 3a (HOSTILE_REVIEW_R1.md objection 4 /
section 5.1.2): extend the V2 full-refit uniformity check to >=100
replicates.

Protocol: exactly diag_a2.py one_v2_rep (synthetic true-law sample:
2000 draws from the discrete power law tau=1.5 over [1,2000]; data RNG
seed 2000+rep; fit via our_pipeline.fit_powerlaw_ours seed 12345,
n_boot=200; boot_v2 seed 777, n_boot=200), reps 24..123, i.e. the
continuation of diag_a2's reps 0..23 with no RNG-stream overlap.

PROVENANCE NOTE: diag_a2.json was written BEFORE our_pipeline.py was
edited to the full-refit bootstrap (02:47 UTC Nov 27), so diag_a2's
"p_v1" column is V1 (tau-only refit) while its "p_v2" (boot_v2) column
is V2 full refit. In the current code fit_powerlaw_ours IS the full
refit, so this script's "p_full_refit_fit" is V2 and is directly
comparable to diag_a2's "p_v2", not to its "p_v1". The primary
uniformity statistic here is p_full_refit_bootv2 (boot_v2), the same
procedure as diag_a2's V2 column in both eras.

Output: our_pipeline_control/uniformity_v2_100.json with per-rep
values, frac<0.05 and frac<0.2 with Clopper-Pearson 95% intervals,
one-sided binomial p against uniform, and the pooled n=124 summary
with diag_a2's 24 reps.
"""
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import stats

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
from diag_a2 import one_v2_rep  # noqa: E402


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _clopper_pearson(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


def _summ(p, label):
    p = np.asarray(p, dtype=float)
    n = len(p)
    out = {"label": label, "n": int(n), "mean": float(np.mean(p)),
           "median": float(np.median(p))}
    for thr in (0.05, 0.2):
        k = int(np.sum(p < thr))
        lo, hi = _clopper_pearson(k, n)
        out[f"frac_lt_{thr}"] = k / n
        out[f"n_lt_{thr}"] = k
        out[f"ci95_lt_{thr}"] = [lo, hi]
        # one-sided binomial p: P(X <= k | n, thr) (conservative side)
        out[f"binom_p_onesided_le_lt_{thr}"] = float(
            stats.binom.cdf(k, n, thr))
    return out


def main():
    t0 = time.time()
    reps = list(range(24, 124))
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(one_v2_rep, [(r, 200) for r in reps]))
    rows = []
    for r in res:
        rows.append({"rep": r["rep"], "tau": r["tau"], "xmin": r["xmin"],
                     "p_full_refit_fit": r["p_v1"],
                     "p_full_refit_bootv2": r["p_v2"]})
        print(f"  rep{r['rep']:03d} tau={r['tau']:.3f} [{r['xmin']}] "
              f"p_fit(V2)={r['p_v1']:.3f} p_bootv2={r['p_v2']:.3f}",
              flush=True)
    p_boot = np.array([r["p_full_refit_bootv2"] for r in rows])
    p_fit = np.array([r["p_full_refit_fit"] for r in rows])
    summ_boot = _summ(p_boot, "new 100 reps, boot_v2 (primary)")
    summ_fit = _summ(p_fit, "new 100 reps, fit_powerlaw_ours (V2 now)")
    # pooled with diag_a2's 24 reps (their p_v2 column is V2 in both eras)
    with open(os.path.join(OUTDIR, "diag_a2.json")) as f:
        old = json.load(f)
    old_p2 = np.array([r["p_v2"] for r in old["uniformity_v2"]])
    pooled = np.concatenate([old_p2, p_boot])
    summ_pool = _summ(pooled, "pooled 124 reps (diag_a2 24 + new 100), boot_v2")
    out = {"code": "r2_uniformity_v2_100.py",
           "our_pipeline_sha256_16": _hash(
               os.path.join(BASE, "scripts", "our_pipeline.py")),
           "diag_a2_sha256_16": _hash(
               os.path.join(BASE, "scripts", "diag_a2.py")),
           "protocol": "diag_a2.one_v2_rep, reps 24..123, n_boot=200, "
                       "data RNG seed 2000+rep, fit seed 12345, "
                       "boot_v2 seed 777",
           "p_method": "V2 full refit (tau AND xmin re-searched per "
                       "synthetic sample, xmax fixed)",
           "provenance_note": "diag_a2.json p_v1 column is V1 (tau-only) "
                             "because it predates the 02:47 UTC full-refit "
                             "edit; its p_v2 column is V2. This file's "
                             "p_full_refit_fit is V2 (current code).",
           "reps": rows,
           "summary_bootv2_new100": summ_boot,
           "summary_fit_new100": summ_fit,
           "summary_bootv2_pooled124": summ_pool,
           "seconds": time.time() - t0}
    with open(os.path.join(OUTDIR, "uniformity_v2_100.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    for s in (summ_boot, summ_fit, summ_pool):
        print(f"{s['label']}: mean={s['mean']:.3f} "
              f"frac<0.05={s['frac_lt_0.05']:.3f} {s['ci95_lt_0.05']} "
              f"frac<0.2={s['frac_lt_0.2']:.3f} {s['ci95_lt_0.2']} "
              f"binom_p(<=k|0.2)={s['binom_p_onesided_le_lt_0.2']:.4f}",
              flush=True)
    print(f"WROTE uniformity_v2_100.json ({time.time() - t0:.0f}s)",
          flush=True)


if __name__ == "__main__":
    main()
