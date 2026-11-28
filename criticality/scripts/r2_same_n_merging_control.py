"""Addendum task 2 (REVIEW_RESPONSE_R1.md section 15 caveat 3):
same-n merging control.

Take the pilot Path A critical seed-12345 size raster (tau 1.456,
n_fit 1875 at n_boot=2000, boot seed 12345; see p_nboot2000.json),
thin it by random avalanche deletion to exactly 1237 avalanches
(Diagnostic A's sizes n_fit), and recompute the V2 full-refit p at
n_boot=2000 for 5 thinning seeds. Also recompute Diagnostic A's own
sizes fit in the same run (verification of the recorded p=0.245) and
report the standardized misfit KS x sqrt(n_fit) for pilot (full,
from p_nboot2000.json, not recomputed here), thinned pilot (5 seeds)
and Diagnostic A.

Thinning is a random subsample without replacement of the sizes
array S (one entry per avalanche); it preserves the size
distribution in expectation, so any p move vs the full pilot is the
smaller-n effect, and any gap vs Diagnostic A at the same n is the
merging (shape) effect.

Output: our_pipeline_control/same_n_merging_control.json.
"""
import hashlib
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline  # noqa: E402
import our_pipeline as op  # noqa: E402

BOOT_SEED = 12345
N_BOOT = 2000
TARGET_N = 1237
THIN_SEEDS = (101, 202, 303, 404, 505)


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _mc_se(p, n):
    return float(math.sqrt(p * (1 - p) / n)) if 0 < p < 1 else 0.0


def _fit_job(job):
    label, arr, thin_seed = job
    f = op.fit_powerlaw_ours(arr, seed=BOOT_SEED, n_boot=N_BOOT)
    ks = f.get("ks")
    n_fit = f.get("n_fit")
    return {
        "label": label,
        "thin_seed": thin_seed,
        "n_input": int(len(arr)),
        "tau": f.get("tau"),
        "xmin": f.get("xmin"),
        "xmax": f.get("xmax"),
        "ks": ks,
        "n_fit": n_fit,
        "ks_sqrt_nfit": float(ks * math.sqrt(n_fit))
        if ks is not None and n_fit else None,
        "p_full_refit": f.get("p"),
        "mc_se": _mc_se(f["p"], N_BOOT) if f.get("p") is not None else None,
        "tau_se": f.get("tau_se"),
        "boot_seed": BOOT_SEED,
        "n_boot": N_BOOT,
        "p_method": "V2 full refit (tau AND xmin re-searched per "
                    "synthetic sample, xmax fixed)",
    }


def main():
    t0 = time.time()
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    rp = os.path.join(BASE, "positive_control", "rasters")
    R = np.load(os.path.join(
        rp, "sim_s1.0_seed12345_pathA_spike_raster.npy"))
    S, _T, _ = pipeline.extract_avalanches(R)
    assert len(S) == 1875, f"pilot S len {len(S)} != 1875"
    assert int(S.max()) == 1966, f"pilot S max {int(S.max())} != 1966"
    print(f"pilot sizes: n={len(S)} max={int(S.max())} "
          f"mean={float(np.mean(S)):.2f}", flush=True)

    diag_dir = os.path.join(OUTDIR, "diagA_rasters")
    Rd = np.load(os.path.join(diag_dir, "diagA_nooverlap_capped.npy"))
    Sd, _Td, _ = pipeline.extract_avalanches(Rd)
    assert len(Sd) == 1237, f"diagA S len {len(Sd)} != 1237"
    print(f"diagA sizes: n={len(Sd)} max={int(Sd.max())} "
          f"mean={float(np.mean(Sd)):.2f}", flush=True)

    # Pilot full-size reference (measured by r2_p_nboot2000.py, not
    # recomputed here).
    with open(os.path.join(OUTDIR, "p_nboot2000.json")) as f:
        p2000 = json.load(f)
    pilot_full = [r for r in p2000["pathA_nboot2000"]
                  if r["label"] == "pathA_crit_seed12345_size_dur"][0]["size"]
    pilot_full = dict(pilot_full)
    pilot_full["ks_sqrt_nfit"] = float(
        pilot_full["ks"] * math.sqrt(pilot_full["n_fit"]))
    pilot_full["label"] = "pilot_full_seed12345"
    pilot_full["n_input"] = 1875
    pilot_full["provenance"] = ("p_nboot2000.json pathA_nboot2000 "
                                "pathA_crit_seed12345_size_dur size; "
                                "not recomputed in this run")

    jobs = []
    for ts in THIN_SEEDS:
        rng = np.random.default_rng(ts)
        idx = rng.choice(len(S), size=TARGET_N, replace=False)
        Sthin = np.sort(S[idx])
        assert len(Sthin) == TARGET_N
        jobs.append((f"thinned_pilot_seed{ts}", Sthin, int(ts)))
        print(f"thin seed {ts}: kept max={int(Sthin.max())} "
              f"mean={float(np.mean(Sthin)):.2f}", flush=True)
    jobs.append(("diagA_nooverlap_capped", Sd, None))

    with ProcessPoolExecutor(max_workers=6) as ex:
        results = list(ex.map(_fit_job, jobs))
    for r in results:
        print(f"{r['label']}: tau={r['tau']:.3f} [{r['xmin']},{r['xmax']}] "
              f"KS={r['ks']:.4f} KS*sqrt(n_fit)={r['ks_sqrt_nfit']:.3f} "
              f"n_fit={r['n_fit']} p={r['p_full_refit']:.4f} "
              f"+- {r['mc_se']:.4f} (boot_seed={r['boot_seed']}, "
              f"n_boot={r['n_boot']})", flush=True)

    thinned = [r for r in results if r["label"].startswith("thinned_pilot")]
    diag = [r for r in results
            if r["label"] == "diagA_nooverlap_capped"][0]
    ps = [r["p_full_refit"] for r in thinned]
    out = {
        "code": "r2_same_n_merging_control.py",
        "our_pipeline_sha256_16": code_hash,
        "p_method": "V2 full refit (tau AND xmin re-searched per "
                    "synthetic sample, xmax fixed)",
        "mc_se_formula": "sqrt(p*(1-p)/n_boot)",
        "boot_seed": BOOT_SEED,
        "n_boot": N_BOOT,
        "protocol": {
            "pilot_raster": "positive_control/rasters/"
                            "sim_s1.0_seed12345_pathA_spike_raster.npy",
            "pilot_sizes_n": 1875,
            "diagA_raster": "our_pipeline_control/diagA_rasters/"
                            "diagA_nooverlap_capped.npy",
            "diagA_sizes_n": 1237,
            "target_n": TARGET_N,
            "thin_seeds": list(THIN_SEEDS),
            "thinning": "random subsample without replacement of the "
                        "pilot sizes array (one entry per avalanche), "
                        "sorted; fit protocol identical to "
                        "fit_powerlaw_ours (xmin re-searched, "
                        "xmax = max of thinned sample)",
        },
        "pilot_full_reference": pilot_full,
        "thinned_pilot": thinned,
        "diagA_recomputed": diag,
        "diagA_recorded": [r for r in p2000["diagA_fits_nboot2000"]
                           if r["label"] == "diagA_nooverlap_capped"][0]["size"],
        "summary": {
            "thinned_p_values": ps,
            "thinned_p_min": float(min(ps)),
            "thinned_p_max": float(max(ps)),
            "thinned_p_mean": float(np.mean(ps)),
            "thinned_p_median": float(np.median(ps)),
            "thinned_all_reject_at_0.05": bool(all(p < 0.05 for p in ps)),
            "thinned_ks_sqrt_nfit": [r["ks_sqrt_nfit"] for r in thinned],
            "thinned_ks_sqrt_nfit_mean": float(np.mean(
                [r["ks_sqrt_nfit"] for r in thinned])),
            "pilot_full_ks_sqrt_nfit": pilot_full["ks_sqrt_nfit"],
            "diagA_ks_sqrt_nfit": diag["ks_sqrt_nfit"],
            "diagA_p_recomputed": diag["p_full_refit"],
        },
        "seconds": time.time() - t0,
    }
    with open(os.path.join(OUTDIR, "same_n_merging_control.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(f"thinned p range {min(ps):.4f}-{max(ps):.4f} "
          f"(mean {np.mean(ps):.4f}); diagA recomputed "
          f"p={diag['p_full_refit']:.4f}", flush=True)
    print(f"WROTE same_n_merging_control.json ({time.time() - t0:.0f}s)",
          flush=True)


if __name__ == "__main__":
    main()
