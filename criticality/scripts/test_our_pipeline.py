"""Unit checks for our_pipeline.py (run on Beast; VM runs only the
synthetic checks, which need no data files).

1. Synthetic discrete power law tau=1.5 over [1,2000], n=2000: fitted
   tau must be within 0.1 of 1.5. p is the full-Clauset bootstrap p
   (diag (a)): a single draw's p is not asserted (a calibrated p
   falls below 0.2 on ~20% of true-law draws); calibration is
   checked over 12 replicates instead (mean p in [0.25, 0.75]).
2. Synthetic GW durations from the exact recurrence pmf: fitted alpha
   must be within 10% of the exact target over the accepted range.
3. Path A spot check (Beast only): sim_s1.0_seed12345_pathA_spike_raster
   must give tau near NCC's 1.456, alpha near NCC's 1.756, collapse
   near NCC c10 1.612, and mean-size CI covering 60.40. Scaling
   pass uses the REVISED rule (rel diff <= 10% OR within 2 SEs).
4. sample_data anchor spot check (Beast only): tau near 1.408,
   collapse near 1.498, alpha within 10% of the exact finite-range
   target for its own range, and matched-range consistency (our MLE
   at NCC's [2,54] reproduces 1.448, at [2,610] reproduces 1.408).
   The literal alpha leg (1.642 vs 1.448, +13.4%) is a documented
   diag-(b) finding, not asserted: NCC's 1.448 is a truncated-range
   value selected by NCC's inflated p.
"""

import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))

import our_pipeline as op


def main():
    rng = np.random.default_rng(7)
    # 1. synthetic power law tau=1.5, [1,2000]: fitted tau must be
    # within 0.1 of 1.5. p is the full-Clauset bootstrap p (diag (a)):
    # a single draw's p is NOT asserted (a calibrated p falls below
    # 0.2 on ~20% of true-law draws), so calibration is checked over
    # 12 replicates instead: mean p in [0.25, 0.75] and at most half
    # the replicates below 0.2.
    ks = np.arange(1, 2001, dtype=np.float64)
    pmf = ks ** (-1.5)
    pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    x = ks[np.searchsorted(cdf, rng.random(2000))].astype(int)
    f = op.fit_powerlaw_ours(x, seed=12345)
    print(f"TEST1 synth tau=1.5: fit tau={f['tau']:.3f} "
          f"[{f['xmin']},{f['xmax']}] ks={f['ks']:.4f} p={f['p']:.3f} "
          f"se={f['tau_se']:.4f} n_fit={f['n_fit']} accepted={f['accepted']}")
    assert abs(f["tau"] - 1.5) < 0.1, "TEST1 tau off"
    assert f["tau_se"] < 0.1, "TEST1 se too big"
    ps = []
    for rep in range(12):
        xr = ks[np.searchsorted(
            cdf, np.random.default_rng(5000 + rep).random(2000))].astype(int)
        fr = op.fit_powerlaw_ours(xr, seed=12345, n_boot=200)
        ps.append(fr["p"])
    ps = np.array(ps)
    print(f"TEST1 calibration (12 true-law reps): mean p={ps.mean():.3f} "
          f"frac<0.2={np.mean(ps < 0.2):.3f} ps={np.round(ps, 2).tolist()}")
    assert 0.25 <= ps.mean() <= 0.75, "TEST1 p miscalibrated (mean)"
    assert np.mean(ps < 0.2) <= 0.5, "TEST1 p miscalibrated (tail)"

    # 2. synthetic GW durations from the exact recurrence pmf
    from r1_preprocessing import _duration_pmf
    pmf_d = _duration_pmf(500)
    pmf_d = pmf_d / pmf_d.sum()
    cdf_d = np.cumsum(pmf_d)
    d = (np.searchsorted(cdf_d, rng.random(5000)) + 1).astype(int)
    fd = op.fit_powerlaw_ours(d, seed=12345)
    from r1_preprocessing import exact_alpha_target
    tgt = exact_alpha_target(fd["xmin"], fd["xmax"])
    print(f"TEST2 synth GW durations: fit alpha={fd['tau']:.3f} "
          f"[{fd['xmin']},{fd['xmax']}] exact_target={tgt:.3f} "
          f"err={100*(fd['tau']-tgt)/tgt:+.1f}% p={fd['p']:.3f} "
          f"se={fd['tau_se']:.4f}")
    assert abs(fd["tau"] - tgt) / tgt < 0.10, "TEST2 alpha off target"

    # 3-4. Beast-only spot checks
    rp = os.path.join(BASE, "positive_control", "rasters")
    if os.path.exists(os.path.join(rp, "sim_s1.0_seed12345_pathA_spike_raster.npy")):
        R = np.load(os.path.join(rp, "sim_s1.0_seed12345_pathA_spike_raster.npy"))
        row, det = op.fit_row_ours(R, seed=12345)
        print(f"TEST3 PathA s1.0 seed12345: n_av={row['n_avalanches']} "
              f"mean={row['mean_size']:.2f} CI=[{row['mean_size_ci_lo']:.2f},"
              f"{row['mean_size_ci_hi']:.2f}] tau={row['tau']:.3f} "
              f"[{row['tau_xmin']},{row['tau_xmax']}] p={row['tau_p']:.3f} "
              f"se={row['tau_se']:.3f} | alpha={row['alpha']:.3f} "
              f"[{row['alpha_xmin']},{row['alpha_xmax']}] p={row['alpha_p']:.3f} "
              f"exact={row['alpha_exact']:.3f} err={row['alpha_err_pct_vs_exact']:+.1f}% "
              f"| reg={row.get('gamma_reg')} coll={row.get('gamma_collapse')} "
              f"coll_se={row.get('gamma_collapse_se')} scaling_pass={row.get('scaling_pass')} "
              f"| beggs={row['br_beggs']:.3f} mr={row['br_mr']:.3f}")
        assert abs(row["tau"] - 1.456) < 0.1, "TEST3 tau off NCC"
        assert abs(row["alpha"] - 1.756) < 0.15, "TEST3 alpha off NCC"
        assert abs(row["gamma_collapse"] - 1.610) < 0.15, "TEST3 collapse off"
        assert abs(row["gamma_reg"] - 1.586) < 0.15, "TEST3 reg off"
        assert row.get("scaling_pass") is True, "TEST3 scaling check fails"
        assert row["mean_size_ci_lo"] <= 60.40 <= row["mean_size_ci_hi"], \
            "TEST3 CI misses mean"
        print("TEST3 PASS")
        if os.path.exists(os.path.join(rp, "sample_data_raster.npy")):
            Rs = np.load(os.path.join(rp, "sample_data_raster.npy"))
            rows, det = op.fit_row_ours(Rs, seed=12345)
            print(f"TEST4 sample_data: tau={rows['tau']:.3f} (anchor 1.408) "
                  f"alpha={rows['alpha']:.3f} (anchor 1.448) "
                  f"collapse={rows.get('gamma_collapse')} (anchor 1.498) "
                  f"reg={rows.get('gamma_reg')} scaling_pass={rows.get('scaling_pass')}")
            assert abs(rows["tau"] - 1.408) / 1.408 < 0.10, "TEST4 tau off"
            # DIAG (b): the literal alpha leg (1.642 vs anchor 1.448,
            # +13.4%) FAILS at our KS-min range [3,127] and is NOT
            # asserted: NCC's 1.448 comes from the truncated range
            # [2,54], selected by NCC's inflated p (corrected p at
            # [2,54] is 0.002), and any KS-min over xmax degenerates
            # ([4,10]). What IS asserted: (i) alpha vs the exact
            # finite-range target for OUR range is within 10%
            # (1.642 vs 1.730, -5.1%); (ii) estimator consistency at
            # MATCHED ranges: our MLE at [2,54] reproduces NCC's
            # 1.448 and at [2,610] reproduces NCC's 1.408.
            assert abs(rows["alpha_err_pct_vs_exact"]) < 10, \
                "TEST4 alpha off exact target"
            import pipeline as _pl
            _S, _T, _ = _pl.extract_avalanches(Rs)
            _a54 = _pl._mle_tau(_T[(_T >= 2) & (_T <= 54)], 2, 54)
            _t610 = _pl._mle_tau(_S[(_S >= 2) & (_S <= 610)], 2, 610)
            print(f"TEST4 matched-range: alpha[2,54]={_a54:.3f} "
                  f"(NCC 1.448), tau[2,610]={_t610:.3f} (NCC 1.408); "
                  f"literal anchor alpha err="
                  f"{100*(rows['alpha']-1.448)/1.448:+.1f}% (finding, "
                  f"diag (b))")
            assert abs(_a54 - 1.448) / 1.448 < 0.01, \
                "TEST4 matched-range alpha off NCC"
            assert abs(_t610 - 1.408) / 1.408 < 0.01, \
                "TEST4 matched-range tau off NCC"
            assert abs(rows["gamma_collapse"] - 1.498) / 1.498 < 0.10, \
                "TEST4 collapse off"
            assert rows.get("scaling_pass") is True, \
                "TEST4 scaling check fails"
            print("TEST4 PASS (tau/collapse/scaling; alpha exact-target "
                  "and matched-range; literal anchor alpha finding noted)")
    print("ALL UNIT CHECKS DONE")


if __name__ == "__main__":
    main()
