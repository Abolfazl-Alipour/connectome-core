# Path B threshold sweep (Worker 1A, Monkey Criticality or Bust, step 1)

Date: 2026-11-28. Runner: `run_pathb_threshold_sweep.py` (copied from
`scripts/run_pathb_new_raster.py`, threshold sweep only; sim, pulse shape,
MNE filter, and fit unchanged). Data: `pathb_threshold_sweep.csv`
(36 rows: 4 thresholds x 3 sigma x 3 seeds),
`pathb_threshold_sweep_details.json` (provenance + per-threshold verdict).

## 1. Method

1. Same chain as the recorded Path B control: branching sim (sigma 0.9/1.0/1.1,
   seeds 12345/999/777, N=128, T=900000, lam=0.002168/ms, calibrated the same
   way; lam matches the recorded 0.002168) -> continuous traces (white noise +
   Gaussian pulse per spike, 4 ms / 6.0) -> REAL MNE filter
   (`pipeline.filter_session_mne`, MNE 1.13.2) -> `pipeline.coherence_raster`
   (R=0.75 fixed, per-pulse) -> `our_pipeline.fit_row_ours` (own fixed-range
   MLE + scaling + collapse).
2. Each (sigma, seed) cell generated its sim + filtered traces ONCE; all four
   thresholds (4.0, 3.0, 2.5, 2.0) were swept in memory on the same traces.
   No filtered traces or rasters were saved to disk. 9 cells, 4 workers,
   1299 s total.
3. Exact finite-range tau/alpha targets were recomputed by `fit_row_ours`
   the same way as the baseline script (not hard-coded).

## 2. Reproduction check

All 9 rows at thr 4.0 reproduce `pathb_new_raster_results.csv` exactly
(tau, alpha, recall, precision, mean size identical to full printed
precision). Example, sigma 1.0 seed 12345: tau 1.5626087422505905,
alpha 1.7623364600312277, recall 0.623, precision 0.972, mean size 17.41.

## 3. Critical (sigma = 1.0) table across thresholds

True mean size (counts): seed 777 = 74.17, seed 999 = 74.07,
seed 12345 = 65.45. True mean size from the true raster is 68.87 / 68.09 /
60.40 (same ordering). `alpha_exact` is the finite-range exact target
recomputed per fit; it moves with threshold because the fitted duration
range changes (see section 6).

| thr | seed | tau | tau err | alpha | alpha_exact | alpha err | det. mean size | recall | precision | n_av | collapse err | scaling |
|-----|------|-----|---------|-------|-------------|-----------|----------------|--------|-----------|------|--------------|---------|
| 4.0 | 777 | 1.554 | +4.9% | 1.758 | 1.5250 | +15.3% | 19.11 | 0.623 | 0.972 | 2972 | 0.0160 | pass |
| 4.0 | 999 | 1.546 | +4.3% | 1.744 | 1.5339 | +13.7% | 19.22 | 0.619 | 0.970 | 2966 | 0.0148 | pass |
| 4.0 | 12345 | 1.563 | +5.5% | 1.762 | 1.5266 | +15.4% | 17.41 | 0.623 | 0.972 | 2810 | 0.0134 | pass |
| 3.0 | 777 | 1.431 | -4.4% | 1.729 | 1.6581 | +4.3% | 18.44 | 0.625 | 0.969 | 3101 | 0.0163 | pass |
| 3.0 | 999 | 1.574 | +6.2% | 1.778 | 1.5339 | +15.9% | 18.29 | 0.621 | 0.966 | 3143 | 0.0148 | pass |
| 3.0 | 12345 | 1.490 | -0.3% | 1.808 | 1.5266 | +18.4% | 16.30 | 0.624 | 0.967 | 3021 | 0.0131 | pass |
| 2.5 | 777 | 1.431 | -4.4% | 1.793 | 1.6581 | +8.1% | 13.59 | 0.625 | 0.934 | 4368 | 0.0174 | pass |
| 2.5 | 999 | 1.539 | +2.9% | 1.821 | 1.6662 | +9.3% | 13.70 | 0.621 | 0.925 | 4384 | 0.0141 | pass |
| 2.5 | 12345 | 1.542 | +3.1% | 1.863 | 1.7249 | +8.0% | 10.18 | 0.624 | 0.907 | 5154 | 0.0112 | pass |
| 2.0 | 777 | 2.129 | +43.6% | 2.445 | 1.5524 | +57.5% | 5.21 | 0.625 | 0.663 | 16079 | 0.0126 | pass |
| 2.0 | 999 | 2.078 | +40.1% | 2.383 | 1.5495 | +53.8% | 5.71 | 0.621 | 0.658 | 14813 | 0.0093 | pass |
| 2.0 | 12345 | 1.997 | +33.9% | 2.400 | 1.7522 | +37.0% | 4.07 | 0.624 | 0.546 | 21543 | 0.0081 | pass |

Branching parameter sigma (Beggs & Plenz 2003) at critical: 1.281-1.290 at
thr 4.0/3.0/2.5, 1.249-1.254 at thr 2.0 (true sigma 1.0; the estimator
over-reads on detected rasters at every threshold). One-step MR at
critical: 0.831-0.835 at thr 4.0, 0.830-0.835 at 3.0, 0.823-0.830 at 2.5,
0.766-0.800 at 2.0.

## 4. Verdict against both bars

Gate bar (critical tau within 10% of 1.5 on all 3 seeds; critical alpha
within 10% of exact on all 3 seeds; mean-size 95% CIs non-overlapping
across sub/critical/super on every seed):

1. thr 4.0: FAIL (tau pass, alpha FAIL at +13.7 to +15.4%, CI pass).
2. thr 3.0: FAIL (tau pass, alpha FAIL at +4.3% / +15.9% / +18.4%, CI pass).
3. thr 2.5: PASS (tau pass, alpha pass at +8.0 to +9.3%, CI pass, scaling
   pass on all 3 critical seeds).
4. thr 2.0: FAIL (tau FAIL at +33.9 to +43.6%, alpha FAIL at +37.0 to
   +57.5%, CI FAIL: subcritical mean-size CIs sit ABOVE critical, ordering
   inverted).

Program bar, stricter (critical alpha within ~5% of exact AND detected
mean size within ~20% of true, all 3 seeds): FAIL at every threshold.

1. thr 4.0: alpha err 13.7-15.4%; mean size 17.4-19.2 vs true 65.4-74.2
   (24-29% of true).
2. thr 3.0: alpha err 4.3-18.4%; mean size 16.3-18.4 (22-28% of true).
3. thr 2.5: alpha err 8.0-9.3% (fails the 5% leg); mean size 10.2-13.7
   (14-19% of true, further from true than at 4.0).
4. thr 2.0: alpha err 37.0-57.5%; mean size 4.1-5.7 (6-8% of true).

**Verdict: no threshold passes Path B on both bars. Thr 2.5 is the best
threshold and the only one that passes the gate bar, but it fails the
program bar on both legs, so the threshold sweep does NOT fix Path B.**

## 5. Recall/precision tradeoff as threshold drops (sigma = 1.0)

1. Recall is FLAT: 0.619-0.623 at thr 4.0, 0.621-0.625 at 3.0, 0.621-0.625
   at 2.5, 0.621-0.625 at 2.0. Lowering the threshold recovers essentially
   zero additional true spikes.
2. Precision falls: 0.970-0.972 at 4.0, 0.966-0.969 at 3.0, 0.907-0.934 at
   2.5, 0.546-0.663 at 2.0. Every extra event below 4.0 is almost entirely
   a false positive.
3. The missed spikes are not sub-threshold pulses. Segment merge loss
   (trace property, threshold-independent) is 0.727-0.740 at critical:
   several true spikes fall inside one mean-crossing segment and only one
   event can come out of it. The threshold cannot touch that loss, which
   is why recall does not move.
4. Lower thresholds only fragment avalanches: detected avalanche count at
   critical rises 2810-2972 (thr 4.0) -> 3021-3143 (3.0) -> 4368-5154
   (2.5) -> 14813-21543 (2.0), and detected mean size falls 17.4-19.2 ->
   16.3-18.4 -> 10.2-13.7 -> 4.1-5.7, moving AWAY from the true 65.4-74.2.
   The tau/alpha movement at 2.5 and 2.0 is a false-positive artifact, not
   recovered signal.

## 6. Caveat on the thr 2.5 gate pass

1. The alpha "pass" at 2.5 is marginal: +8.0 to +9.3% against a 10% bar,
   on all three seeds just inside the line.
2. Part of it is a moving target, not a better estimate. The fitted alpha
   barely moves (1.744-1.762 at 4.0 vs 1.793-1.863 at 2.5), but the exact
   target moves up (1.5250-1.5339 at 4.0 vs 1.6581-1.7249 at 2.5) because
   the fitted duration range changes. The estimate is not converging on a
   fixed truth; the bar is moving toward the estimate.
3. Mean size gets worse at 2.5 (10.2-13.7) than at 4.0 (17.4-19.2), and
   the subcritical rows at 2.5 are already garbage (section 7), so the CI
   separation at 2.5 is separation between two wrong numbers, not evidence
   the pipeline works. Do not treat 2.5 as a fix; it is the least-bad
   threshold on one leg only.

## 7. Subcritical and supercritical behaviour

Subcritical (sigma 0.9, true mean size 9.5-10.7, recall ~0.90):

1. thr 4.0: precision 0.895-0.922, tau 1.726-1.771, alpha 2.094-2.684,
   mean size 4.29-5.05.
2. thr 3.0: precision collapses to 0.166-0.210 (81k-89k events vs
   18k-21k true spikes), tau 3.303-3.344, alpha 3.752-3.781, mean size
   1.34-1.38. Sparse true activity means the noise floor dominates as
   soon as the threshold drops.
3. thr 2.5: precision 0.037-0.046 (368k-404k events), tau 2.154-4.185,
   alpha 4.936-4.998, mean size 1.87-1.98.
4. thr 2.0: precision 0.010-0.012 (1.44M-1.53M events), tau 5.064-5.191,
   alpha 5.975-6.103, mean size 9.88-11.40. The mean size lands near the
   true value by accident (noise saturates bins and merges everything),
   while tau/alpha are absurd; the CI ordering inverts (sub above
   critical), which is what fails the gate CI leg at 2.0.

Supercritical (sigma 1.1, true mean size 366.7-389.9, recall 0.388-0.437):

1. Threshold barely matters: precision stays 0.986-0.999 at every
   threshold, recall 0.388-0.398 at 4.0/3.0 rising only to 0.403-0.407 at
   2.5 and 0.432-0.437 at 2.0. Dense overlapping pulses saturate the
   detector; the threshold is not the binding constraint here either.
2. tau 1.277-1.322 at 4.0, 1.277-1.290 at 3.0, 1.364-1.419 at 2.5,
   1.382-1.391 at 2.0; alpha 1.453-1.525 at 4.0/3.0, 1.566-1.614 at 2.5,
   1.564-1.578 at 2.0. Scaling FAILS at every threshold (collapse error
   0.19-0.33).

## 8. Files

1. `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/pathb_threshold_sweep.csv`
2. `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/PATHB_THRESHOLD_SWEEP.md` (this file)
3. `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/run_pathb_threshold_sweep.py`
4. `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/pathb_threshold_sweep_details.json`
5. `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/run.log`
