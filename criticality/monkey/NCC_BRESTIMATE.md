# NCC toolbox brestimate on the 60 per-condition monkey cells

Date: Nov 28, 2026. DESCRIPTIVE ONLY. No criticality verdict about the brain
itself anywhere in this report. The gate still blocks any monkey criticality
claim. This report compares three estimators on the same rasters and states
whether they agree.

## Method

- Rasters: `mr_percondition/rasters/*_percond_thr4.0.npy` (20 files, 4 days x
  5 conditions), binary 0/1, 128 channels x 1-ms bins. Built from the
  per-condition ICA cleaning with the new per-pulse raster (threshold 4 SD,
  R 0.75). Same rasters as `mr_results.csv`.
- Subnetworks: same channel lists as the MR run (`run_mr_percondition.py`
  `load_groups`): whole128 = all 128 channels; FPN-noPCC and FTN-noPCC from
  `outputs/alternative_sets/ALT-B_FPN-noPCC.csv` and `ALT-B_FTN-noPCC.csv`
  (1-indexed channel column, minus 1, sorted; 34 channels each).
- Estimator: the NCC toolbox port `scripts/ncc_matlab.py` `brestimate`
  (Wilting-Priesemann MR, canonical version). Call:
  `nm.rastertoasdf2(R_sub, 1, "Ecog", "Spikes", tag)` then
  `nm.brestimate(asdf2)`, defaults (actrange 0..nchannels, delays k=1..100).
  Returns (br, slopevals, brsimple, amplitude). br is the exponential fit
  slope(k) = amplitude * br^k over delays 1..100. brsimple is the one-step
  slope. `slopevals` are the per-delay slopes.
- Too-few-events rule: a cell is recorded as nan (not forced) when it has 0
  events or fewer than 3 distinct POSITIVE activity levels. This is the same
  rule our MR uses (`branching_estimates` needs >= 3 distinct a[t] > 0
  values). It flags exactly the two sparse anesthetized cells.
- Our MR and sigma for comparison: `mr_results.csv`, read-only. Our MR is
  the simplified one-step Wilting-Priesemann slope (regression through origin
  on binned means of E[a_{t+1}|a_t]); our sigma is the Beggs & Plenz 2003
  branching parameter (mean of a_{t+1}/a_t within avalanches).
- Runtime: 858 s total for 60 cells. Runner:
  `scripts/run_ncc_brestimate_percondition.py`.

## Validation

- `scripts/test_ncc_matlab.py`: 28/28 tests passed (28 s), including the two
  brestimate checks: cbmodel at criticality, br=0.921, brsimple=0.867,
  amp=0.860 (check: br in [0.7, 1.3]); sample_data, br=0.941,
  brsimple=0.931 (check: finite).
- On the monkey rasters, brestimate returned finite br, brsimple and
  amplitude on all 58 computed cells.
- Sanity: `slopevals[0]` equals brsimple to CSV rounding (<= 2e-7) on all 58
  finite cells, as it must (both are the k=1 slope).

## (a) br ranges

60 rows, 58 finite br, 2 nan. br is near 1.0 on every finite cell.

By subnetwork (finite cells only):

| subnetwork | n | br min | br max | br mean | brsimple range | amplitude range |
|---|---:|---:|---:|---:|---|---|
| whole128 | 20 | 0.9732 | 0.9875 | 0.9812 | 0.1888-0.5615 | 0.1157-0.4340 |
| FPN-noPCC | 19 | 0.9739 | 0.9893 | 0.9813 | 0.1010-0.2130 | 0.0727-0.1595 |
| FTN-noPCC | 19 | 0.9637 | 0.9827 | 0.9736 | 0.1186-0.4369 | 0.0716-0.3370 |

By condition (all subnetworks, finite cells only):

| condition | n | br min | br max | br mean |
|---|---:|---:|---:|---:|
| awake_open | 12 | 0.9693 | 0.9858 | 0.9781 |
| awake_closed | 12 | 0.9637 | 0.9863 | 0.9777 |
| anesthetized | 10 | 0.9712 | 0.9830 | 0.9766 |
| recovery_closed | 12 | 0.9785 | 0.9893 | 0.9839 |
| recovery_open | 12 | 0.9646 | 0.9846 | 0.9770 |

br by subnetwork x condition (mean; whole128 awake_open 0.9831, awake_closed
0.9813, anesthetized 0.9767, recovery_closed 0.9854, recovery_open 0.9797;
FPN-noPCC 0.9794 / 0.9821 / 0.9805 / 0.9855 / 0.9790; FTN-noPCC 0.9718 /
0.9697 / 0.9728 / 0.9809 / 0.9725). No condition separates from any other:
anesthetized br (mean 0.9766) is the same as awake_open (0.9781) and
awake_closed (0.9777).

For reference, our MR on the same cells: whole128 0.1896-0.5668 (mean
0.4165, n=20); FPN-noPCC 0.1016-0.2177 (mean 0.1606, n=19); FTN-noPCC
0.1188-0.4393 (mean 0.3071, n=19). Our sigma: whole128 1.1588-1.2728 (mean
1.2232); FPN-noPCC 0.9671-1.1905 (mean 1.0890); FTN-noPCC 0.9352-1.2496
(mean 1.1641).

## (b) Whole128 comparison: our MR vs NCC br vs our sigma

MR = our one-step MR, br = NCC brestimate, brs = NCC brsimple, sig = our
Beggs & Plenz sigma, amp = NCC amplitude. All 20 whole128 cells finite.

| day | session | condition | our MR | NCC br | brsimple | sigma | amplitude |
|---|---|---|---:|---:|---:|---:|---:|
| 20120719KT | Session1 | awake_closed | 0.429 | 0.975 | 0.425 | 1.248 | 0.248 |
| 20120719KT | Session1 | awake_open | 0.478 | 0.983 | 0.471 | 1.262 | 0.282 |
| 20120719KT | Session2 | anesthetized | 0.554 | 0.979 | 0.549 | 1.252 | 0.434 |
| 20120719KT | Session2 | recovery_closed | 0.394 | 0.984 | 0.388 | 1.187 | 0.246 |
| 20120719KT | Session3 | recovery_open | 0.345 | 0.975 | 0.339 | 1.193 | 0.225 |
| 20120730PF | Session1 | awake_closed | 0.488 | 0.982 | 0.482 | 1.260 | 0.325 |
| 20120730PF | Session1 | awake_open | 0.515 | 0.983 | 0.508 | 1.258 | 0.325 |
| 20120730PF | Session2 | anesthetized | 0.240 | 0.976 | 0.239 | 1.198 | 0.154 |
| 20120730PF | Session2 | recovery_closed | 0.419 | 0.986 | 0.413 | 1.223 | 0.267 |
| 20120730PF | Session3 | recovery_open | 0.379 | 0.985 | 0.373 | 1.199 | 0.237 |
| 20120802PF | Session1 | awake_closed | 0.332 | 0.986 | 0.324 | 1.182 | 0.185 |
| 20120802PF | Session1 | awake_open | 0.342 | 0.986 | 0.333 | 1.159 | 0.189 |
| 20120802PF | Session2 | anesthetized | 0.190 | 0.973 | 0.189 | 1.169 | 0.116 |
| 20120802PF | Session2 | recovery_closed | 0.515 | 0.984 | 0.510 | 1.256 | 0.372 |
| 20120802PF | Session3 | recovery_open | 0.380 | 0.979 | 0.374 | 1.248 | 0.267 |
| 20120813KT | Session1 | awake_closed | 0.468 | 0.981 | 0.463 | 1.249 | 0.281 |
| 20120813KT | Session1 | awake_open | 0.309 | 0.981 | 0.299 | 1.169 | 0.163 |
| 20120813KT | Session2 | anesthetized | 0.567 | 0.978 | 0.561 | 1.273 | 0.430 |
| 20120813KT | Session2 | recovery_closed | 0.509 | 0.988 | 0.505 | 1.229 | 0.359 |
| 20120813KT | Session3 | recovery_open | 0.477 | 0.980 | 0.471 | 1.249 | 0.322 |

On every whole128 cell the three estimators split three ways: our MR 0.19-0.57
(subcritical reading), NCC br 0.97-0.99 (near 1.0), our sigma 1.16-1.27
(above 1.0). Sigma does not separate conditions either (awake, anesthetized
and recovery values overlap: 1.159-1.273 across all conditions).

## (c) brsimple vs our MR cross-check, and why br is much larger

brsimple and our MR are both one-step slopes, computed differently (NCC:
unweighted OLS with intercept on raw (a_t, a_{t+1}) pairs; ours: weighted
through-origin regression on binned means of E[a_{t+1}|a_t]). They agree
closely: over the 58 finite cells, mean |brsimple - our MR| = 0.0041, max
0.0094 (20120813KT Session1 awake_open whole128, -0.0094). NO cell differs
by more than 0.05, none by more than 0.10. The cross-check passes cleanly:
the one-step slope is the same quantity under both implementations.

br is much larger than brsimple on every cell: br - brsimple ranges
0.417-0.876, mean 0.686 (n=58). Smallest gap 0.417 (20120813KT anesthetized
whole128); largest 0.876 (20120730PF anesthetized FPN-noPCC). The gap comes
from the delay-decay fit, not the data: brsimple and our MR use the same
one-step slope and agree; br fits the decay of the slope across delays
1..100, and that decay is slow.

Worked example, 20120730PF Session1 awake_open whole128 (br=0.983,
amp=0.325, brsimple=0.508, our MR=0.515). Observed slope(k) vs fitted
amp*br^k:

| k | 1 | 2 | 3 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|
| observed slope(k) | 0.508 | 0.384 | 0.297 | 0.247 | 0.295 | 0.206 | 0.120 | 0.100 |
| fitted amp*br^k | 0.319 | 0.314 | 0.309 | 0.298 | 0.274 | 0.231 | 0.139 | 0.060 |

The observed curve is not a single exponential. It drops fast over the
first few ms (0.51 at k=1 to 0.25 at k=5), then decays slowly and is still
0.10 at k=100. A single exponential cannot match both parts, so the
least-squares fit splits the difference: it follows the slow tail (br
0.983) and under-predicts the k=1 slope (fitted 0.319 vs observed 0.508).
The same shape repeats on the other example cells (20120719KT awake_closed
FPN-noPCC: slope(1)=0.146, slope(100)=0.018, fitted k=1 0.077, R2=0.728;
20120730PF anesthetized whole128: slope(1)=0.239, slope(100)=0.009,
fitted k=1 0.150, R2=0.873; 20120730PF awake_open FPN-noPCC: slope(1)=
0.181, slope(100)=0.028, fitted k=1 0.116, R2=0.868; 20120813KT awake_open
whole128: slope(1)=0.299, slope(100)=0.033, fitted k=1 0.160, R2=0.775).
On every example the fitted curve at k=1 sits well below the observed
one-step slope.

Fit quality: exponential-fit R2 across the 58 finite cells is median 0.874,
min 0.591, max 0.951; no cell below 0.5, none negative. The fit is decent
but systematically misses the early drop and the tail level. The tail level
slope(100) across finite cells is median 0.0279, range -0.0006 to 0.0995
(lowest: 20120730PF anesthetized FPN-noPCC, -0.0006, the only cell whose
curve decays to ~0 by 100 ms; highest: 20120730PF awake_open whole128,
0.0995).

Plain statement: br measures the decay rate of the long tail of the
delay-slope curve, not the one-step branching. That is why it is ~0.69
higher than the one-step slope on the same data.

## (d) Agreement verdict (about the estimators, not the brain)

- The canonical MR (NCC br) does NOT agree with our MR. It reads 0.96-0.99
  on all 58 finite cells, in every condition and every subnetwork, while our
  one-step MR reads 0.19-0.57 (whole128) on the same cells.
- The email's line "on the MR estimator I see no sign of criticality" does
  NOT hold under the NCC numbers. Under the canonical MR the reading is
  near-critical (br 0.96-0.99) on every finite cell, including anesthetized
  (mean 0.9766) and recovery.
- br carries no condition contrast: awake (0.978-0.981), anesthetized
  (0.977) and recovery (0.977-0.984) give the same br on whole128. A
  branching parameter that reads ~0.98 under anesthesia just as under awake
  does not separate the conditions.
- The single-cell precedent from Nov 27 reproduces across all 60 cells: on
  Varley's shipped raster the three estimators split (NCC br 0.969, our MR
  0.350, our sigma 1.416); here they split the same way on every cell
  (br ~0.98, one-step MR ~0.16-0.52 depending on subnetwork, sigma
  ~1.09-1.22).
- The disagreement is in the estimator, not the data: the one-step slopes
  agree to within 0.01, and the gap is entirely the delay-decay fit applied
  to a non-exponential slope curve (fast early drop, long slow tail).

## Nan cells (2, not forced)

- 20120802PF Session2 anesthetized FPN-noPCC: 308 events, only 2 distinct
  positive activity levels {1, 2}; br, brsimple and amplitude nan. Our MR
  is also nan on this cell; our sigma is 1.190.
- 20120802PF Session2 anesthetized FTN-noPCC: 154 events, only 2 distinct
  positive activity levels {1, 2}; br, brsimple and amplitude nan. Our MR
  is also nan; our sigma is 1.000.
- Caution: the 20120730PF anesthetized subnetwork cells DID pass the rule
  (FPN 420 events, 4 positive levels, br=0.977; FTN 164 events, 3 positive
  levels, br=0.973) but rest on very few events; read their br values with
  that in mind. The anesthetized sparseness is in the raw data, not the
  cleaning (see MR_PERCONDITION.md).

## Files

- `mr_percondition/ncc_brestimate.csv` (60 rows; md5
  428065535f41226878c1ec9ccf7828a0): day, session, condition, subnetwork,
  br, brsimple, amplitude, n_events, n_channels, duration_s.
- `mr_percondition/ncc_brestimate_slopevals.npz` (60 keys, each 100
  delays; md5 5b8e4a2f1f0858c082a48af68e83a368): per-cell slopevals, keyed
  `day_session_condition_subnetwork`; nan for the 2 nan cells.
- `scripts/run_ncc_brestimate_percondition.py`: runner (Beast).
- `scripts/analyze_ncc_brestimate.py`: analysis script behind this report
  (run from /tmp on Beast; not a repo deliverable).
- Comparison source: `mr_percondition/mr_results.csv` (read-only).
