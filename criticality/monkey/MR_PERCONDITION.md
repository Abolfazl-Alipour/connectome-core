# MR on per-condition cleaned monkey data

DESCRIPTIVE ONLY. No criticality verdict language anywhere in this file: no tau, no alpha, no exponent relation, no claim about criticality. The gate still blocks any monkey criticality claim.

## Method

Per-condition ICA cleaning (Reza order Nov 27, 2026): the time series was cut to each condition first, FastICA fitted independently on each condition segment alone (20 fits), rules-only removal per condition (R1, R2, R3, R5 numeric only, R6, R7; R4 deleted; no floor, no override, no hand forcing). The saved per-condition ICA fits were reused without refitting: sources S = (Z - mean_) @ components_.T, removed component rows zeroed, inverse-transform Z_clean = S_clean @ mixing_.T + mean_. Filter is session-level MNE (1-120 Hz + 50-250 Hz notches, FIR, zero-phase, per-channel z-score), cut to the condition segment AFTER filtering. Rasters use the NEW per-pulse coherence_raster (threshold 4 SD, binarize, R 0.75). Estimator is pipeline.branching_estimates: MR is the Wilting-Priesemann slope of E[a_{t+1}|a_t] vs a_t; Beggs is the mean within-avalanche a_{t+1}/a_t. mean_size is total events divided by the number of avalanches (runs of non-empty 1-ms bins).

Runner: scripts/run_mr_percondition.py (adapted from scripts/run_mr_cleaned_monkey.py; the only change is loading the saved per-condition fits instead of fitting ICA per session). 4 day-workers ran in parallel on Beast, Nov 27, 2026 (0730: 523 s, 0802: 484 s, 0719: 537 s, 0813: 388 s).

Component identities are per-condition: the old 0813 component 74/101 calls do NOT apply and were not carried forward. There is no "same component 74" in open and closed anymore.

## MR table (MR / Beggs / events / mean size)

### 20120719KT

| condition | whole128 MR | whole128 Beggs | whole128 events | whole128 mean size | FPN-noPCC MR | FPN-noPCC Beggs | FTN-noPCC MR | FTN-noPCC Beggs | n_removed |
|---|---|---|---|---|---|---|---|---|---|
| awake_open | 0.4782 | 1.2621 | 30231 | 2.307 | 0.1973 | 1.1290 | 0.3499 | 1.2148 | 12 |
| awake_closed | 0.4293 | 1.2480 | 20690 | 2.045 | 0.1502 | 1.0760 | 0.3467 | 1.2401 | 6 |
| anesthetized | 0.5541 | 1.2525 | 18780 | 2.757 | 0.1955 | 1.0796 | 0.4372 | 1.2070 | 6 |
| recovery_closed | 0.3941 | 1.1866 | 11546 | 1.837 | 0.1663 | 1.0779 | 0.2426 | 1.1149 | 4 |
| recovery_open | 0.3450 | 1.1933 | 10472 | 1.716 | 0.1271 | 1.0694 | 0.2406 | 1.1319 | 3 |

### 20120730PF

| condition | whole128 MR | whole128 Beggs | whole128 events | whole128 mean size | FPN-noPCC MR | FPN-noPCC Beggs | FTN-noPCC MR | FTN-noPCC Beggs | n_removed |
|---|---|---|---|---|---|---|---|---|---|
| awake_open | 0.5146 | 1.2577 | 29706 | 2.322 | 0.1868 | 1.0900 | 0.4049 | 1.2496 | 10 |
| awake_closed | 0.4881 | 1.2600 | 28699 | 2.4 | 0.1612 | 1.0992 | 0.3771 | 1.2315 | 5 |
| anesthetized | 0.2397 | 1.1980 | 1224 | 1.389 | 0.1016 | 0.9671 | 0.1188 | 0.9352 | 8 |
| recovery_closed | 0.4192 | 1.2231 | 26039 | 1.976 | 0.1305 | 1.1106 | 0.2989 | 1.1899 | 8 |
| recovery_open | 0.3795 | 1.1991 | 25134 | 1.806 | 0.1458 | 1.0991 | 0.2752 | 1.1847 | 4 |

### 20120802PF

| condition | whole128 MR | whole128 Beggs | whole128 events | whole128 mean size | FPN-noPCC MR | FPN-noPCC Beggs | FTN-noPCC MR | FTN-noPCC Beggs | n_removed |
|---|---|---|---|---|---|---|---|---|---|
| awake_open | 0.3419 | 1.1588 | 20671 | 1.71 | 0.1414 | 1.0645 | 0.2129 | 1.1505 | 9 |
| awake_closed | 0.3321 | 1.1817 | 17296 | 1.68 | 0.1314 | 1.0398 | 0.2151 | 1.1716 | 13 |
| anesthetized | 0.1896 | 1.1692 | 801 | 1.339 | nan | 1.1905 | nan | 1.0000 | 3 |
| recovery_closed | 0.5150 | 1.2560 | 22857 | 2.318 | 0.1688 | 1.0857 | 0.4108 | 1.2171 | 3 |
| recovery_open | 0.3796 | 1.2478 | 24423 | 2.089 | 0.1540 | 1.1116 | 0.2908 | 1.2356 | 4 |

### 20120813KT

| condition | whole128 MR | whole128 Beggs | whole128 events | whole128 mean size | FPN-noPCC MR | FPN-noPCC Beggs | FTN-noPCC MR | FTN-noPCC Beggs | n_removed |
|---|---|---|---|---|---|---|---|---|---|
| awake_open | 0.3086 | 1.1692 | 14190 | 1.643 | 0.1243 | 1.0533 | 0.2055 | 1.0979 | 5 |
| awake_closed | 0.4679 | 1.2488 | 15445 | 2.096 | 0.1597 | 1.0852 | 0.3658 | 1.2063 | 4 |
| anesthetized | 0.5668 | 1.2728 | 19567 | 2.951 | 0.2118 | 1.1166 | 0.4393 | 1.2028 | 5 |
| recovery_closed | 0.5095 | 1.2293 | 13511 | 2.305 | 0.1808 | 1.0830 | 0.3273 | 1.1525 | 5 |
| recovery_open | 0.4767 | 1.2495 | 22666 | 2.26 | 0.2177 | 1.1522 | 0.2756 | 1.1475 | 5 |

## Missing cells

None. All 60 cells computed (4 days x 5 conditions x 3 subnetworks). No missing rows.

Two MR values are nan, not missing: 20120802PF anesthetized FPN-noPCC and FTN-noPCC. The MR estimator needs at least 3 distinct activity levels a_t with a_t > 0 to fit its slope; those two subnetwork rasters have fewer (308 and 154 events over 650.6 s, almost all single-event bins). Beggs is still defined for both (1.190 and 1.000). The nan is the estimator being undefined on an extremely sparse raster, not a failed computation.

## Anesthetized sparseness is in the raw data, not the cleaning

The two PF days' anesthetized segments are about 20x sparser than the two KT days' at the same 4 SD threshold, BEFORE any cleaning (independent diagnostic, max_raster on the raw filtered segment): 20120730PF raw 1,296 events vs 20120719KT raw 18,062; 20120802PF raw 989 vs 20120813KT raw 18,953. Median raw events per channel: PF days 6-7, KT days 157-170; 75-87 of 128 channels have fewer than 10 raw events on the PF days, vs 14-18 on the KT days. ICA cleaning removes only 2-6% of the variance in these segments and barely changes the event counts (clean: 1,224 / 801 / 18,780 / 19,567). The sparseness is a property of the recorded data on those days. Reported as observed; no cause is claimed.

## Per-condition removal counts per scan

| scan | removed |
|---|---|
| 20120719KT awake_open | 12 |
| 20120719KT awake_closed | 6 |
| 20120719KT anesthetized | 6 |
| 20120719KT recovery_closed | 4 |
| 20120719KT recovery_open | 3 |
| 20120730PF awake_open | 10 |
| 20120730PF awake_closed | 5 |
| 20120730PF anesthetized | 8 |
| 20120730PF recovery_closed | 8 |
| 20120730PF recovery_open | 4 |
| 20120802PF awake_open | 9 |
| 20120802PF awake_closed | 13 |
| 20120802PF anesthetized | 3 |
| 20120802PF recovery_closed | 3 |
| 20120802PF recovery_open | 4 |
| 20120813KT awake_open | 5 |
| 20120813KT awake_closed | 4 |
| 20120813KT anesthetized | 5 |
| 20120813KT recovery_closed | 5 |
| 20120813KT recovery_open | 5 |

Total removed: 122 (per-session rules-only was 137). Full removal sets with per-component rules: outputs/ica_percondition/ICA_PERCONDITION_REPORT.md.

## Old-pipeline baseline, REFERENCE ONLY, never mixed

Awake only, from our_pipeline_control/details_monkey/*.json. Old pipeline: old EM preprocessing + old segment-argmax (segmax) raster + per-session ICA with the floor-plus-override picks. The new numbers above use per-condition ICA + rules-only removal + the new per-pulse raster. The two pipelines differ in three ways at once, so no difference between the tables is attributable to any single change. Do not treat this as a controlled comparison.

| day | whole128 MR | whole128 Beggs | FPN-noPCC MR | FPN-noPCC Beggs | FTN-noPCC MR | FTN-noPCC Beggs |
|---|---|---|---|---|---|---|
| 20120719KT awake | 0.4714 | 1.2283 | 0.1374 | 1.1191 | 0.3175 | 1.1601 |
| 20120730PF awake | 0.4763 | 1.1936 | 0.1412 | 1.0838 | 0.3605 | 1.2051 |
| 20120802PF awake | 0.4410 | 1.2132 | 0.1322 | 1.1004 | 0.3372 | 1.1922 |
| 20120813KT awake | 0.4410 | 1.2301 | 0.0830 | 1.0696 | 0.3503 | 1.1649 |

For reference, the new per-condition awake_open whole128 MR values are: 20120719KT 0.478, 20120730PF 0.515, 20120802PF 0.342, 20120813KT 0.309. (Same caveat as above: different cleaning, different raster, different ICA fit.)

## Files

- mr_percondition/mr_results.csv (merged, 60 rows, 0 missing)
- mr_percondition/mr_results_<day>.csv (per-day, resume source)
- mr_percondition/rasters/*_percond_thr4.0.npy (20 rasters, whole128 per scan)
- mr_percondition/run_<day>.log (4 run logs)
- scripts/run_mr_percondition.py (runner, md5-verified VM/Beast)
- Inputs: outputs/ica_percondition/ (20 picks JSONs, 20 fit npz, ICA_PERCONDITION_REPORT.md)

The 24 retired old-pick MR cells (mr_cleaned_monkey/, old per-session floor-plus-override picks) stay retired and are never reused. No raster in mr_cleaned_monkey/ was used here.
