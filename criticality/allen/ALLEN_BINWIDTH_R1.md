# Allen bin-width sensitivity R1: 2-ms and 5-ms bins, session 1079018622

Round 1 bin-width arm of the subnetwork-criticality test. Status: INTERIM.
Version 2, 2026-11-27 21:09 UTC. It corrects version 1 after a hostile review
(`HOSTILE_REVIEW_ALLEN_BINWIDTH_R1.md`). Version 1 is preserved as
`ALLEN_BINWIDTH_R1_v1.md`. The response doc is
`REVIEW_RESPONSE_ALLEN_BINWIDTH_R1.md`. The table holds 143 of 144 keys.
Five NCC fits and 1 gate-fail row still run on Beast (section 5.5).
Verdict: 3 rows are quotable near-critical by value under the v2 rule.
Zero rows are near-critical by value and form. No region passes the
form test. The 1-ms verdict still stands. Extraction and fits run on
Beast (`/home/reza/zfs-1tb/connectome-allen/`). Tables and this report
are mirrored on the VM (`~/workspace/connectome-neurotycho/`).

## 0. Pre-registration (written before any wide-bin fit)

1. Session, regions, windows and units match the 1-ms round
   (`ALLEN_NEUROPIXELS_R1.md` sections 1 to 4). Session is 1079018622.
   Mouse is 548717, female, wt/wt, dated 2021-01-27. The image set is
   familiar. Good units number 2381. Windows are FULL, TASK, PASSIVE
   and SPONT. Groups number 12: VISp, VISl, VISal, VISrl, VISam,
   VISpm, VIShigher, THAL, LP, LGd, LGv and WHOLE.
2. New saved rasters use 2-ms and 5-ms bins. They come from the same
   spike file (`spikes_1079018622.npz`). Each raster holds one bin
   index per occupied unit-bin. The method matches the 1-ms
   extraction, with bin width as the only change. Avalanches are
   maximal runs of non-empty bins at
   the new bin width. Size is total binned events in the run. Duration
   is run length in bins. Mean duration in ms is bins times bin width.
3. Two pipelines fit every saved raster. OUR (our own pipeline) is
   primary (spec `OUR_PIPELINE_SPEC_R1.md`, frozen copy
   `round2_field/varley/our_pipeline_FROZEN_f176303cc07c7a2a.py`,
   md5 `a00afadd5d32498fa263b09195411796`). NCC is comparison only
   (`scripts/ncc_matlab.py`, md5 `a478abd0af4851a1171f6d6684fc57ca`,
   max 6000 greedy candidates, same as phase 1 and 2).
4. Quotability rule (v2, spec-consistent, per exponent, per
   pipeline). An exponent is quotable only if it meets two tests.
   Its fitted-point count is at least 100. It lies strictly inside
   1.05 and 8.0. Final p is a reported diagnostic, never a gate.
   This rule supersedes the v1 rule used in version 1 of this
   report. The v1 rule also needed final p of at least 0.2 and
   capped exponents at 5.0. It came from the 1-ms NCC gated table.
   The 1-ms refit doc already superseded it the same day
   (`ALLEN_OUR_REFIT_R1.md` section 2 item 8). Version 1 of this
   report re-adopted v1 with no disclosure. That drift is corrected
   here. The fit code still enforces v1 (`allen_run_binwidth.py`
   lines 293 and 407). The CSV (comma-separated values) flag
   columns still carry v1. Every v2 count in this report is
   recomputed from raw CSV columns, not from those flag columns.
   Scaling distance and position are computed only when BOTH
   exponents of a pair are quotable.
5. Near-critical quotable (primary verdict, both pipelines). Part
   A is near-critical by value. A region row passes part A only
   if it meets four tests. BOTH exponents are quotable under v2
   (item 4). Tau is within 10 percent of 1.5. Alpha is within 10
   percent of its exact finite-range target for its accepted
   range. The scaling leg passes. For OUR pairs the scaling leg
   is the OUR scaling check: relative difference at most 10
   percent, or difference within 2 combined standard errors. For
   NCC pairs the scaling leg is the NCC relation residual at most
   0.10 (`ncc_rel_resid_vs_reg`). The merge code applies these two
   different tests (`allen_merge_binwidth.py` lines 138 to 161).
   Version 1 misstated this as one shared test. Part B is
   near-critical by value and form. A row passes part B only if
   it passes part A and a fifth test. The fifth test is the form
   bar: BOTH final p values are at least 0.2. This bar comes from
   the 1-ms refit doc (`ALLEN_OUR_REFIT_R1.md` section 16 item
   6). There, p of at least 0.2 is a form bar, not a quotability
   gate. A control gap in the same direction is also needed for a
   verdict-changing result. Controls are out of scope for this arm
   (item 12). So no row here can fully pass the verdict-changing
   bar yet. No other rule decides the headline.
6. Question 1 (headline). Does any region move into quotable
   near-critical range at 2 ms or 5 ms? The question has two
   parts: by value (item 5 part A) and by value and form (item 5
   part B).
7. Question 2 (duration leg). Does the duration leg improve at wider
   bins? Measured four ways: duration fitted-point counts and quotable
   alpha count per bin width. Also alpha error against the exact
   finite-range target and count of FULL rows failing the joint gate
   on the duration side alone. The 1-ms baseline is 5 of 11 FULL region rows
   failing on the duration side alone.
8. Question 3 (WHOLE). Does the pooled whole-brain raster stay
   degenerate at 2 ms and 5 ms? Measured by avalanche count against
   the 500 gate, mean size and mean duration.
9. Seeds: 12345 primary on all 48 region rows per bin width. Seeds 999 and 777 run on FULL rows only (12 rows per bin width per extra seed). This matches phase 2 scope. Total 72 fits per bin width, 144 fits.
10. Scaling line: the fixed 1-ms reference line is used at all bin
    widths, so positions stay comparable. The line passes through
    (tau 1, alpha 1) with slope 1.218 (VIShigher FULL NCC regression
    at 1 ms). The per-bin-width VIShigher FULL regression slope is
    reported as a sensitivity. Distance is the perpendicular distance
    in (tau, alpha) space; position is the tau coordinate of the
    projection onto the line.
11. Residual labels. Gamma is the scaling exponent.
    `scaling_rel_diff` (OUR) is the relative difference between
    the OUR size-vs-duration regression slope and the OUR collapse
    slope. It is the absolute difference divided by their mean.
    `rel_resid_vs_reg` is the relative residual of the
    exponent-relation prediction against the regression slope. It
    is the absolute value of (gamma implied minus gamma regression)
    divided by gamma regression. Gamma implied equals (alpha minus
    1) divided by (tau minus 1). Both OUR and NCC versions are
    reported under those labels. The NCC symmetric percent version
    (`exp_rel_pct_diff`, as in the 1-ms tables) is also reported.
12. Controls are out of scope for this arm. The task covers regions
    only, at the same windows and units as the 1-ms round.

## 1. Method

1. Extraction script `allen_extract_rasters_binwidth.py` (new file,
   does not edit `allen_extract_rasters.py`). Bin index is floor of
   (spike time minus window start) times 1000 divided by bin width,
   plus 1. Bin count is ceiling of window length times 1000 divided
   by bin width. SPONT keeps spikes inside the two spontaneous sub-windows only. The gap between them stays empty bins, so avalanches cannot cross it, exactly as at 1 ms.
2. Extraction is vectorized (np.unique plus reduceat), as at 1 ms.
   It is cross-checked against NCC `avprops` on VISp FULL at each
   bin width: sizes, durations and shapes must match exactly.
3. OUR fits run from the saved avalanche arrays, never from a dense
   raster. The frozen estimator functions are called directly.
   `fit_powerlaw_ours` fits size and duration. It uses a
   500-sample full-refit bootstrap, with seed per row.
   `exact_alpha_target` and `exact_tau_target` give finite-range
   targets. `mean_size_ci` logic uses chunked resampling. It uses
   the same random stream and the same 1000 resamples.
   Branching (Beggs plus MR) is computed from per-bin event counts
   with the same math as `pipeline.branching_estimates`. Scaling regression and collapse use vectorized mean profiles built from the saved shape arrays. They use the same formulas, gamma grid (0.5 to 3.0, step 0.01) and 50-resample bootstrap as the frozen module. The primary window is durations of at least 3 bins with at least 10 avalanches. Each vectorized helper was verified equal to the frozen
   module on test data before the batch ran (see section 6).
4. NCC fits mirror `allen_run_avalanches.fit_saved` exactly. The
   binsize is set to the new bin width. `brestimate` runs on the
   saved raster. `plparams` fits size and duration, with seed per
   row, 2 jobs and max 6000 candidates. `sizgivdur` regresses over
   the accepted duration range. `avgshapes` uses cutoffs (3,2) and
   (3,10). `avshapecollapse` and `avshapecollapsestd` follow. The
   500-avalanche and 100-fitted-point gates are recorded, not used
   to blank values. Fitted values are reported whenever a fit
   exists, with their counts and p values. Gate-failed rows stay
   visible.
5. Fits ran in 8 main Beast shards (bw_w1 to bw_w8) plus 4 helper shards, 5 seed helpers and 2 window helpers, with disjoint row shards. Each worker wrote one partial CSV per pipeline. The merge dedupes on (region, window, bin_ms, seed). No worker wrote to any other worker's file, to `allen_our_results.csv`, or to `ALLEN_OUR_REFIT_R1.md`.

## 2. Pipeline-independent results (from the saved arrays, no fit)

Extraction is DONE at both bin widths. Cross-checks pass exactly at
both widths (section 6). Binned events fall slightly as bins widen. Same-unit spikes inside one bin collapse to one binned event. WHOLE FULL counts: 139,621,278 at 1 ms, 139,322,544 at 2 ms, 136,804,064 at 5 ms. Raw spikes on good units total 139,701,822.

### 2.1 FULL window (9443 s), 2-ms bins

| Region | Units | Binned events | Avalanches | Mean size | Mean dur (bins) | Mean dur (ms) | Max dur (bins) |
|---|---:|---:|---:|---:|---:|---:|---:|
| VISp | 156 | 6,802,114 | 841,398 | 8.08 | 3.79 | 7.6 | 208 |
| VISl | 166 | 4,578,736 | 986,540 | 4.64 | 2.67 | 5.3 | 115 |
| VISal | 131 | 5,087,908 | 935,258 | 5.44 | 2.97 | 5.9 | 179 |
| VISrl | 91 | 3,388,853 | 1,072,444 | 3.16 | 2.06 | 4.1 | 49 |
| VISam | 147 | 5,037,269 | 1,014,423 | 4.97 | 2.91 | 5.8 | 120 |
| VISpm | 92 | 2,245,031 | 1,061,143 | 2.12 | 1.65 | 3.3 | 31 |
| VIShigher | 627 | 20,337,797 | 179,377 | 113.38 | 25.09 | 50.2 | 1,111 |
| LP | 69 | 4,497,622 | 1,040,415 | 4.32 | 2.68 | 5.4 | 481 |
| LGd | 24 | 2,690,319 | 922,355 | 2.92 | 2.09 | 4.2 | 45 |
| LGv | 36 | 5,144,610 | 1,045,321 | 4.92 | 2.93 | 5.9 | 68 |
| THAL | 129 | 12,332,551 | 381,612 | 32.32 | 11.19 | 22.4 | 553 |
| WHOLE | 2381 | 139,322,544 | 11 | 12,665,686 | 428,952 | 857,903 | 4,514,224 |

1. Single areas keep 0.84 to 1.07 million avalanches at 2 ms, so
   avalanche counts do not limit any fit. Mean durations are 1.65
   to 3.79 bins (3.3 to 7.6 ms), up from 1.29 to 2.20 bins at 1 ms.
   The duration distribution is wider, but it is still concentrated at small values. The pilot OUR fit (section 3) still picks a far tail for alpha.
2. Pooling still merges avalanches hard. VIShigher mean size rises
   from 17.71 at 1 ms to 113.38 at 2 ms; THAL rises from 6.77 to
   32.32. Mean size still tracks event rate, not regime.
3. WHOLE is degenerate at 2 ms: 11 avalanches in FULL (mean size
   12.7 million, mean duration 858 s). It fails the 500-avalanche
   gate in every window (FULL 11, TASK 11, PASSIVE 1, SPONT 2).

### 2.2 FULL window (9443 s), 5-ms bins

| Region | Units | Binned events | Avalanches | Mean size | Mean dur (bins) | Mean dur (ms) | Max dur (bins) |
|---|---:|---:|---:|---:|---:|---:|---:|
| VISp | 156 | 6,749,242 | 132,576 | 50.91 | 12.75 | 63.7 | 734 |
| VISl | 166 | 4,553,019 | 222,017 | 20.51 | 7.00 | 35.0 | 165 |
| VISal | 131 | 4,997,010 | 193,798 | 25.78 | 8.15 | 40.8 | 237 |
| VISrl | 91 | 3,334,531 | 303,202 | 11.00 | 4.77 | 23.8 | 82 |
| VISam | 147 | 5,007,474 | 160,628 | 31.17 | 10.48 | 52.4 | 258 |
| VISpm | 92 | 2,239,190 | 388,193 | 5.77 | 3.27 | 16.4 | 112 |
| VIShigher | 627 | 20,131,224 | 7,286 | 2,763.00 | 257.95 | 1,289.8 | 114,395 |
| LP | 69 | 4,391,977 | 189,258 | 23.21 | 8.65 | 43.2 | 677 |
| LGd | 24 | 2,574,649 | 230,539 | 11.17 | 5.40 | 27.0 | 132 |
| LGv | 36 | 4,968,134 | 139,256 | 35.68 | 12.49 | 62.5 | 294 |
| THAL | 129 | 11,934,760 | 11,622 | 1,026.91 | 161.38 | 806.9 | 11,153 |
| WHOLE | 2381 | 136,804,064 | 1 | 136,804,064 | 1,887,392 | 9,436,960 | 1,887,392 |

1. Single areas keep 132k to 388k avalanches at 5 ms, still far
   above the 500 gate. Mean durations are 3.27 to 12.75 bins (16 to
   64 ms). The duration distribution now spans real decades, so the
   duration leg has room to be estimated if the shape is a power law.
2. Pooled rows nearly collapse. VIShigher has 7,286 avalanches with mean size 2,763 and mean duration 1.29 s. THAL has 11,622 avalanches with mean size 1,027 and mean duration 0.81 s. Their
   avalanche counts are still above the gate, but each avalanche is
   a long merged stretch, so their exponents describe merged
   structure, not single-area dynamics.
3. WHOLE is fully degenerate at 5 ms. It has 1 avalanche in FULL, the whole 9,443 s session as one avalanche. It has 1 in TASK, 1 in PASSIVE and 2 in SPONT. No whole-brain avalanche object exists at any tested bin
   width.

## 3. OUR-pipeline fits (primary)

72 rows at 2 ms, 71 rows at 5 ms, 143 rows total in
`allen_binwidth_results.csv`. Each FULL item below gives tau first.
It lists the fitted size range, KS statistic, fitted-point count
and final p. KS is the Kolmogorov-Smirnov statistic. Then it gives
alpha the same way, with its fitted duration range in bins. Then
it gives the percent errors against the exact finite-range
targets. Then the regression and collapse gammas with
`scaling_rel_diff` and `rel_resid_vs_reg`. Then the Beggs and MR
branching estimates and mean size. Beggs is the mean
within-avalanche event ratio. MR is the regression slope of binned
conditional means. Q marks a quotable exponent under v2 (section 0
item 4). Every fitted OUR exponent in this section is quotable
under v2, so Q appears on each value below. The full columns
(standard errors, mean-size confidence intervals, collapse errors,
profile counts) are in the CSV. The pilot row (VISp FULL 2 ms, OUR
done 09:20 UTC) matches the batch row exactly; the merge deduped
it.

### 3.1 FULL, 2-ms bins, OUR

1. LGd: tau 4.169, Q, over [9,89], KS 0.011, 39,825 points, p 0.000.
   Alpha 4.647, Q, over [7,45] bins, KS 0.006, 25,108 points, p 0.002.
   Errors +179 and +159 percent. Regression 1.072, collapse 1.080,
   srd 0.007, rr 0.073. Beggs 1.161, MR 0.447. Mean size 2.92.
2. LGv: tau 3.770, Q, over [12,182], KS 0.008, 84,711 points, p 0.000.
   Alpha 4.116, Q, over [7,68] bins, KS 0.012, 83,071 points, p 0.000.
   Errors +152 and +127 percent. Regression 1.068, collapse 1.070,
   srd 0.002, rr 0.054. Beggs 1.237, MR 0.543. Mean size 4.92.
3. LP: tau 4.694, Q, over [38,1319], KS 0.014, 3,039 points, p 0.124.
   Alpha 5.532, Q, over [20,481] bins, KS 0.015, 2,215 points, p 0.070.
   Errors +213 and +187 percent. Regression 1.126, collapse 1.130,
   srd 0.004, rr 0.090. Beggs 1.220, MR 0.533. Mean size 4.32.
4. THAL: tau 2.342, Q, over [40,3453], KS 0.062, 85,938 points, p 0.000.
   Alpha 3.549, Q, over [40,553] bins, KS 0.051, 19,351 points, p 0.000.
   Errors +56 and +81 percent. Regression 1.118, collapse 1.120,
   srd 0.002, rr 0.699. Beggs 1.343, MR 0.743. Mean size 32.32.
5. VISal: tau 2.515, Q, over [10,672], KS 0.021, 118,322 points, p 0.000.
   Alpha 5.326, Q, over [37,179] bins, KS 0.013, 928 points, p 0.840.
   Errors +68 and +175 percent. Regression 1.229, collapse 1.230,
   srd 0.001, rr 1.324. Beggs 1.261, MR 0.602. Mean size 5.44.
6. VISam: tau 3.408, Q, over [17,423], KS 0.011, 40,288 points, p 0.000.
   Alpha 4.107, Q, over [10,120] bins, KS 0.023, 33,721 points, p 0.000.
   Errors +127 and +121 percent. Regression 1.125, collapse 1.130,
   srd 0.004, rr 0.147. Beggs 1.243, MR 0.550. Mean size 4.97.
7. VIShigher: tau 1.381, Q, over [6,7323], KS 0.047, 128,849 points,
   p 0.000. Alpha 1.521, Q, over [4,1111] bins, KS 0.049, 117,963
   points, p 0.000. Errors -8 and -16 percent. Regression 1.240,
   collapse 1.240, srd 0.0001, rr 0.103. Beggs 1.313, MR 0.835.
   Mean size 113.38.
8. VISl: tau 2.596, Q, over [9,443], KS 0.010, 114,574 points, p 0.000.
   Alpha 3.084, Q, over [6,115] bins, KS 0.022, 94,327 points, p 0.000.
   Errors +73 and +70 percent. Regression 1.235, collapse 1.240,
   srd 0.004, rr 0.057. Beggs 1.247, MR 0.575. Mean size 4.64.
9. VISp: tau 2.312, Q, over [12,1154], KS 0.017, 131,056 points, p 0.000.
   Alpha 4.867, Q, over [40,208] bins, KS 0.025, 3,256 points, p 0.002.
   Errors +54 and +150 percent. Regression 1.238, collapse 1.240,
   srd 0.002, rr 1.381. Beggs 1.296, MR 0.659. Mean size 8.08.
10. VISpm: tau 5.492, Q, over [10,70], KS 0.006, 6,238 points, p 0.300.
    Alpha 6.268, Q, over [7,31] bins, KS 0.010, 6,149 points, p 0.020.
    Errors +267 and +254 percent. Regression 1.068, collapse 1.070,
    srd 0.002, rr 0.098. Beggs 1.127, MR 0.343. Mean size 2.12.
11. VISrl: tau 2.866, Q, over [13,190], KS 0.009, 25,680 points, p 0.000.
    Alpha 3.789, Q, over [6,49] bins, KS 0.016, 49,494 points, p 0.000.
    Errors +91 and +113 percent. Regression 1.282, collapse 1.310,
    srd 0.021, rr 0.166. Beggs 1.203, MR 0.499. Mean size 3.16.

### 3.2 FULL, 5-ms bins, OUR

1. LGd: tau 2.762, Q, over [30,403], KS 0.050, 21,525 points, p 0.000.
   Alpha 4.403, Q, over [31,132] bins, KS 0.037, 4,076 points, p 0.000.
   Errors +84 and +128 percent. Regression 1.122, collapse 1.120,
   srd 0.001, rr 0.722. Beggs 1.273, MR 0.691. Mean size 11.17.
2. LGv: tau 2.255, Q, over [40,1064], KS 0.050, 35,247 points, p 0.000.
   Alpha 2.790, Q, over [23,294] bins, KS 0.053, 21,482 points, p 0.000.
   Errors +50 and +45 percent. Regression 1.093, collapse 1.090,
   srd 0.002, rr 0.306. Beggs 1.362, MR 0.727. Mean size 35.68.
3. LP: tau 2.404, Q, over [39,4890], KS 0.083, 31,671 points, p 0.000.
   Alpha 3.880, Q, over [40,677] bins, KS 0.045, 6,067 points, p 0.000.
   Errors +60 and +98 percent. Regression 1.179, collapse 1.180,
   srd 0.001, rr 0.740. Beggs 1.319, MR 0.743. Mean size 23.21.
4. THAL: tau 1.406, Q, over [40,91967], KS 0.081, 8,684 points, p 0.000.
   Alpha 1.689, Q, over [40,11153] bins, KS 0.069, 5,484 points,
   p 0.000. Errors -6 and -14 percent. Regression 1.102, collapse
   1.100, srd 0.002, rr 0.541. Beggs 1.245, MR 0.871.
   Mean size 1026.91.
5. VISal: tau 1.618, Q, over [7,1780], KS 0.058, 94,044 points, p 0.000.
   Alpha 3.651, Q, over [38,237] bins, KS 0.047, 7,667 points, p 0.000.
   Errors +8 and +88 percent. Regression 1.277, collapse 1.280,
   srd 0.002, rr 2.362. Beggs 1.324, MR 0.783. Mean size 25.78.
6. VISam: tau 1.872, Q, over [18,1292], KS 0.080, 65,718 points, p 0.000.
   Alpha 3.744, Q, over [40,258] bins, KS 0.039, 7,230 points, p 0.000.
   Errors +25 and +92 percent. Regression 1.165, collapse 1.170,
   srd 0.004, rr 1.700. Beggs 1.346, MR 0.750. Mean size 31.17.
7. VIShigher: tau 1.240, Q, over [5,1442391], KS 0.078, 6,514 points,
   p 0.000. Alpha 1.354, Q, over [4,114395] bins, KS 0.085, 5,928
   points, p 0.000. Errors -17 and -26 percent. Regression 1.320,
   collapse 1.340, srd 0.015, rr 0.119. Beggs 1.155, MR 0.922.
   Mean size 2763.00.
8. VISl: tau 1.781, Q, over [11,1012], KS 0.044, 78,542 points, p 0.000.
   Alpha 3.524, Q, over [29,165] bins, KS 0.029, 10,170 points, p 0.000.
   Errors +19 and +83 percent. Regression 1.270, collapse 1.280,
   srd 0.008, rr 1.543. Beggs 1.324, MR 0.765. Mean size 20.51.
9. VISp: tau 1.384, Q, over [3,4935], KS 0.069, 100,455 points, p 0.000.
   Alpha 1.509, Q, over [2,734] bins, KS 0.074, 101,175 points, p 0.000.
   Errors -7 and -12 percent. Regression 1.288, collapse 1.300,
   srd 0.009, rr 0.028. Beggs 1.327, MR 0.820. Mean size 50.91.
10. VISpm: tau 4.705, Q, over [40,387], KS 0.025, 2,363 points, p 0.006.
    Alpha 6.071, Q, over [22,112] bins, KS 0.012, 1,205 points, p 0.596.
    Errors +214 and +218 percent. Regression 1.100, collapse 1.100,
    srd 0.0001, rr 0.245. Beggs 1.254, MR 0.566. Mean size 5.77.
11. VISrl: tau 2.862, Q, over [28,307], KS 0.042, 28,721 points, p 0.000.
    Alpha 4.817, Q, over [20,82] bins, KS 0.039, 7,584 points, p 0.000.
    Errors +91 and +154 percent. Regression 1.205, collapse 1.210,
    srd 0.004, rr 0.701. Beggs 1.318, MR 0.684. Mean size 11.00.

### 3.3 Quotability, seed stability, scaling (OUR)

1. At 2 ms, 66 of 72 rows have a quotable tau under v2. The same
   66 rows have a quotable alpha. All 66 fitted rows have both.
   The 6 rows without exponents are WHOLE gate-fail rows. Under
   the superseded v1 rule the counts were 8 tau and 6 alpha.
2. At 5 ms, 63 of 71 rows have a quotable tau under v2. The same
   63 rows have a quotable alpha. All 63 fitted rows have both.
   The 8 rows without exponents are 6 WHOLE rows plus VIShigher
   PASSIVE and VIShigher SPONT. Under v1 the counts were 1 tau
   and 7 alpha. No OUR row is near-critical by value and form at
   either width (section 5.1).
3. Two OUR rows are near-critical by value. Both are TASK rows at
   5 ms. VISp TASK has tau 1.583 and alpha 1.955, both p 0.000.
   THAL TASK has tau 1.547 and alpha 1.760, both p 0.000. Both
   pass the OUR scaling check. No OUR row is near-critical by
   value at 2 ms. No FULL row is near-critical by value at either
   width.
4. Seed spreads on FULL rows are exactly zero for OUR point
   estimates. Tau and alpha are identical across seeds 12345, 999
   and 777 on every completed row. The seed enters only the
   bootstrap CIs, so the point estimates are seed-free by
   construction.
5. The scaling check passes on 66 of 66 estimable non-WHOLE FULL
   rows at both widths. The 6 WHOLE FULL rows have no scaling
   value, since they are not estimable. The scaling relative
   difference is at most 0.021 at 2 ms and 0.015 at 5 ms.
   Regression gamma and collapse gamma agree closely. The
   exponent relation (`rel_resid_vs_reg`) passes 0.10 on five
   FULL rows at 2 ms: LGd, LGv, LP, VISl and VISpm. At 5 ms it
   passes on VISp only. VIShigher FULL 2 ms sits just above the
   bar at 0.103; VIShigher FULL 5 ms at 0.119.
6. VIShigher FULL regression slope rises with bin width: 1.218
   at 1 ms (NCC reference), 1.240 at 2 ms (OUR), 1.320 at
   5 ms (OUR). The gap between the fixed 1.218 line and the 5-ms
   slope is 8.36 percent against the 1.218 reference. It is 7.72
   percent against the 5-ms slope. The scaling-line distances
   are stable to this sensitivity.

## 4. NCC comparison fits

Each FULL item gives tau first. It lists the fitted size range, KS, fitted points, final p and acceptance. Then it gives alpha the same way. Then the percent errors, the regression gamma and the implied gamma. Then the symmetric percent difference and `rel_resid_vs_reg`. Then the candidate counts tested and the NCC branching estimate. Q marks a quotable
exponent under v2 (section 0 item 4). Three NCC exponents are
not quotable under v2. They are LP alpha at 2 ms and VISpm alpha
at 2 ms. The fitted-point counts are 44 and 81. The third is
VISpm alpha at 5 ms, with 18 fitted points. Each is marked not Q
below. The full columns are in the CSV.

### 4.1 FULL, 2-ms bins, NCC

1. LGd: tau 4.032, Q, over [14,74], KS 0.010, 8,895 points, p 0.172,
   accepted. Alpha 4.627, Q, over [7,36], KS 0.005, 25,104 points,
   p 0.276, accepted. Errors +169 and +160 percent.
   Regression 1.205, implied 1.196, symmetric difference 0.7
   percent, rr 0.007. Ranges tested 555 and 134. Branching 0.999.
2. LGv: tau 3.594, Q, over [16,46], KS 0.005, 36,027 points, p 0.216,
   accepted. Alpha 5.000, Q, over [15,37], KS 0.010, 6,709 points,
   p 0.222, accepted, at the ceiling. Errors +140 and +171
   percent. Regression 1.191, implied 1.542, symmetric difference
   25.7 percent, rr 0.295. Ranges tested 2691 and 690.
   Branching 0.992.
3. LP: tau 4.633, Q, over [36,1319], KS 0.016, 3,652 points, p 0.174,
   accepted. Alpha 2.865, not Q (44 fitted points), over [46,481], KS 0.136, 44 points,
   p 0.294, accepted. Errors +209 and +46 percent. Regression
   not estimable (44 duration points). Ranges tested 375 and 392.
   Branching 0.993.
4. THAL: tau 1.779, Q, over [13,615], KS 0.054, 208,748 points,
   p 0.000, rejected. Alpha 3.681, Q, over [48,227], KS 0.035,
   12,999 points, p 0.000, rejected. Errors +19 and +89 percent.
   Regression 1.142, implied 3.442, symmetric difference 100.3
   percent, rr 2.012. Ranges tested 6000 and 6000 (cap).
   Branching 0.995.
5. VISal: tau 2.799, Q, over [29,244], KS 0.040, 23,229 points,
   p 0.000, rejected. Alpha 5.000, Q, over [41,179], KS 0.037, 585
   points, p 0.278, accepted, at the ceiling. Errors +87 and
   +157 percent. Regression 1.313, implied 2.223, symmetric
   difference 51.5 percent, rr 0.694. Ranges tested 6000 and
   1195. Branching 0.975.
6. VISam: tau 3.347, Q, over [17,132], KS 0.005, 40,208 points,
   p 0.222, accepted. Alpha 4.127, Q, over [13,36], KS 0.007,
   14,994 points, p 0.186, accepted. Errors +123 and +125
   percent. Regression 1.320, implied 1.332, symmetric difference
   0.9 percent, rr 0.010. Ranges tested 2381 and 938.
   Branching 0.987.
7. VIShigher: tau 1.257, Q, over [4,1605], KS 0.031, 143,612 points,
   p 0.000, rejected. Alpha 1.537, Q, over [14,379], KS 0.038,
   60,071 points, p 0.000, rejected. Errors -16 and -19 percent.
   Regression 1.233, implied 2.089, symmetric difference 51.5
   percent, rr 0.694. Ranges tested 6000 and 6000 (cap).
   Branching 0.983.
8. VISl: tau 2.454, Q, over [17,99], KS 0.005, 39,746 points, p 0.212,
   accepted. Alpha 2.859, Q, over [6,20], KS 0.003, 89,325 points,
   p 0.244, accepted. Errors +64 and +66 percent. Regression
   1.338, implied 1.279, symmetric difference 4.5 percent,
   rr 0.044. Ranges tested 4984 and 954. Branching 0.972.
   Scaling distance 0.056, position 2.497.
9. VISp: tau 2.187, Q, over [10,176], KS 0.007, 162,324 points,
   p 0.000, rejected. Alpha 5.000, Q, over [44,208], KS 0.015, 2,321
   points, p 0.492, accepted, at the ceiling. Errors +46 and
   +157 percent. Regression 1.167, implied 3.370, symmetric
   difference 97.1 percent, rr 1.887. Ranges tested 6000 and
   1862. Branching 0.978.
10. VISpm: tau 5.000, Q, over [16,70], KS 0.027, 672 points, p 0.462,
    accepted, at the ceiling. Alpha 5.000, not Q (81 fitted points), over [15,31], KS 0.101,
    81 points, p 0.210, accepted, at the ceiling. Errors +234 and
    +172 percent. Regression not estimable (81 duration points).
    Ranges tested 254 and 184. Branching 0.996.
11. VISrl: tau 2.850, Q, over [14,64], KS 0.006, 21,010 points,
    p 0.196, accepted. Alpha 3.887, Q, over [9,29], KS 0.006, 15,195
    points, p 0.242, accepted. Errors +90 and +117 percent.
    Regression 1.605, implied 1.561, symmetric difference 2.8
    percent, rr 0.028. Ranges tested 2583 and 290. Branching
    0.945. Scaling distance 0.384, position 3.170 (seed 777;
    seed 999 distance 0.402, position 3.161).

### 4.2 FULL, 5-ms bins, NCC (VIShigher pending, section 5.5)

1. LGd: tau 2.711, Q, over [37,195], KS 0.034, 15,620 points, p 0.000,
   rejected. Alpha 2.567, Q, over [16,38], KS 0.007, 15,505 points,
   p 0.244, accepted. Errors +81 and +39 percent. Regression
   1.134, implied 0.916, symmetric difference 21.3 percent,
   rr 0.192. Ranges tested 6000 and 2426. Branching 0.999.
2. LGv: tau 1.842, Q, over [20,493], KS 0.049, 62,750 points, p 0.000,
   rejected. Alpha 2.205, Q, over [22,75], KS 0.006, 21,245 points,
   p 0.202, accepted. Errors +23 and +16 percent. Regression
   1.195, implied 1.431, symmetric difference 18.0 percent,
   rr 0.198. Ranges tested 6000 and 5177. Branching 0.980.
3. LP: tau 1.801, Q, over [17,393], KS 0.046, 62,456 points, p 0.000,
   rejected. Alpha 5.000, Q, over [106,677], KS 0.052, 197 points,
   p 0.518, accepted, at the ceiling. Errors +20 and +153
   percent. Regression 1.042, implied 4.994, symmetric difference
   130.9 percent, rr 3.792. Ranges tested 6000 and 2782.
   Branching 0.994.
4. THAL: tau 1.308, Q, over [24,33718], KS 0.084, 9,656 points,
   p 0.000, rejected. Alpha 1.098, Q, over [4,694], KS 0.092, 9,940
   points, p 0.000, rejected. Errors -13 and -39 percent.
   Regression 1.130, implied 0.318, symmetric difference 112.1
   percent, rr 0.718. Ranges tested 6000 and 6000 (cap).
   Branching 0.994. Note the NCC alpha 1.098 against the OUR alpha 1.689 on the same row. The pipelines pick different duration ranges and disagree. Both fits are rejected.
5. VISal: tau 1.338, Q, over [4,145], KS 0.012, 115,549 points,
   p 0.000, rejected. Alpha 1.376, Q, over [3,24], KS 0.003, 95,394
   points, p 0.216, accepted. Errors -10 and -16 percent.
   Regression 1.283, implied 1.112, symmetric difference 14.2
   percent, rr 0.133. Ranges tested 6000 and 1675. Branching
   0.940.
6. VISam: tau 2.105, Q, over [32,1023], KS 0.079, 43,943 points,
   p 0.000, rejected. Alpha 1.289, Q, over [6,24], KS 0.003, 59,404
   points, p 0.262, accepted. Errors +40 and -26 percent.
   Regression 1.185, implied 0.262, symmetric difference 127.7
   percent, rr 0.779. Ranges tested 6000 and 4511. Branching
   0.983.
7. VIShigher: PENDING at report time (NCC fit still running, see
   section 5.5). OUR values are in section 3.2 item 7. The sizes
   fit has run 9 h 53 min without accepting any ranked candidate.
   The search tests candidates in ranked order, so late acceptance
   is unlikely. The row will likely report a cap-6000 rejection
   with final p 0.000, like the other pooled FULL rows. This is a
   likelihood, not a fact. The row cannot be called quotable
   near-critical until the fit lands.
8. VISl: tau 1.816, Q, over [21,508], KS 0.044, 48,963 points, p 0.000,
   rejected. Alpha 1.552, Q, over [5,28], KS 0.003, 75,188 points,
   p 0.184, accepted. Errors +21 and -10 percent. Regression
   1.313, implied 0.676, symmetric difference 64.0 percent,
   rr 0.485. Ranges tested 6000 and 1593. Branching 0.939.
9. VISp: tau 1.288, Q, over [8,560], KS 0.024, 69,722 points, p 0.000,
   rejected. Alpha 1.210, Q, over [2,31], KS 0.003, 85,770 points,
   p 0.244, accepted. Errors -14 and -24 percent. Regression
   1.272, implied 0.729, symmetric difference 54.2 percent,
   rr 0.427. Ranges tested 6000 and 1855. Branching 0.941.
10. VISpm: tau 4.962, Q, over [49,387], KS 0.021, 1,150 points,
    p 0.516, accepted. Alpha 3.944, not Q (18 fitted points), over [46,112], KS 0.205,
    18 points, p 0.338, accepted. Errors +231 and +104 percent.
    Regression not estimable (18 duration points). Ranges tested
    1305 and 778. Branching 0.993.
11. VISrl: tau 2.762, Q, over [32,159], KS 0.025, 22,964 points,
    p 0.000, rejected. Alpha 5.000, Q, over [24,49], KS 0.015, 3,853
    points, p 0.172, accepted, at the ceiling. Errors +84 and
    +165 percent. Regression 1.108, implied 2.270, symmetric
    difference 68.8 percent, rr 1.048. Ranges tested 6000 and
    1337. Branching 0.990.

### 4.3 Quotability, cap hits, seed stability (NCC)

1. At 2 ms, 62 of 72 rows have a quotable tau under v2. The
   count for alpha is 57 of 72. Both legs are quotable on 56 of
   72 rows. At 5 ms, 57 of 71 rows have a quotable tau. The count
   for alpha is 54 of 71. Both legs are quotable on 53 of 71
   rows. One NCC row is near-critical by value (item 2). None is
   near-critical by value and form at either width. Under the
   superseded v1 rule the counts were 26 tau and 33 alpha at 2
   ms, with 18 both. At 5 ms they were 13 tau and 34 alpha, with
   8 both.
2. Values-only near-critical rows: 1 at 2 ms. It is VIShigher TASK (tau 1.507, alpha 1.695). At 5 ms there are 2: LGv TASK (tau 1.470, alpha 1.794) and VISal TASK (tau 1.549, alpha 1.615). All three
   are TASK windows, all three have tau final p 0.000. Under v2
   all three are quotable on both legs. Only VIShigher TASK
   passes the scaling leg (relation residual 0.069). LGv TASK
   fails it (0.448). VISal TASK fails it (0.208). So the NCC
   headline count by value is 1, not 3.
3. The 6000-candidate cap is hit often on FULL rows. At 2 ms, THAL and VIShigher hit it on both fits. VISp and VISal hit it on the size fit. At 5 ms, 26 of 29 completed non-WHOLE FULL size fits hit 6000. The 3 exceptions are VISpm FULL on all 3 seeds. VISpm tested 1305 ranges, accepted, tau 4.962. At seed 12345 alone, 9 of 10 completed FULL size fits hit 6000. VISpm is the exception there too; VIShigher is pending. A cap hit means no candidate in the ranked 6000 passed the search p bar. The row then reports the best-ranked candidate as rejected with its final p.
4. NCC seed spreads on FULL rows are small: tau spread at most
   0.024 and alpha spread at most 0.117, with one exception.
   VISal FULL 2 ms tau spread is 0.405. Seed 999 accepts tau 2.394 over [11,93] with p 0.186. Seeds 12345 and 777 reject to the cap at tau 2.799 over [29,244]. The greedy
   search can land on a different range when a borderline
   candidate flips on its per-candidate random number stream. THAL FULL
   5 ms seeds 12345 and 999 are identical (tau 1.308, alpha
   1.098, spread 0.000).
5. Quotable pairs sit far from the critical point on the scaling
   line. The closest NCC quotable pair to the line at 2 ms is
   VISl TASK. Its distance is 0.015, position 2.529, tau 2.518,
   alpha 2.872. Version 1 named LGd SPONT here, with distance
   0.060. That was wrong: 0.015 is smaller than 0.060. LGd SPONT
   stays a quotable pair, but it is not the closest. At 5 ms the
   closest is VISl SPONT: distance 0.002, position 3.045, tau
   3.047, alpha 3.490. Distance alone does not mean
   near-critical: position must also sit near 1.5.
6. Two TASK rows moved toward critical values at 5 ms. VIShigher
   TASK NCC tau 1.190 (p 0.000, cap 6000) and alpha 1.400
   (p 0.000, cap 6000), regression 1.240, rr 0.698. THAL TASK
   NCC tau 1.431 (p 0.000, cap 6000) and alpha 2.513 (p 0.238,
   accepted, 3310 ranges), regression 1.165, rr 2.012. VIShigher
   TASK fails the form test on both p values. THAL TASK fails
   the form test on tau p alone.

## 5. Verdict

### 5.1 Q1: does any region move into quotable near-critical range at 2 or 5 ms?

1. Yes by value, no by value and form. Three rows are quotable
   near-critical by value under v2. They are OUR VISp TASK 5 ms
   (tau 1.583, alpha 1.955) and OUR THAL TASK 5 ms (tau 1.547,
   alpha 1.760). The third is NCC VIShigher TASK 2 ms (tau 1.507,
   alpha 1.695). Each row passes the value tests in section 0
   item 5 part A. Zero rows are near-critical by value and form.
   All three fail the form test: each has tau final p 0.000. The
   two OUR rows also have alpha final p 0.000. The NCC row has
   alpha final p 0.248, but its tau p still fails. The 1-ms
   verdict still stands: no 1-ms region is near critical by value
   and form. The smallest 1-ms region tau is 2.325, far above 1.5
   (refit doc section 16 item 1).
2. The values-only count is 5 rows. There are 2 OUR rows: VISp TASK 5 ms and THAL TASK 5 ms. There are 3 NCC rows: VIShigher TASK 2 ms, LGv TASK 5 ms and VISal TASK 5 ms. All five are TASK
   windows, all five have tau final p 0.000, and none is a
   FULL row. Of the five, 3 pass the scaling leg (item 1). The
   other 2 fail it: LGv TASK 5 ms (relation residual 0.448) and
   VISal TASK 5 ms (0.208).
3. The three closest FULL rows by value all fail the alpha-vs-exact-target leg. They fail it, not just the p bar. VISp FULL 5 ms OUR alpha is 1.509 against target 1.709 (minus 11.7 percent). VIShigher FULL 2 ms OUR alpha is 1.521 against target 1.813 (minus 16.1 percent). THAL FULL 5 ms OUR alpha is 1.689 against target 1.969 (minus 14.2 percent). Their tau values sit within 8 percent of 1.5. But the fitted duration ranges are wide. So the exact finite-range alpha targets are 1.71 to 1.97, not 2.0. The fitted alphas fall short of those targets.
4. The same three rows also fail the exponent relation in
   different ways. VISp FULL 5 ms passes it (rr 0.028). VIShigher FULL 2 ms sits just above the bar (0.103). THAL FULL 5 ms fails badly (0.541: implied gamma 1.699 against regression gamma 1.102). Tau and alpha can each look
   near their targets while the pair is mutually inconsistent
   with the measured scaling slope.
5. At 5 ms the pooled rows overshoot below critical. VIShigher FULL OUR tau 1.240 and alpha 1.354 sit 17 and 26 percent below their targets. VIShigher TASK OUR tau 1.191 and alpha 1.299 sit lower still. THAL PASSIVE 5 ms OUR tau 1.050
   and alpha 1.110 sit lower still. THAL PASSIVE 5 ms OUR tau is
   1.0500337. It sits only 0.0000337 above the 1.05 lower bound of
   the OUR optimizer. That bound is the MLE (maximum likelihood
   estimation) floor. The code flags a bound hit only on exact
   equality within 0.000001, so this fit passes as interior. It is
   the closest OUR exponent to the floor in the table. The next
   closest is 0.060 away: the same row's alpha, at 1.110. A
   likelihood still rising at the boundary would give a value like
   this. Wider bins do not move the pooled rows toward critical
   monotonically; they merge avalanches until the distributions
   flatten past the critical values.

### 5.2 Q2: does the duration leg improve?

1. Yes for estimability, no for quotability. Duration fitted-point counts rise from 7 to 80 at 1 ms. That range covers FULL region rows on the five rows that return no fit. At 2 ms, OUR FULL duration fitted points run 928 to 117,963. NCC FULL seed 12345 counts run 44 to 89,325. At 5 ms, OUR counts run 1,205 to 101,175. NCC FULL seed 12345 counts run 18 to 95,394. The rise to thousands holds for OUR only. NCC counts stay small on LP and VISpm. Two of the examples below fall instead of rising. NCC FULL duration fitted points, LGd: 16 at 1 ms, 25,104 at 2 ms, 15,505 at 5 ms. VISp: 18,676 at 1 ms, 2,321 at 2 ms, 85,770 at 5 ms. VISl: 19,785 at 1 ms, 89,325 at 2 ms, 75,188 at 5 ms. VIShigher: 215,235 at 1 ms, 60,071 at 2 ms, pending at 5 ms.
2. Quotable alpha counts on FULL rows rise under v2 but stay small
   in effect. At 1 ms, 6 of 11 FULL rows have quotable alpha under
   v2 at seed 12345 (VISp, VISl, VISal, VIShigher, THAL, VISrl).
   Under the superseded v1 rule the count was 2 of 11 (VISl,
   VISrl). At 2 ms, OUR has 11 quotable FULL alphas at seed 12345
   and NCC has 9. The NCC exceptions are LP (44 fitted points)
   and VISpm (81 fitted points). At 5 ms, OUR has 11 quotable
   FULL alphas at seed 12345 and NCC has 9 of 10 completed. The
   NCC exception is VISpm (18 fitted points). VIShigher is
   pending.
3. The blocker moves from fitted-point count to the p bar and
   to alpha-vs-target error. OUR FULL tau p is 0.000 on 9 of 11 rows at 2 ms. At 5 ms it is 0.000 on 10 of 11. OUR FULL alpha p is 0.000 on 6 of 11 at 2 ms. At 5 ms it is 0.000 on 10 of 11. NCC FULL
   tau p is 0.000 on 4 of 11 at 2 ms and 9 of 11 at 5 ms.
   The corrected full-refit p rejects the fitted power law
   even where the exponent values look close to critical.
   This matches the spec diagnostic (a). The corrected p rejects even known-critical Path A data. So a p of 0.000 on real data does not by itself prove the data are not critical. It proves the fitted power law does not survive this test. OUR p does not predict NCC p. NCC alpha p reaches 0.2 or more on 7 of 10 completed 5 ms FULL rows at seed 12345. OUR alpha p is 0.000 on 10 of 11 such rows. NCC p and OUR p are different quantities: no-refit search p against full-refit Clauset p.
4. No FULL row returns no fit at 2 ms in either pipeline (0 of
   11), and none at 5 ms OUR (0 of 11). At 5 ms NCC the only
   unreturned FULL fit is VIShigher (pending, section 5.5).
   The five 1-ms no-fit rows (LGd, LGv, LP, VISam, VISpm) all
   return fits at both wider widths. By the quotability leg count (tau quotable but alpha not, under v2), the counts are as follows. At 2 ms: OUR 0 rows, NCC 2 rows (LP, VISpm). At 5 ms: OUR 0 rows, NCC 1 row (VISpm). Only VIShigher seed 12345 is truly pending at 5 ms. THAL seed 12345 is complete and rejected.

### 5.3 Q3: WHOLE stays degenerate

1. Yes. WHOLE FULL has 11 avalanches at 2 ms. Mean size is 12,665,686, mean duration 428,952 bins. At 5 ms it has 1 avalanche: the whole 9,443 s session is one avalanche. Mean size is 136,804,064, mean duration 1,887,392 bins. TASK has 11 at
   2 ms and 1 at 5 ms; PASSIVE 1 at both; SPONT 2 at both.
   Every WHOLE row fails the 500-avalanche gate, so no fit
   is reported at any tested bin width.
2. Branching on WHOLE is meaningless here. Beggs is 1.041 at 2 ms and 1.017 at 5 ms. MR is 0.966 and 0.984. They are computed over 11 and 1 avalanches. Do not quote these as evidence of
   criticality.

### 5.4 SPONT and window notes

1. LGd SPONT 2 ms NCC is a quotable pair (tau 1.206, alpha
   1.156, both quotable, p 0.446 and 0.704). Scaling distance is
   0.060, position 1.159. It sits near the scaling line but far
   below the critical point. Under v2 it is no longer the only
   sub-1.5 NCC tau among quotable pairs. THAL PASSIVE 2 ms NCC
   is also a quotable pair (tau 1.304, alpha 4.596, distance
   2.047, position 2.886). VIShigher FULL 2 ms NCC is also a
   quotable pair on all 3 seeds (tau 1.257, alpha 1.537,
   distance 0.142, position 1.367). None of the three sits at the
   critical point, so none is a near-critical pair.
2. LGv SPONT 5 ms NCC (tau 1.076, alpha 1.034) is quotable on
   tau only (alpha p 0.140). Its alpha 1.034 sits below the 1.05
   v2 bound, so it stays not quotable under v2. LGd SPONT 5 ms
   NCC (tau 1.086,
   alpha 3.975) is a quotable pair (distance 1.821, position
   2.494) far from the line. VISal SPONT 5 ms NCC (tau 3.194,
   alpha 3.651) is a quotable pair (distance 0.014, position
   3.184) far above the critical point.
3. VIShigher SPONT 2 ms NCC tau sits at the 1.0 lattice floor
   (alpha 3.126, p 0.248), so it is not quotable. THAL SPONT
   5 ms (35 avalanches) and VIShigher SPONT 5 ms (15
   avalanches) fail the 500-avalanche gate, so no fits are
   reported for them. VIShigher PASSIVE 5 ms (267 avalanches)
   also fails the gate, so no fits are reported for it either.
   The THAL SPONT 5 ms gate-fail row itself
   is still queued (section 5.5).

### 5.5 Pending rows and how to finalize

1. Six items were still running when this report was written
   (2026-11-27 21:09 UTC). Five NCC fits: VIShigher FULL 5 ms
   seeds 12345, 999 and 777; THAL FULL 5 ms seed 777; THAL
   PASSIVE 5 ms seed 12345. One gate-fail row: THAL SPONT 5 ms
   seed 12345 (35 avalanches, no fit by design). All six workers
   are detached on Beast and will finish on their own. The verdict
   in section 5.1 covers the 143 merged rows only. The final merge
   is owed when the watcher fires READY (item 3).
2. Version 1 claimed the pending fits cannot change the verdict.
   That claim is retracted. No proof exists for it. Seed tracking
   covers only 1 of the 5 pending NCC fits. It is THAL FULL 5 ms
   seed 777. Its counterparts 12345 and 999 are identical (tau
   1.308, alpha 1.098). VIShigher FULL 5 ms seeds 999 and 777
   track seed 12345, which is itself pending. THAL PASSIVE 5 ms
   seed 12345 has no seed counterparts at all, since extra seeds
   run on FULL rows only. The VISal FULL 2 ms flip proves a
   pending seed can flip acceptance. Seed 999 accepts tau 2.394.
   Seeds 12345 and 777 reject at 2.799. The spread is 0.405. OUR
   p does not predict NCC p. NCC alpha p reaches 0.2 or more on 7
   of 10 completed 5 ms FULL rows at seed 12345. OUR alpha p is
   0.000 on 10 of 11 such rows. A pending NCC alpha can pass p
   while its OUR twin fails. The VIShigher FULL 5 ms NCC sizes
   fit has run 9 h 53 min without accepting any ranked candidate.
   The search tests candidates in ranked order, so late acceptance
   is unlikely. It is not ruled out. The row will likely report a
   cap-6000 rejection with final p 0.000, like every other pooled
   FULL sizes fit. That is a likelihood, not a fact.
3. To finalize after the workers finish, re-run the merge on
   Beast with the same prefixes. Then re-fetch the CSV:

   ```
   cd /home/reza/zfs-1tb/connectome-allen && python3 /home/reza/zfs-1tb/connectome-neurotycho/allen_merge_binwidth.py --prefixes bw_w1 bw_w2 bw_w3 bw_w3b bw_w3c bw_w3d bw_w3e bw_w4 bw_w5 bw_w6 bw_w7 bw_w7b bw_w7c bw_w7d9 bw_w7d7 bw_w7e bw_w7f bw_w7g bw_w8 bw_pilot --out allen_binwidth_results.csv
   ```
   The merge dedupes and reports CONFLICT on any differing
   value. The finished table has 144 keys.
4. Do not kill the running workers. Their mains are w7 (VIShigher
   FULL 12345), w7d9 (999), w7d7 (777), w7e (THAL FULL 777) and
   w7g (THAL PASSIVE, then SPONT). Kill children before mains
   only if a worker must be stopped, as learned from the pilot
   incident (section 6 item 4).

## 6. Verification log

1. Frozen estimator check. `our_pipeline_FROZEN_f176303cc07c7a2a.py`
   md5 `a00afadd5d32498fa263b09195411796` and `ncc_matlab.py` md5
   `a478abd0af4851a1171f6d6684fc57ca` verified at import by every fit
   worker (md5s match on VM and Beast). The frozen copy differs from
   `scripts/our_pipeline.py` only in Stage 1 preprocessing docstrings;
   Stages 2 to 6 are identical (diff checked 2026-11-27).
2. Extraction cross-checks. Vectorized extraction equals NCC
   `avprops` exactly (sizes, durations, shapes) on VISp FULL at
   2 ms (841,398 avalanches) and at 5 ms (132,576 avalanches).
3. Vectorized OUR helpers. `allen_binwidth_verify.py` passes 13 of
   13 synthetic checks on the VM. The checks cover branching,
   mean-size CI, regression slope, profile matrix, collapse gamma,
   error and curvature. Each result matches the frozen module
   exactly or within tolerance, including all standard errors. On
   the real 2-ms VISp FULL row on Beast, the regression slope is
   identical (1.237840). Collapse on a 200k-avalanche subsample is
   identical (gamma 1.2400, error 0.001379). Frozen collapse took
   75.6 s, vectorized 1.4 s.
4. Pilot row. VISp FULL 2 ms seed 12345 OUR fit finished and wrote
   `bw_pilot_our.csv` (values in section 3). Its NCC fit was interrupted once by a VM runtime restart. The restart killed the SSH session and the driver. Orphaned NCC pool workers (PIDs 539378 and 539379, parent dead) were killed by hand 2026-11-27 09:27 UTC. The OUR row survived because each row is flushed on write. The
   NCC pilot was relaunched detached with nohup and finished
   09:43:45 UTC. All batch workers run detached with nohup from
   the start.
5. Batch launch. 8 workers (`bw_w1` to `bw_w8`), 18 rows each,
   launched 2026-11-27 about 09:40 UTC. Load was 11.3 on 12 cores
   at launch (plus 4 thesis RPC jobs and the pilot). Phase-1 NCC rows took 4 to 31 min each: VISp FULL 1,838 s, VISl FULL 1,075 s, VISl TASK 267 s. So the batch was first expected to take several hours. The pooled 5-ms NCC rows took far longer
   (item 7), so the batch ran about 11 hours to 143 of 144 keys.
6. Helpers. 4 helper shards launched about 11:00 UTC. They are
   `bw_w3b` THAL 2 ms, `bw_w3c` LP 2 ms, `bw_w7b` THAL 5 ms and
   `bw_w7c` LP 5 ms. They parallelize the pooled rows. 5 seed
   helpers launched about 12:30 UTC. They are `bw_w7d9`
   VIShigher 5 ms seed 999, `bw_w7d7` seed 777 and `bw_w7e` THAL
   5 ms seeds 999/777. The other two are `bw_w3d` VIShigher 2 ms
   seeds and `bw_w3e` THAL 2 ms seeds. They ran because the pooled
   FULL seed rows sat serially behind invocation 1. 2 window
   helpers launched about 16:05 UTC. They are `bw_w7f` VIShigher
   5 ms TASK/PASSIVE/SPONT and `bw_w7g` THAL 5 ms
   TASK/PASSIVE/SPONT. They ran because the TASK rows do not
   depend on the FULL fit finishing. All helpers use new prefixes;
   the merge dedupes on (region, window, bin_ms, seed). No worker
   was ever killed with pkill.
7. Long pole. The NCC greedy search on pooled 5-ms rows is the cost driver. THAL FULL 5 ms sizes took 5 h 44 min (6000 candidates, no acceptance). VIShigher TASK 5 ms sizes took 3 h 01 min. VIShigher FULL 5 ms sizes passed 9 h 53 min without returning at report time. Cost grows with fitted-range
   width (max size 1,442,391 on VIShigher FULL 5 ms). Beast load
   peaked near 29 on 12 cores (thesis RPC round-21 workers shared
   the machine) and eased to about 12 by 17:00 UTC. Pool workers
   accumulate CPU steadily throughout, so the fits progress, they
   do not hang. A py-spy attach was refused (needs sudo); no
   escalation was attempted.
8. Merge check. The final merge ran on Beast with all 20 prefixes
   and wrote 143 rows with zero CONFLICT lines. The pilot/w1
   duplicate row (VISp FULL 2 ms seed 12345) has identical values
   in both files, which confirms determinism. The merged CSV md5
   matches on VM and Beast (section 7).
9. Runtime restarts. The VM runtime restarted 4 times during
   monitoring (about 13:00, 15:00, 16:30 and 20:35 UTC). Each
   restart killed only the monitoring shell; no Beast worker was
   touched (all detached with nohup). One restart wiped /tmp scratch (draft sections and an interim analysis text). The final analysis was regenerated from the merged CSV and saved in the workspace. No fit data was lost: every row is flushed
   to its partial CSV on write.
10. Determinism checks. OUR point estimates are identical across
    seeds on every completed FULL row (spread 0.000). THAL FULL
    5 ms NCC seeds 12345 and 999 are identical (tau 1.308, alpha
    1.098). The one exception is VISal FULL 2 ms NCC tau (seed
    999 accepts 2.394, seeds 12345/777 reject at 2.799); see
    section 4.3 item 4.
11. Scope check. No worker opened, copied or quoted pre-gate
    real-monkey files, stage-2b files or round-3 diagnosis files.
    `scripts/our_pipeline.py` and `scripts/ncc_matlab.py` were
    not edited. `allen_our_results.csv` and `ALLEN_OUR_REFIT_R1.md`
    (the parallel 1-ms refit worker's files) were not touched.
    All writes went to this arm's own files only.
12. Version 2 recomputation. All v2 quotability counts in this
    report were recomputed from raw CSV columns with an
    independent script. The script did not use the v1 flag
    columns. It also recomputed the headline rows, the cap
    counts, the duration ranges, the seed spreads, the scaling
    passes and the floor distances. The CSV is unchanged (md5
    `666357e125a78e95716e95a37acc0934`).

## 7. Files

1. Beast `/home/reza/zfs-1tb/connectome-allen/rasters_2ms/` and
   `rasters_5ms/`: per region x window raster npz plus avalanche
   npz (same tag scheme as the 1-ms `rasters/`). 96 files each;
   `rasters_2ms/` 712 MB, `rasters_5ms/` 580 MB.
2. Beast `/home/reza/zfs-1tb/connectome-allen/`:
   `manifest_binwidth_2ms.json`, `manifest_binwidth_5ms.json`,
   `allen_binwidth_results.csv` (143 rows, md5
   `666357e125a78e95716e95a37acc0934`), `allen_binwidth_results_interim.csv`
   (earlier merge, superseded), fit logs `allen_binwidth_*.log`,
   partial CSVs `bw_w*_our.csv` and `bw_w*_ncc.csv`.
3. VM `~/workspace/connectome-neurotycho/` (mirrored, md5-verified).
   Files are `ALLEN_BINWIDTH_R1.md` (this file, version 2) and
   `ALLEN_BINWIDTH_R1_v1.md` (version 1, preserved). The review and
   the response are `HOSTILE_REVIEW_ALLEN_BINWIDTH_R1.md` and
   `REVIEW_RESPONSE_ALLEN_BINWIDTH_R1.md`. The table is
   `allen_binwidth_results.csv` (md5
   `666357e125a78e95716e95a37acc0934`). The analysis text is
   `allen_binwidth_FINAL_ANALYSIS.txt` (regenerated from the CSV by
   `allen_binwidth_analysis.py`, 129 lines). Scripts are
   `allen_extract_rasters_binwidth.py`, `allen_run_binwidth.py`,
   `allen_merge_binwidth.py`, `allen_binwidth_verify.py` and
   `allen_binwidth_analysis.py`. Launch scripts are
   `allen_launch_binwidth.sh`, `allen_launch_binwidth_helpers.sh`,
   `allen_launch_binwidth_seeds.sh` and
   `allen_launch_binwidth_windows.sh`. The watcher is
   `bw_watch_final_v2.sh`. It polls Beast every 30 min until 144
   OUR keys and all 5 pending NCC keys are present. It logs to
   `bw_final_watch_v2.log`.
4. VM keeps only the tables, the report and the scripts. The new
   rasters live on Beast only. Report, version 1, response doc and
   CSV are also mirrored to Beast
   `/home/reza/zfs-1tb/connectome-neurotycho/`.
