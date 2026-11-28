# Step 2 threshold sweep on the real monkey data (Worker 2)

Date: 2026-11-28. Worker: 2 (threshold sweep on the real monkey data).
Program: Monkey Criticality or Bust, step 2.
Question: does the best step 1 detector move the real monkey data toward
criticality, against the Varley 4.0 baseline?

Terms used here. Tau is the avalanche size exponent. Alpha is the
avalanche duration exponent. MR is the one-step branching ratio estimate
(Wilting-Priesemann slope). Mean size is the mean avalanche size in
events. ECoG is electrocorticography (brain surface recording). ICA is
independent component analysis. SD is standard deviation. FPN is the
frontoparietal network. FTN is the frontotemporal network. PCC is the
posterior cingulate cortex, excluded from both subnetworks.

## 1. Answer

1. No. No method moves the monkey data toward criticality.
2. Whole128 awake tau stays 2.41 to 2.89 across methods (critical target
   about 1.5). Whole128 awake MR stays 0.41 to 0.51 (critical target 1.0).
3. Whole128 awake mean size stays 1.84 to 2.70 (sim critical truth about
   65). The step 1 gate pass does not transfer to the real data.
4. The matched filter at 3.0 SD leaves awake alpha almost unchanged
   (2.80 against baseline 2.87) and awake tau almost unchanged (2.52
   against baseline 2.41). Its sim alpha gain is gone on real data.
5. Varley at 2.5 SD moves awake tau and alpha AWAY from criticality
   (tau 2.89, alpha 3.74) while it raises MR and mean size. More events
   do not mean closer to criticality here.
6. No condition separates under any method. Awake, anesthetized, and
   recovery keep the same ordering in every method.
7. FPN stays furthest from criticality under every method (tau 3.19 to
   3.45, MR 0.13 to 0.25, all 20 scans).

## 2. Whole128 means per method

Means over scans, with SD in brackets. Gamma collapse n is the count of
cells where the collapse was estimable. Critical targets: tau about 1.5,
MR 1.0, mean size large (sim critical truth about 65).

All 20 scans:

| Method | Tau | Alpha | MR | Mean size | Collapse gamma (n) | Exponent-relation residual (n) | Events/scan |
|---|---|---|---|---|---|---|---|
| Varley 4.0 (baseline) | 2.422 (0.248) | 2.951 (0.489) | 0.416 (0.103) | 2.047 (0.419) | 1.489 (16) | 0.042 (16) | 18,697 (8,361) |
| Varley 2.5 | 2.660 (0.609) | 3.655 (0.442) | 0.533 (0.071) | 2.923 (0.739) | 1.438 (20) | 0.023 (20) | 208,224 (67,248) |
| Matched filter 3.0 SD | 2.458 (0.273) | 2.784 (0.316) | 0.424 (0.100) | 2.004 (0.475) | 1.467 (18) | 0.028 (18) | 25,024 (8,454) |
| Matched filter 4.0 SD | 2.407 (0.208) | 2.753 (0.248) | 0.393 (0.113) | 1.868 (0.352) | 1.500 (12) | 0.036 (12) | 5,452 (2,603) |

Awake only (8 scans: awake open plus awake closed, 4 days):

| Method | Tau | Alpha | MR | Mean size | Collapse gamma (n) | Exponent-relation residual (n) | Events/scan |
|---|---|---|---|---|---|---|---|
| Varley 4.0 (baseline) | 2.411 (0.215) | 2.868 (0.398) | 0.420 (0.081) | 2.025 (0.311) | 1.496 (7) | 0.044 (7) | 22,116 (6,563) |
| Varley 2.5 | 2.888 (0.673) | 3.738 (0.424) | 0.514 (0.043) | 2.699 (0.235) | 1.413 (8) | 0.020 (8) | 223,046 (30,105) |
| Matched filter 3.0 SD | 2.516 (0.213) | 2.800 (0.141) | 0.409 (0.079) | 1.841 (0.226) | 1.475 (8) | 0.032 (8) | 24,089 (4,571) |
| Matched filter 4.0 SD | 2.473 (0.237) | 2.839 (0.276) | 0.411 (0.101) | 1.870 (0.328) | 1.484 (5) | 0.037 (5) | 5,348 (2,071) |

Notes on the tables.

1. The exponent-relation residual is the relative difference between
   the regression gamma and the collapse gamma (scaling_rel_diff from
   fit_row_ours). All methods sit at 0.02 to 0.04, so the residual does
   not separate methods either.
2. Collapse gamma is near 1.4 to 1.5 for every method, but the n differs.
   The collapse is often not estimable, most of all on FPN (section 3).
3. The full means table (all subnetworks, both scopes, with SD, min, max,
   and n per metric) is means_by_method.csv.

## 3. Subnetwork means (all 20 scans)

| Subnetwork | Method | Tau | Alpha | MR | Mean size | Collapse gamma (n) | Events/scan |
|---|---|---|---|---|---|---|---|
| FPN-noPCC | Varley 4.0 (baseline) | 3.186 | 3.443 | 0.161 | 1.288 | not estimable (0) | 5,041 |
| FPN-noPCC | Varley 2.5 | 3.451 | 3.071 | 0.249 | 1.541 | 1.178 (17) | 56,080 |
| FPN-noPCC | Matched filter 3.0 SD | 3.452 | 3.543 | 0.151 | 1.266 | not estimable (0) | 6,753 |
| FPN-noPCC | Matched filter 4.0 SD | 3.380 | 3.695 | 0.126 | 1.203 | not estimable (0) | 1,433 |
| FTN-noPCC | Varley 4.0 (baseline) | 2.504 | 2.905 | 0.307 | 1.762 | 1.283 (6) | 4,629 |
| FTN-noPCC | Varley 2.5 | 2.540 | 2.865 | 0.362 | 1.970 | 1.320 (20) | 53,006 |
| FTN-noPCC | Matched filter 3.0 SD | 2.522 | 2.903 | 0.302 | 1.669 | 1.367 (11) | 6,120 |
| FTN-noPCC | Matched filter 4.0 SD | 2.382 | 2.759 | 0.311 | 1.678 | not estimable (0) | 1,338 |

Awake only, FPN: baseline tau 3.361, MR 0.157; Varley 2.5 tau 3.950,
MR 0.233; matched filter 3.0 SD tau 3.602, MR 0.140; matched filter
4.0 SD tau 3.425, MR 0.128. Awake only, FTN: baseline tau 2.506,
MR 0.310; Varley 2.5 tau 2.401, MR 0.353; matched filter 3.0 SD tau
2.558, MR 0.307; matched filter 4.0 SD tau 2.330, MR 0.332.

1. FPN tau is about 3.2 to 3.5 under every method, and FPN MR is 0.13
   to 0.25. The subnetwork gap (FPN steepest, lowest MR) survives all
   three new detectors unchanged.
2. The collapse gamma is not estimable on FPN for baseline and both
   matched filter methods (0 of 20 cells each). Only Varley 2.5 yields
   it (17 of 20), because its raster is dense enough. A missing collapse
   is a property of the fit, not proof of anything about criticality.

## 4. Event counts per method

Whole128 events per scan, mean over 20 scans, with ratio to baseline:

1. Varley 4.0 (baseline): 18,697 events per scan (1.00x).
2. Varley 2.5: 208,224 events per scan (11.14x baseline).
3. Matched filter 3.0 SD: 25,024 events per scan (1.34x baseline).
4. Matched filter 4.0 SD: 5,452 events per scan (0.29x baseline).

Whole128 events per scan by condition (mean over 4 days):

| Condition | Varley 4.0 | Varley 2.5 | Matched filter 3.0 SD | Matched filter 4.0 SD |
|---|---|---|---|---|
| awake open | 23,700 | 229,732 | 25,196 | 5,612 |
| awake closed | 20,532 | 216,359 | 22,982 | 5,084 |
| anesthetized | 10,093 | 114,160 | 19,196 | 4,664 |
| recovery closed | 18,488 | 217,738 | 28,870 | 6,439 |
| recovery open | 20,674 | 263,131 | 28,878 | 5,462 |

Flags on the counts.

1. The matched filter recall concern from step 1 stands, but it cuts
   both ways on real data. On sims the matched filter at 3.0 SD had
   recall 0.48, so it missed more than half the true spikes. On monkey
   it still finds MORE events than baseline Varley 4.0 (1.34x).
2. Recall cannot be measured on real data because there is no ground
   truth. Event counts alone cannot say which detector is closer to the
   true spikes. Both facts above must be held at once.
3. The matched filter at 4.0 SD goes nearly silent on quiet scans. Its
   fewest whole128 scan is 20120802PF anesthetized: 279 events, 221
   avalanches, mean size 1.26. Its next fewest is 20120730PF
   anesthetized: 341 events. Eight of its nine missing cells are
   avalanches below 500 (section 6).
4. Varley 2.5 is saturated, not sensitive. It finds 72,443 to 336,144
   events per whole128 scan. Its mean avalanche duration is 1.79 ms
   (range 1.54 to 2.30) against 1.47 ms for the matched filter 3.0 SD,
   and its mean max avalanche size is 304 events against 69 for the
   matched filter 3.0 SD and 44 for the matched filter 4.0 SD. A
   threshold that low turns most bins into events.

## 5. Three findings that need care

1. Varley 2.5 anesthetized is the only place tau gets near 1.5 to 2.0.
   Whole128 anesthetized tau is 1.92 (20120719KT), 1.87 (20120813KT),
   2.32 (20120730PF), and 2.37 (20120802PF). MR there is 0.46 to 0.70
   and mean size is 2.16 to 5.03. This is not a criticality signal
   (judgment). Alpha stays 2.76 to 4.01 there, MR stays below 0.70, the
   low tau appears in only two of four days, it appears only under
   anesthesia and never in awake data, and it comes from the saturated
   2.5 SD raster of finding 4 in section 4.
2. Alpha error against the exact finite-range target is about plus 92
   to plus 103 percent for EVERY method on whole128 (baseline plus
   99.8 percent, Varley 2.5 plus 103.3 percent, matched filter 3.0 SD
   plus 91.8 percent, matched filter 4.0 SD plus 96.0 percent). The
   exact target is computed over each cell's own fit range. On the
   20120813KT awake open baseline cell (alpha xmin 1, xmax 14) it is
   1.385, while measured alpha is 2.85. Across cells the target stays
   far below the measured alpha of 2.8 to 3.7. This number is set by
   the fit range, not by the method,
   so it cannot separate methods on real data. Raw alpha is the number
   to compare across methods.
3. The fit range itself moves under Varley 2.5. Whole128 tau xmin is 2
   to 37 and alpha xmin is 5 to 13 for Varley 2.5. Baseline tau xmin is
   1 in 14 of 20 scans and alpha xmin is 1 in 16 of 20. Matched filter
   3.0 SD tau xmin is 1 or 2 in all 20 scans and alpha xmin is 1 or 2
   in all 20. Worker 1B showed one xmin flip can move alpha error by
   45 points on sims, so the Varley 2.5 alpha and tau values carry this
   range instability with them.

## 6. Missing cells

13 of 240 rows are missing exponents (tau, alpha, gamma blank; MR and
mean size still reported). The missing rule is the same as
run_avalanche_fits.py: fewer than 500 avalanches, or a fit that is not
estimable.

1. Matched filter 4.0 SD: 8 cells with fewer than 500 avalanches (whole
   128 anesthetized on 20120730PF and 20120802PF; FPN and FTN
   anesthetized on both days; FTN awake closed on 20120802PF with 498;
   FTN awake open on 20120813KT with 367).
2. Matched filter 3.0 SD: 1 cell, 20120802PF anesthetized FTN-noPCC
   (size or duration fit not estimable, duration xmax 3 too small for
   the xmin grid).
3. Varley 4.0 baseline: 4 cells, all already missing in the source
   files (anesthetized FPN and FTN on 20120730PF and 20120802PF, fewer
   than 500 avalanches). These were copied as missing, not re-decided.

## 7. Method, assumptions, provenance, QA

1. Filter and cleaning reuse run_mr_percondition.py exactly. Each day
   zip is loaded, the SESSION is MNE filtered (real MNE 1.13.2, 1 to
   120 Hz plus 50 to 250 Hz notches, per-channel z-score), the segment
   is cut after filtering, and the saved per-condition ICA fit is
   loaded and applied with the saved per-condition removals. ICA was
   not re-run. No matched pursuit and no peak splitting were used.
2. The matched filter template is the SIM pulse exactly: Gaussian,
   sigma 4 ms, amplitude 6.0, half-width 12 ms, template norm 15.98.
   It was NOT tuned to the monkey data. This is an assumption, stated
   plainly: the monkey pulse shape is unknown, and the template may
   not match it.
3. The empirical SD is computed per scan from the monkey matched
   filter output, per channel. Across 20 scans the median per-channel
   SD has median 53.59 and range 32.76 to 96.61. Lowest is 20120719KT
   recovery closed (32.76). Highest is 20120730PF anesthetized
   (96.61). The same nominal 3.0 SD is therefore a different absolute
   threshold on each scan, and the SD itself is signal-contaminated
   (the same caveat worker 1B noted on sims: the threshold rises with
   event rate).
4. Varley 2.5 uses pipeline.coherence_raster directly (threshold 2.5,
   R 0.75), the literal Varley per-pulse coherence raster.
5. The fit is our_pipeline.fit_row_ours with seed 0, the same as
   everywhere. MR is the one-step MR from pipeline.branching_estimates
   (br_mr). The branching parameter sigma (Beggs and Plenz 2003) is
   br_beggs. Subnetworks are subsets of the same whole128 raster.
6. Baseline rows are COPIED, not recomputed. They come from
   mr_percondition/mr_results.csv (MR, branching parameter sigma,
   events, removals) plus avalanche_fits.csv (tau, alpha, xmin, p,
   avalanches, mean size) plus avalanche_fits_detail.json
   (gamma_collapse_op, collapse_error_op, scaling_rel_diff,
   scaling_pass, SEs, xmax). The gamma collapse in the merged CSV is
   the fit_row_ours definition for all four methods. The
   avalanche_fits.csv gamma_collapse column is a different definition
   (shape collapse over all durations) and is NOT used here. Duration
   stats and mean-size CIs are blank for baseline rows because the
   source files do not hold them.
7. Tau exact and alpha exact for baseline rows were recomputed from the
   RECORDED xmin and xmax with the same closed-form exact-target
   functions fit_row_ours uses (our_pipeline exact_tau_target and
   exact_alpha_target). No baseline raster was refit and no baseline
   fit was re-run for this.
8. QA checks run before the full run. On the 20120813KT awake open
   scan, max_raster at 4.0 SD equals the saved baseline raster exactly
   (14,190 events). Coherence_raster at 2.5 SD equals max_raster at
   2.5 SD exactly (180,322 events, 24 s). The matched filter 3.0 SD
   whole128 cell from the smoke test reproduces exactly in the full
   run (tau 2.851033323667723, alpha 2.926045788903621, MR
   0.31658926249303365, mean size 1.5976653003029764, 17,929 events).
9. Full run: 4 workers (one per day), 1,317 s wall. A one-day solo
   validation run (20120813KT, 604 s) ran first and matched the smoke
   values exactly. All headline numbers in this report were computed
   from threshold_sweep.csv by analyze_step2.py, never hand-typed.

## 8. Files

All paths are under /home/reza/zfs-1tb/connectome-neurotycho/
monkey_bust/step2_monkey/ on Beast.

1. threshold_sweep.csv: 240 rows (180 new plus 60 baseline).
2. threshold_sweep_new.csv: the 180 new rows alone.
3. means_by_method.csv: means table per method, whole128 plus FPN
   plus FTN, all 20 scans and awake 8, with SD, min, max, n.
4. mf_sd_per_scan.csv: matched filter empirical SD per scan (median,
   p10, p90, min, max, threshold values, removals).
5. threshold_sweep_details.json: provenance plus per-cell fit details.
6. rasters/: 60 detected rasters (.npy, int8, 128 by T), 5.9 GB.
7. fig_tau_vs_method.png, fig_mr_vs_method.png,
   fig_meansize_vs_method.png: box plus day dots per subnetwork.
8. run_step2_monkey.py: the runner. analyze_step2.py: means, tables,
   plots. smoke_step2.py: the one-scan smoke test. report_numbers.py
   and report_sds.py: report number checks.
9. run.log, run_day0813.log, smoke.log, analyze.log: run logs.
