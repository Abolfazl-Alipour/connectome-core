# Avalanche fits, real monkey ECoG, per-condition cleaned rasters

Date: 2026-11-28. Measurement and plotting only. No criticality verdict
about the brain is stated here, and tau is not compared to 1.5 as a
pass/fail bar: subsampled data is judged against the matched-simulation
control, not against 1.5.

## Inputs

1. Rasters: `mr_percondition/rasters/*_percond_thr4.0.npy`, 20 files
   (4 days x 5 conditions), binary 0/1 arrays of shape (128, n_bins),
   1 ms bins, threshold 4 SD, per-condition ICA cleaning.
2. Subnetworks: `scripts/run_mr_percondition.py` `load_groups()`, the same
   lists as the MR run. whole128 is all 128 channels. FPN-noPCC and
   FTN-noPCC are the 34 channels each from
   `outputs/alternative_sets/ALT-B_FPN-noPCC.csv` and
   `outputs/alternative_sets/ALT-B_FTN-noPCC.csv` (CSV numbers are
   1-indexed, converted to 0-indexed).
3. Cross-check: `n_events`, `duration_s`, and `mean_size` computed here
   match `mr_percondition/mr_results.csv` for all 60 cells (no warnings).

## Methods (repo pipeline, simplified)

1. Avalanches are consecutive non-empty 1 ms bins
   (`scripts/pipeline.py` `extract_avalanches`).
2. tau (sizes) and alpha (durations) are fixed-range MLE fits
   (`scripts/our_pipeline.py` `fit_row_ours` / `fit_powerlaw_ours`):
   xmin searched 1 to 40, xmax fixed at the observed max, xmin picked by
   smallest KS distance, p from 500 fully refit synthetic datasets
   (Clauset). The p value is diagnostic only, never a gate.
3. Regression slope is `gamma_regression`, primary (3,10) window:
   counts-weighted log-log regression of mean size vs duration, using
   durations of at least 3 ms with at least 10 avalanches each.
4. Predicted slope is gamma_implied = (alpha - 1) / (tau - 1), from the
   fitted exponents in `fit_row_ours`.
5. Collapse gamma and collapse error are `scripts/pipeline.py`
   `shape_collapse_gamma`, grid 0.5 to 3.0 step 0.05, called on ALL
   durations with at least 10 avalanches. Note on this choice: the
   function minimises the RAW mean cross-duration variance of rescaled
   profiles, not a scale-free error. Restricted to durations of at least
   3 ms, the error shrinks mechanically as gamma grows (long profiles
   are divided by T^(gamma - 1)), and gamma pegs at the 3.0 grid edge
   (34 of 60 cells peg when restricted this way). The T = 1 profile is
   scale-anchored (divided by 1^(gamma - 1) = 1), so the all-durations
   call the function was written for has a genuine interior minimum.
   Cross-check: `our_pipeline.gamma_collapse` (normalised error,
   durations of at least 3 ms) is in `avalanche_fits_detail.json`.
6. Missing rule: a cell is missing/insufficient exactly when
   `fit_row_ours` flags `exponent_not_estimable` (fewer than 500
   avalanches, or fewer than 100 avalanches inside the fitted range, or
   a fit not estimable). For missing cells no fit number is forced:
   tau, alpha, p values, xmin values, regression slope, predicted
   slope, collapse gamma, and collapse error are blank in the CSV.
   `n_avalanches`, `mean_size`, `n_events`, `n_channels`, and
   `duration_s` are still reported.
7. Seed 0 throughout. Runner: `scripts/run_avalanche_fits.py`.
   Plotting: `scripts/plot_avalanche_fits.py`. Plot cache (sizes,
   durations, mean profiles per duration, fit parameters per cell):
   `mr_percondition/avalanche_plot_cache.pkl`.

## Fit table: condition x subnetwork (range across days)

Ranges are min to max across the fitted days; n is fitted days of 4.
`reg` shows the number of days with a regression slope in brackets.
`n_av` is the total avalanche count across the 4 days. Collapse error
is the raw `shape_collapse_gamma` error (see the caveat in section
"Reading the collapse error").

| condition | subnetwork | n | tau | alpha | gamma_collapse | collapse_error | regression_slope | predicted_slope | n_av |
|---|---|---|---|---|---|---|---|---|---|
| awake_open | whole128 | 4 | 2.21-2.80 | 2.58-3.81 | 1.30-1.50 | 0.006-0.025 | 1.19-1.50 (4) | 1.01-2.21 | 46,617 |
| awake_open | FPN-noPCC | 4 | 3.06-3.70 | 3.19-3.60 | 1.05-1.20 | 0.002-0.003 | 1.20-1.25 (2) | 0.86-1.26 | 19,489 |
| awake_open | FTN-noPCC | 4 | 2.16-3.55 | 2.56-3.21 | 1.10-1.40 | 0.003-0.022 | 1.16-1.19 (2) | 0.86-1.34 | 12,947 |
| awake_closed | whole128 | 4 | 2.21-2.65 | 2.57-2.88 | 1.40-1.50 | 0.014-0.024 | 1.33-1.51 (4) | 1.14-1.29 | 39,739 |
| awake_closed | FPN-noPCC | 4 | 3.00-3.71 | 3.48-4.21 | 1.10-1.15 | 0.001-0.005 | - (0) | 0.98-1.60 | 16,782 |
| awake_closed | FTN-noPCC | 4 | 2.11-2.73 | 2.50-3.80 | 1.30-1.40 | 0.003-0.013 | 0.99-1.20 (3) | 1.24-2.20 | 11,619 |
| anesthetized | whole128 | 4 | 2.08-2.88 | 2.33-3.29 | 1.25-1.50 | 0.0002-0.025 | 1.47-1.51 (2) | 1.19-1.24 | 14,921 |
| anesthetized | FPN-noPCC | 2 | 2.65-3.32 | 3.07-3.14 | 1.15-1.15 | 0.001-0.002 | - (0) | 0.92-1.26 | 7,623 |
| anesthetized | FTN-noPCC | 2 | 1.99-1.99 | 2.31-2.33 | 1.30-1.35 | 0.011-0.016 | 1.13-1.21 (2) | 1.32-1.34 | 4,284 |
| recovery_closed | whole128 | 4 | 2.20-2.37 | 2.57-3.70 | 1.35-1.50 | 0.012-0.023 | 1.35-1.51 (4) | 1.28-1.97 | 35,183 |
| recovery_closed | FPN-noPCC | 4 | 2.73-3.24 | 3.20-3.75 | 1.10-1.20 | 0.001-0.004 | - (0) | 1.19-1.27 | 15,064 |
| recovery_closed | FTN-noPCC | 4 | 2.18-3.47 | 2.53-4.18 | 1.30-1.35 | 0.004-0.009 | 1.12-1.41 (3) | 1.29-1.33 | 10,111 |
| recovery_open | whole128 | 4 | 2.33-2.78 | 2.74-4.04 | 1.40-1.45 | 0.006-0.014 | 1.29-1.48 (4) | 1.28-2.15 | 41,736 |
| recovery_open | FPN-noPCC | 4 | 2.50-4.12 | 2.97-3.64 | 1.10-1.15 | 0.0003-0.002 | 1.04-1.06 (2) | 0.85-1.31 | 18,470 |
| recovery_open | FTN-noPCC | 4 | 2.19-2.91 | 2.65-3.73 | 1.25-1.35 | 0.005-0.013 | 1.29-1.36 (3) | 0.98-1.43 | 11,569 |

Ranges by subnetwork (all fitted days pooled):

| subnetwork | tau | alpha | gamma_collapse | collapse_error | regression_slope | predicted_slope |
|---|---|---|---|---|---|---|
| whole128 (20 days) | 2.08-2.88 | 2.33-4.04 | 1.25-1.50 | 0.0002-0.025 | 1.19-1.51 (18 days) | 1.01-2.21 |
| FPN-noPCC (18 days) | 2.50-4.12 | 2.97-4.21 | 1.05-1.20 | 0.0003-0.005 | 1.04-1.25 (4 days) | 0.85-1.60 |
| FTN-noPCC (18 days) | 1.99-3.55 | 2.31-4.18 | 1.10-1.40 | 0.003-0.022 | 0.99-1.41 (13 days) | 0.86-2.20 |

Per-day values, standard errors, fitted counts, and the collapse
cross-check are in `avalanche_fits.csv` and
`avalanche_fits_detail.json`. Fit ranges: xmin_tau is 1 to 3 in most
cells (one whole128 cell has 7); xmin_alpha is 1 to 5. Avalanches
inside the fitted range (n_fit): sizes 201 to 13,916, durations 127
to 13,176. Bootstrap standard errors: tau 0.015 to 0.256, alpha 0.019
to 0.295. Observed maxima: sizes 6 to 174 (whole128 10 to 174, FPN
6 to 25, FTN 11 to 37); durations 5 to 45 ms (whole128 5 to 45, FPN
5 to 10, FTN 7 to 17). Mean avalanche size: whole128 1.34 to 2.95,
FPN-noPCC 1.14 to 1.47, FTN-noPCC 1.12 to 2.36.

## Missing / insufficient cells (4 of 60)

| day | session | condition | subnetwork | n_events | n_avalanches | reason |
|---|---|---|---|---|---|---|
| 20120730PF | Session2 | anesthetized | FPN-noPCC | 420 | 350 | n_avalanches = 350 < 500 |
| 20120730PF | Session2 | anesthetized | FTN-noPCC | 164 | 128 | n_avalanches = 128 < 500 |
| 20120802PF | Session2 | anesthetized | FPN-noPCC | 308 | 271 | n_avalanches = 271 < 500 |
| 20120802PF | Session2 | anesthetized | FTN-noPCC | 154 | 137 | n_avalanches = 137 < 500 |

All four are the sparse anesthetized PF cells. The sparseness is in
the raw data, not the cleaning: PF anesthetized scans have 1,296 and
989 raw events against 18,062 and 18,953 on the KT days (see
`MR_PERCONDITION.md`). The two whole128 anesthetized PF cells are
fitted (881 and 598 avalanches), but they rest on only 3 durations
with at least 10 avalanches each (durations 1, 2, 3 ms); see the
collapse caveat below.

## Regression slope is often not estimable (21 of 56 fitted cells)

The (3,10) regression needs at least 3 durations of at least 3 ms
with at least 10 avalanches each. In the 34-channel subnetworks most
avalanches last 1 to 2 ms, so that bar is often missed. Counts with a
regression slope: whole128 18 of 20, FPN-noPCC 4 of 18, FTN-noPCC 13
of 18. Cells without one: FPN-noPCC awake_closed on all 4 days,
awake_open on 0802PF and 0813KT, anesthetized on 0719KT and 0813KT,
recovery_closed on all 4 days, recovery_open on 0719KT and 0730PF;
FTN-noPCC recovery_closed 0719KT, recovery_open 0719KT, awake_closed
0802PF, awake_open 0802PF and 0813KT; whole128 anesthetized 0730PF
and 0802PF. The predicted slope exists for all 56 fitted cells, so
any regression-vs-predicted comparison is thin in FPN-noPCC in
particular (4 days only).

## Plain reading

1. Size distributions. The CCDFs bend downward at the largest sizes
   in most panels: the empirical curve falls below the fitted power-law
   line at the tail. The fitted tau values are 2.08 to 2.88 (whole128),
   2.50 to 4.12 (FPN-noPCC), and 1.99 to 3.55 (FTN-noPCC). The fitted
   range starts low (xmin 1 to 3 in most cells) and covers most
   avalanches (n_fit 201 to 13,916), so the bend is inside the fitted
   range, not beyond it. The Clauset p values are low in much of the
   table (37 of 56 size fits and 47 of 56 duration fits have p below
   0.2); p is reported as a diagnostic only and is not used to accept
   or reject any cell.
2. Duration distributions. Alpha values are 2.33 to 4.04 (whole128),
   2.97 to 4.21 (FPN-noPCC), and 2.31 to 4.18 (FTN-noPCC). Durations
   are short: the longest avalanche is 5 to 10 ms in FPN-noPCC, 7 to
   17 ms in FTN-noPCC, and 5 to 45 ms in whole128. The duration CCDFs
   show the same downward bend at the longest durations as the size
   CCDFs. Alpha is fitted over very few distinct durations in the
   subnetworks (2 to 5 durations with at least 10 avalanches in
   FPN-noPCC, 1 to 7 in FTN-noPCC, 3 to 13 in whole128).
3. Collapse. Best gamma values are 1.25 to 1.50 (whole128), 1.05 to
   1.20 (FPN-noPCC), and 1.10 to 1.40 (FTN-noPCC). In the collapse
   figure the rescaled whole128 profiles form a broad hump with
   visible spread across durations; the FTN-noPCC profiles do the same
   with somewhat less spread; the FPN-noPCC profiles look nearly flat
   because only durations 3 to 5 ms enter and their mean profiles are
   almost flat.
4. Reading the collapse error. The reported error is the raw mean
   cross-duration variance of rescaled profiles, not normalised by
   amplitude, so it is not comparable across subnetworks or cells with
   different mean sizes: FPN-noPCC errors (0.0003 to 0.005) are small
   partly because FPN-noPCC profiles are small (mean size 1.14 to
   1.47). Two further caveats: (a) the two sparse whole128
   anesthetized PF cells have only 3 durations in the collapse, and
   their tiny errors (0.0015 and 0.0002) come from collapsing 3 short
   profiles, not from a well-tested collapse; (b) FPN-noPCC collapses
   rest on 2 to 5 durations. The normalised cross-check
   (`our_pipeline.gamma_collapse`, durations of at least 3 ms) is
   estimable in 22 of 56 fitted cells: whole128 gamma 1.31 to 1.62,
   error 0.0026 to 0.0120 (16 cells); FTN-noPCC gamma 1.15 to 1.44,
   error 0.0022 to 0.0064 (6 cells); FPN-noPCC none (fewer than 5
   durations with at least 10 avalanches in every cell). Where both
   exist, the all-durations gamma and the normalised gamma agree to
   0.077 on average (max 0.20).
5. Regression slope vs predicted slope. Where both exist: whole128
   regression 1.19 to 1.51 against predicted 1.01 to 2.21; FPN-noPCC
   regression 1.04 to 1.25 (4 days) against predicted 0.85 to 1.60;
   FTN-noPCC regression 0.99 to 1.41 (13 days) against predicted 0.86
   to 2.20. The predicted slope spans a wider range than the
   regression slope in every subnetwork, and the regression slope is
   missing in 21 of 56 fitted cells, so this comparison rests on
   uneven ground.
6. Subnetwork pattern in the numbers. FPN-noPCC has the steepest tau
   (2.50 to 4.12), the steepest alpha (2.97 to 4.21), the lowest
   collapse gamma (1.05 to 1.20), the shortest avalanches (max 5 to 10
   ms), and the smallest mean sizes (1.14 to 1.47). Whole128 has the
   shallowest tau (2.08 to 2.88) and the highest collapse gamma (1.25
   to 1.50). FTN-noPCC sits between the two on tau and gamma. No
   condition stands out from the others on any of these ranges: the
   awake, anesthetized, and recovery ranges overlap heavily within
   each subnetwork.

## Figures

`mr_percondition/avalanche_plots/`:

1. `avalanche_ccdf_size.png`: size CCDF (log-log) with the fitted tau
   power law per day. 3 rows (subnetwork) x 5 columns (condition), 4
   days overlaid per panel. Each panel is labelled with the tau range
   across fitted days and the total avalanche count.
2. `avalanche_ccdf_duration.png`: same layout for durations with the
   fitted alpha power law.
3. `avalanche_collapse.png`: rescaled mean avalanche shapes
   (y = size(t) / T^(gamma - 1) vs x = t / T) at each day best gamma,
   durations of at least 3 ms with at least 10 avalanches. Each panel
   is labelled with the gamma and collapse error ranges across fitted
   days.

Colours match the MR figure: whole128 dark blue #1f4e79, FPN-noPCC
teal #2e8b74, FTN-noPCC orange #d07b2d. Days are linestyles: 0719 KT
solid, 0730 PF dashed, 0802 PF dash-dot, 0813 KT dotted; fitted power
laws are thin dotted lines. No per-condition detail figures were
needed: the three summary figures are readable at chat size. The plot
cache keeps every per-day size/duration list and mean profile, so
detail figures can be rebuilt without refitting.

## Files

1. `mr_percondition/avalanche_fits.csv`: one row per raster x
   subnetwork (60 rows), columns day, session, condition, subnetwork,
   tau, alpha, tau_p, alpha_p, xmin_tau, xmin_alpha, n_avalanches,
   mean_size, gamma_collapse, collapse_error, regression_slope,
   predicted_slope, n_events, n_channels, duration_s, missing,
   missing_reason.
2. `mr_percondition/avalanche_fits_detail.json`: sidecar with
   standard errors, fitted counts, the normalised collapse
   cross-check, the T >= 3 collapse sensitivity, and scaling
   diagnostics per cell.
3. `mr_percondition/avalanche_plot_cache.pkl`: per-cell sizes,
   durations, mean profiles per duration, and fit parameters for
   plotting.
4. `mr_percondition/avalanche_plots/` (3 PNGs, above).
5. `scripts/run_avalanche_fits.py`, `scripts/plot_avalanche_fits.py`.
