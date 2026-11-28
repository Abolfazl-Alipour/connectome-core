# Allen Neuropixels R1: OUR-pipeline refit, session 1079018622

Round 1 spike arm, primary result. Status: OUR-pipeline refit is DONE
(116 rows). NCC numbers below are comparison only. Nothing in this file
reuses NCC's greedy search, cutoffs, collapse bounds, or pvcalc rule
for any OUR number.

## 1. Verdict

1. No region is near critical under OUR pipeline.
2. The closest region value to critical is VIShigher PASSIVE tau 2.325,
   which is 55 percent above 1.5, and its fit is rejected (final p 0.000).
   The closest value is estimator-dependent: NCC gives VIShigher FULL
   tau 1.840 against OUR 2.469, a 0.629 move from range choice alone
   (section 6, item 6).
3. Under the spec-consistent quotability rule (section 2, item 8),
   every fitted FULL tau and every fitted FULL alpha is quotable.
   The old rule named only VISam tau 4.371 quotable (final p 0.212
   to 0.248 across three seeds) and no FULL alpha. That count was
   a rule artifact, not a data property (section 5).
4. Scaling distance and position now exist for all 110 fitted rows
   (section 5). No region row sits near the critical point on the
   scaling line. The closest position is VIShigher PASSIVE at tau
   2.383, with distance 0.075 from the line. Line position alone
   is not criticality. Known-subcritical sims sit as close to the
   line as critical sims (section 5, item 5).
5. The corrected final p rejects the power-law form almost everywhere:
   tau p is 0.000 on 73 of 110 fitted rows, and alpha p is 0.000 on
   92 of 110. The values are still reported, but they are not
   measurements of a power law where p rejects the form.
6. The nearest-to-critical value in the whole refit is a rejected fit
   on a random control, not a region: the size-matched VIShigher
   control gives tau 1.558 with KS 0.088 and final p 0.000.
7. The hierarchy answer does not change under OUR pipeline. Tau does
   not follow the anatomical hierarchy, and it does not follow firing
   rate either (section 8).
8. Task engagement does not move exponents in a consistent direction
   (section 7). Both task and passive states sit far from critical.

## 2. Pre-registration

This block was fixed before the run. It is also the header of the fit
script `allen_our/allen_our_refit.py`. Item 8 records the v2 correction
to the quotability rule and the reason the v1 block overstates
pre-registration for that rule.

1. Rows: all 116 rows of `allen_region_results_merged.csv`, keyed by
   (region, window, control_kind, seed). Region rows are 48 at seed
   12345 plus FULL 3-seed spreads (24 rows, seeds 999 and 777).
   Size-matched controls are 11 rows at seed 12345. Rate-matched
   controls are 33 rows (11 groups times seeds 12345, 999, 777).
2. Method: OUR pipeline spec `OUR_PIPELINE_SPEC_R1.md`, Stages 2 to 6.
   The frozen our_pipeline has sha256 prefix f176303cc07c7a2a (file
   `round2_field/varley/our_pipeline_FROZEN_f176303cc07c7a2a.py`).
   The shared `scripts/our_pipeline.py` differs from it only in
   preprocessing docstrings, and it was NOT used.
3. Inputs: saved 1-ms rasters and avalanche arrays on Beast
   (`/home/reza/zfs-1tb/connectome-allen/rasters/`, 140 files).
   Spikes are the events (direct raster, no preprocessing). Avalanches
   are consecutive non-empty 1-ms bins. Saved sizes, durations, and
   profiles are used as given. Each row was verified against
   re-extraction from the raster bin counts before fitting.
4. Fits: frozen `fit_powerlaw_ours`, 500 bootstrap samples, bootstrap
   seed equal to the row seed (12345, 999, or 777). Xmax is fixed at
   the observed max. Xmin grid is 1 to min(40, xmax divided by 4).
   Xmin is picked by minimum KS. Final p is the full-refit Clauset
   bootstrap p. It is a reported diagnostic, not a gate by itself.
5. Scaling: gamma_reg uses the primary (3,10) window (durations of
   3 ms or more with 10 avalanches or more), counts-weighted log-log
   regression. Gamma_collapse uses the same (3,10) window, scale-free
   error, gamma grid 0.5 to 3.0 in steps of 0.01, bootstrap standard
   error from 50 resamples. A collapse is IDENTIFIED when the minimum
   error at gamma plus or minus 0.2 divided by the error at the
   minimum is 1.5 or more. The primary scaling check PASSES when the
   relative difference is 10 percent or less, or the difference is
   within 2 combined standard errors. Sensitivities over all
   durations with 10 avalanches or more are also computed.
6. Branching: `pipeline.branching_estimates` on the per-bin
   population counts. Beggs is the mean within-avalanche ratio of
   events in bin t plus 1 to events in bin t. MR is the through-origin
   slope of binned conditional means E[a(t+1) given a(t)].
   These are NOT the NCC brestimate numbers, so OUR-vs-NCC branching
   gaps are definitional and are not reported as moves (section 6).
7. Exact targets: `r1_preprocessing.exact_alpha_target` and
   `exact_tau_target` over each accepted range (Galton-Watson survival
   recurrence for durations, Borel law for sizes). Alpha error is
   reported against the exact finite-range target, never against 2.0.
8. Quotability (spec-consistent rule, v2 correction of the v1 rule).
   The v1 rule was copied from the NCC gated table
   `allen_region_results_gated.csv`. It needs fitted-point count 100
   or more AND final p 0.2 or more AND 1.05 < exponent < 5.0. That
   rule is NOT in the OUR spec. Spec Stage 3 and Stage 7 state that p is a
   reported diagnostic, NOT a gate (`OUR_PIPELINE_SPEC_R1.md` lines
   150, 266-267). The 5.0 edge is an NCC lattice ceiling with no OUR
   justification: the OUR optimizer bounds are (1.05, 8.0). The v2
   rule drops both the p gate and the 5.0 edge. An exponent is
   quotable when its own fitted-point count is 100 or more AND
   1.05 < exponent < 8.0. Final p is reported alongside every value
   as a diagnostic, never as a gate. Values outside the rule are
   reported for completeness and are NOT measurements to quote.
   The v1 rule was fixed in the refit script header (09:13 UTC).
   The pilot (09:08 UTC) had already fitted VISp, VISpm, and
   VIShigher FULL, all at p 0.000. Calling the v1 block
   pre-registered overstates the guarantee against data peeking.
   The v1 rule is kept in section 5 only as a sensitivity case, and
   the v1 quotable columns in the CSV are preserved unchanged. The
   new columns `tau_quotable_spec`, `alpha_quotable_spec`,
   `scaling_dist_spec`, and `scaling_pos_tau_spec` carry the v2
   rule (section 18, item 1).
9. Scaling-line distance and position: line alpha minus 1 equals
   m_ref times (tau minus 1) through (1,1) in (tau, alpha) space.
   M_ref is OUR VIShigher FULL seed-12345 gamma_reg, which is 1.172
   (NCC used 1.218). Distance is the perpendicular distance.
   Position is the tau-coordinate of the projection. Both are
   computed only when BOTH exponents are quotable (spec-consistent
   rule, item 8).
10. Exponent-relation residuals, labeled separately, both with the
    mean-denominator convention of NCC exp_rel_pct_diff:
    scaling_rel_diff equals |gamma_reg minus gamma_collapse| divided
    by their mean (Stage-5 reg-vs-collapse check);
    rel_resid_vs_reg equals |gamma_implied minus gamma_reg| divided
    by their mean (exponent relation vs regression, where
    gamma_implied equals (alpha minus 1) divided by (tau minus 1)
    with delta-method standard error).
    The CSV also carries rel_resid_vs_reg_denom_reg, which uses
    gamma_reg alone as the denominator.
11. Scaling (regression, collapse, implied) is computed for every row
    where the estimators are estimable, even when the fitted-point
    gate fails. Quotability is decided per exponent by rule 8 only.
12. WHOLE rows fail the 500-avalanche gate in every window (205, 196,
    3, and 2 avalanches) and get no exponents, same as NCC.
13. Units note: OUR scaling_rel_diff and rel_resid_vs_reg in the CSV
    are fractions (0.002 means 0.2 percent). NCC exp_rel_pct_diff in
    the CSV is percent as shipped (39.460 means 39.46 percent).
    The report text uses percent for both.

## 3. Method and checks

1. Session, regions, windows, and controls are exactly as in
   `ALLEN_NEUROPIXELS_R1.md` sections 1 to 5. Session 1079018622,
   mouse 548717, female, wt/wt, 2021-01-27, familiar image set.
   2381 good units, 139.7M spikes, 0 to 9443 s.
2. The run used the frozen module for every exponent, regression,
   mean-size CI, and exact target. The only re-implementation is the
   collapse profile builder, which is vectorized (section 3, item 5).
3. Verification of inputs: all 116 rows pass the exact re-extraction
   check (saved sizes and durations equal the runs of non-empty bins
   rebuilt from the raster bin counts, element for element). The
   pilot also proved `pipeline.extract_avalanches` equal to the saved
   arrays on VISp FULL, VISpm FULL, and VIShigher FULL, including
   profile spot checks.
4. The collapse vectorization was validated against the frozen
   `gamma_collapse` before the full run (`allen_our/validate.log`).
   On VISp FULL and VIShigher FULL, both windows (durmin 3 and
   durmin None), gamma, error, and both curvature errors agree
   exactly (gamma difference 0.0000, relative error difference
   0.00e+00). Bootstrap standard errors at n_boot 10 agree exactly
   (VISp 0.0, VIShigher 0.005164). The frozen function takes 140 to
   301 s per row for the bootstrap; the vectorized version takes
   1.4 to 2.3 s for the same numbers. Same math, same gamma grid,
   same error formula, same bootstrap index stream (same RNG calls
   in the same order), same `_collapse_gamma_from_P` from the frozen
   module. Only the profile grouping is vectorized.
5. The full run took 35 minutes wall time on Beast (5 workers,
   09:24 to 09:59 UTC, 2026-11-27). Slowest single row was the
   VIShigher size-matched control at 263 s. The log has zero errors
   (`allen_our/refit.log`, 116 of 116 rows).
6. NCC comparison values in `allen_our_results.csv` come from the
   merged table first. Where the merged table blanked a row under
   the joint gate (56 tau values, 56 alpha values), the gated
   table's log-recovered value fills it, marked `gated_recovered`
   in `ncc_tau_source` and `ncc_alpha_source`. The gated seed-12345
   value also fills the 999 and 777 rows of the same group. That
   fill is ASSUMED, not measured: NCC point estimates are not
   seed-stable. THAL FULL rate tau is 4.525 at seed 12345 and 4.510
   at seeds 999 and 777 (spread 0.015). VISrl FULL region alpha is
   4.377 at seeds 12345 and 777 and 3.793 at seed 999 (spread
   0.584). VISp FULL region alpha spread is 0.133 and THAL FULL
   region alpha spread is 0.062 in the same table. The filled 999
   and 777 NCC alpha cells are therefore unreliable to about plus
   or minus 0.6 in the worst observed case. No report sentence
   depends on them: Table 3 is seed 12345 and section 13 seed
   claims are OUR-only. WHOLE rows have no NCC exponents either
   (source `none`).
7. The NCC branching columns (br, brsimple) are a different pair of
   estimators from OUR Beggs and MR. NCC br is an exponential fit
   over lagged OLS slopes at delays 1 to 100. NCC brsimple is an OLS
   slope with intercept over all bins. OUR Beggs averages
   within-avalanche ratios only. OUR MR is a through-origin slope
   of binned conditional means. Section 6 compares like with like
   only.
8. Mean size and its bootstrap CI (1000 resamples) are pipeline
   independent of the fit. Rate-matched control mean sizes land
   within 0.84 to 1.13 times their regions, which confirms mean size
   is rate-driven (section 9).

## 4. FULL window, regions (seed 12345)

Table 1 lists OUR values with NCC comparison. Q marks a quotable
exponent under the v1 rule (section 2, item 8). The v1 rule is
superseded: under the spec-consistent rule every fitted exponent
in this table is quotable, and section 5 gives the v2 counts.
Under the v1 rule, a tau or alpha printed without Q is shown for
completeness only and is NOT a measurement to quote. Ranges are
[xmin, xmax]. NCC p is the inflated no-refit p;
OUR p is the full-refit Clauset p. The two p values are not the same
quantity, and the gap between them is the point of section 5.

Table 1. FULL window, seed 12345. Tau exact target is 1.49 to 1.50
for every range (Borel law). Alpha exact targets are per range.

| Region | Units | Rate (/s) | Mean size [CI] | Tau [range] p, KS, se, n_fit, Q | Alpha [range] p, KS, se, n_fit, Q, exact, err | Reg +- se | Coll +- se | Implied +- se | relRC% | relIR% | Beggs | MR |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| VISp | 156 | 721 | 3.41 [3.40, 3.42] | 3.382 [23,282] 0.000, 0.0190, 0.022, 21629 | 3.917 [10,91] 0.000, 0.0205, 0.022, 32117, 1.853, +111% | 1.218 +- 0.004 | 1.220 +- 0.000 | 1.225 +- 0.015 | 0.2 | 0.6 | 1.21 | 0.51 |
| VISl | 166 | 485 | 2.40 [2.39, 2.40] | 3.453 [12,173] 0.000, 0.0063, 0.021, 27038 | 4.221 [8,61] 0.000, 0.0097, 0.030, 19869, 1.819, +132% | 1.213 +- 0.007 | 1.220 +- 0.004 | 1.313 +- 0.017 | 0.6 | 7.9 | 1.17 | 0.41 |
| VISal | 131 | 540 | 2.63 [2.63, 2.64] | 3.410 [12,295] 0.000, 0.0052, 0.017, 36703 | 4.043 [7,75] 0.000, 0.0131, 0.020, 40852, 1.814, +123% | 1.202 +- 0.007 | 1.200 +- 0.005 | 1.263 +- 0.012 | 0.2 | 5.0 | 1.18 | 0.44 |
| VISrl | 91 | 360 | 1.92 [1.91, 1.92] | 3.374 [4,154] 0.000, 0.0139, 0.008, 167961 | 4.040 [4,43] 0.000, 0.0058, 0.016, 73324, 1.722, +135% | 1.333 +- 0.022 | 1.350 +- 0.005 | 1.280 +- 0.008 | 1.3 | 4.1 | 1.14 | 0.34 |
| VISam | 147 | 534 | 2.37 [2.36, 2.37] | 4.371 [11,165] 0.212, 0.0038, 0.031, 21411, Q | 5.310 [8,65] 0.000, 0.0080, 0.050, 13952, 1.821, +192% | 1.116 +- 0.009 | 1.120 +- 0.000 | 1.279 +- 0.019 | 0.4 | 13.6 | 1.15 | 0.39 |
| VISpm | 92 | 238 | 1.47 [1.47, 1.47] | 6.801 [6,25] 0.000, 0.0154, 0.072, 7398 | 5.574 [3,15] 0.000, 0.0223, 0.019, 79840, 1.604, +248% | 1.050 +- 0.005 | 1.050 +- 0.005 | 0.788 +- 0.010 | 0.0 | 28.4 | 1.07 | 0.21 |
| VIShigher | 627 | 2156 | 17.71 [17.64, 17.79] | 2.469 [40,2715] 0.000, 0.0234, 0.005, 113589 | 2.890 [18,460] 0.000, 0.0339, 0.009, 95102, 1.924, +50% | 1.172 +- 0.003 | 1.170 +- 0.005 | 1.286 +- 0.007 | 0.1 | 9.3 | 1.33 | 0.72 |
| THAL | 129 | 1310 | 6.77 [6.76, 6.78] | 4.123 [31,361] 0.008, 0.0052, 0.020, 33997 | 5.529 [30,120] 0.844, 0.0077, 0.096, 2568, 1.924, +187% | 1.094 +- 0.002 | 1.100 +- 0.000 | 1.450 +- 0.032 | 0.5 | 28.0 | 1.27 | 0.59 |
| LP | 69 | 477 | 2.16 [2.16, 2.16] | 5.515 [17,230] 0.456, 0.0101, 0.141, 2283 | 6.399 [10,71] 0.002, 0.0145, 0.147, 3183, 1.844, +247% | 1.104 +- 0.006 | 1.100 +- 0.005 | 1.196 +- 0.049 | 0.4 | 8.0 | 1.13 | 0.36 |
| LGd | 24 | 285 | 1.70 [1.70, 1.70] | 5.816 [7,30] 0.000, 0.0170, 0.049, 10653 | 6.030 [5,20] 0.000, 0.0216, 0.040, 17804, 1.702, +254% | 1.050 +- 0.007 | 1.050 +- 0.004 | 1.044 +- 0.013 | 0.0 | 0.5 | 1.08 | 0.27 |
| LGv | 36 | 547 | 2.33 [2.33, 2.33] | 6.833 [15,63] 0.018, 0.0157, 0.106, 3675 | 6.861 [8,34] 0.000, 0.0218, 0.057, 11247, 1.790, +283% | 1.079 +- 0.002 | 1.080 +- 0.000 | 1.005 +- 0.021 | 0.1 | 7.1 | 1.14 | 0.38 |

1. Under the v1 rule, quotable FULL tau is VISam 4.371 only and
   quotable FULL alpha is none. Every other FULL tau fails on
   final p (0.000 to 0.018), on the 5.0 edge (LP 5.515, LGd 5.816,
   VISpm 6.801, LGv 6.833), or both. Under the spec-consistent
   rule, all 11 FULL taus and all 11 FULL alphas are quotable
   (section 5). The v1 count was a rule artifact.
2. Tau runs 2.469 to 6.833 across regions, against the exact target
   1.49 to 1.50 (errors +65 to +356 percent). Alpha runs 2.890 to
   6.861, against exact targets 1.60 to 1.92 (errors +50 to +283
   percent). The closest alpha to its target is VIShigher at +50
   percent, and its fit is rejected (p 0.000).
3. Tau standard errors are 0.005 to 0.141. The distance from 1.5 is
   tens to hundreds of standard errors everywhere, including
   VIShigher (2.469 plus or minus 0.005).
4. Scaling distance and position are reported for every FULL row
   under the spec-consistent rule (section 5, Table 3). The
   closest FULL position to the critical point is VIShigher at
   tau 2.552, distance 0.109 from the line.
5. Mean-size CIs are tight (plus or minus 0.01 to 0.07). Mean size
   is measured precisely; it is the exponents that fail, not the
   counts.

## 5. Quotable table (spec-consistent rule, v2)

Table 2 lists the sensitivity of quotability to the rule. The
spec-consistent rule needs fitted-point count 100 or more AND
1.05 < exponent < 8.0. Final p is reported as a diagnostic and is
never used as a gate (section 2, item 8). Under it, all 110 fitted
rows have both exponents quotable: 66 region rows, 33 rate-control
rows, and 11 random-control rows. The 6 WHOLE rows have no
exponents and stay unquotable under every rule.

Table 2. Quotability sensitivity (counts of rows, from
`allen_our_results.csv`, 116 rows, 110 fitted).

| Rule | Tau quotable | Alpha quotable | Both quotable |
|---|---|---:|---:|---:|
| v1 reported (count 100 or more, p 0.2 or more, 1.05 < exp < 5.0) | 8 | 2 | 0 |
| Drop 5.0 edge only (count 100 or more, p 0.2 or more, 1.05 < exp < 8.0) | 16 | 11 | 2 |
| Drop p leg only (count 100 or more, 1.05 < exp < 5.0) | 53 | 45 | 40 |
| Spec-consistent (count 100 or more, 1.05 < exp < 8.0, p diagnostic) | 110 | 110 | 110 |

Table 3. Scaling distance and position for the 44 distinct fitted
region rows at seed 12345, under the spec-consistent rule. M_ref is
1.172 (OUR VIShigher FULL gamma_reg). Distance is the perpendicular
distance of the (tau, alpha) point to the line alpha minus 1 equals
1.172 times (tau minus 1) through (1, 1). Position is the
tau-coordinate of the projection onto that line. The 22 FULL rows
at seeds 999 and 777 repeat these values exactly, because OUR point
estimates are seed-independent (section 13). The CSV columns
`scaling_dist_spec` and `scaling_pos_tau_spec` carry the same
numbers for all 110 fitted rows, including controls.

| Region | FULL dist / pos | TASK dist / pos | PASSIVE dist / pos | SPONT dist / pos |
|---|---|---|---|---|
| VISp | 0.082 / 3.444 | 0.177 / 3.972 | 0.114 / 3.252 | 0.432 / 4.494 |
| VISl | 0.225 / 3.625 | 0.070 / 3.961 | 0.177 / 3.482 | 0.130 / 4.321 |
| VISal | 0.143 / 3.518 | 0.142 / 3.678 | 0.214 / 3.694 | 0.168 / 4.499 |
| VISrl | 0.167 / 3.502 | 0.171 / 3.669 | 0.176 / 3.406 | 0.160 / 3.530 |
| VISam | 0.234 / 4.549 | 0.469 / 4.611 | 0.304 / 4.494 | 1.349 / 4.416 |
| VISpm | 1.443 / 5.704 | 0.088 / 4.187 | 1.306 / 4.366 | 0.076 / 4.012 |
| VIShigher | 0.109 / 2.552 | 0.122 / 2.505 | 0.075 / 2.383 | 0.170 / 3.549 |
| THAL | 0.565 / 4.552 | 0.062 / 4.153 | 0.040 / 3.886 | 0.755 / 4.919 |
| LP | 0.071 / 5.569 | 0.111 / 4.700 | 0.144 / 5.817 | 0.627 / 4.546 |
| LGd | 0.398 / 5.513 | 0.435 / 4.658 | 0.269 / 5.197 | 0.574 / 3.392 |
| LGv | 0.632 / 6.352 | 0.226 / 5.374 | 0.411 / 5.051 | 0.107 / 3.330 |

1. The v1 "no quotable pair" claim was a rule artifact, not a data
   property. Under the v1 rule the p leg alone passes on 16 tau rows
   and 11 alpha rows. The 5.0 edge then kills 8 tau rows and 9 alpha
   rows. The killed taus are all above 5.0. They are LP FULL 5.515
   at three seeds, THAL SPONT 5.493, VISam SPONT 5.443, and LGd
   PASSIVE 5.402. The rest are VISam random 6.907 and VISrl random
   5.481. The killed alphas include THAL FULL 5.529 at three seeds
   and VISam rate 5.647 at three seeds. Dropping the edge alone
   gives 2 rows with both quotable: VISrl FULL random (tau 5.481,
   alpha 6.215) and VISam PASSIVE region (tau 4.263, alpha 5.291).
   Dropping the p leg alone gives 40 rows with both quotable,
   including VIShigher FULL, TASK, and PASSIVE and the size-control
   pair (tau 1.558, alpha 2.139). No exponent fails the 100-point
   gate except WHOLE.
2. The v1 quotable exponents, kept here for the record, are 8 tau
   and 2 alpha. Tau: VISam FULL 4.371 at seeds 12345, 999, and 777;
   VISam PASSIVE 4.263; THAL TASK 4.200; VISl TASK 3.908; VISp
   SPONT 4.823; VISal SPONT 4.627. Alpha: VIShigher SPONT 4.097
   and VISl SPONT 4.976. All 8 v1 quotable taus sit at 3.908 to
   4.823, far above 1.5. The two v1 quotable alphas sit at 4.097
   and 4.976, against exact targets 1.918 (+114 percent) and 1.685
   (+195 percent). VISam FULL tau is quotable at all three seeds
   (p 0.212, 0.216, 0.248). No v1 quotability call flips across
   seeds (section 13).
3. No region row sits near the scaling line AND near the critical
   point. Eight of the 44 region rows sit within 0.1 of the line.
   Twenty-five sit within 0.2. Every position is at tau 2.383 or
   higher. The closest position to the critical point (1, 1) is
   VIShigher PASSIVE at tau 2.383, distance 0.075. The next closest
   positions are VIShigher TASK at 2.505 and VIShigher FULL at
   2.552. The smallest distance is THAL PASSIVE at 0.040, but its
   position is 3.886. The scaling-line position leg under OUR is
   therefore measured and closed as a criticality argument. Rows
   sit on the line only far from the critical point.
4. Line proximity is generic, not discriminating. Controls sit
   closer to the line than most regions. VISrl random distance is
   0.023 at position 5.463. VISpm random is 0.030 at 5.740. VISam
   rate is 0.029 at 4.950. The closest control position to the
   critical point is the VIShigher size control at 1.797. Its
   distance is 0.314. It is a rejected fit on a random pool
   (section 12, item 4).
5. Line position alone is not criticality. Take the mean-field line
   (slope 2.0 through (1, 1)). Known-subcritical sim rows in
   `positive_control_results.csv` sit 0.000 to 0.167 from the line.
   Critical rows sit 0.070 to 0.652. Supercritical rows sit 0.127
   to 0.304. The bands overlap fully, so line distance does not
   separate regimes. The Allen region rows behave the same way:
   distance without a near-critical position proves nothing.
6. Bound-flag inconsistency (v1): the refit script `at_bound()`
   uses 7.999. The CSV `tau_at_bound` and `alpha_at_bound` flags
   are False on all 116 rows. Yet 57 taus and 65 alphas exceed 5.0.
   A CSV reader sees no exponent at a bound while the v1 rule
   killed rows on a 5.0 edge. The CSV values are unchanged in v2.
   The flags record the optimizer bound, not the v1 edge.

## 6. OUR vs NCC, per row

Table 3 gives the FULL-region deltas (OUR minus NCC). The full
116-row comparison, with NCC p, NCC fitted counts, and NCC scaling,
is in `allen_our_results.csv`.

Table 3. FULL window, seed 12345. Delta is OUR minus NCC.

| Region | Tau OUR | Tau NCC | Delta tau | Alpha OUR | Alpha NCC | Delta alpha |
|---|---:|---:|---:|---:|---:|---:|
| VISp | 3.382 | 4.309 | -0.927 | 3.917 | 3.823 | +0.094 |
| VISl | 3.453 | 3.437 | +0.016 | 4.221 | 4.094 | +0.127 |
| VISal | 3.410 | 3.401 | +0.009 | 4.043 | 5.000 | -0.957 |
| VISrl | 3.374 | 3.586 | -0.212 | 4.040 | 4.377 | -0.337 |
| VISam | 4.371 | 4.347 | +0.024 | 5.310 | 5.000 | +0.310 |
| VISpm | 6.801 | 5.000 | +1.801 | 5.574 | 5.000 | +0.574 |
| VIShigher | 2.469 | 1.840 | +0.629 | 2.890 | 2.307 | +0.583 |
| THAL | 4.123 | 4.123 | -0.000 | 5.529 | 4.605 | +0.924 |
| LP | 5.515 | 4.204 | +1.311 | 6.399 | 4.768 | +1.631 |
| LGd | 5.816 | 5.000 | +0.816 | 6.030 | 5.000 | +1.030 |
| LGv | 6.833 | 5.000 | +1.833 | 6.861 | 5.000 | +1.861 |

1. Tau agrees within 0.2 on 4 of 11 regions: VISl (+0.016), VISal
   (+0.009), VISam (+0.024), THAL (-0.000). It moves by more than
   0.2 on 7: VISp -0.927, VISrl -0.212, VISpm +1.801, VIShigher
   +0.629, LP +1.311, LGd +0.816, LGv +1.833.
2. Alpha agrees within 0.2 on 2 of 11: VISp (+0.094), VISl (+0.127).
   It moves by more than 0.2 on 9, and it moves UP on 7 of those 9.
   OUR alpha is systematically steeper than NCC alpha.
3. The moves have two known causes, both mechanical. First, NCC
   searches (xmin, xmax) pairs and truncates the tail at a searched
   xmax; OUR fixes xmax at the observed max and fits the full tail,
   which steepens alpha wherever the far tail is sparse. Second,
   NCC's 5.000 ceiling caps its steepest fits, while OUR reports
   the fitted value past 5.0 (VISpm tau 6.801, LGv tau 6.833 and
   alpha 6.861, LP alpha 6.399). The NCC 5.000 entries are ceiling
   artifacts, not measurements at 5.000.
4. THAL tau is the cleanest p comparison in the dataset. Both
   pipelines pick the identical range [31,361] with the identical
   fitted count (33997) and the identical tau (4.123). The p values
   differ anyway: OUR 0.008, NCC 0.202. Same fit, opposite
   quotability. The difference is the p computation alone (full
   refit vs no refit). This is the corrected p working as designed.
5. VISl SPONT agrees to three decimals on both exponents (OUR tau
   4.222569 vs NCC 4.223, alpha 4.975964 vs NCC 4.976). VIShigher
   SPONT is close (tau 3.420 vs 3.398, alpha 4.097 vs 4.053).
   Small rows with short duration ranges leave both estimators
   little room to differ.
6. VIShigher moves the most among the pooled regions: tau +0.629
   (1.840 to 2.469) and alpha +0.583 (2.307 to 2.890). Both fits
   stay rejected under both pipelines (final p 0.000). NCC
   VIShigher tau 1.840 is a capped non-acceptance: the NCC search
   tested 6000 candidate ranges and accepted none (section 17,
   item 8). The +0.629 delta compares an OUR fit against a capped
   NCC non-fit.
7. THAL SPONT is the largest single move among region rows: NCC
   tau 1.217 [6,18] becomes OUR tau 5.493 [29,123], a move of
   +4.276. The one sub-1.5 NCC value in the dataset does not
   survive the OUR refit (section 7, item 4). Across all rows the
   largest move is VISl FULL rate control at +4.604 (OUR 5.604
   against NCC 1.000).
8. Branching is NOT comparable across pipelines (section 3, item 7).
   OUR Beggs runs 1.052 to 1.340 and OUR MR runs 0.165 to 0.742
   across non-WHOLE region rows. The 0.943 MR top comes only from
   WHOLE degenerate rows. NCC br runs 0.934 to 1.000 and NCC brsimple
   runs -0.004 to 0.920. The gap is definitional: four different
   estimators, measured on the same rasters (the control run shows
   the same gap on identical data). No branching "move" is claimed.

## 7. What the corrected p means

1. Tau final p is 0.000 on 73 of 110 fitted rows and below 0.05 on
   91 of 110. Alpha final p is 0.000 on 92 of 110 and below 0.05 on
   97 of 110. Only 16 tau rows and 11 alpha rows reach p 0.2.
2. This is the calibrated p doing its job, not a bug. The spec
   records that the corrected p rejects known-critical Path A sizes
   on 2 of 3 seeds (p 0.008 to 0.070), because avalanches merge in
   the driven process and the size distribution is not an exact
   truncated power law. A p near zero therefore says the exact
   power-law form does not hold, and it does not by itself say the
   system is far from critical.
3. The verdict does not rest on p alone. The values agree with p.
   Under the v1 rule, quotable taus run 3.908 to 4.823. Quotable
   alphas run 4.097 to 4.976, with errors of +114 and +195 percent
   against exact targets. Under the spec-consistent rule every
   fitted exponent is quotable, and the values still sit far from
   critical (section 5). Every tau standard error is small (0.005
   to 0.141 in FULL). Value test and form test point the same way.
4. The one place where p and value disagree is the VIShigher
   size-matched control (section 9, item 4): tau 1.558 sits within
   4 percent of the exact Borel target, yet KS is 0.088 (largest in
   the dataset) and p is 0.000. Value-closeness without
   form-acceptance is not a criticality finding.

## 8. Scaling

1. Reg-vs-collapse passes on 109 of 109 rows with scaling
   (scaling_rel_diff median 0.24 percent, max 2.40 percent).
   The 10-percent-or-2-SE bar passes everywhere, including all
   controls. This matches the NCC finding: reg/collapse agreement
   is generic, not evidence of criticality. This count is not
   quoted as support. The maximum rel diff is 2.40 percent, four
   times below the 10 percent bar, so the check cannot fail on this
   data. Of the 109 rows, 106 pass within 2 combined SE and 3 pass
   through the 10 percent leg alone. Every control passes (44 of
   44).
2. The all-durations sensitivity flattens both estimates, as the
   spec predicts (VISp reg 1.218 primary vs 1.128 all-durations,
   collapse 1.220 vs 1.130; same pattern on every region). Reg and
   collapse still agree in the sensitivity window.
3. The exponent relation (implied vs reg) is mixed. Median residual
   is 8.2 percent; 41 of 110 rows sit above 10 percent. FULL-region
   residuals: VISp 0.6 percent, LGd 0.5 percent, VISrl 4.1 percent,
   VISal 5.0 percent, LGv 7.1 percent, VISl 7.9 percent, LP 8.0
   percent, VIShigher 9.3 percent, VISam 13.6 percent, THAL 28.0
   percent, VISpm 28.4 percent. The relation holds best where tau
   and alpha are both steepest from critical in the same direction,
   and it fails worst on THAL and VISpm.
4. The relation residual is smaller under OUR than under NCC on
   8 of 11 FULL regions. The smaller cases are VISp 0.6 vs 39.5
   percent, VISal 5.0 vs 26.3, VIShigher 9.3 vs 24.4, and VISpm
   28.4 vs 53.0. The rest are LGv 7.1 vs 34.6, LP 8.0 vs 21.1,
   LGd 0.5 vs 16.2, and VISam 13.6 vs 13.8. It is worse on three
   regions: THAL (28.0 vs 5.8 percent), VISl (7.9 vs 3.6 percent),
   and VISrl (4.1 vs 0.9 percent). A small residual still sits far
   from critical: VISp implied 1.225 vs reg 1.218 agrees to 0.6
   percent at tau 3.382, alpha 3.917. The relation test and the
   value test give different answers, as in NCC.
5. Collapse is IDENTIFIED on 109 of 109 rows (curvature ratio
   minimum 2.17, median 54.21, maximum 355.41). The lowest ratios
   are VISrl rows (SPONT 2.17, TASK 2.42, FULL 3.04). The 1.5 bar
   does not discriminate on this data: every minimum is sharp,
   including controls. On sim data the bar separated critical and
   subcritical rows (1.84 to 2.41) from supercritical rows (1.01
   to 1.37). Here it separates nothing, because the profiles are
   short and steep everywhere. The minimum 2.17 sits inside the sim
   critical and subcritical band of 1.84 to 2.41. By the sim
   calibration, the lowest Allen rows look critical-like on
   curvature alone. Only 1 of 109 rows falls below 2.41 (VISrl
   SPONT at 2.17).
6. Scaling distance and position exist for all 110 fitted rows
   under the spec-consistent rule (section 5). M_ref is 1.172 for
   the record.

## 9. Branching

1. OUR Beggs runs 1.052 to 1.340 across the 72 region rows and
   1.035 to 1.339 across all 110 fitted rows. It exceeds 1.0
   everywhere. It does not separate regions, windows, or controls:
   the ranges overlap fully.
2. OUR MR runs 0.165 to 0.742 across non-WHOLE region rows. The
   0.943 top comes only from WHOLE degenerate rows. It tracks event
   rate, not anatomy. Lowest MR values sit on the lowest-rate rows
   (LGv random 0.113 at 114 events/s, VISpm TASK 0.165 at 181/s).
   Highest MR values sit on WHOLE (0.938 to 0.943 at about
   15000/s). FULL-region MR: VISpm 0.21, LGd 0.27, VISrl 0.34,
   LP 0.36, LGv 0.38, VISam 0.39, VISl 0.41, VISal 0.44, VISp 0.51,
   THAL 0.59, VIShigher 0.72. Pooling raises MR; the pooled
   controls match (VIShigher random 0.81, rate 0.69).
3. Beggs above 1.0 does not mean supercritical here. The estimator
   averages ratios only over within-avalanche bin pairs, which
   conditions on both bins being non-empty. Small denominators
   inflate the mean. The control run shows the same range (1.14
   to 1.45) on known subcritical, critical, and supercritical sims.
   The pipeline doc states 1.14 to 1.45 for this estimator
   (`OUR_PIPELINE_R1.md`, lines 183 to 184). The 1.07 lower bound
   appears only in monkey context and is not a sim figure.
   Beggs carries no criticality signal on this data.
4. WHOLE rows give Beggs 1.07 to 1.10 and MR 0.93 to 0.94. A
   degenerate 205-avalanche raster still returns near-1 branching
   by every estimator. Branching alone cannot arbitrate.

## 10. TASK vs PASSIVE

Both windows are about 3601 s with the same familiar images and the
same presentation count (4797). TASK is the active change-detection
block; PASSIVE is passive replay.

1. Tau falls from task to passive in 7 regions (VISp -0.673, VISl
   -0.561, VISal -0.038, VISrl -0.266, VIShigher -0.087, THAL -0.345,
   LGv -0.182) and rises in 4 (VISam +0.009, VISpm +1.239, LP
   +1.092, LGd +0.413).
2. Alpha falls in 8 regions (VISp -0.885, VISl -0.491, VISrl -0.305,
   VISam -0.245, VISpm -0.694, VIShigher -0.174, THAL -0.247, LGv
   -0.499) and rises in 3 (VISal +0.066, LP +1.331, LGd +0.739).
3. Direction is mixed, as under NCC. There is no consistent
   task-engagement effect on either exponent.
4. Both states sit far from critical. Under the v1 rule, quotable
   taus in TASK or PASSIVE are three. They are VISl TASK 3.908
   (p 0.624), THAL TASK 4.200 (p 0.670), and VISam PASSIVE 4.263
   (p 0.368). All other TASK and PASSIVE taus run 2.325 to 5.707.
   Their final p runs 0.000 to 0.032, except LGd PASSIVE tau 5.402
   (p 0.274, fails the 5.0 edge). LP PASSIVE tau p 0.004 sits
   inside the range and is not an exception. Under the spec-consistent rule, every TASK and
   PASSIVE tau and alpha is quotable (section 5). No TASK or
   PASSIVE alpha is quotable under the v1 rule.
5. The largest task-to-passive moves are VISpm tau +1.239 (4.121 to
   5.359) and LP tau +1.092 with alpha +1.331 (4.615 to 5.707,
   5.407 to 6.738). Both move AWAY from critical in passive, while
   VISp and VISl move slightly toward it (VISp tau 3.838 to 3.165,
   VISl 3.908 to 3.347). No single direction holds.
6. VIShigher TASK tau 2.413 and PASSIVE tau 2.325 are the closest
   region values to critical in either state. Both fits are
   rejected (p 0.000), and their alphas are 2.843 and 2.669
   (exact targets 1.893 and 1.913, errors +50 and +39 percent).

## 11. SPONT (299 s gray screen)

1. Under the v1 rule, quotable pairs are none. Quotable taus are
   VISp 4.823 (p 0.708) and VISal 4.627 (p 0.742). Quotable alphas
   are VIShigher 4.097 (p 0.278, error +114 percent) and VISl 4.976
   (p 0.222, error +195 percent). Under the spec-consistent rule,
   all 11 SPONT region rows have both exponents quotable. Their
   scaling distances run 0.076 to 1.349 and their positions run
   3.330 to 4.919 (section 5, Table 3).
2. VISl SPONT agrees with NCC to three decimals on both exponents
   (OUR tau 4.222569 vs NCC 4.223, alpha 4.975964 vs NCC 4.976).
   Its tau p differs (OUR 0.046, NCC quotable), so only the alpha
   is quotable under OUR and under the v1 rule.
3. VIShigher SPONT is close to NCC (tau 3.420 vs 3.398, alpha 4.097
   vs 4.053). VISal SPONT tau moves (4.627 vs 4.396); its alpha
   matches (4.991 vs 4.991).
4. THAL SPONT is the largest SPONT move and it removes the only
   sub-1.5 value in the NCC table. NCC tau 1.217 [6,18] becomes OUR
   tau 5.493 [29,123] (p 0.338, fails the 5.0 edge under the v1
   rule). Its alpha is
   5.102 (p 0.000). The NCC value came from a narrow range (sizes
   6 to 18) in 299 s of data; OUR KS-min picks a steeper tail range
   instead. It is not a criticality finding under either pipeline,
   and under OUR it is not even a low tau.
5. Thalamic SPONT moves are large in both directions: LGd tau 3.828
   vs NCC 5.000 and alpha 3.430 vs 4.869; LGv tau 3.411 vs 2.313
   and alpha 3.661 vs 4.623; LP tau 5.023 vs 5.000. VISrl SPONT
   tau 3.409 vs NCC 2.421. Short windows with few avalanches leave
   both estimators unstable; no SPONT claim survives on its own.

## 12. Controls

1. Size-matched controls (FULL, seed 12345, same unit count, units
   drawn across all regions). Control tau is HIGHER than its region
   in 7 of 11 cases: VISp +2.663 (6.044 vs 3.382), VISl +2.259,
   VISal +2.664, VISrl +2.106, VISam +2.536, THAL +1.595, LP
   +0.338. It is LOWER in 4: VISpm -1.085, VIShigher -0.911,
   LGd -0.086, LGv -0.636. Control alpha is higher in 6 of 11.
   No size control has a quotable tau or alpha under the v1 rule.
   Under the spec-consistent rule every size control is quotable
   (section 5).
2. These controls are rate-mismatched (section 6.3 of the R1
   report), so the gap partly reflects rate, not anatomy. The
   rate-matched set is the clean comparison.
3. Rate-matched controls (FULL, same event total, all three seeds).
   Control tau is HIGHER than its region in 9 of 11 cases at the
   same event rate: VISp +3.083 (6.465 vs 3.382), VISl +2.151,
   VISal +2.202, VISrl +2.267, VISam +0.557, VIShigher +0.644,
   THAL +1.408, LP +0.819, LGd +0.751. Exceptions are VISpm
   -0.708 and LGv -0.189. Control alpha is higher in 7 of 11.
   No rate control has a quotable tau or alpha under the v1 rule.
   Under the spec-consistent rule every rate control is quotable
   (section 5).
4. The VIShigher size-matched control is the closest-to-critical
   value in the dataset and it is a rejected fit on a random pool.
   OUR tau 1.558 [40,5781], n_fit 136056, KS 0.0877 (largest in
   the dataset), final p 0.000, tau_se 0.002. Alpha 2.139
   [40,1129], n_fit 68565, KS 0.0712, final p 0.000. Tau sits
   within 4 percent of the exact Borel target (1.4996) and alpha
   within 9 percent of its exact target (1.961). The values are
   near-critical; the form is not a power law. The rate-matched
   VIShigher control gives tau 3.114 (p 0.000) at the same event
   total as the region, so the 1.558 is a rate artifact of the
   38.9M-event pool (twice the region rate), not anatomy.
5. The control gap confirms and strengthens the NCC rate-control
   finding. Under NCC only 3 rate controls could be measured in
   the merged table, and all 3 sat higher than their regions.
   "Measured" here means present in the merged table at seed 12345
   (VISam 4.928, VIShigher 2.396, THAL 4.525). The gated table
   holds all 11 rate taus, including LGd 2.230 (below its region
   5.000) and VISl 1.000 (a floor artifact). Under OUR all 11 can
   be measured (as values, not as quotable exponents), and 9 of 11
   sit higher. The exponent depends on which units are pooled,
   not only on the rate. Both sides sit far above 1.5 (regions
   2.469 to 6.833, rate controls 3.114 to 6.644), so the gap does
   not rescue criticality.
6. Control scaling matches regions: control reg runs 0.998 to 1.089
   and control collapse runs 1.000 to 1.090, with the same 109 of
   109 scaling pass. Control Beggs runs 1.035 to 1.339 and control
   MR runs 0.113 to 0.811, the same bands as regions. Nothing in
   scaling or branching separates anatomical regions from random
   unit pools.

## 13. Seed spreads

1. OUR point estimates are exactly seed-independent. Tau spread is
   0.000 and alpha spread is 0.000 for every FULL region and every
   rate control across seeds 12345, 999, and 777. The bootstrap
   seed changes only p and the bootstrap standard error.
2. Final p varies a little across seeds. VISam FULL tau p runs
   0.212 to 0.248. It is quotable at all three seeds under both
   rules. THAL FULL tau p runs 0.002 to 0.014. It fails the p gate
   at all three seeds under the v1 rule. It is quotable under the
   spec-consistent rule, since p is diagnostic. LP FULL tau p runs
   0.422 to 0.456. It passes p at all three seeds. It is quotable
   at all three under the spec-consistent rule. Only the dropped
   5.0 edge blocks it under v1. THAL FULL alpha p runs 0.822 to
   0.844. It is quotable under the spec-consistent rule at all
   three seeds. No v1 quotability call flips across seeds.
3. Regression spread is 0.000 everywhere. Collapse and branching
   spreads are 0.000 to within rounding. The spreads change no
   conclusion.

## 14. WHOLE

1. WHOLE fails the 500-avalanche gate in every window (FULL 205,
   TASK 196, PASSIVE 3, SPONT 2). No exponents under OUR, same as
   NCC. The pooled whole-brain raster is not an analyzable
   avalanche object at 1-ms bins.
2. WHOLE branching is Beggs 1.07 to 1.10 and MR 0.93 to 0.94. The
   degenerate raster still returns near-1 branching by every
   estimator (section 9, item 4).

## 15. Hierarchy answer

Same six questions as R1 section 8, answered from OUR numbers.

1. Do exponents vary systematically across regions (hierarchy)?
   They vary, but not systematically with hierarchy. OUR FULL tau,
   low to high: VIShigher 2.469, VISrl 3.374, VISp 3.382, VISal
   3.410, VISl 3.453, THAL 4.123, VISam 4.371, LP 5.515, LGd 5.816,
   VISpm 6.801, LGv 6.833. The anatomical order is thalamus (LGd,
   LGv, LP) lowest, then VISp, then higher visual low to high
   (VISl, VISal, VISrl, VISam, VISpm). The measured order is
   nothing like that. LGv, a thalamic nucleus and the lowest area
   in the hierarchy, has the highest tau (6.833). VISpm, a higher
   visual area, has the second highest (6.801). VISp, the primary
   area, has the third lowest (3.382). No monotonic trend along
   the hierarchy, in FULL or in any other window.
2. Does any region sit near critical (tau about 1.5, alpha about
   its finite-range target, regression about collapse, branching
   about 1)? No. The closest region values are VIShigher FULL
   (tau 2.469, alpha 2.890) and its TASK and PASSIVE rows (tau
   2.413 and 2.325, alpha 2.843 and 2.669). Every VIShigher fit
   is rejected (final p 0.000).    Regression and
   collapse agree closely almost everywhere, but that agreement
   is generic (it holds in the controls too). The exponent
   relation residual is small for VISp (0.6 percent) and LGd
   (0.5 percent) but large for THAL (28.0 percent) and VISpm
   (28.4 percent) in FULL. Branching is Beggs 1.035 to 1.340 and
   MR 0.165 to 0.742 on non-WHOLE region rows, so it carries no
   signal here. The MR 0.94 top comes only from WHOLE degenerate
   rows. Under the v1 rule, all quotable taus are 3.908 to 4.823
   across all windows. All quotable alphas are 4.097 and 4.976,
   against exact targets 1.918 and 1.685. Under the
   spec-consistent rule every fitted exponent is quotable, and the
   closest region values are still VIShigher FULL, TASK, and
   PASSIVE (section 5). The one sub-1.5 NCC tau, THAL SPONT
   1.217, becomes 5.493 under OUR. The closest-to-critical value
   in the dataset is a rejected fit on a random control
   (section 12, item 4).
3. Does the region ordering match the known anatomical hierarchy?
   No (see item 1). It does not match firing rate either. Tau
   does not rise or fall monotonically with events per second
   across single areas: VISpm has the lowest rate (238/s) but
   the second-highest tau (6.801); LGv has a mid rate (547/s)
   but the highest tau (6.833); VIShigher has the highest rate
   (2156/s) but the lowest tau (2.469).
4. Single most informative next session or region to add? A second
   animal, not a second region: every visual area and thalamus
   in this session is already covered, and the open question is
   whether any per-region pattern replicates across animals. Best
   candidate by the same pick rule: session 1128520325 (VISp 138,
   higher visual 478, thalamus 103, Familiar, mouse 585326).
   Source: the pick rule is in `allen_pick_session.py` (bottleneck
   score is the minimum of VISp, higher-visual, and thalamic
   good-unit counts, then total units). The screen is
   `/home/reza/zfs-1tb/connectome-allen/session_pick.csv`, rank 9
   of the top 15. Session 1128520325 is the best wt/wt session
   after the used session 1079018622 (rank 5, score 105). Its
   score is 103 and its total is 2271 units.
   Within this session, the next test is the bin-width
   sensitivity (2-ms and 5-ms rasters, separate worker), because
   the duration exponent is the weak leg at 1-ms bins (item 6).
5. Per-region table: section 4 and `allen_our_results.csv`
   (116 rows, per-exponent quotability flags, NCC comparison,
   scaling metrics for every row).
6. Passive vs task-engaged splits: no consistent effect
   (section 10). Tau falls from task to passive in 7 regions and
   rises in 4; alpha falls in 8 and rises in 3. Both states sit
   far from critical.

## 16. Verdict, restated with the evidence

1. No region is near critical under OUR pipeline, by value and by
   form. The value test: the smallest region tau in any window is
   VIShigher PASSIVE 2.325 (55 percent above 1.5). The smallest
   region alpha error against its exact target is VIShigher
   PASSIVE at +39.5 percent. Under the v1 rule the only quotable
   FULL tau is VISam 4.371. Under the spec-consistent rule every
   FULL tau is quotable, but all sit at 2.469 or above.
2. The form test: the corrected final p rejects the power-law form
   on 73 of 110 tau fits and 92 of 110 alpha fits at p 0.000, and
   on 91 of 110 tau fits and 97 of 110 alpha fits below 0.05.
   Where p passes, the values are still far from critical.
3. The scaling test does not rescue criticality. Reg-vs-collapse
   passes on 109 of 109 rows, but it also passes on every control,
   so it is generic and is not quoted as support. The exponent
   relation holds closely for VISp and LGd in FULL and fails by 28
   percent for THAL and VISpm. The scaling line now has measured
   distances and positions (section 5). No region row sits near
   the critical point on the line. The closest position is
   VIShigher PASSIVE at tau 2.383. Collapse minima are sharp
   everywhere (curvature 2.17 to 355.41), including controls, so
   the identified flag does not discriminate on this data. The
   lowest curvature 2.17 sits inside the sim critical and
   subcritical band (1.84 to 2.41), so the lowest rows look
   critical-like on curvature alone.
4. The control test does not rescue criticality. Random-unit pools
   at matched rate have steeper tails than anatomical regions in
   9 of 11 cases, which shows the exponent depends on unit
   composition. Both sides sit far above 1.5.
5. The branching test does not rescue criticality. Beggs exceeds
   1.0 everywhere (1.035 to 1.340). MR tracks rate: 0.113 to 0.943
   across all rows, and 0.165 to 0.742 on non-WHOLE region rows.
   This holds on WHOLE and on controls. Neither separates regions,
   states, or controls.
6. What would change the verdict? A second animal in which a region
   returns a quotable tau within about 10 percent of 1.5. Its
   quotable alpha must sit within about 10 percent of its exact
   target. Both need final p 0.2 or more, plus a control gap in the
   same direction. Here quotable means the spec-consistent rule, and
   p 0.2 or more is a form bar, not a quotability gate. A bin-width sensitivity that moves the duration
   exponent onto its exact target would also matter, because the
   duration leg is the weak one at 1-ms bins. Neither exists in
   this session.

## 17. Limits and open items

1. One session, one animal. The hierarchy null (no trend) needs a
   second animal to test replication. Session 1128520325 is the
   pick (section 15, item 4).
2. The duration exponent is the weak leg at 1-ms bins. Durations
   concentrate at 1 to 2 ms, so the duration fit has few points
   above any range floor. The bin-width sensitivity (2-ms and
   5-ms rasters) runs in parallel and may move alpha.
3. The corrected final p rejects known-critical sim data on 2 of
   3 seeds (spec Stage 3). The p bar (0.2) is therefore strict:
   a true power law with merged avalanches can fail it. The
   verdict here does not depend on p alone (section 16, item 2),
   but a future pipeline with a merging-aware p would sharpen
   the form test.
4. The collapse curvature bar (1.5) does not discriminate on this
   data (minimum 2.17, median 54.21). The minimum 2.17 sits inside
   the sim critical and subcritical band of 1.84 to 2.41 (section 8,
   item 5). It was calibrated on sim
   and monkey data, where supercritical rows gave 1.01 to 1.37.
   Its non-discrimination here is a measurement about Allen spike
   profiles (short and steep everywhere), not a failure of the
   collapse computation.
5. OUR alpha is systematically steeper than NCC alpha (up on 7 of
   9 moving FULL regions). The cause is mechanical (fixed xmax
   at the observed max vs searched xmax, plus the 5.0 ceiling).
   Neither estimator is "right" by construction; the agreement
   cases (VISp, VISl) and the disagreement cases are both in the
   table, and the verdict is the same under either.
6. VISpm SPONT has a regression (0.974) but no collapse: fewer
   than 5 durations carry 10 avalanches or more (max duration
   8 ms). It is the only non-WHOLE row without scaling.
7. The NCC comparison p values for seeds 999 and 777 were never
   recovered from the logs where the merged table blanked them.
   The CSV leaves those NCC p cells empty and marks the source.
   NCC point estimates are not seed-stable (section 3, item 6), so
   the filled 999 and 777 values are assumed, not measured. The
   comparison values stand only because Table 3 is seed 12345 and
   the seed claims are OUR-only. The NCC p comparison at 999 and
   777 does not exist.
8. The NCC VIShigher FULL tau 1.840 is a capped non-acceptance.
   The NCC search tested 6000 candidate ranges and accepted none
   (`allen_region_results_gated.csv`, VIShigher FULL region row:
   tau_ranges_tested 6000, alpha_ranges_tested 6000). The OUR-vs-NCC
   delta +0.629 compares an OUR fit against a capped NCC non-fit.
   This does not touch the OUR verdict, since OUR 2.469 is also
   rejected.
9. Bound flags and quotability used different edges in v1. The
   refit script `at_bound()` uses 7.999. The CSV `tau_at_bound`
   and `alpha_at_bound` flags are False on all 116 rows. Yet 57
   taus and 65 alphas exceed 5.0. The v1 quotability rule killed
   rows on a 5.0 edge instead. The CSV values are unchanged in v2.
   The flags record the optimizer bound, not the v1 edge.

## 18. Files

1. `allen_our_results.csv` (116 rows, VM
   `~/workspace/connectome-neurotycho/allen_our_results.csv`, Beast
   `/home/reza/zfs-1tb/connectome-neurotycho/allen_our_results.csv`
   and `/home/reza/zfs-1tb/connectome-allen/allen_our_results.csv`):
   one row per fit, keyed by (region, window, control_kind, seed),
   with OUR values, quotability flags, scaling metrics, branching,
   and NCC comparison columns. The v2 file adds four columns:
   `tau_quotable_spec`, `alpha_quotable_spec`,
   `scaling_dist_spec`, and `scaling_pos_tau_spec`. Original
   columns are unchanged. Old MD5 b7a752ee8b60b4b0e143bb760529699a.
   New MD5 22c0af30e84b3b9965846a964aa5e47e (same on VM and Beast).
2. `ALLEN_OUR_REFIT_R1.md` (this file, v2, same three locations).
   Its own MD5 is recorded in
   `allen_our/REVIEW_RESPONSE_ALLEN_OUR_R1.md` and in
   `ITERATION_LOG.md` Round 4 section 3, since a file cannot carry
   its own hash. The v1 file is preserved as
   `ALLEN_OUR_REFIT_R1_v1.md`, MD5
   f8c8bd6a3545ae8f79624bf500ee3625. The review response is
   `allen_our/REVIEW_RESPONSE_ALLEN_OUR_R1.md`.
3. `allen_our/allen_our_refit.py` (fit script, new file; the shared
   `scripts/our_pipeline.py` and `scripts/ncc_matlab.py` were not
   edited). MD5 4fb8760fec7cd0860d9f084b385c2078 (same on VM and
   Beast). It imports the frozen our_pipeline by sha256 prefix
   f176303cc07c7a2a and asserts the hash at start.
4. `allen_our/allen_our_merge.py` (merge script, new file). MD5
   a39d1cb4709a1539d82516896a701095 (same on VM and Beast).
5. `allen_our/allen_our_analyze.py` (report analysis script, new
   file; prints every number in this report from the CSV).
6. `allen_our/details/` (116 per-row JSON files, one per fit, with
   full fit details, timings, and integrity flags).
7. `allen_our/pilot.log`, `allen_our/validate.log`,
   `allen_our/refit.log`, `allen_our/merge.log`,
   `allen_our/analysis.txt` (run logs and analysis output).
8. Inputs (unchanged, not copied): Beast
   `/home/reza/zfs-1tb/connectome-allen/rasters/` (140 files),
   `allen_region_results_merged.csv` (NCC comparison source),
   `allen_region_results_gated.csv` (log-recovered NCC values).
9. Files NOT touched, as ordered: `fss_monkey.json`,
   `fss_monkey_results.csv`, stage-2b work, round-3 diagnosis
   files, `scripts/our_pipeline.py`, `scripts/ncc_matlab.py`,
   `rasters_2ms/`, `rasters_5ms/`.
