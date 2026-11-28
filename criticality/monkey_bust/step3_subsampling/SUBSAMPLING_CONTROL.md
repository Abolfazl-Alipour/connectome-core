# Subsampling control (step 3, Worker 3)

Date: Nov 28, 2026. Question: how much of the monkey-vs-critical gap is
just subsampling (128 channels observed out of a large network), and is
the monkey still subcritical once that effect is removed?

## 0. Verdict

1. The subsampling effect at criticality (full 1014 units to 128 units,
   sigma = 1.0) is large: tau steepens 1.196 to 1.440 (+0.244), the
   one-step MR falls 0.958 to 0.808 (-0.150), mean avalanche size falls
   76.0 to 18.5 (4.1x smaller). Subsampling alone moves every headline
   number a long way toward the monkey values. It does not close the gap.
2. The monkey (awake whole128, per-condition ICA, threshold 4 SD) is
   steeper and lower than the subsampled critical sim on every metric
   that separates regimes, with non-overlapping ranges: tau 2.411 vs
   1.440, alpha 2.868 vs 1.647, MR 0.420 vs 0.808, mean size 2.03 vs
   18.5. The monkey is subcritical even after accounting for
   subsampling.
3. The monkey is beyond even the subsampled SUBCRITICAL sim (sigma =
   0.9) on the same three metrics: tau 2.411 vs 1.902, MR 0.420 vs
   0.629, mean size 2.03 vs 3.84, all non-overlapping. On the matched
   sim ladder the monkey sits below sigma = 0.9.
4. Two metrics do NOT separate monkey from subsampled critical and
   must not be quoted as evidence either way: collapse gamma (monkey
   1.425 vs sim 1.414, identical) and the exponent relation (monkey
   passes at 3.7% on seed means while the known-critical full sim fails
   at 202.8%). The scaling-line distance separates on the mean (monkey
   0.456 vs sim 0.104) but is not a clean criticality test: the
   known-critical full sim is itself 0.289 off the mean-field line.
5. RECORD CORRECTION (flagged, section 5): the record's "Allen sits ON
   the line (0.016-0.233)" is true only for the data-derived line
   (slope 1.218). Recomputed on the mean-field line (slope 2.0, the
   line the monkey distances use), Allen is on average FARTHER from
   the line (mean 1.007) than the monkey awake mean (0.456). The
   Allen-monkey contrast reverses on a common footing. The stored
   Allen numbers verify exactly under their own definition.

## 1. Method

Full-1014 branching rasters at sigma 0.9/1.0/1.1 x seeds 1/2/3 were
REGENERATED from the saved cascade summaries (SCORE_SUBSET_R1.md
method: adjacency real-1014, p and n_steps from details/*.json, seed,
synth_common.branching_raster) and verified bit-exact against
cascades/*.npz (sizes array-equal, durations array-equal, mean
offspring equal). All 9 cells verified True, 0 errors. Every raster
was fitted with our_pipeline.fit_row_ours (seed=0), the fixed pipeline.
Five random 128-unit subsets (subset seeds 2001-2005, same 5 index
sets for every sigma x seed) were fitted the same way: 45 subset
cells. The s-core-as-subset numbers are reference rows copied from
branching_connectome_r1_score_subset.csv (same regeneration method and
fit, not recomputed here), flagged source=reference in the CSV.
Pool(4). Runner: run_subsampling.py; analysis: analyze_subsampling.py.

SEED CORRECTION: the task brief said seeds 12345/999/777. Those seeds
do not exist in branching_connectome_r1.csv, details/, or cascades/
for the real-1014 run; the recorded seeds are 1, 2, 3 (12345/999/777
are the Allen NCC seeds). This run used the recorded inputs 1/2/3.
p per sigma: 0.9 -> 0.0260595651, 1.0 -> 0.02843289,
1.1 -> 0.0348912054; n_steps 40000 in all cells.

## 2. Full-raster reproduction check (task a)

The regenerated full rasters reproduce branching_connectome_r1.csv
EXACTLY (max abs difference 0.0 on tau, alpha, mean size, MR, and the
branching parameter sigma, all 9 cells). Seed means at sigma 1.0:
tau 1.196, alpha 2.038, mean size 76.0, MR 0.958, branching parameter
sigma 1.222, gamma_collapse 2.070, collapse error 0.021. This matches
the brief values and the SCORE_SUBSET_R1.md table. No mismatch; the
run proceeded on verified rasters.

Full-raster seed means (3 seeds per cell):

| sigma | tau | alpha | MR | branching param. sigma | mean size | gamma_collapse | collapse error | exp-rel resid (seed-mean) | scaling dist (MF) |
|---|---|---|---|---|---|---|---|---|---|
| 0.9 | 1.486 | 2.193 | 0.898 | 1.382 | 11.4 | 2.107 | 0.023 | 22.6% | 0.099 |
| 1.0 | 1.196 | 2.038 | 0.958 | 1.222 | 76.0 | 2.070 | 0.021 | 202.8% | 0.289 |
| 1.1 | - | - | 0.992 | 1.009 | 424,649 | - | - | - | - |

"-" at 1.1: 6/25/9 avalanches only (endemic regime, one giant
avalanche spanning the raster), below the 500-avalanche gate, so no
exponents. Mean size is the endemic mean, not avalanche statistics.

## 3. Subsampling effect size, full 1014 to 128 units, sigma = 1.0

Random-128 seed means (15 cells = 5 subsets x 3 seeds):

| metric | full 1014 | random 128 | change |
|---|---|---|---|
| tau | 1.196 (1.142-1.295) | 1.440 (1.350-1.495) | +0.244 steeper |
| alpha | 2.038 (2.028-2.044) | 1.647 (1.570-1.802) | -0.391 |
| MR (one-step) | 0.958 (0.957-0.959) | 0.808 (0.773-0.829) | -0.150 |
| branching param. sigma (Beggs) | 1.222 (1.217-1.230) | 1.301 (1.272-1.318) | +0.079 (UP, opposite to MR) |
| mean size | 76.0 (74.8-77.3) | 18.5 (14.3-21.7) | 4.1x smaller |
| mean-size 95% CI (mean of per-cell) | (61.4, 91.5) | (16.4, 20.8) | no overlap |
| gamma_collapse | 2.070 (2.00-2.14) | 1.414 (1.37-1.47) | -0.656 |
| collapse error | 0.021 (0.016-0.026) | 0.0089 (0.007-0.012) | -0.012 |
| exp-rel resid (seed-mean) | 202.8% | 6.7% | fails -> passes |
| scaling dist (MF line) | 0.289 (0.196-0.340) | 0.104 (0.021-0.133) | closer to the line |
| scaling position (MF line) | 1.016 | 0.775 | -0.241 |
| n_avalanches | 5,113 | 2,739 | -46% |
| n_events | 388,439 | 50,384 | 7.7x fewer (1014/128 = 7.9 expected) |

Per-subset means at sigma 1.0 (spread across the 5 subsets): tau
1.386-1.478, mean size 14.7-20.9, MR 0.779-0.825. Subset identity
moves tau by about 0.09; the full-to-128 shift (+0.244) is about 3x
that spread, so the effect is real, not subset noise.

Notes on the effect: (1) MR and the Beggs branching parameter move in
OPPOSITE directions under subsampling (MR down 0.150, Beggs up 0.079),
so they are not interchangeable subsampling corrections; MR is the one
that falls. (2) Subsampling makes the exponent relation PASS (6.7%)
on the known-critical sim that fails it at full size (202.8%), because
tau moves away from 1 and (alpha-1)/(tau-1) stops exploding. The
relation cannot be used as a criticality detector here. (3)
Subsampling moves the point CLOSER to the mean-field scaling line
(0.289 to 0.104). Distance to that line is therefore not a
subsampling-corrected criticality test on this pipeline either.

Reference: the s-core as a subset of the full run at sigma 1.0 (152
nodes, from branching_connectome_r1_score_subset.csv): tau 1.188,
alpha 1.614, MR 0.933, mean size 60.6, branching parameter sigma
1.169, scaling dist 0.107. It matches the FULL network, not the
isolated s-core (tau 1.376, mean size 32.5). A connected core subset
inherits the whole system; a random 128-unit subset shows the pure
subsampling steepening (tau 1.440). Subset identity matters: quoting a
subset tau without saying which subset is meaningless.

## 4. Regimes still separate after subsampling (task c)

Random-128 seed means:

| sigma | tau | alpha | MR | mean size | gamma_collapse | scaling dist (MF) | n_avalanches |
|---|---|---|---|---|---|---|---|
| 0.9 | 1.902 (1.767-2.089) | 2.234 (2.025-2.391) | 0.629 (0.559-0.671) | 3.84 (3.05-4.40) | 1.355 | 0.255 (0.158-0.391) | 2,772 |
| 1.0 | 1.440 (1.350-1.495) | 1.647 (1.570-1.802) | 0.808 (0.773-0.829) | 18.5 (14.3-21.7) | 1.414 | 0.104 (0.021-0.133) | 2,739 |
| 1.1 | - | - | 0.942 (0.932-0.947) | 132,074 (40,552-289,284) | - | - | 5.1 (2-13) |

Mean size separates all three regimes with no overlap (3.8 vs 18.5 vs
132,074). MR separates all three with no overlap (0.63 vs 0.81 vs
0.94). Tau separates 0.9 from 1.0 with no overlap (1.90 vs 1.44); 1.1
has no exponents (endemic). The subsampling effect is not
regime-specific: it steepens tau and drops MR at both 0.9 and 1.0, and
the regimes stay separated afterwards.

## 5. Scaling-line distances (task d)

Definition (QUASICRITICALITY_R1.md): mean-field line alpha - 1 =
2*(tau - 1); distance = |alpha - 1 - 2*(tau - 1)| / sqrt(5); position
= ((tau - 1) + 2*(alpha - 1)) / sqrt(5).

Monkey whole128, per-condition ICA, threshold 4 SD
(mr_percondition/avalanche_fits.csv + mr_results.csv, read-only; tau
and alpha are our_pipeline.fit_row_ours, MR is our one-step MR):

| set | tau | alpha | MR | mean size | scaling dist (MF) | scaling pos (MF) |
|---|---|---|---|---|---|---|
| awake (8 rows) | 2.411 (2.213-2.803) | 2.868 (2.568-3.808) | 0.420 (0.309-0.515) | 2.03 (1.64-2.40) | 0.456 (0.119-0.800) | 2.302 |
| all 20 rows | 2.422 (2.081-2.878) | 2.951 (2.335-4.045) | 0.417 (0.190-0.567) | 2.05 (1.34-2.95) | 0.420 (0.018-0.800) | 2.381 |

Record check, monkey: the brief said MR 0.19-0.57 and tau whole128
2.08-2.88. Verified: all-20 MR 0.190-0.567, tau 2.081-2.878. The
record's "0.32-0.86 off the line" is NOT the range of this dataset:
on this dataset the awake range is 0.119-0.800 (mean 0.456), and one
awake row (20120719KT awake_open) sits 0.119 from the line. The 0.32
and 0.86 are the QUASICRITICALITY_R1 accepted-tail-fit MEANS (0.320
uncleaned core, 0.864 cleaned best-practice) on different datasets
with a p/xmin gate. Same order of magnitude, different quantity; the
record's range does not describe the per-condition whole128 awake
rows.

Record check, Allen (allen_region_results.csv, 36 quotable rows of
70; tau/alpha are the NCC-comparison fits, seed 12345):

1. The stored scaling_dist column uses the DATA-DERIVED line, slope
   m_ref = 1.218 (VIShigher FULL inv_svz_reg; allen_summarize.py).
   Recomputing the stored values from tau/alpha with slope 1.218
   reproduces them exactly (mean 0.438, range 0.000-2.370). The cited
   regions verify exactly: VISl 0.032-0.085, VISal TASK 0.047 / SPONT
   0.092 / PASSIVE 0.133, VISam PASSIVE 0.016 / TASK 0.092, VISp TASK
   0.027, VIShigher TASK 0.042 / SPONT 0.084 / FULL 0.180 / PASSIVE
   0.233, THAL FULL 0.126 / TASK 0.123, VISrl FULL 0.144.
2. On the COMMON mean-field footing (slope 2.0), the same 36 rows give
   mean distance 1.007 (range 0.000-1.974). The cited regions
   recompute to: VISl TASK 0.943, VISal TASK 0.865, VISam PASSIVE
   1.130, VISp TASK 0.953, VIShigher TASK 0.447, VIShigher FULL 0.167,
   THAL FULL 1.181, VISrl FULL 0.803, VISrl SPONT 0.066. Only 3 of
   the 36 rows are within 0.1 of the mean-field line.
3. DISCREPANCY FLAGGED: the record's "Allen sits ON the line" and
   "monkey sits 0.32-0.86 OFF the line" use DIFFERENT lines (Allen
   1.218, monkey 2.0). On one common line, Allen (mean 1.007) is
   farther from the line than monkey awake (mean 0.456). The
   Allen-monkey contrast in the record does not survive a common
   footing and must not be quoted as stated.
4. Further caveats on the Allen numbers: the full 36-row stored range
   is 0.000-2.370, not 0.016-0.233 (the record cites the closest
   regions); one 0.000 row is degenerate (VIShigher FULL tau = 1.0,
   alpha = 1.0); several alphas sit at the 5.0 ceiling (THAL, VISam);
   and these are NCC exponents, while the OUR refit found zero
   quotable rows (ALLEN_OUR_REFIT_R1.md). The Allen scaling-line
   evidence rests on NCC fits the OUR pipeline does not reproduce as
   quotable.

Sim scaling-line distances (mean-field, for the common footing):
full critical 0.289 (0.196-0.340), subsampled critical 0.104
(0.021-0.133), subsampled subcritical (0.9) 0.255 (0.158-0.391),
s-core-as-subset critical 0.107. The known-critical full sim is
0.289 off the mean-field line, so distance from that line does not
by itself certify or reject criticality on this pipeline.

## 6. Comparison table and verdict (task e)

Seed means. Monkey: awake whole128 (8 rows). Sim: random-128
subsets (15 cells) and full raster (3 seeds), sigma = 1.0.

| metric | monkey whole128 (awake) | subsampled critical sim (128, sigma 1.0) | full sim (1014, sigma 1.0) |
|---|---|---|---|
| tau | 2.411 (2.213-2.803) | 1.440 (1.350-1.495) | 1.196 (1.142-1.295) |
| alpha | 2.868 (2.568-3.808) | 1.647 (1.570-1.802) | 2.038 (2.028-2.044) |
| MR (one-step) | 0.420 (0.309-0.515) | 0.808 (0.773-0.829) | 0.958 (0.957-0.959) |
| branching param. sigma (Beggs) | 1.223 (1.159-1.262) | 1.301 (1.272-1.318) | 1.222 (1.217-1.230) |
| mean size | 2.03 (1.64-2.40) | 18.5 (14.3-21.7) | 76.0 (74.8-77.3) |
| gamma_collapse | 1.425 (1.30-1.50) | 1.414 (1.37-1.47) | 2.070 (2.00-2.14) |
| collapse error | 0.0170 (0.006-0.025) | 0.0089 (0.007-0.012) | 0.021 (0.016-0.026) |
| exp-rel resid (seed-mean) | 3.7% | 6.7% | 202.8% |
| scaling-line dist (MF) | 0.456 (0.119-0.800) | 0.104 (0.021-0.133) | 0.289 (0.196-0.340) |
| scaling-line pos (MF) | 2.302 (1.944-3.081) | 0.775 (0.686-0.937) | 1.016 (0.997-1.051) |
| n_avalanches | 10,795 | 2,739 | 5,113 |

Key question, answered: YES, the monkey is steeper and lower than
the subsampled critical sim. Tau is +0.97 steeper (ranges do not
overlap; the lowest monkey tau, 2.213, is far above the highest
subsampled-critical tau, 1.495). Mean size is 9.1x smaller (ranges do
not overlap). MR is 0.39 lower (ranges do not overlap). The monkey
also sits below the subsampled subcritical (sigma 0.9) sim on all
three: tau 2.411 vs 1.902 (monkey min 2.213 > sim max 2.089), MR
0.420 vs 0.629 (monkey max 0.515 < sim min 0.559), mean size 2.03 vs
3.84 (monkey max 2.40 < sim min 3.05). After the subsampling
correction, the monkey is subcritical, below sigma = 0.9 on the
matched ladder.

What does NOT separate (do not over-claim): collapse gamma is
identical (1.425 vs 1.414); collapse error ranges overlap; the
exponent relation passes on the monkey (3.7%) and on the subsampled
critical sim (6.7%) while failing on the known-critical full sim
(202.8%), so it tracks tau-near-1, not criticality; the scaling-line
distance separates on the mean (0.456 vs 0.104, ranges barely touch:
monkey min 0.119 vs sim max 0.133) but the full critical sim is
itself 0.289 off the line, so distance alone is not a criticality
certificate.

## 7. Caveats

1. This ladder corrects for the NUMBER of observed channels (128),
   not for the measurement type. The sim is a spike raster; the
   monkey numbers are thresholded ECoG field data (4 SD, per-condition
   ICA). A field-vs-spike difference is not corrected here; that is
   the detection step's territory (Varley recipe on field data).
2. Recording lengths differ (sim 40 s, 40,000 bins; monkey about 890
   s per row). Mean size is per avalanche so length does not bias it
   directly, but the monkey has about 4x more avalanches per row
   (10,795 vs 2,739), so its fit is the more precise of the two.
3. The 1.1 cells have no exponents anywhere (full or subset): the
   endemic regime is identified by mean size and MR, not by tau.
4. The Beggs branching parameter does not behave like MR under
   subsampling (up on random subsets, down on the s-core subset), so
   it must not be used as a subsampling-corrected criticality
   readout. MR is the stable one (monotone in sigma at every size:
   full 0.898/0.958/0.992; random-128 0.629/0.808/0.942).
5. p-values are diagnostic only (standing rule) and are in the CSV;
   no gate in this report uses them.

## 8. Files

- subsampling_control.csv (63 rows: 9 full + 45 random-128 + 9
  s-core reference; all metrics per row, own_* columns mirror
  branching_connectome_r1.csv, plus exp_rel_resid, scaling_dist_mf,
  scaling_pos_mf, regen_verified, repro_vs_r1_maxdiff, source)
- details_run/sub_real-1014_r<sigma>_s<seed>.json (9 files: p,
  n_steps, regen_verified, repro_vs_r1_maxdiff, full + 5 subset
  fit rows and details)
- run_subsampling.py (runner, Pool(4), idempotent via detail JSONs)
- analyze_subsampling.py (seed means, monkey/Allen verification)
- probe_timing.py, probe_timing.log, run_subsampling.log,
  analyze_subsampling.log (logs)
- SUBSAMPLING_CONTROL.md (this report)
- ITERATION_LOG_ENTRY.md (log entry for the coordinator)

Sources (all read from files, nothing copied from the brief without
verification): branching_connectome_r1.csv (258 rows),
branching_connectome_r1_score_subset.csv (15 rows),
cascades/real-1014_r*.npz, details/real-1014_r*.json,
mr_percondition/mr_results.csv + avalanche_fits.csv (60 cells),
connectome-allen/allen_region_results.csv (70 rows),
SCORE_SUBSET_R1.md, QUASICRITICALITY_R1.md, ALLEN_OUR_REFIT_R1.md.
