# Monkey Criticality or Bust: final verdict

Date: 2026-11-28. Worker 4 (final verdict).
Program: Monkey Criticality or Bust. Steps 1, 2, and 3 complete and verified by
the coordinator; every headline number below was recomputed by Worker 4 from
the step CSVs (script `monkey_bust/verify_headlines.py`,
log `monkey_bust/verify_headlines.log`). Nothing is copied from the brief.
Terminology: the number is the branching parameter sigma (Beggs and Plenz 2003).
No new term is introduced anywhere in this report.

## 1. Verdict: (b) THE DATA IS NOT CRITICAL

**The Varley criticality claim does not hold on this monkey ECoG data with a
validated pipeline.**

The best validated pipeline is the Path B gate passer: matched filter plus
peak detection, empirical SD scale, 3.0 SD, applied to the real monkey data
with per-condition ICA cleaning and the real MNE filter. Under that pipeline
the awake whole128 data reads:

1. tau 2.516 (range 2.315 to 2.851, n = 8 scans), against the critical target of about 1.5.
2. One-step branching ratio MR 0.409 (range 0.311 to 0.499), against the critical target of 1.0.
3. Mean avalanche size 1.84 (range 1.54 to 2.13), against 18.50 for the matched subsampled critical simulation and about 65 for the true critical raster at 128 channels.
4. Alpha 2.800 (range 2.651 to 3.037), against about 2.0.

The decisive comparison is the subsampling ladder (Step 3), which corrects for
the 128-channel observation. The monkey numbers sit below even the subsampled
SUBCRITICAL simulation (branching parameter sigma 0.9) on all three decisive
measures, with non-overlapping ranges:

| Measure | Monkey awake, matched filter 3.0 SD (n = 8) | Subsampled-128 critical sim, sigma 1.0 (n = 15) | Subsampled-128 subcritical sim, sigma 0.9 (n = 15) | Full-1014 critical sim, sigma 1.0 (n = 3) | Critical target |
|---|---|---|---|---|---|
| tau | 2.516 [2.315, 2.851] | 1.440 [1.350, 1.495] | 1.902 [1.766, 2.089] | 1.196 [1.142, 1.295] | about 1.5 |
| MR | 0.409 [0.311, 0.499] | 0.808 [0.773, 0.829] | 0.629 [0.559, 0.670] | 0.958 [0.957, 0.960] | 1.0 |
| Mean size | 1.84 [1.54, 2.13] | 18.50 [14.27, 21.66] | 3.84 [3.05, 4.40] | 75.97 [74.75, 77.33] | large (true about 65 at 128 channels) |
| Alpha | 2.800 [2.651, 3.037] | 1.647 [1.570, 1.802] | 2.234 [2.025, 2.391] | 2.038 [2.028, 2.044] | about 2.0 |

The monkey is steeper (tau higher by 1.08), lower (MR lower by 0.40), and
smaller (mean size 10 times smaller) than the subsampled critical simulation.
Against the subsampled subcritical simulation it is still steeper by 0.61 in
tau, lower by 0.22 in MR, and smaller by a factor of 2 in mean size. On the
matched ladder the monkey reads below sigma 0.9: subcritical, not critical,
not near-critical.

No method moves the data toward criticality. The baseline Varley 4.0 pipeline
gives tau 2.411, MR 0.420, mean size 2.03. The best threshold (Varley 2.5)
moves the data AWAY (tau 2.888, alpha 3.738, mean size 2.70, raster saturated
at 208,224 events per scan over all 20 scans). The matched filter at 4.0 SD
gives tau 2.473, MR 0.411, mean size 1.87, nearly unchanged from baseline.
The verdict is therefore not a property of one pipeline: four methods, two
thresholds each, all read subcritical, and the best validated pipeline reads
subcritical on tau, MR, and mean size.

This report does NOT say "Varley lied". That claim would require proving the
data cannot be critical under ANY validated pipeline, which is not proven.
What is proven is narrower and is stated exactly: with the best pipeline that
passes the Path B gate, and after correcting for subsampling to 128 channels,
the monkey awake data reads subcritical on tau, MR, and mean size, with
non-overlapping ranges against the matched critical simulation. Section 7
states what would be needed to overturn this verdict.

![Decisive comparison](figures/fig_decisive_comparison.png)

Figure: `monkey_bust/figures/fig_decisive_comparison.png`, built by
`monkey_bust/figures/make_decisive_comparison.py` from the recomputed means
and ranges in the table above. Error bars are min-max ranges, not standard
errors.

## 2. Step 1A: threshold sweep on Path B sims (36 rows)

File: `monkey_bust/step1_threshold/pathb_threshold_sweep.csv`
(4 thresholds x 3 sigma values x 3 seeds; Path B pulse sims, seeds 12345/999/777).
Runner: `monkey_bust/step1_threshold/run_pathb_threshold_sweep.py`.
Report: `monkey_bust/step1_threshold/PATHB_THRESHOLD_SWEEP.md`.

Bars. Gate bar: critical tau within 10 percent of 1.5 on all 3 seeds; critical
alpha within 10 percent of the exact target on all 3 seeds; mean-size 95
percent CIs non-overlapping across subcritical, critical, and supercritical on
every seed. Program bar (stricter): critical alpha within about 5 percent of
the exact target AND detected mean size within about 20 percent of true, all
3 seeds. Table below is the critical leg only (sigma 1.0, n = 3 seeds each);
true mean size is the true raster mean size (counts form in brackets).

| Threshold | tau, mean [range] | Alpha error, mean [range] | Mean size, mean [range] | True mean size, mean [range] | Recall, mean | Gate | Program |
|---|---|---|---|---|---|---|---|
| 2.0 SD | 2.068 [1.997, 2.129] | +49.4% [+37.0, +57.5] | 4.99 [4.07, 5.71] | 65.78 [60.40, 68.87] (counts 71.23 [65.45, 74.17]) | 0.623 | FAIL | FAIL |
| 2.5 SD | 1.504 [1.431, 1.542] | +8.5% [+8.0, +9.3] | 12.49 [10.18, 13.70] | 65.78 [60.40, 68.87] | 0.623 | PASS | FAIL |
| 3.0 SD | 1.498 [1.431, 1.574] | +12.9% [+4.3, +18.4] | 17.68 [16.30, 18.44] | 65.78 [60.40, 68.87] | 0.623 | FAIL | FAIL |
| 4.0 SD | 1.554 [1.546, 1.563] | +14.8% [+13.7, +15.4] | 18.58 [17.41, 19.22] | 65.78 [60.40, 68.87] | 0.622 | FAIL | FAIL |

Findings, recomputed:

1. Recall is FLAT at 0.62 at every threshold (0.622 at 4.0, 0.623 at 2.0, 2.5, and 3.0, sigma 1.0). Lowering the threshold recovers zero additional true spikes.
2. The loss is segment merging, threshold-independent: segment merge loss is 0.733 at criticality at every threshold (several true spikes fall inside one mean-crossing segment and only one event can come out of it).
3. Thr 4.0 reproduces the baseline exactly. Thr 2.5 is the best threshold and the only gate passer, but it fails the program bar on both legs (alpha error +8.0 to +9.3 percent, above the 5 percent leg; mean size 10.2 to 13.7, 14 to 19 percent of true).
4. At thr 2.5 the subcritical leg is wrecked: alpha 4.96 (range 4.94 to 5.00) at sigma 0.9, mean size 1.91. The gate pass at 2.5 is bought by fragmenting avalanches, not by recovering signal: detected avalanche count at criticality rises from 2,810 to 2,972 (thr 4.0) to 4,368 to 5,154 (thr 2.5), and mean size falls.
5. No threshold passes both bars. The threshold is a dead knob for detection; it only trades precision for false positives (precision falls from 0.97 at 4.0 to 0.55 to 0.66 at 2.0, sigma 1.0).

## 3. Step 1B: alternative detection methods on Path B sims (117 rows)

File: `monkey_bust/step1_methods/pathb_methods.csv`
(5 methods x 3 thresholds x 3 sigma values x 3 seeds, minus truth rows).
Runner: `monkey_bust/step1_methods/run_pathb_methods.py`.
Report: `monkey_bust/step1_methods/PATHB_METHODS.md`.
Table below is the critical leg only (sigma 1.0, n = 3 seeds each).

| Method | Thr | tau, mean [range] | Alpha error, mean [range] | Mean size, mean [range] | Recall, mean [range] | Precision, mean [range] | Gate | Program |
|---|---|---|---|---|---|---|---|---|
| Matched filter, empirical SD | 3.0 SD | 1.466 [1.458, 1.478] | +7.0% [+6.4, +7.7] | 15.75 [14.98, 16.39] | 0.479 [0.476, 0.484] | 0.929 [0.927, 0.932] | PASS | FAIL |
| Matched filter, empirical SD | 4.0 SD | 1.472 [1.463, 1.477] | +7.7% [+7.4, +8.0] | 15.02 [14.67, 15.54] | 0.466 [0.461, 0.476] | 0.927 [0.924, 0.931] | PASS | FAIL |
| Matched filter, empirical SD | 2.5 SD | 1.469 [1.462, 1.482] | +22.3% [+6.7, +52.3] | 15.69 [14.91, 16.30] | 0.480 [0.477, 0.484] | 0.929 [0.927, 0.932] | FAIL (seed-unstable alpha) | FAIL |
| Matched filter, MAD SD (diagnostic) | 3.0 SD | 1.495 [1.473, 1.511] | +9.7% [+7.5, +11.8] | 4.14 [3.59, 4.44] | 0.480 | 0.735 | FAIL | FAIL |
| Peak detection (find_peaks) | 4.0 SD | 1.554 [1.546, 1.562] | +14.8% [+13.7, +15.4] | 18.58 [17.41, 19.23] | 0.622 [0.619, 0.623] | 0.972 [0.970, 0.972] | FAIL | FAIL |
| Threshold plus binarize, no coherence (R step omitted) | 3.0 SD | 1.436 [1.429, 1.447] | +24.8% [+8.4, +37.1] | 356.80 [325.28, 381.57] | 1.000 | 0.650 [0.639, 0.657] | FAIL | FAIL |
| Threshold plus binarize, no coherence (R step omitted) | 4.0 SD | 1.442 [1.431, 1.453] | +22.2% [+9.0, +33.0] | 332.92 [312.80, 348.00] | 0.999 [0.998, 1.000] | 0.738 [0.724, 0.747] | FAIL | FAIL |
| Truth (true raster, ceiling) | - | 1.445 [1.438, 1.456] | -2.3% [-3.1, -1.1] | 65.78 [60.40, 68.87] | 1.000 | 1.000 | PASS | PASS |

Findings, recomputed:

1. Matched filter plus peak detection (empirical SD) is the first method to pass the Path B gate, at 3.0 SD and at 4.0 SD. Best is 3.0 SD: smallest alpha errors (+6.4 to +7.7 percent) and most seed-stable tau (1.458 to 1.478).
2. It still FAILS the program bar, on both legs: alpha error +6.4 to +7.7 percent (just misses the 5 percent leg) and mean size minus 76 to minus 77 percent of true (15.0 to 16.4 against true 65.4 to 74.2 counts), far from the 20 percent leg.
3. The gate pass comes from a WORSE detector: recall 0.48, the worst of the peak methods (Varley baseline 0.62). The gate bar alone can certify a worse detector; the program bar exists for this reason.
4. Peak detection equals the baseline Varley rule to about 3 decimals (tau 1.554 vs 1.554, recall 0.622 vs 0.622 at 4.0 SD, sigma 1.0). The R coherence step adds nothing on these sims, and positive-only peak picking changes nothing because negative lobes never cross threshold.
5. Threshold plus binarize without coherence recovers recall (about 1.0) but is seed-unstable on alpha (+9 to +33 percent across seeds at 4.0 SD; +8 to +37 percent at 3.0 SD) and inflates mean size to about 5 times true (333 to 357 against 65.8). It trades one failure for another.
6. Truth passes the program bar (alpha error -1.1 to -3.1 percent, mean size exact), so the fit and the avalanche definition are NOT the problem. The failure is in detection.
7. Mechanism: the threshold is a dead knob because Z at true spikes is far above any threshold (median 12.13 SD at sigma 1.0 seed 12345; 10.1 to 12.1 SD across all 9 cells). The failure is peak merging: same-channel ISI median 6 ms against a 7 ms pulse width above 4 SD, so nearby true spikes merge into one detected peak.

Carried forward to Step 2: matched filter plus peak detection, empirical SD scale, 3.0 SD (gate passer, smallest alpha errors), plus 4.0 SD as the second gate passer, plus Varley 2.5 SD as the best threshold from Step 1A.

## 4. Step 2: gate passers on the real monkey data (240 rows)

File: `monkey_bust/step2_monkey/threshold_sweep.csv`
(4 methods x 20 scans x 3 subnetworks). Runner:
`monkey_bust/step2_monkey/run_step2_monkey.py`.
Report: `monkey_bust/step2_monkey/STEP2_THRESHOLD_SWEEP.md`.
Means table: `monkey_bust/step2_monkey/means_by_method.csv`.
Figures: `monkey_bust/step2_monkey/fig_tau_vs_method.png`,
`fig_mr_vs_method.png`, `fig_meansize_vs_method.png`.
Table below is awake whole128 (n = 8 scans: 4 days x awake closed/open),
recomputed from the raw CSV; all-20-scan means are in `means_by_method.csv`
and agree with these to rounding.

| Method | tau, mean [range] | Alpha, mean [range] | MR, mean [range] | Mean size, mean [range] | Events/scan, mean [range] | Gamma collapse (n) | Collapse error, mean [range] (n) | Scaling rel diff, mean |
|---|---|---|---|---|---|---|---|---|
| Varley 4.0 (baseline) | 2.411 [2.213, 2.803] | 2.868 [2.568, 3.808] | 0.420 [0.309, 0.515] | 2.03 [1.64, 2.40] | 22,116 [14,190, 30,231] | 1.496 (n = 7) | 0.0061 [0.0026, 0.0103] (n = 7) | 0.044 |
| Varley 2.5 | 2.888 [2.116, 3.751] | 3.738 [3.145, 4.334] | 0.514 [0.457, 0.572] | 2.70 [2.43, 3.09] | 223,046 [172,564, 250,649] | 1.438 (n = 20, all scans) | - | 0.020 |
| Matched filter 3.0 | 2.516 [2.315, 2.851] | 2.800 [2.651, 3.037] | 0.409 [0.311, 0.499] | 1.84 [1.54, 2.13] | 24,089 [17,929, 30,667] | 1.475 (n = 8) | 0.0045 [0.0035, 0.0063] (n = 8) | 0.032 |
| Matched filter 4.0 | 2.473 [2.270, 2.877] | 2.839 [2.606, 3.314] | 0.411 [0.262, 0.522] | 1.87 [1.41, 2.20] | 5,348 [2,720, 8,103] | - | - | 0.037 |

Targets: tau about 1.5, MR 1.0, mean size large (sim critical truth about 65).

Findings, recomputed:

1. NO method moves the data toward criticality. The matched filter at 3.0 SD, the best validated pipeline, gives tau 2.516, alpha 2.800, MR 0.409, mean size 1.84: almost unchanged from the Varley 4.0 baseline (tau 2.411, alpha 2.868, MR 0.420, mean size 2.03). At 4.0 SD it gives tau 2.473, alpha 2.839, MR 0.411, mean size 1.87.
2. Varley 2.5 moves AWAY: tau 2.888, alpha 3.738, MR 0.514, mean size 2.70, with a saturated raster (208,224 events per scan averaged over all 20 scans; 223,046 per scan awake, 11.14 times baseline). Lowering the threshold floods the raster with false positives, exactly as Step 1A predicted.
3. Matched filter 4.0 goes nearly silent on quiet anesthetized scans: 4,664 events per scan on average, range 279 to 9,472, and tau is estimable on only 2 of the 4 anesthetized scans. The 4.0 SD threshold on the matched-filter output is too high for quiet scans.
4. The matched-filter empirical SD varies about 3-fold across scans (32.76 to 96.61, 20 distinct per-scan values), so the 3.0 SD threshold is a different absolute level on every scan. The detector is not calibrated across scans.
5. FPN stays furthest from criticality under every method (all-20-scan means: tau 3.186 to 3.452, MR 0.126 to 0.249; awake means: tau 3.361 to 3.950, MR 0.128 to 0.233). FTN sits between FPN and whole128. No subnetwork separates toward criticality.
6. No condition separates under any method. Whole128 anesthetized under matched filter 3.0 gives tau 2.477, MR 0.417, mean size 2.28; recovery closed gives tau 2.326, MR 0.468, mean size 2.15. Awake, anesthetized, and recovery overlap on every measure under every method.
7. Collapse and scaling-relation numbers do not rescue the data. Matched filter 3.0 awake whole128: gamma collapse 1.475, collapse error 0.0045, scaling rel diff 0.032. These look good, but at mean size 1.84 the collapse is nearly vacuous (most avalanches are singletons, so profiles trivially coincide), and the known-critical simulation itself has a LARGER collapse error (0.029 full, 0.036 subsampled). Collapse quality does not separate monkey from critical here; tau, MR, and mean size do.

![Tau vs method](step2_monkey/fig_tau_vs_method.png)
![MR vs method](step2_monkey/fig_mr_vs_method.png)
![Mean size vs method](step2_monkey/fig_meansize_vs_method.png)

Figures reused from Step 2 (box plus day dots per subnetwork). No Step 2 figure was rebuilt.

## 5. Step 3: subsampling control (63 rows)

File: `monkey_bust/step3_subsampling/subsampling_control.csv`
(9 full-1014 rows plus 54 subset rows: 6 subsets x 3 sigma values x 3 seeds).
Runner: `monkey_bust/step3_subsampling/run_subsampling.py`.
Report: `monkey_bust/step3_subsampling/SUBSAMPLING_CONTROL.md`.
Branching sims on the real 1014-node graph, seeds 1, 2, 3 (see correction 1 in
Section 6). The ladder numbers below are the RANDOM-128 subsets only
(5 random subsets x 3 seeds, n = 15 per sigma). The sixth subset,
`score152_ref`, is a 152-node reference subset, not a random 128 draw, and is
excluded; it behaves almost like the full network (sigma 1.0: tau 1.188,
MR 0.933, mean size 60.59) and including it would understate the subsampling
effect (n = 18 means would be tau 1.398, MR 0.829, mean size 25.52 at
sigma 1.0). Either way the verdict in Section 1 is unchanged.

| Row | tau, mean [range] | Alpha, mean [range] | MR, mean [range] | Mean size, mean [range] |
|---|---|---|---|---|
| Full-1014, sigma 0.9 (n = 3) | 1.486 [1.460, 1.502] | 2.193 [2.141, 2.273] | 0.898 [0.894, 0.902] | 11.40 [10.13, 12.24] |
| Full-1014, sigma 1.0 (n = 3) | 1.196 [1.142, 1.295] | 2.038 [2.028, 2.044] | 0.958 [0.957, 0.960] | 75.97 [74.75, 77.33] |
| Full-1014, sigma 1.1 (n = 3) | not estimable | not estimable | 0.992 [0.992, 0.992] | 424,649 [160,135, 667,801] |
| Random-128, sigma 0.9 (n = 15) | 1.902 [1.766, 2.089] | 2.234 [2.025, 2.391] | 0.629 [0.559, 0.670] | 3.84 [3.05, 4.40] |
| Random-128, sigma 1.0 (n = 15) | 1.440 [1.350, 1.495] | 1.647 [1.570, 1.802] | 0.808 [0.773, 0.829] | 18.50 [14.27, 21.66] |
| Random-128, sigma 1.1 (n = 15) | not estimable | not estimable | 0.949 [0.932, 0.980] | 148,969 [40,552, 289,284] |

Findings, recomputed:

1. The full-1014 run at sigma 1.0 reproduces the expected critical values: tau 1.196, mean size 76.0, MR 0.958. Note the fitted tau is 1.196, not the nominal 1.5: the fixed-range MLE under-reads tau on the full branching sim by about 20 percent. The ladder comparison is therefore made against the subsampled sim, not against the nominal 1.5, which is the correct apples-to-apples move.
2. Subsampling to random 128 units at sigma 1.0: tau 1.196 to 1.440 (+0.244), MR 0.958 to 0.808 (-0.150), mean size 76.0 to 18.5 (4.1 times smaller). Subsampling steepens tau toward the nominal value while cutting MR and mean size hard. The three measures move in different directions, which is why all three are needed.
3. Monkey awake whole128 under the best pipeline (tau 2.411 to 2.516 depending on method, MR 0.409 to 0.420, mean size 1.84 to 2.03) is steeper, lower, and smaller than the subsampled critical sim (tau 1.440, MR 0.808, mean size 18.5), with non-overlapping ranges on all three measures.
4. Monkey also sits below the subsampled SUBCRITICAL sim (sigma 0.9: tau 1.902, MR 0.629, mean size 3.84), with non-overlapping ranges on all three measures. On the matched ladder the monkey reads below sigma 0.9.
5. At sigma 1.1 the exponents are not estimable (one giant avalanche swallows the run), full and subsampled alike. That is expected supercritical behavior and is not used in the verdict.
6. Caveat: the ladder corrects for channel count (128), not for field-versus-spike measurement. The sims are spike rasters observed as spikes; the monkey data is ECoG field data turned into events by a detector. If field measurement itself compresses a critical system to tau 2.5, MR 0.41, and mean size 1.8 at 128 channels, the ladder comparison would be the wrong comparator. No such forward-model control exists yet (see Section 7).

Step 3 has no PNG figures; its tables are in `SUBSAMPLING_CONTROL.md` and the CSV above. No Step 3 figure was built.

## 6. Record corrections

These correct the program record. Each was checked by Worker 4 against the files on Beast; where a coordinator number did not reproduce, that is stated plainly below instead of silently repeated.

### 6.1 Real-1014 branching run seeds are 1, 2, 3

Verified in `monkey_bust/step3_subsampling/subsampling_control.csv`: the
`seed` column holds only 1, 2, 3 for both full and subset rows. The values
12345/999/777 are the Allen NCC seeds and the Path B pulse-sim seeds
(`step1_threshold/pathb_threshold_sweep.csv`,
`step1_methods/pathb_methods.csv`), not the Real-1014 seeds. Any record entry
that attributes 12345/999/777 to the Real-1014 run is wrong.

### 6.2 Allen scaling line: the Allen-monkey contrast reverses on a common footing

The stored Allen `scaling_dist` uses the data-derived slope-1.218 line through
(1, 1). The source file is `allen_region_results.csv` (70 rows, seed 12345,
10 regions x 4 windows; md5 cf6584d2034444331308291d4e709ea0). It was missing
from Beast when Worker 4 checked, which is why the pair did not reproduce
there; the coordinator located it on the VM and synced it to Beast, where it
now reproduces exactly. On its 36 rows with a stored `scaling_dist` value:
stored mean 0.438; recomputed from tau and alpha with slope 1.218, mean
0.438 (max absolute difference 0.0002); recomputed with the common
mean-field slope 2.0, mean 1.007 (range 0.000 to 1.974). The cited closest
regions verify exactly on slope 1.218 (VISl 0.032 to 0.085, VISal TASK 0.047,
VISam PASSIVE 0.016, VISp TASK 0.027, VIShigher TASK 0.042, THAL FULL 0.126,
VISrl FULL 0.144) and are much farther on slope 2.0 (VISl TASK 0.943, VISal
TASK 0.865, VISam PASSIVE 1.130, VISp TASK 0.953, VIShigher TASK 0.447, THAL
FULL 1.181, VISrl FULL 0.803).

So on the common mean-field line (slope 2.0 through (1, 1)), Allen is
FARTHER from the line (mean 1.007) than monkey awake whole128 (mean 0.456,
Section 6.3). The Allen-monkey contrast in the record reverses on a common
footing and must not be quoted as stated. The direction holds on every
variant tried (gated 13-row subset: 0.436 on slope 1.218, 0.860 on slope
2.0; other subsets: 1.24 to 1.35 on slope 2.0). A further reason to quote
only the common-footing comparison: the reference slope itself differs
between files (1.218 in the binwidth merge, 1.172 as the VIShigher FULL
`gamma_reg` in `allen_our_results.csv`), so the slope-1.218 line is not a
stable reference. Allen phase-1 verdict stays OPEN (consistent with
criticality under subsampling, not proven).

### 6.3 Monkey "0.32 to 0.86 off the line" is not the per-condition whole128 awake range

Confirmed. The 0.32 and 0.86 figures are the QUASICRITICALITY_R1
accepted-tail-fit means on other datasets (`QUASICRITICALITY_R1.md`:
distance to the mean-field line 0.320 uncleaned; 0.864 cleaned awake,
n = 29). They are not the range of the per-condition whole128 awake rows.

The per-condition whole128 awake rows, recomputed by Worker 4 from
`mr_percondition/avalanche_fits.csv` (tau and alpha per scan, distance to the
mean-field line, slope 2.0 through (1, 1), n = 8 scans), give mean 0.456,
range 0.119 to 0.800. This reproduces the coordinator's correction exactly
(mean 0.4564, range 0.119 to 0.800).

## 7. Caveats

1. The matched filter uses the sim pulse template on real data. The template is the Gaussian pulse used to build the Path B sims (sigma 4 ms, amplitude 6.0, half width 12 ms). It was not tuned to the real monkey data; it is an assumption, not a fit. If real ECoG pulses differ in width or shape, the matched filter is mismatched, and its gate pass on sims does not transfer cleanly.
2. Recall cannot be measured on real data. There is no ground truth for the monkey ECoG, so event counts alone cannot say which detector is closer to the true spikes. The matched filter finds 24,089 events per scan awake (3.0 SD) against Varley 4.0 at 22,116 and Varley 2.5 at 223,046, but "more events" and "fewer events" are both consistent with being wrong in opposite directions.
3. The gate pass comes from a worse detector, and no method passes the program bar. Matched filter 3.0 SD has recall 0.48 on the positive control (Varley baseline 0.62), alpha error +6.4 to +7.7 percent (program bar 5 percent), and mean size minus 77 percent (program bar 20 percent). The detection itself is not fixed; the gate pass is narrow, not solved.
4. The subsampling ladder corrects for channel count, not for field-versus-spike measurement. See Section 5, finding 6. A realistic ECoG forward-model control (critical sims turned into field traces, then detected) is the missing control that could change the comparator.
5. The NCC br 0.97 to 0.99 does not overturn the one-step subcritical reading. The NCC `br` is the exponential fit of the delay-decay slope over delays 1 to 100 (`mr_percondition/ncc_brestimate.csv`, awake whole128: br mean 0.982, range 0.975 to 0.986, n = 8). The one-step slope from the same toolbox, `brsimple`, is mean 0.413 (range 0.299 to 0.508), which matches our own one-step MR (awake whole128 mean 0.420, range 0.309 to 0.515, `mr_percondition/mr_results.csv`). The near-1.0 `br` is a long-delay tail fit, not one-step branching, and the branching parameter sigma in the Beggs and Plenz 2003 sense is a one-step quantity. The subcritical reading stands on the one-step measures (MR and mean size), which agree across three independent estimators: our MR, NCC `brsimple`, and the fitted exponents.
6. Collapse quality does not separate the data (Section 4, finding 7). At mean size about 2, shape collapse is nearly vacuous, and the known-critical sim collapses worse than the monkey data. Do not cite the small collapse error as support for criticality.
7. The full critical sim's fitted tau is 1.196, not the nominal 1.5 (Section 5, finding 1). The verdict does not rest on the nominal value; it rests on the matched subsampled sim, where the same fitting pipeline gives tau 1.440, MR 0.808, and mean size 18.50, all far from the monkey numbers.

## 8. What would change the verdict

The verdict is (b) under the best validated pipeline now available. Any one of the following would overturn it; none exists yet:

1. A detection method that passes the PROGRAM bar on Path B: critical alpha within 5 percent of the exact target AND detected mean size within 20 percent of true, on all 3 seeds. Best now is matched filter 3.0 SD at alpha +6.4 to +7.7 percent and mean size minus 77 percent. A method that recovers recall above about 0.9 without the no-coherence blowup (mean size 5 times true, seed-unstable alpha) would be the natural candidate. Peak-splitting and matched pursuit are excluded by prior order and were not reintroduced.
2. A different validated pipeline that recovers criticality on the real data: a detector validated on a realistic field forward model (not pulses on white noise), applied to the monkey data, returning tau near 1.5, MR near 1.0, and mean size in the tens on awake whole128.
3. A forward-model control showing the ladder is the wrong comparator: critical sims passed through a realistic ECoG measurement model (field mixing, volume conduction, the real MNE filter) and the best detector, landing at tau about 2.5, MR about 0.41, and mean size about 1.8 at 128 channels. That would show field measurement, not subcritical dynamics, produces the monkey numbers, and the subsampling ladder would need to be replaced by a field ladder.
4. What would NOT change it: another threshold (dead knob, Section 2); another peak picker (equals Varley to 3 decimals, Section 3); quoting the NCC br 0.97 to 0.99 (delay-decay tail fit, Section 7 item 5); or quoting the small collapse error (vacuous at mean size about 2, Section 7 item 6).

If none of items 1 to 3 is produced, the program closes on verdict (b): the monkey ECoG data under the best validated pipeline is subcritical, below sigma 0.9 on the matched ladder, and the Varley criticality claim does not hold on this data.

## 9. Code paths for every headline number

Beast root: `/home/reza/zfs-1tb/connectome-neurotycho/`. All paths below are under it unless stated otherwise. Verification script: `monkey_bust/verify_headlines.py`, output `monkey_bust/verify_headlines.log` (recomputed means and ranges for every number in Sections 2 to 5).

| Headline number | Script | CSV | Beast path |
|---|---|---|---|
| Step 1A threshold table (Section 2) | `monkey_bust/step1_threshold/run_pathb_threshold_sweep.py` | `monkey_bust/step1_threshold/pathb_threshold_sweep.csv` (36 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/` |
| Step 1B methods table (Section 3) | `monkey_bust/step1_methods/run_pathb_methods.py` | `monkey_bust/step1_methods/pathb_methods.csv` (117 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_methods/` |
| Step 1B mechanism (Z 12.13 SD, ISI 6 ms, pulse 7 ms) | `monkey_bust/step1_methods/run_pathb_methods.py`, diagnostics `diag_*.py` in the same directory | `monkey_bust/step1_methods/pathb_methods.csv` (`z_at_true_median` column) | same as above; narrative in `monkey_bust/step1_methods/PATHB_METHODS.md` sections 4 to 5 |
| Step 2 monkey table (Section 4) | `monkey_bust/step2_monkey/run_step2_monkey.py`, analysis `monkey_bust/step2_monkey/analyze_step2.py` | `monkey_bust/step2_monkey/threshold_sweep.csv` (240 rows); means `monkey_bust/step2_monkey/means_by_method.csv` | `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step2_monkey/` |
| Step 2 figures | `monkey_bust/step2_monkey/run_step2_monkey.py` (plotting in the same run) | `monkey_bust/step2_monkey/threshold_sweep.csv` | `monkey_bust/step2_monkey/fig_tau_vs_method.png`, `fig_mr_vs_method.png`, `fig_meansize_vs_method.png` |
| Step 3 ladder table (Section 5) | `monkey_bust/step3_subsampling/run_subsampling.py` | `monkey_bust/step3_subsampling/subsampling_control.csv` (63 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step3_subsampling/` |
| Decisive comparison figure (Section 1) | `monkey_bust/figures/make_decisive_comparison.py` (new; transcribes recomputed means/ranges from `verify_headlines.log`, no new computation) | `monkey_bust/step2_monkey/threshold_sweep.csv`, `monkey_bust/step3_subsampling/subsampling_control.csv` | `monkey_bust/figures/fig_decisive_comparison.png` |
| NCC br / brsimple (Section 7 item 5) | `scripts/run_ncc_brestimate_percondition.py` | `mr_percondition/ncc_brestimate.csv` (60 rows); report `mr_percondition/NCC_BRESTIMATE.md` | `/home/reza/zfs-1tb/connectome-neurotycho/mr_percondition/` |
| Our MR, monkey awake (Section 7 item 5) | `run_mr_percondition.py` | `mr_percondition/mr_results.csv` (60 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/mr_percondition/` |
| Monkey scaling-line distance 0.456 (Section 6.3) | `quasicriticality_r1.py` (fits); distance recomputed by Worker 4 from tau/alpha | `mr_percondition/avalanche_fits.csv` (60 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/mr_percondition/` |
| Allen scaling distances (Section 6.2) | `allen_our/allen_our_refit.py`, `allen_our/allen_our_merge.py`, `allen_merge_binwidth.py` (slope-1.218 line); recomputation by Worker 4 | `allen_our_results.csv` (116 rows), `allen_our/allen_region_results_gated.csv` (70 rows), `allen_our/allen_region_results_merged.csv` (116 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/` |
| Quasicriticality 0.320 / 0.864 (Section 6.3) | `quasicriticality_r1.py` | `quasicriticality_bp_accepted.csv` (35 rows), `quasicriticality_core_accepted.csv` (32 rows) | `/home/reza/zfs-1tb/connectome-neurotycho/` |

Files not touched: Ising files, the GitHub push, and the monkey rasters were not
modified by this worker. No computation was re-run except the verification
recomputation (`verify_headlines.py`, read-only over the existing CSVs) and the
one new summary figure. Matched pursuit and peak-splitting were not
reintroduced.

## 10. Deliverables

1. This report: `monkey_bust/MONKEY_CRITICALITY_OR_BUST.md`.
2. New figure: `monkey_bust/figures/fig_decisive_comparison.png` (script `monkey_bust/figures/make_decisive_comparison.py`). Step 2 figures reused, not rebuilt. No Step 1 or Step 3 figures exist; their tables are cited by path instead.
3. Log entry: `monkey_bust/ITERATION_LOG_ENTRY.md` (separate file, for the coordinator to merge; `ITERATION_LOG.md` was not appended to).
4. Verification: `monkey_bust/verify_headlines.py` and `monkey_bust/verify_headlines.log`.
