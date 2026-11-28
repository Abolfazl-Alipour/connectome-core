# Path B alternative detection methods (Worker 1B)

Date: 2026-11-28. Worker: 1B (alternative detection methods).
Program: Monkey Criticality or Bust, step 1.
Chain tested: branching sim (sigma 0.9 / 1.0 / 1.1, seeds 12345 / 999 / 777,
N = 128, T = 900000, lam = 0.002168 per ms, calibrated) to continuous traces
(white noise plus Gaussian pulse per spike, sigma 4 ms, amplitude 6.0) to
REAL MNE filter (`pipeline.filter_session_mne`, MNE 1.13.2) to detection to
`our_pipeline.fit_row_ours` (own fixed range maximum likelihood estimation,
MLE). Sims, traces, filter, and fit are identical to the baseline
(`run_pathb_new_raster.py`). Only the detector changes.
Files: `pathb_methods.csv` (117 rows), `pathb_methods_details.json`
(provenance plus verdict plus fit details), `run_pathb_methods.py` (runner),
`run.log`, `smoke.log`, `probe.log`.

## 1. Verdict

1. Gate bar (Path B gate): PASS for one method only: matched filter plus peak
   detection with the empirical standard deviation (SD) scale, at 3.0 SD and
   at 4.0 SD. Tau is within 10 percent of 1.5 on all 3 critical seeds, alpha
   is within 10 percent of the finite range exact target on all 3 critical
   seeds, and mean size 95 percent confidence intervals (CIs) do not overlap
   across subcritical, critical, and supercritical on every seed.
2. Program bar (stricter): FAIL for every method, including the gate passer.
   No method gets critical alpha within 5 percent of the exact target AND
   detected mean size within 20 percent of true. Best is matched filter
   (empirical SD) at 3.0 SD: alpha error plus 6.4 to plus 7.7 percent (just
   misses 5 percent), mean size minus 77 to minus 79 percent (far from 20
   percent).
3. Best method plus threshold to carry forward: matched filter plus peak
   detection, empirical SD scale, 3.0 SD. It has the smallest alpha errors
   (plus 6.4, plus 7.1, plus 7.7 percent on seeds 12345, 999, 777) and the
   most seed stable tau (1.458 to 1.478). But it also has the worst recall
   (0.48) of the peak methods. The gate pass does not mean detection is
   fixed. Step 2 must treat the gate pass as narrow, not as solved.
4. No method passes Path B on both bars. Report the best honestly: the gate
   pass is real and seed stable, and the program bar failure is large and
   systematic (mean size recovery, not a near miss).

## 2. Methods tested (established names only)

1. Threshold plus binarize without coherence (method `threshold_binarize_no_coherence`).
   Every sample with absolute value of Z at or above the threshold is an
   event. Z is the MNE filtered, per channel z scored trace, so the
   threshold is in SD units of Z (per channel SD equals 1 by z scoring).
   No cross channel coherence step (R step omitted). Reza has not decided
   on dropping R permanently; this is a test, not a decision.
2. Peak detection (method `peak_detection_find_peaks`). `scipy.signal.find_peaks`
   on Z, positive peaks only, height equal to threshold times SD (SD equals 1),
   distance equal to 1 sample (1 ms), then binarize the peak times.
   Positive only differs from the baseline Varley rule (local maxima of
   absolute value). The probe showed the difference is nil here: negative
   lobes never cross the threshold.
3. Matched filter plus peak detection (methods `matched_filter_empirical_sd`
   and `matched_filter_mad_sd_DIAGNOSTIC`). Correlate each channel filtered
   trace with the known pulse template: Gaussian, sigma 4 ms, amplitude 6.0,
   half width 12 ms (25 taps). This is the exact pulse used to build the sim.
   The template was not tuned to the data. The template is symmetric, so
   convolution equals correlation. Then `find_peaks` on the matched filter
   output, distance 1 ms, then binarize peak times. Threshold is measured on
   the matched filter output own scale, with two scale estimators.
   1. Empirical SD (PRIMARY): threshold times per channel empirical SD of
      the matched filter output. Same convention as the baseline, which uses
      empirical per channel SD of Z.
   2. MAD based noise SD (DIAGNOSTIC): threshold times per channel
      1.4826 times median absolute deviation (MAD) of the matched filter
      output, a standard robust noise scale estimator. Same method, different
      scale estimator, reported separately so a scale estimator failure cannot
      masquerade as a matched filter failure (or the reverse).
4. Truth (method `truth`). The true raster, fitted the same way, as the
   ceiling reference. It shows what perfect detection gives under the same
   fit. Truth passes the program bar at criticality (alpha error minus 1.1
   to minus 3.1 percent, mean size minus 7 to minus 8 percent versus the
   branching process counts mean), so the fit and the avalanche definition
   are not the problem. Detection is the problem.

Thresholds tested per method: 4.0, 3.0, 2.5 SD on that method own output
scale. Each (sigma, seed) cell was generated once and filtered once, then all
methods times thresholds ran on the same filtered traces in memory. No
filtered traces or detected rasters were saved to disk. Four workers max.
Full run took 634 seconds wall for 9 cells times 13 fits (117 rows).

## 3. Method comparison table, critical sigma = 1.0

Seeds are listed in order 12345, 999, 777. Tau exact target is about 1.48.
Alpha exact target is about 1.52 to 1.53 for the detected ranges. True mean
size (branching process counts) is 65.4, 74.1, 74.2. True raster mean size is
60.4, 68.1, 68.9.

1. Truth: tau 1.456, 1.442, 1.438. Alpha error minus 1.1, minus 3.1, minus 2.8
   percent. Mean size 60.4, 68.1, 68.9. Recall 1.000. Precision 1.000.
   Merge loss 0.000. Scaling pass on all seeds. Program bar: PASS.
2. Baseline Varley threshold plus binarize with coherence, thr 4.0, R 0.75
   (from `pathb_new_raster_results.csv`, for reference): tau 1.563, 1.546,
   1.554. Alpha error plus 15.4, plus 13.7, plus 15.3 percent. Mean size
   17.4, 19.2, 19.1. Recall 0.623, 0.619, 0.623. Precision 0.972, 0.970,
   0.972. Merge loss 0.568, 0.573, 0.571. Gate: FAIL (alpha). Program: FAIL.
3. Threshold plus binarize without coherence, thr 4.0: tau 1.431, 1.453,
   1.443. Alpha error plus 33.0, plus 9.0, plus 24.6 percent. Mean size
   312.8, 338.0, 348.0. Recall 1.000, 0.998, 0.999. Precision 0.724, 0.747,
   0.743. Merge loss minus 4.11, minus 3.90, minus 3.97 (4 to 5 times too
   many events). Gate: FAIL. Program: FAIL.
4. Threshold plus binarize without coherence, thr 3.0: tau 1.429, 1.447,
   1.432. Alpha error plus 37.1, plus 8.4, plus 28.9 percent. Mean size
   325.3, 363.6, 381.6. Recall 1.000. Precision 0.639, 0.656, 0.655.
   Gate: FAIL. Program: FAIL.
5. Threshold plus binarize without coherence, thr 2.5: tau 1.429, 1.468,
   1.478. Alpha error plus 19.5, plus 35.4, plus 37.4 percent. Mean size
   187.5, 267.0, 265.0. Recall 1.000. Precision 0.596, 0.612, 0.612.
   Gate: FAIL. Program: FAIL.
6. Peak detection, thr 4.0: tau 1.562, 1.546, 1.554. Alpha error plus 15.4,
   plus 13.7, plus 15.3 percent. Mean size 17.4, 19.2, 19.1. Recall 0.623,
   0.619, 0.623. Precision 0.972, 0.970, 0.972. Merge loss 0.568, 0.573,
   0.571. These numbers equal the baseline Varley numbers to 3 decimals, so
   the R step adds nothing at 4.0 SD, and positive only peaks equal absolute
   value peaks here. Gate: FAIL (alpha). Program: FAIL.
7. Peak detection, thr 3.0: tau 1.565, 1.548, 1.558. Alpha error plus 15.6,
   plus 13.8, plus 15.5 percent. Mean size 17.3, 19.2, 19.1. Recall 0.624,
   0.621, 0.625. Precision 0.971, 0.970, 0.972. Gate: FAIL. Program: FAIL.
8. Peak detection, thr 2.5: tau 1.485, 1.555, 1.569. Alpha error plus 17.3,
   plus 14.4, plus 4.2 percent. Mean size 16.7, 19.0, 18.7. Recall 0.624,
   0.621, 0.625. Precision 0.968, 0.969, 0.970. Gate: FAIL. Program: FAIL.
9. Matched filter, empirical SD, thr 4.0: tau 1.477, 1.475, 1.463. Alpha
   error plus 7.8, plus 8.0, plus 7.4 percent. Mean size 14.7, 14.9, 15.5.
   Recall 0.476, 0.461, 0.461. Precision 0.931, 0.924, 0.926. Merge loss
   0.652, 0.667, 0.666. Gate: PASS. Program: FAIL (alpha misses 5 percent,
   mean size misses 20 percent by a factor of 4).
10. Matched filter, empirical SD, thr 3.0: tau 1.478, 1.462, 1.458. Alpha
    error plus 7.7, plus 7.1, plus 6.4 percent. Mean size 15.0, 15.9, 16.4.
    Recall 0.483, 0.478, 0.476. Precision 0.932, 0.927, 0.929. Merge loss
    0.644, 0.650, 0.651. Gate: PASS. Program: FAIL.
11. Matched filter, empirical SD, thr 2.5: tau 1.482, 1.464, 1.462. Alpha
    error plus 7.9, plus 52.3, plus 6.7 percent. Mean size 14.9, 15.9, 16.3.
    Recall 0.484, 0.478, 0.477. Gate: FAIL (seed 999 alpha fit instability,
    see section 6 item 2). Program: FAIL.
12. Matched filter, MAD SD (diagnostic), thr 4.0: tau 1.521, 1.504, 1.501.
    Alpha error plus 11.2, plus 10.4, plus 9.8 percent. Mean size 13.7,
    14.7, 15.1. Recall 0.484, 0.478, 0.477. Precision 0.920, 0.919, 0.918.
    Gate: FAIL (narrowly, all 3 seeds just miss 10 percent). Program: FAIL.
13. Matched filter, MAD SD (diagnostic), thr 3.0: tau 1.502, 1.511, 1.473.
    Alpha error plus 11.8, plus 9.7, plus 7.5 percent. Mean size 3.6, 4.4,
    4.4 (noise flood: precision 0.70 to 0.75, 13k to 15k avalanches).
    Gate: FAIL. Program: FAIL.
14. Matched filter, MAD SD (diagnostic), thr 2.5: tau 3.117, 3.084, 3.097.
    Alpha error plus 132.1, plus 130.1, plus 130.4 percent. Mean size 1.8,
    2.0, 2.0. Precision 0.353, 0.416, 0.416. Avalanches 53k to 60k. The
    noise flood destroys the fits. Gate: FAIL. Program: FAIL.

Mean size CI separation (subcritical less than critical less than
supercritical, 95 percent CI, per seed) PASSES for every method times
threshold (12 of 12). It is the easy leg: even binarize, which inflates
mean size 5 times, separates regimes because the inflation rises with rate.
Scaling pass (regression gamma versus collapse gamma) is True at criticality
for all methods except binarize at 3.0 SD, but see section 6 item 4: the
binarize scaling pass is vacuous.

## 4. Recall, precision, and mean size recovery across methods

Threshold 4.0 SD, seeds 12345, 999, 777. Recall and precision are within 2 ms
per channel means. Merge loss (events) equals 1 minus detected events over
true spikes; negative means too many events.

1. Subcritical sigma 0.9 (true mean size counts 10.7, 10.0, 9.5; true spikes
   17919, 19587, 20605):
   1. Binarize: recall 1.000. Precision 0.462 to 0.468. Mean size 62.1, 70.0,
      75.9 (6 to 8 times true). Merge loss minus 9.0 (10 times too many
      events).
   2. Peak detection: recall 0.901 to 0.906. Precision 0.939 to 0.955. Mean
      size 4.8, 5.2, 5.6 (about half true). Merge loss 0.125 to 0.155.
   3. Matched filter empirical SD: recall 0.842 to 0.853. Precision 0.941
      to 0.948. Mean size 5.9, 6.1, 6.6. Merge loss 0.178 to 0.203.
   4. Matched filter MAD SD: recall 0.842 to 0.853. Precision 0.878 to
      0.892. Mean size 4.7, 4.9, 5.3. Merge loss 0.119 to 0.152.
2. Critical sigma 1.0: see section 3. Recall falls from subcritical to
   critical for every peak method (peak detection 0.90 to 0.62, matched
   filter 0.85 to 0.46), because same channel spikes pile up inside
   avalanches as rate rises (section 5).
3. Supercritical sigma 1.1 (true mean size counts 378.9, 389.9, 366.7; true
   spikes 490221, 543138, 524226):
   1. Binarize: recall 0.914 to 0.919. Precision 0.918 to 0.927. Mean size
      1639.2, 1697.0, 1678.1 (4.4 times true).
   2. Peak detection: recall 0.388 to 0.390. Precision 0.999. Mean size
      31.3, 32.8, 33.4 (one twelfth true). Merge loss 0.874 to 0.876.
   3. Matched filter empirical SD: recall 0.296 to 0.299. Precision 0.994.
      Mean size 26.5, 27.4, 26.3. Merge loss 0.903 to 0.904.
   4. Matched filter MAD SD: recall 0.341 to 0.344. Precision 0.971 to
      0.973. Mean size 18.5, 19.1, 18.6. Merge loss 0.858 to 0.861.
4. Mean size recovery at criticality (detected over true counts):
   1. Truth: minus 7.7, minus 8.1, minus 7.1 percent (passes 20 percent).
   2. Binarize at 4.0 SD: plus 378, plus 356, plus 369 percent.
   3. Peak detection at 4.0 SD: minus 73.4, minus 74.1, minus 74.3 percent.
   4. Matched filter empirical SD at 3.0 SD: minus 77.1, minus 78.5, minus
      77.9 percent.
   5. No detector recovers mean size. Peak methods lose a factor of 4 by
      merging; binarize gains a factor of 5 by counting every above
      threshold sample as an event.

## 5. Why no method passes the program bar: peak merging, not threshold

1. The threshold is not the binding constraint at criticality. Z at true
   spike times (sigma 1.0, seed 12345): median 12.13 SD, 10th percentile
   5.76 SD, 90th percentile 25.48 SD, fraction above 4 SD equals 0.999.
   Across all 9 cells the median is 10.1 to 12.1 SD and the fraction above
   4 SD is 0.899 to 1.000.
2. The local maxima height distribution is bimodal with a gap. Of 11.66
   million local maxima of Z (critical, seed 12345): 49,138 exceed 2.5 SD,
   48,984 exceed 3.0 SD, 48,914 exceed 4.0 SD. Only 224 maxima sit between
   2.5 and 4.0 SD. Lowering the threshold from 4.0 to 2.5 SD adds 224
   events to 48,914. That is why peak detection recall is flat at 0.619 to
   0.625 across 2.5 to 4.0 SD. Threshold is a dead knob at criticality.
   Worker 1A independent Varley threshold sweep confirms the same flatness
   at criticality and also fails the gate at 4.0 and 3.0 SD.
3. The binding constraint is peak merging. Same channel inter spike interval
   (ISI) at criticality: median 6 ms; 29 percent at or below 2 ms, 50
   percent at or below 5 ms, 64 percent at or below 10 ms, 75 percent at or
   below 25 ms. The isolated filtered pulse peaks at 6.01 SD at t equals 0
   ms, is 7 ms wide above 4 SD, 11 ms wide above 2 SD, 15 ms wide above 1
   SD, with ringing side lobes near minus 0.15 SD. Spikes on the same
   channel within about 10 ms sum into one hump with one local maximum.
4. Nearest detected peak distance to each true spike (critical, seed 12345,
   thr 4.0 SD): within 2 ms 62.3 percent, within 5 ms 83.8 percent, within
   10 ms 95.7 percent, within 25 ms 100 percent. Every spike has a peak
   nearby, but 38 percent have no peak within 2 ms: the peak exists, it is
   displaced 3 to 25 ms by merging with same channel neighbors. Event
   count proves it is merging, not a fixed lag: 48,914 peaks for 113,249
   spikes.
5. True avalanches are short and dense (critical, seed 12345): median
   duration 2 ms, mean 7.5 ms, 90th percentile 16 ms; median size 2, mean
   60.4. A few huge avalanches dominate the mean. Inside them, the same
   channel fires in consecutive 1 ms bins, so its pulses overlap fully.
6. Segment merge loss (trace property, independent of detector): 0.727 at
   criticality, 0.220 to 0.238 at subcritical, 0.883 to 0.886 at
   supercritical. Only 27 percent of critical spikes sit in distinct mean
   crossing segments. Merging scales with rate, which is why recall falls
   from 0.90 (subcritical) to 0.62 (critical) to 0.39 (supercritical) for
   peak detection.
7. Matched filtering merges more, not less. The 25 ms template merges same
   channel pulses up to about 25 ms apart, while the raw signal resolves
   pairs further apart than about 10 ms. So matched filter recall (0.46) is
   worse than peak detection recall (0.62), and its merge loss (0.65 to
   0.67) is worse (0.57). The matched filter improves alpha anyway (plus 7
   to 8 percent versus plus 14 to 15 percent): smoothing the merged humps
   gives duration distributions closer to the exact target. That is why it
   passes the gate while detecting worse. The gate bar alone can certify a
   worse detector. The program bar exists for this reason.
8. Binarize recovers all spikes (recall 1.000) but counts each pulse 5
   times: one event per above threshold sample, about 5 samples per pulse
   above 4 SD, so mean size inflates 5 times and durations inflate too.
   Alpha goes to 2.06 to 2.60 (error plus 9 to plus 37 percent). Dropping
   the R step does not fix the alpha failure; it was never the R step. The
   baseline coherence raster already equals the local maxima raster at 4.0
   SD (propagation adds nothing), so the R step is not what splits
   avalanches.
9. Threshold DOES matter at low rate. At subcritical, peak detection at 3.0
   SD floods: events jump from about 16k (thr 4.0) to about 47k to 50k,
   precision falls to 0.30 to 0.36, avalanches jump to 30k to 35k, mean size
   collapses to 1.4 to 1.6. At 2.5 SD: events 182k to 200k, precision 0.07
   to 0.09, avalanches 126k to 136k. Cause: the z score denominator is rate
   dependent. At criticality pulses inflate the trace SD, so noise maxima
   sit lower in SD units (about 0.7 times). At subcritical the noise sits
   near 1.0 SD units, so many more noise maxima cross 3.0 SD. A fixed SD
   threshold therefore means different things at different rates. Same
   effect in the matched filter scales (section 6 item 3).

## 6. Caveats and fit robustness

1. Matched filter scales are both rate dependent. Empirical SD of the
   matched filter output (median across channels, seed 12345): 35.4 at
   sigma 0.9, 50.6 at sigma 1.0, 55.1 at sigma 1.1. MAD based noise SD:
   28.7, 17.6, 9.9 (falls with rate). Threshold value at 4.0 SD
   (empirical): 141.8, 202.3, 220.4. Matched filter output at true spikes
   (median): 468.8, 642.4, 570.3. Template norm is 15.98; theoretical
   noise only SD is about 14.1. Neither scale is rate stable, so a fixed
   SD number on the matched filter output is not a fixed detector across
   regimes. The MAD variant fails in opposite directions: it floods at low
   rate (thr 2.5 SD catastrophic) and its threshold sits far below the true
   peaks at high rate yet recall stays low (0.34), because merging, not
   threshold, rules at high rate.
2. Single seed alpha fit instability: matched filter empirical SD at 2.5 SD,
   seed 999, alpha error plus 52.3 percent (alpha 2.878), while seeds 12345
   and 777 give plus 7.9 and plus 6.7 percent with near identical events,
   recall, and mean size. Cause: the KS minimizing xmin search picked xmin
   18, xmax 82 (exact target 1.889) instead of xmin 1, xmax about 90
   (exact target about 1.52). Gamma regression (1.587) and gamma collapse
   (1.64) for that row are normal, so the duration distribution is fine
   and the alpha MLE xmin choice is the unstable part. The gate alpha leg
   can flip on xmin choice alone. Peak detection shows the same effect:
   thr 2.5 SD, seed 12345, tau 1.485 with xmin 4 versus 1.555 and 1.569 on
   the other seeds. Worker 1A Varley sweep shows it too (thr 3.0 SD, seed
   777, alpha error plus 4.3 percent versus plus 15.9 and plus 18.4 percent
   on the other seeds).
3. Exact targets are only meaningful at criticality. Truth off criticality:
   subcritical tau error plus 7.0 to plus 25.0 percent, alpha error plus
   47.9 to plus 54.2 percent; supercritical tau error minus 13.6 to minus
   14.4 percent, alpha error minus 12.5 to minus 13.8 percent. That is
   expected: the exact targets assume the critical law. The gate uses them
   only at criticality, which is correct.
4. Binarize scaling pass is vacuous. Gamma regression 3.05 to 3.26 and gamma
   collapse pinned at 3.00 (the grid maximum) at criticality, thr 4.0 SD.
   Both estimates agree with each other near 3.0, far from the truth 1.58
   to 1.59, and the collapse search saturates at its grid edge. Scaling
   pass True here does not mean the scaling is right. Collapse error is
   0.057 to 0.084 for binarize versus 0.011 to 0.013 for truth, 0.013 to
   0.016 for peak detection, 0.015 to 0.019 for matched filter.
5. Branching estimates at criticality, thr 4.0 SD (branching parameter sigma,
   Beggs and Plenz 2003; MR one step estimator): truth sigma 1.147, 1.139,
   1.138 and MR 0.964, 0.967, 0.969. Peak detection sigma 1.290, 1.289,
   1.289 and MR 0.831, 0.835, 0.832. Matched filter empirical SD sigma
   1.292, 1.292, 1.288 and MR 0.810, 0.817, 0.814. Binarize sigma 1.065,
   1.068, 1.068 and MR 0.997, 0.996, 0.997 (near 1.0 because every above
   threshold sample counts, so the one step regression sees near perfect
   persistence; not a pass signal).
6. No new method names and no new terms were introduced. Method labels are
   the established terms from the task only. The pulse template is the sim
   pulse exactly (Gaussian sigma 4 ms, amplitude 6.0, half width 12 ms).

## 7. Recommendation for step 2

1. Carry forward: matched filter plus peak detection, empirical SD scale,
   3.0 SD. It is the only method besides its 4.0 SD sibling that passes
   the gate, it has the smallest alpha errors (plus 6.4 to plus 7.7 percent)
   and the most seed stable tau (1.458 to 1.478), and it is threshold
   insensitive across 3.0 to 4.0 SD (alpha error moves by less than 1 point).
2. Do not treat the gate pass as solved. Recall is 0.48, mean size is minus
   78 percent, merge loss is 0.65. Any step 2 claim built on this detector
   inherits a 4 times mean size compression. The program bar stays the bar
   for step 2.
3. Do not spend step 2 effort on threshold tuning. At criticality the
   threshold is a dead knob for peak methods (recall flat 0.619 to 0.625
   from 2.5 to 4.0 SD; matched filter recall flat 0.46 to 0.48). The
   threshold only matters at low rate, where lowering it floods the raster
   with noise.
4. The failure to fix is peak merging: same channel spikes within about 10
   ms collapse into one local maximum (median same channel ISI 6 ms at
   criticality). No threshold change and no matched filter variant in this
   test splits merged peaks; matched filtering merges more. Splitting
   merged peaks needs deconvolution style peak splitting, which is outside
   the three tested methods. Matched pursuit was retired by Reza direction
   Nov 26, so reintroducing any peak splitting method needs his explicit
   call, not a worker level decision.
5. The gate bar needs a mean size or recall leg before it certifies a
   detector for monkey data. As written it passes a detector with recall
   0.46 and mean size minus 78 percent. Suggest the coordinator add the
   program bar (alpha 5 percent, mean size 20 percent) as a required leg,
   or add a recall floor, before step 2 uses a gate pass to justify
   applying a detector to monkey local field data.
6. Fit robustness: report alpha and tau with their fitted xmin and xmax
   ranges alongside, and flag any seed where xmin jumps (as in section 6
   item 2). A single xmin flip can move alpha error by 45 points and flip
   the gate.
