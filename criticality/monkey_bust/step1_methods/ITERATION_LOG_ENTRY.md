# ITERATION LOG ENTRY - Worker 1B, alternative detection methods (Nov 28, 2026)

Worker 1B tested three established detection methods on the Path B positive
control (same sims, traces, MNE filter, and fit as the baseline; only the
detector changes). Full grid: 3 methods (plus 1 diagnostic scale variant)
times 3 thresholds (4.0, 3.0, 2.5 SD) times 3 sigmas (0.9, 1.0, 1.1) times 3
seeds (12345, 999, 777), plus a true raster ceiling reference per cell.
117 rows. Full run 634 seconds wall on Beast (4 workers).

## Verdict

1. Gate bar: PASS for matched filter plus peak detection, empirical SD scale,
   at 3.0 SD and at 4.0 SD (first method to pass the Path B gate; baseline
   Varley fails alpha). Critical alpha error plus 6.4 to plus 7.7 percent at
   3.0 SD, plus 7.4 to plus 8.0 percent at 4.0 SD, all 3 seeds; tau 1.458 to
   1.478; mean size CIs separated on every seed.
2. Program bar: FAIL for every method. Best (matched filter, empirical SD,
   3.0 SD) misses alpha 5 percent (plus 6.4 to plus 7.7 percent) and mean
   size 20 percent (minus 77 to minus 79 percent; detected 15.0 to 16.4
   versus true 65.4 to 74.2).
3. Peak detection equals baseline Varley at 4.0 SD to 3 decimals (tau 1.562,
   1.546, 1.554; alpha error plus 15.4, plus 13.7, plus 15.3 percent),
   proving the R step adds nothing at 4.0 SD and is not what splits
   avalanches. Gate FAIL at all thresholds.
4. Threshold plus binarize without coherence: recall 1.000 but alpha error
   plus 8.4 to plus 37.4 percent (seed unstable) and mean size 187 to 382
   (4 to 6 times true). Gate FAIL. Dropping R does not fix alpha.
5. Matched filter with MAD based noise SD (diagnostic): gate FAIL, narrowly
   at 4.0 SD (alpha error plus 9.8 to plus 11.2 percent), catastrophically
   at 2.5 SD (tau about 3.1, alpha error about plus 130 percent, noise
   flood, precision 0.35 to 0.42).

## Mechanism (the finding that matters for step 2)

1. Threshold is a dead knob at criticality. Z at true spikes: median 12.13
   SD, 99.9 percent above 4 SD. Only 224 of 11.66 million local maxima sit
   between 2.5 and 4.0 SD. Peak detection recall is flat 0.619 to 0.625
   across 2.5 to 4.0 SD.
2. The failure is peak merging. Same channel ISI median 6 ms at criticality
   (64 percent at or below 10 ms); isolated filtered pulse is 7 ms wide
   above 4 SD. Spikes on the same channel within about 10 ms sum into one
   local maximum: 48,914 peaks for 113,249 spikes, recall 0.62, merge loss
   0.57. Nearest peak within 2 ms for 62.3 percent of spikes, within 25 ms
   for 100 percent.
3. Matched filtering merges more (25 ms template): recall 0.46, merge loss
   0.65 to 0.67, yet alpha improves to plus 7 to 8 percent. The gate pass
   comes from a worse detector. The gate bar needs a mean size or recall
   leg before it certifies a detector for monkey data.
4. Truth ceiling passes the program bar at criticality (alpha error minus
   1.1 to minus 3.1 percent, mean size minus 7 to minus 8 percent), so the
   fit and avalanche definition are not the problem.
5. Fit robustness caveat: one xmin flip moves alpha error 45 points
   (matched filter empirical SD at 2.5 SD, seed 999: alpha error plus 52.3
   percent, xmin 18, versus plus 6.7 to plus 7.9 percent on the other
   seeds). Report xmin and xmax with alpha and tau.

## Recommendation for step 2

1. Carry forward matched filter plus peak detection, empirical SD, 3.0 SD.
2. Do not spend step 2 effort on threshold tuning (dead knob at
   criticality; floods only at low rate).
3. The failure to fix is peak merging (same channel spikes within about
   10 ms). Splitting merged peaks needs deconvolution style peak splitting,
   outside the tested methods. Matched pursuit was retired by Reza Nov 26;
   reintroducing any peak splitting method needs his explicit call.

## Files (Beast, /home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_methods/)

1. `pathb_methods.csv` (117 rows, md5 2bb462a3d35b720798e37ca18578c1cc).
2. `PATHB_METHODS.md` (full report).
3. `run_pathb_methods.py` (runner).
4. `pathb_methods_details.json` (provenance, verdict, fit details).
5. `run.log`, `smoke.log`, `probe.log` (logs).
6. Supporting scripts: `probe_detect.py`, `diag_maxima_heights.py`,
   `diag_pulse_shape_isi.py`, `diag_isi_all_cells.py`,
   `analyze_tables.py`, `analyze_anomalies.py`, `check_verdict_1a.py`.
