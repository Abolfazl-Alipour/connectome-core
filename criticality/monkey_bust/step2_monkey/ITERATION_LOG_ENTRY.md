# Iteration log entry: step 2 threshold sweep on real monkey data (Worker 2)

Date: 2026-11-28. Program: Monkey Criticality or Bust, step 2.

1. Worker 2 applied the step 1 gate passers to the real monkey ECoG
   (20 scans, 4 days by 5 conditions, per-condition ICA cleaning, real
   MNE filter). Three new detectors ran on the same cleaned trace per
   scan: matched filter plus peak detection at 3.0 SD and 4.0 SD
   (empirical SD, sim pulse template exactly), and Varley coherence
   raster at 2.5 SD. Baseline Varley 4.0 rows were copied from the
   existing files, not recomputed.
2. Answer: no. No method moves the data toward criticality. Whole128
   awake tau is 2.41 (baseline), 2.89 (Varley 2.5), 2.52 (matched
   filter 3.0 SD), 2.47 (matched filter 4.0 SD). Whole128 awake MR is
   0.42, 0.51, 0.41, 0.41. Whole128 awake mean size is 2.03, 2.70,
   1.84, 1.87. The step 1 gate pass does not transfer to real data.
3. Varley 2.5 moves awake tau and alpha away from criticality (alpha
   3.74) while raising MR and mean size. It finds 11.14x baseline
   events (208,224 per scan) and its raster is saturated (mean max
   avalanche size 304 events).
4. The matched filter at 3.0 SD finds 1.34x baseline events (25,024
   per scan) but leaves awake alpha (2.80) and tau (2.52) almost
   unchanged from baseline. Its sim recall was 0.48, and recall cannot
   be measured on real data (no ground truth).
5. The matched filter at 4.0 SD finds 0.29x baseline events (5,452
   per scan) and goes nearly silent on quiet anesthetized scans (279
   events on 20120802PF anesthetized). Eight of its cells fall below
   500 avalanches.
6. Only Varley 2.5 anesthetized whole128 cells get tau near 1.9 (two
   of four days), with alpha still 2.76 to 4.01 and MR at most 0.70.
   This is not treated as a criticality signal (judgment): it is
   anesthesia only, inconsistent across days, and from a saturated
   raster.
7. FPN stays furthest from criticality under every method (tau 3.19
   to 3.45, MR 0.13 to 0.25). No condition separates under any method.
8. Files (Beast, monkey_bust/step2_monkey/): threshold_sweep.csv
   (240 rows), means_by_method.csv, mf_sd_per_scan.csv,
   threshold_sweep_details.json, rasters/ (60 rasters, 5.9 GB),
   fig_tau_vs_method.png, fig_mr_vs_method.png,
   fig_meansize_vs_method.png, run_step2_monkey.py,
   analyze_step2.py, STEP2_THRESHOLD_SWEEP.md (full report).
9. Caveats for the coordinator: the matched filter template is the
   sim pulse, not tuned to monkey data; the empirical SD varies
   3-fold across scans (median 32.76 to 96.61); alpha error against
   the exact target is about plus 92 to plus 103 percent for all
   methods on real data, so it cannot separate methods there; the
   collapse gamma is not estimable on FPN for baseline and both
   matched filter methods.
