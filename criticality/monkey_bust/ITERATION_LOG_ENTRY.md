# Iteration log entry: Monkey Criticality or Bust, final verdict (Worker 4)

Date: 2026-11-28. Worker: 4 (final verdict).

## Verdict: (b) THE DATA IS NOT CRITICAL

The Varley criticality claim does not hold on this monkey ECoG data with a
validated pipeline. Best validated pipeline is the Path B gate passer
(matched filter plus peak detection, empirical SD, 3.0 SD). Awake whole128
under it, n = 8 scans: tau 2.516 [2.315, 2.851], MR 0.409 [0.311, 0.499],
mean size 1.84 [1.54, 2.13], alpha 2.800. Matched subsampled critical sim
(random 128, sigma 1.0, n = 15): tau 1.440 [1.350, 1.495], MR 0.808
[0.773, 0.829], mean size 18.50 [14.27, 21.66]. Monkey sits below even the
subsampled subcritical sim (sigma 0.9: tau 1.902, MR 0.629, mean size 3.84)
on all three measures, non-overlapping ranges. No method moves the data
toward criticality (Varley 2.5 moves away; matched filter 4.0 nearly
unchanged from baseline). Program bar still unpassed by every method on
Path B, so detection is not fixed; the verdict is about the best validated
pipeline now available, not about all possible pipelines.

## What was delivered

1. `monkey_bust/MONKEY_CRITICALITY_OR_BUST.md` (final report, verdict first).
2. `monkey_bust/figures/fig_decisive_comparison.png` (new summary figure;
   script `monkey_bust/figures/make_decisive_comparison.py`). Step 2 figures
   reused, not rebuilt. No Step 1 or Step 3 figures exist; tables cited.
3. `monkey_bust/verify_headlines.py` plus `monkey_bust/verify_headlines.log`
   (all headline numbers recomputed from the step CSVs; nothing copied
   from the brief).

## Verification notes (Worker 4 recomputation)

1. Step 1A, 1B, and 2 numbers reproduce the brief exactly (including the
   random-only Step 3 ladder: sigma 1.0 tau 1.440, MR 0.808, mean size
   18.50; sigma 0.9 tau 1.902, MR 0.629, mean size 3.84).
2. Step 3 ladder numbers are random-128 only (n = 15 per sigma).
   `score152_ref` (152-node reference subset, sigma 1.0 tau 1.188,
   MR 0.933, mean size 60.59) is excluded; including it gives n = 18 means
   tau 1.398, MR 0.829, mean size 25.52, verdict unchanged.
3. Monkey scaling-line distance reproduces exactly: per-condition whole128
   awake rows, mean-field line, mean 0.456, range 0.119 to 0.800, n = 8
   (`mr_percondition/avalanche_fits.csv`). The 0.32 to 0.86 figures are the
   QUASICRITICALITY_R1 accepted-tail-fit means (0.320 uncleaned, 0.864
   cleaned awake), confirmed in `QUASICRITICALITY_R1.md`.
4. Allen correction direction confirmed but exact numbers NOT reproduced:
   no Allen file now on Beast yields the coordinator pair (0.438 on the
   slope-1.218 line; 1.007 on the slope-2.0 line) for any 36-row subset
   tried (closest: gated-file stored 13 rows, mean 0.436 on slope 1.218,
   0.860 on slope 2.0; 9 visual regions x 4 windows seed 12345, n = 36
   exactly, 0.313 on slope 1.218, 1.241 on slope 2.0). In every variant
   Allen on the common mean-field line (1.24 to 1.35) is farther than
   monkey awake (0.456), so the contrast reversal stands; Allen phase-1
   verdict stays OPEN. The report states this gap plainly and does not
   quote 0.438/1.007 as reproduced. The file literally named
   `allen_region_results.csv` does not exist on Beast.
5. Real-1014 seeds confirmed as 1, 2, 3 in
   `step3_subsampling/subsampling_control.csv`.

## What would change the verdict

A method passing the Path B program bar (alpha within 5 percent AND mean
size within 20 percent of true, all seeds); a different validated pipeline
(field forward-model validated) recovering criticality on the real data; or
a forward-model control showing field measurement itself produces the
monkey numbers. None exists yet. If none is produced, the program closes
on verdict (b).
