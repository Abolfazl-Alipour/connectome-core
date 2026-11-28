# Iteration log entry — Worker 1A threshold sweep (2026-11-28)

Swept the coherence_raster threshold (4.0 / 3.0 / 2.5 / 2.0, R=0.75 fixed)
on the Path B positive control, 9 cells (sigma 0.9/1.0/1.1 x seeds
12345/999/777), sim + MNE-filtered traces generated once per cell, all
thresholds in memory, no traces saved. Thr 4.0 reproduces the baseline CSV
exactly. Headline at critical (sigma 1.0): recall is FLAT at 0.62 at every
threshold, so lowering the threshold recovers no missed spikes (the loss is
segment merging, 0.73-0.74, threshold-independent); precision falls
0.97 -> 0.97 -> 0.91-0.93 -> 0.55-0.66. Gate bar: PASS only at thr 2.5
(tau 1.431-1.542, alpha err +8.0 to +9.3%, CI pass), FAIL at 4.0, 3.0, 2.0.
Program bar: FAIL at every threshold (best, thr 2.5: alpha err 8.0-9.3% vs
5% bar, mean size 10.2-13.7 vs true 65.4-74.2). The 2.5 gate pass is
marginal and partly a moving exact target (alpha_exact rises 1.53 -> 1.66-1.72
as the fitted range changes); mean size gets worse at 2.5 than at 4.0.
Verdict: no threshold fixes Path B; best threshold is 2.5 on the gate bar
only. Subcritical rows collapse into noise below 4.0 (precision 0.01 at
thr 2.0, tau 5.1-5.2). Files:
monkey_bust/step1_threshold/pathb_threshold_sweep.csv,
PATHB_THRESHOLD_SWEEP.md, run_pathb_threshold_sweep.py.
