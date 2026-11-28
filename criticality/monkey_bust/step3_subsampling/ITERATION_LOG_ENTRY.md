# ITERATION_LOG entry: step 3 subsampling control (Worker 3, Nov 28, 2026)

## Step 3: subsampling control — monkey is subcritical after subsampling correction

Worker 3 (Beast, Pool(4)). Full-1014 branching rasters at sigma 0.9/1.0/1.1
x seeds 1/2/3 regenerated from saved cascades (SCORE_SUBSET_R1.md method),
all 9 verified bit-exact, full fits reproduce branching_connectome_r1.csv
EXACTLY (max diff 0.0). Five random 128-unit subsets per raster (same 5
index sets, subset seeds 2001-2005), all fitted with fit_row_ours.

Subsampling effect at sigma 1.0 (full 1014 -> random 128): tau 1.196 ->
1.440 (+0.244), MR 0.958 -> 0.808 (-0.150), mean size 76.0 -> 18.5
(4.1x smaller), alpha 2.038 -> 1.647. Regimes still separate after
subsampling: mean size 3.84 (0.9) vs 18.5 (1.0) vs 132,074 (1.1, endemic,
no exponents); MR 0.629 vs 0.808 vs 0.942, no overlap.

Verdict: monkey awake whole128 (tau 2.411, MR 0.420, mean size 2.03) is
steeper/lower than the subsampled critical sim (tau 1.440, MR 0.808, mean
size 18.5) with non-overlapping ranges on tau, alpha, MR, and mean size,
and sits below even the subsampled subcritical (0.9) sim (tau 1.902, MR
0.629, mean size 3.84). Monkey is subcritical after subsampling
correction, below sigma 0.9 on the matched ladder. Non-separators, do not
quote as evidence: collapse gamma (monkey 1.425 vs sim 1.414), exponent
relation (monkey passes 3.7% seed-mean; known-critical full sim fails
202.8%), scaling-line distance (full critical sim is itself 0.289 off the
mean-field line).

RECORD CORRECTIONS flagged: (1) brief seeds 12345/999/777 do not exist
for the real-1014 run; recorded seeds are 1/2/3. (2) "Allen sits ON the
line (0.016-0.233)" is true only on the data-derived slope-1.218 line;
on the common mean-field line (slope 2.0) Allen recomputes to mean 1.007
(range 0.000-1.974), farther than monkey awake (mean 0.456). The
Allen-monkey contrast in the record uses different lines and does not
survive a common footing. (3) Record "monkey 0.32-0.86 off the line" is
the QUASICRITICALITY_R1 accepted-tail-fit means on other datasets, not
the range of the per-condition whole128 awake rows (0.119-0.800, mean
0.456). Monkey MR 0.19-0.57 and tau 2.08-2.88 verified exactly.

Caveat: the ladder corrects for channel count (128), not for field-vs-
spike measurement (sim is spikes; monkey is thresholded ECoG).

Files (Beast /home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/
step3_subsampling/): subsampling_control.csv (63 rows),
SUBSAMPLING_CONTROL.md, run_subsampling.py, analyze_subsampling.py,
details_run/*.json (9).
