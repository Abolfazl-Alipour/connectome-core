# S-core as a subset of the full-1014 raster (SCORE_SUBSET_R1)

Date: Nov 28, 2026. Worker: Beast compute subagent. Reza approved Nov 28, 15:10 CST.
Question: at criticality, does the s-core observed inside the full-network run give the
isolated s-core tau (1.376) or the full-network tau (1.196)?

## 0. Method: how the raster was obtained (read first)

The full binary branching raster was NOT saved on disk by the R1 grid run. Only cascade
summaries (sizes, durations, mean offspring) were saved in `cascades/*.npz`. The raster
used here was REGENERATED deterministically from the recorded inputs: adjacency from
`real_degree_matched_1014_edges.csv`, p and n_steps from the parent `details/*.json`,
seed, with `synth_common.branching_raster` (fully seeded, `np.random.default_rng(seed)`).
Before any subset fit, each regenerated raster was VERIFIED bit-exact against the saved
cascade summaries: cascade sizes array-equal, durations array-equal, mean offspring
equal to full float precision. All 15 cells verified True, 0 errors. This is recovery
of the identical raster, not a new simulation: no new seed, no new p, no new
realisation was introduced. The subset fits are therefore on the same raster as the
original run and are directly comparable to the Yeo subsets in
`branching_connectome_r1_subsets.csv`, which were fitted the same way
(`our_pipeline.fit_row_ours`, seed=0) on the same rasters during the grid run.

S-core rows: the `node_id` column of `score_induced_152_nodes.csv` (152 nodes, 0-based
indices into the 1014-node raster; min 7, max 1013). Fit: `op.fit_row_ours(R[idx, :]`,
seed=0), exactly as the Yeo subsets in `run_grid_r1.py`. No NCC columns (our-pipeline
only, per task). No config-1014 control (Reza: not now). Runner:
`run_score_subset.py`; per-cell details in `details_score_subset/*.json` (15 files,
kept out of `details/` so `collect_r1.py` never picks them up).

Terminology: the quantity in the CSV column `own_br_beggs` (legacy column name) is the
branching parameter sigma (Beggs & Plenz 2003), mean of a(t+1)/a(t) within avalanches.
The exponent-relation residual is |gamma_implied - gamma_reg| / gamma_reg, where
gamma_implied = (alpha - 1) / (tau - 1). Two averages are reported: the residual of
the seed means, and the mean of the per-seed residuals. Corrected p is diagnostic
only, never a gate (standing rule).

## 1. Verdict: the key question

At sigma 1.0 (criticality), the subset s-core tau is **1.188**. It matches the FULL
network (**1.196**), NOT the isolated s-core (**1.376**). Difference subset-vs-full:
0.008. Difference subset-vs-isolated: 0.188. The s-core observed inside the full run
behaves like the full network, not like the s-core run alone. The observation mode
sets the tau, not the node set.

Mean size at 1.0 tells the same story: subset 60.6, full 76.0, isolated 32.5. The
s-core rows inside the full run show avalanches nearly twice as large as the isolated
s-core run produces, because the s-core nodes are driven by the whole network
(activity flows in from the periphery and back out). The mean-size 95% ranges do not
overlap (subset about 50-73, isolated about 28-38), so the difference is real, not
seed noise. MR does not distinguish the modes (subset 0.933, isolated 0.934, full
0.958). The branching parameter sigma is lower on the subset (1.169) than on the
isolated run (1.225) or the full run (1.222): activity that passes through outside
nodes is invisible to the subset, so the measured branching is lower. That is a
subsampling effect on the branching parameter, not a regime difference.

At sigma 0.9 the picture flips: subset tau 1.604 matches the ISOLATED s-core (1.586),
not the full network (1.486). Difference subset-vs-isolated: 0.018. Difference
subset-vs-full: 0.118. Alpha also matches isolated (1.897 vs 1.873) and not full
(2.193). So subcritically the subset shows its own local exponents; at criticality
it inherits the whole system's exponents. The mechanism is the correlation length: at
criticality avalanches span the system, so a subset inherits the whole run;
subcritically avalanches are small and local, so the subset shows local dynamics.
(Epistemic status: the flip is measured on 3 seeds per cell; the correlation-length
mechanism is the interpretation, not a separate measurement.)

At sigma 0.5 the subset sits closer to the full network on tau (2.390 vs full 2.451,
isolated 2.267) and alpha (3.084 vs full 3.045, isolated 2.352), but the subset alpha
is unstable: per-seed alphas are 2.50, 2.52, 4.24, so the seed mean is pulled by seed
3. Gamma_reg at 0.5 (1.330) is a 2-seed mean (seed 3 not estimable). Do not over-read
the 0.5 alpha.

## 2. Comparison table (seed means; 3 seeds per cell)

| sigma | mode | tau | alpha | mean size | MR | branching param. sigma | gamma_reg | gamma_collapse | exp-rel resid (seed-mean) | exp-rel resid (mean of seeds) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | isolated s-core | 2.267 | 2.352 | 2.0 | 0.512 | 1.261 | 1.461 | 1.530 | 27.0% | 26.9% |
| 0.5 | subset s-core | 2.390 | 3.084 | 1.8 | 0.446 | 1.236 | 1.330 | 1.390 | 17.1% | 17.1% |
| 0.5 | full 1014 | 2.451 | 3.045 | 2.0 | 0.538 | 1.347 | 1.864 | 2.003 | 24.4% | 24.2% |
| 0.9 | isolated s-core | 1.586 | 1.873 | 10.9 | 0.886 | 1.288 | 1.720 | 1.763 | 13.2% | 13.2% |
| 0.9 | subset s-core | 1.604 | 1.897 | 9.7 | 0.858 | 1.254 | 1.502 | 1.533 | 0.9% | 1.5% |
| 0.9 | full 1014 | 1.486 | 2.193 | 11.4 | 0.898 | 1.382 | 2.002 | 2.107 | 22.6% | 22.6% |
| 1.0 | isolated s-core | 1.376 | 1.766 | 32.5 | 0.934 | 1.225 | 1.761 | 1.803 | 16.9% | 17.1% |
| 1.0 | subset s-core | 1.188 | 1.614 | 60.6 | 0.933 | 1.169 | 1.500 | 1.540 | 152.3% | 154.2% |
| 1.0 | full 1014 | 1.196 | 2.038 | 76.0 | 0.958 | 1.222 | 1.948 | 2.070 | 202.8% | 204.9% |
| 1.1 | isolated s-core | 1.053 | 1.555 | 936.8 | 0.974 | 1.064 | 1.637 | 1.763 | 542.6% | 543.8% |
| 1.1 | subset s-core | - | - | 233,448 | 0.980 | 1.023 | - | - | - | - |
| 1.1 | full 1014 | - | - | 424,649 | 0.992 | 1.009 | - | - | - | - |
| 1.5 | isolated s-core | - | - | 1,044,100 | 0.996 | 1.005 | - | - | - | - |
| 1.5 | subset s-core | - | - | 3,147,400 | 0.997 | 1.003 | - | - | - | - |
| 1.5 | full 1014 | - | - | 7,781,545 | 0.999 | 1.001 | - | - | - | - |

"-" at 1.1/1.5 means no exponent: the subset had 4/7/4 avalanches at 1.1 and 1/1/2
at 1.5, far below the 500-avalanche gate, so nothing was forced. The isolated s-core
at 1.1 still had 772/867/864 avalanches (tau 1.053); at 1.5 it had 2/3/5, so no tau
either. The huge mean sizes at 1.1/1.5 are the endemic regime (one giant avalanche
spanning the raster), not avalanche statistics.

## 3. Per-seed values at sigma 1.0

Subset s-core: seed 1 tau 1.144, alpha 1.450, mean size 61.6, n_av 1827;
seed 2 tau 1.115, alpha 1.680, mean size 59.6, n_av 1868;
seed 3 tau 1.304, alpha 1.712, mean size 60.6, n_av 1807.
Isolated s-core: seed 1 tau 1.347, alpha 1.752, mean size 34.0, n_av 4675;
seed 2 tau 1.350, alpha 1.787, mean size 32.3, n_av 4827;
seed 3 tau 1.432, alpha 1.758, mean size 31.1, n_av 4790.
Full 1014: seed 1 tau 1.295, alpha 2.028, mean size 77.3, n_av 5108;
seed 2 tau 1.142, alpha 2.044, mean size 75.8, n_av 5105;
seed 3 tau 1.152, alpha 2.041, mean size 74.8, n_av 5126.

The subset tracks the full network's seed-to-seed variation (subset seeds 1-2 near
full seeds 2-3; subset seed 3 near full seed 1), because the subset is a view of the
same run. That is itself evidence that the subset inherits the full run. The subset
tau seed spread (1.115-1.304) is wider than the isolated spread (1.347-1.432).
Corrected tau p on the subset at 1.0 is 0.064, 0.028, 0.000 (all rejected;
diagnostic only). The reg-vs-collapse scaling check passes on all 9 fitted subset
cells (0.5, 0.9, 1.0 x 3 seeds), consistent with the prior finding that it
separates nothing.

## 4. Exponent relation

- Subset s-core FAILS at 1.0: 152% (seed-mean), 154% (mean of seeds). Per-seed
  implied gammas are 3.11, 5.90, 2.35 against measured gamma_reg 1.46, 1.47, 1.56.
  The failure is structural: tau near 1 makes (alpha - 1) / (tau - 1) explode, the
  same as the full network (203%).
- Subset s-core PASSES at 0.9: 0.9% (seed-mean), 1.5% (mean of seeds); per-seed
  residuals 0.1%, 0.7%, 3.7%, all pass individually. The isolated s-core fails at
  0.9 (13.2%) and the full network fails at 0.9 (22.6%). So the exponent-relation
  pass does NOT track criticality: it passes subcritically (0.9) on the subset and
  fails at criticality (1.0) on the same subset. This mirrors the Default Mode
  finding (pass only as a subset of the s-core raster at 1.0, fail elsewhere) and
  strengthens it: the pass follows the (graph, subset, sigma) combination, not the
  critical point.
- Contrast with Default Mode: the DM subset of the s-core raster passes at 1.0
  (0.2%), but the WHOLE s-core subset fails at 1.0 (152%). So the DM pass is
  specific to the DM node set, not to the s-core as a whole.
- At 0.5 the subset fails (17.1%) but is closer than isolated (27.0%) and full
  (24.4%).

## 5. What it means

1. The fitted tau is an observation-mode quantity, not a network property. The same
   152 nodes give tau 1.376 alone and 1.188 inside the full run. Quoting "the
   s-core tau" without the mode is meaningless.
2. The s-core's "own" tau (1.376) exists only in the isolated run. Inside the real
   system (the full network), the core's observed tau is the full network's tau
   (1.196).
3. For the Dec 1 story: the subnetwork thesis cannot rest on isolated-graph
   exponents. A subnetwork's exponents must be measured the way the brain is
   measured (as a subset of the whole system), and there the subnetwork inherits
   the whole system's exponents at criticality.
4. The exponent relation is not a criticality detector here: it passes at 0.9
   (subcritical) on the subset s-core and fails at 1.0 (critical) on the same
   subset.
5. MR and the branching parameter sigma do not distinguish the modes at 1.0 (MR
   0.933/0.934/0.958; branching parameter sigma 1.169/1.225/1.222). Tau, alpha,
   mean size, and gamma do.

## 6. Files

- `branching_connectome_r1_score_subset.csv` (15 rows; subset_network=score-152,
  n_nodes_subset=152, graph=real-1014; own-pipeline columns mirror
  `branching_connectome_r1_subsets.csv`; plus `exp_rel_resid` per cell and
  `regen_verified`; no NCC columns)
- `details_score_subset/*.json` (15 per-cell details)
- `run_score_subset.py` (runner, idempotent)
- `SCORE_SUBSET_R1.md` (this report)

Sources: `branching_connectome_r1.csv` (258 rows) and
`branching_connectome_r1_subsets.csv` (240 rows) for the isolated and full-network
comparison values; `BRANCHING_CONNECTOME_R1.md` sections 1a, 4e, 5f, 5g.
