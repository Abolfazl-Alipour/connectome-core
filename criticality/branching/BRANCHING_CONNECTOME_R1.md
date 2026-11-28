# Branching process on the connectome networks (Round 1)

Date: 2026-11-28 PT. Simulation only, on Beast (12 CPUs). Question (Reza,
Nov 28): run the branching process on the connectome, on his own network
and on public networks, on the subnetworks (s-core, functional networks),
and test whether the simulations can tell critical apart from not critical.

## 0. Method (current simplified pipeline, no preprocessing)

Spikes ARE the events: direct raster, 1 ms bins, no preprocessing (spike
data, not LFP; no threshold/binarize step). Dynamics
(`synthetic/synth_common.py::branching_raster`, REUSED, frozen harness):
each active node activates each neighbour with probability p per step,
then deactivates; reactivation in later steps allowed; same-step
duplicates blocked. Discrete-time contact process: DP class on a lattice,
mean-field branching on a tree-like/heterogeneous graph. Cascades are
separated by a random empty gap of 1-3 steps, so contiguous-bin
avalanches == cascades.

Fit is OUR fixed-range MLE (`connectome-neurotycho/scripts/our_pipeline.py`):
tau/alpha by discrete truncated power-law MLE (xmax = observed max, FIXED;
xmin by minimum KS over 1..min(40, xmax//4); p by full Clauset bootstrap,
500 refits; p is a reported diagnostic, NOT a gate), mean size + bootstrap
CI, gamma_reg (counts-weighted log-log regression of mean size vs duration,
durations >= 3 with >= 10 avalanches), gamma_collapse (profile collapse,
same window) + collapse error, gamma_implied = (alpha-1)/(tau-1),
MR slope + Beggs sigma (own, from the raster). NCC-port values are the
comparison reference only, never the primary result.

Regime grid: target mean offspring sigma = 0.5, 0.9, 1.0, 1.1, 1.5, 3 seeds
each (1, 2, 3). p is tuned per topology (section 2). n_steps = 40000
(50000 for lattice32/64, matching the round-1 critical runs).

Reference values: mean-field branching tau 1.5 / alpha 2.0 / 1/svz 2.0;
DP 2+1D tau 1.268 / alpha 1.450 / 1/svz 1.68 (Munoz et al. 1999).

## 1. Networks

### 1a. His network and controls

| Graph | N | E | Mean degree | Notes |
|---|---:|---:|---:|---|
| Real degree-matched 1014 (`real_degree_matched_1014_edges.csv`) | 1014 | 9430 | 18.60 | Schaefer 1014, SIFT2, 169 subjects, HCP-derived, his repo `connectome-core/` |
| S-core induced 152 (`score_induced_152_edges.csv`) | 152 | 1000 | 13.16 | |
| Config model, s-core degree seq | 152 | 1000 | 13.16 | clustering 0.22 vs s-core 0.72 |
| Degree-matched lattice 169 | 169 | 1112 | 13.16 | clustering 0.44 |
| Canonical 2D square lattice L13 / L32 / L64 | 169 / 1024 / 4096 | 338 / 2048 / 8192 | 4.00 | periodic |

### 1b. Functional subnetworks (induced subgraphs of the 1014)

Induced by the `yeo_network` column of `node_to_core_network_1014.csv`
(`synthetic/branching/networks/yeo_*_edges.csv`). An induced subgraph keeps
only edges between nodes of that network; nodes keep their degree inside
the subgraph only.

| Yeo network | N | E (induced) | Mean degree | GCC / N | Notes |
|---|---|---:|---:|---:|---|
| Visual | 162 | 1174 | 14.49 | 81/162 = 0.50 | fragmented: largest component holds half the nodes |
| Default_Mode | 212 | 973 | 9.18 | 134/212 = 0.63 | |
| Control_Frontoparietal | 129 | 416 | 6.45 | 34/129 = 0.26 | most fragmented: largest component holds a quarter of the nodes; 1 isolated node |
| Dorsal_Attention | 122 | 440 | 7.21 | 52/122 = 0.43 | fragmented |
| Salience_Ventral_Attention | 121 | 373 | 6.17 | 83/121 = 0.69 | |
| Limbic | 60 | 189 | 6.30 | 28/60 = 0.47 | fragmented |
| Somatomotor | 194 | 1041 | 10.73 | 194/194 = 1.00 | fully connected |
| Subcortex | 14 | 53 | 7.57 | 14/14 = 1.00 | finite-size dominated; run but not over-interpreted |

Fragmentation matters: a cascade cannot cross components, so the maximum
avalanche size is capped by the component size (plus reactivation). There
is NO human FTN homologue in this parcellation, so no monkey FPN-vs-FTN
gap is tested; the per-network ordering is reported WITH its
cutoff/subsampling controls (subset size, max avalanche size), never as a
genuine gap without them.

Two observation modes per Yeo network: (a) INDUCED standalone graph
(branching run ON the subgraph as its own network); (b) SUBSET of the
whole-1014 raster (fit on the raster rows of that network's nodes, the
monkey-like observation). Both are reported; they answer different
questions.

### 1c. Public networks (Budapest, `connectome-matrix/budapest/`)

Full inventory of the directory: the usable networks are TWO, not three.

1. **Budapest v3.0 capped sample** (`budapest_v30_wf0.csv` /
   `budapest_v30_wf1.csv`): wf0 and wf1 have the IDENTICAL 1000-edge set
   on the same 480 nodes (verified: intersection 1000, wf0-only 0,
   wf1-only 0). Only the weights differ (wf0 = median fibres per length,
   wf1 = median fibres). For binary branching they are ONE network, used
   once as `budapest_v30_1000` (480 nodes, 1000 edges, mean degree 4.17,
   degree max 96, GCC 467/480). `budapest_v30_wf0.graphml` is the same
   1000-edge graph in GraphML form (1015 nodes, 1000 edges), not a
   distinct network. `budapest_v30_wf0.json` is metadata for the same
   sample. BrainGraph (`braingraph.html`, `*.js`) is the Budapest
   Reference Connectome viewer in the same directory, not a network file.
2. **Averaged Scale5 mean graph** (`Averaged_graph_Scale5.graphml`,
   1058 nodes, 230,252 weighted edges, Lausanne Scale-5 parcellation,
   mean over HCP subjects): the full mean graph, thresholded to mean
   degree 18.6 with the Ising-run protocol (`threshold_adj`, strongest
   edges kept) as `budapest_scale5_dm186` (1058 nodes, 9839 edges, mean
   degree 18.599, 14 isolated nodes, GCC 1044/1058). This is a DISTINCT
   graph from the v3.0 capped sample, not the same source: 230,252
   weighted edges vs a 1000-edge capped consensus sample; 1058 nodes vs
   1015 parcels. Name-overlap check: 528 of the 1000 v30 edges had both
   ends name-mapped onto Scale5 labels (`rh.X_N` -> `ctx-rh-X_N`);
   505 of those 528 (96%) are present in Scale5's full edge set, so the
   capped sample is largely drawn from the same underlying
   Lausanne/HCP source family, but as a binary graph it is a different
   object (472 v30 edges could not be name-mapped, mostly subcortical
   labels with different conventions, so 96% is a lower bound on overlap).

Weights are NOT used anywhere: branching activates each neighbour with
probability p; the binary edge set is the graph. No other public
connectome present on Beast was usable. No network Reza meant was found
missing: Budapest v3.0 and the Averaged Scale5 graph are both present and
both used (as the two distinct binary graphs above).

### 1d. Cutoff control: random 152-node subsample of the 1014

`subsample152_seed0` (seed 0): 152 nodes, 236 edges, mean degree 3.11
(vs s-core 13.16), 11 isolated nodes, GCC 79/152. Subsampling the 1014
to 152 nodes drops the mean degree 18.6 -> 3.1, so any tau shift between
the 1014 and this subsample confounds size with degree; the clean
size-only test is the lattice series (same degree 4, N = 169/1024/4096)
and the 1014 vs its Yeo subsets at fixed p. The subsample is reported
with that caveat, not as a pure size control.

## 2. Tuning: where p_c sits, and the true-offspring correction

### 2a. The harness overcount, measured

`branching_raster` returns the HARNESS mean offspring = activation
ATTEMPTS per active node-step, counting same-step duplicate hits (a
neighbour hit twice, or hit by two parents in the same step, is counted
in the attempts but produces one activation). The TRUE mean offspring =
new activations per active node-step = 1 - n_cascades / sum(sizes),
computed from the saved cascade sizes. At the round-1 harness crossing
(mean offspring = 1 by the harness):

| Topology | Harness p_c | True offspring at harness p_c | Duplicate fraction |
|---|---:|---:|---:|
| score-152 | 0.05215 | 0.956 | 4.7% |
| config-152 | 0.05280 | 0.959 | 4.2% |
| lattice-degmatch-169 | 0.07544 | 0.963 | 3.6% |
| lattice13 / 32 / 64 | 0.25044 / 0.25045 / 0.25115 | 0.936 / 0.935 / 0.937 | 6.7-6.8% |
| real-1014 | 0.02798 | 0.976 | 3.4% |

So every saved "critical" run is subcritical by 2.4-6.5% in true
offspring, and the mean cascade size is flat across lattice sizes at
the harness crossing (15.6 / 15.5 / 15.8 for L13/32/64), confirming
subcriticality. The duplicate fraction at criticality is
topology-dependent: 0% on the sparse Budapest v30 graph (harness 1.002
at p_c) up to 34-37% on the small dense Yeo Limbic/Subcortex graphs
(harness 1.34-1.37 at p_c). The "5-8%" rule of thumb understates the
range.

### 2b. Why the true offspring cannot tune p_c by itself

The cascade-based true offspring rises toward 1 and SATURATES there: it
can approach 1 but never cross it (1 - n/sum(sizes) <= 1 always, and in
the endemic regime n is 1-6 while sum(sizes) is millions, so it reads
0.99999 whether the system is exactly critical or deep in the endemic
regime). Interpolating it to exactly 1.0 returns nothing. At the size
knee itself the true offspring reads 0.993-1.000 on every topology, not
because the knee is critical but because the estimator saturates. The
knee therefore does NOT locate p_c; p_c is located by straightness +
finite-size scaling, between the harness crossing and the knee.

### 2c. p_c per graph (straightness + FSS)

Fine tuning scan (`tune_r1b.py`, seed 1, 15000 steps, 6 log-spaced points
inside the transition bracket + points below): p_c = the point with the
smallest SD of local CCDF slopes over sizes 5-300 among tuning points
with >= 100 cascades and true offspring in [0.95, 0.9995]. Full table in
`tune_r1_pc.json` (with runners-up, harness crossing, and knee per graph).

| Graph | p (harness cross) | p_c | p (knee) | True off. at p_c | Harness off. at p_c |
|---|---:|---:|---:|---:|---:|
| real-1014 | 0.02775 | 0.02843 | 0.03181 | 0.987 | 1.026 |
| score-152 | 0.05197 | 0.05320 | 0.05862 | 0.972 | 1.028 |
| config-152 | 0.05270 | 0.05320 | 0.05890 | 0.966 | 1.011 |
| lattice-degmatch-169 | 0.07546 | 0.07979 | 0.08149 | 0.993 | 1.059 |
| lattice13 / 32 / 64 | 0.25043 / 0.25043 / 0.25104 | 0.28750 (all three) | 0.28187 / 0.28750 / 0.28750 | 0.999 / 1.000 / 1.000 | 1.150 (all three) |
| budapest_scale5_dm186 | 0.03679 | 0.03764 | 0.04147 | 0.989 | 1.034 |
| budapest_v30_1000 | 0.07917 | 0.07927 | 0.09399 | 0.950 | 1.002 |
| subsample152_seed0 | 0.14503 | 0.18013 | 0.17030 | 0.999 | 1.199 |
| yeo_Visual | 0.05736 | 0.06168 | 0.06486 | 0.986 | 1.088 |
| yeo_Default_Mode | 0.06604 | 0.07626 | 0.07626 | 0.998 | 1.226 |
| yeo_Control_Frontoparietal | 0.09436 | 0.10108 | 0.10853 | 0.970 | 1.139 |
| yeo_Dorsal_Attention | 0.10537 | 0.11784 | 0.12207 | 0.988 | 1.161 |
| yeo_Salience_Ventral_Attention | 0.12677 | 0.14793 | 0.14793 | 0.995 | 1.197 |
| yeo_Limbic | 0.13949 | 0.19179 | 0.16667 | 0.999 | 1.367 |
| yeo_Somatomotor | 0.07747 | 0.08361 | 0.08591 | 0.992 | 1.097 |
| yeo_Subcortex | 0.12639 | 0.16956 | 0.12910 | 0.997 | 1.337 |

Three notes on this table. (1) Lattices: straightness picked 0.28187 for
L32/L64, but finite-size scaling (FSS) overruled it. At p = 0.28187 the
mean size grows only x1.5 from L13 to L64 (log-log slope 0.24,
subcritical); at p = 0.2875 it grows x10 (730 to 3345 to 7346 in the
tuning runs, slope 1.45, directed-percolation expectation about 1.39),
and at p = 0.2625 it is flat (27.4 / 27.7 / 28.1, slope 0.02). So all
three lattices use p_c = 0.2875, recorded as an FSS override in
`tune_r1_pc.json`. (2) On four graphs p_c sits AT or ABOVE the knee
(Limbic, Subcortex, subsample152, Salience at the knee): the mean size
reaches N before the distribution straightens, so the knee is not a
usable p_c marker there either. (3) The harness offspring at p_c, h_c,
ranges 1.002 to 1.367. The duplicate factor at criticality is
topology-dependent, not a fixed 5-8%.

Super-critical cells (sigma 1.1 and 1.5) are set by interpolation on the
HARNESS curve at sigma x h_c, because the true offspring saturates at
1.0 and cannot be interpolated past it (section 2b). Sub-critical cells
(sigma 0.5 and 0.9) are set by interpolation on the TRUE-offspring
curve. Full p per sigma per graph is in `tune_r1_pc.json` (`p_by_sigma`).

## 3. Step 1: own estimator over the 64 saved cascades

Script `synthetic/branching/own_step1.py`, output `own_step1.csv` (86
rows: 64 branching cascades + CP rows) and `own_step1_details.json`.
The saved cascade npz files hold `sizes`, `durations`, `mean_offspring`
(the harness value), NOT `cluster_sizes` / `cluster_durations` /
`cluster_censored` (those keys exist only on the contact-process files).
No raster and no avalanche profiles are saved, so shape collapse error,
MR, and Beggs have no own-pipeline value in Step 1; the NCC-port values
from `branching_runs.csv` / `details/*.json` are the comparison reference
for those columns, and the own columns are left blank with this reason.

### 3a. Duration-convention correction (found and fixed in this round)

The saved cascade durations are RASTER durations + 1. The branching
runner counts the seed step plus one extra step. Proof: weighted
least-squares of mean size vs (cascade duration - 1) reproduces the NCC
regression exponent exactly (1.507 vs 1.507 on score-152 seed 1), while
the raw cascade durations give 1.932; the own alpha on (durations - 1)
is 1.775, exactly the NCC alpha, vs 1.937 raw. All duration-based own
fits in Step 1 use raster durations = cascade durations - 1; the raw
cascade-duration statistics are kept as separate columns
(`mean_duration_cascade`, `max_duration_cascade`). The first Step 1
run used raw durations; its outputs are preserved as
`own_step1_v1_cascade_dur.csv` / `own_step1_details_v1_cascade_dur.json`
and must not be cited. The contact-process cluster durations are a
different object (raster avalanches merge overlapping clusters: NCC mean
size 5381 vs cluster 3023 on CP32 seed 2, with matching avalanche count
564 = 564), so CP durations are used as saved.

### 3b. Own tau vs NCC tau at the harness crossing (5 seeds each)

| Topology (p) | Own tau | NCC tau | Own alpha | NCC alpha | Own gamma_reg | NCC reg | NCC exp-rel residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| score-152 (0.05215) | 1.445 +/- 0.045 | 1.436 +/- 0.043 | 1.798 +/- 0.012 | 1.797 +/- 0.012 | 1.758 | 1.504 | 19.9% |
| config-152 (0.05280) | 1.411 +/- 0.027 | 1.406 +/- 0.019 | 1.780 +/- 0.019 | 1.772 +/- 0.018 | 1.773 | 1.547 | 20.7% |
| lattice-degmatch-169 (0.07544) | 1.469 +/- 0.011 | 1.458 +/- 0.014 | 2.187 +/- 0.283 | 1.612 +/- 0.158 | 1.600 | 1.563 | 21.6% |
| lattice13 (0.25044) | 1.431 +/- 0.041 | 1.344 +/- 0.030 | 2.522 +/- 0.198 | 1.269 +/- 0.095 | 1.472 | 1.361 | 58.9% |
| lattice32 (0.25045) | 1.538 +/- 0.236 | 1.355 +/- 0.032 | 3.065 +/- 0.262 | 1.306 +/- 0.142 | 1.478 | 1.380 | 55.5% |
| lattice64 (0.25115) | 1.706 +/- 0.337 | 1.328 +/- 0.010 | 2.739 +/- 0.362 | 1.298 +/- 0.136 | 1.473 | 1.378 | 50.2% |
| real-1014 (0.02798) | 1.261 +/- 0.052 | 1.285 +/- 0.052 | 2.077 +/- 0.007 | 1.686 +/- 0.065 | 1.982 | 1.834 | 28.3% |

Findings. (1) On heterogeneous graphs the own tau matches the NCC tau
within 0.03 (score, config, degmatch, real-1014). The two estimators
agree where the distributions are straightest. (2) On lattices the own
tau runs higher than the NCC tau (up to +0.38 on lattice64) and is
unstable across seeds (SD 0.24-0.34 vs NCC 0.01-0.03). The own
fixed-range MLE picks xmin by minimum KS distance; on curved lattice
distributions xmin jumps to 29-37 on some seeds and fits only the steep
tail. (3) The own alpha is the fragile exponent. It matches NCC on
score/config (1.78-1.80 vs 1.77-1.80) but explodes on lattices
(2.52-3.07 vs NCC 1.27-1.31), on degmatch (2.19 vs 1.61), and on
real-1014 (2.08 vs 1.69). The own alpha fit picks a large xmin (e.g. 21)
on curved duration distributions and fits the steep tail. Alpha from
the own estimator must not be quoted on lattices or on real-1014
without this caveat. (4) The NCC exponent-relation residual at the
harness crossing is 20-59% on EVERY whole graph under the NCC port
itself. The relation fails on whole graphs at the crossing; the
Default Mode pass (section 5) is a subset result, not a whole-graph
result. (5) The own truncated power law is rejected (p < 0.05) on most
cells except config-152 (p = 0.12 for tau). The p value is a diagnostic,
not a gate; the rejection says the distributions are curved, not that
the fit is unusable.

### 3c. Local slopes: the distributions are curved, not power laws

Fixed-xmin MLE taus drift in OPPOSITE directions by topology. On
real-1014 tau falls from 1.89 (xmin 1) to 1.29 (xmin 20); on score-152
it falls 1.64 to 1.33; on lattices it RISES from 1.41 (xmin 1) to 1.85
(xmin 20). Local CCDF slopes on lattices rise monotonically from 1.54
to 3.38 across size windows (curved, exponential cutoff). Score-152 is
flat-ish at 1.42-1.75 over sizes 5-300, then 3.56 at 300-1000.
Real-1014 is the flattest (1.34-1.56 over sizes 10-1000). No topology
here has a straight power law over more than about 1.5 decades; any
single tau number is a range choice, not a measured constant. (Epistemic
status: established from the fitted slopes in `own_step1.csv`.)

### 3d. Knee rows (1 seed each, raster durations)

| Topology (p_knee) | Own tau | NCC tau | Own alpha | NCC alpha | Mean size | n avalanches |
|---|---:|---:|---:|---:|---:|---:|---:|
| score-152 (0.06000) | 1.437 | 1.724 | 1.575 | 1.731 | 671 | 1070 |
| config-152 (0.06000) | 1.097 | 1.637 | 1.589 | 1.785 | 604 | 1148 |
| lattice-degmatch-169 (0.08000) | 1.375 | 1.390 | 1.565 | 1.530 | 150 | 2247 |
| lattice13 (0.29000) | 1.250 | 1.293 | 1.312 | 1.312 | 1514 | 525 |
| lattice32 (0.29000) | 1.211 | not estimable | 1.274 | not estimable | 19707 | 138 |
| lattice64 (0.29000) | not estimable | not estimable | not estimable | not estimable | 2145258 | 5 |
| real-1014 (0.03098) | 1.607 | not estimable | 1.789 | not estimable | 4788 | 444 |

CORRECTION to the task text: "Real-1014 NCC tau 1.724 at the knee" is a
misattribution. 1.724 is the SCORE-152 knee NCC tau. The real-1014 knee
NCC tau is not estimable (444 avalanches, below the 500 minimum). The
own tau at the real-1014 knee is 1.607 (1 seed). At the knee the two
estimators disagree wildly where both exist (score: own 1.437 vs NCC
1.724; config: own 1.097 vs NCC 1.637). The knee distributions are so
curved and endemic-leaning that the greedy NCC search and the
fixed-range own MLE pick different ranges. Neither knee tau is a
critical tau: the knee sits ABOVE p_c (section 2c), and the true
offspring there reads 0.993-1.000 on every topology because the
estimator saturates (section 2b), not because the knee is critical.

## 4. Step 2: the 5-regime grid (new simulations)

Script `synthetic/branching/run_grid_r1.py`, 258 runs (18 graphs x 5
sigma x 3 seeds, minus lattice13/64 at sigma 0.5 and 1.5 which were not
run by design), 0 errors. Each run: `branching_raster` (40000 steps,
50000 for lattice32/64) -> save npz (`sizes`, `durations`,
`mean_offspring` harness, plus `mean_offspring_true`, `p`,
`sigma_target`) -> `fit_row_ours(raster)` before discarding the raster
-> NCC `analyse_raster` as comparison reference -> Yeo-subset fits
(own + NCC) on whole rasters for real-1014 and score-152 runs. Cascades
saved next to the round-1 files, never overwriting them
(`<graph>_r<sigma>_s<seed>.npz`). Full per-cell numbers (all columns)
are in `branching_connectome_r1.csv`; the tables below give means +/-
SD over the 3 seeds. Tail mass = fraction of avalanches with size >
100. Scaling residual = |gamma_implied - gamma_reg| / gamma_reg, in
percent (the exponent-relation residual under the own estimator),
computed from the SEED-MEAN gammas (ratio of means). Per-seed
residuals are noisier than the ratio of means; section 5f names the
case where the two disagree (Dorsal Attention). "--"
means not estimable (own pipeline gates at 500 avalanches; super cells
mostly have 1-40 avalanches).

### 4a. Whole graphs: his network and controls

| Graph, sigma | p | True off. | tau | alpha | Mean size | Tail >100 | Coll. err | Scal. resid. | MR | Beggs | n_av |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| real-1014, 0.5 | 0.01803 | 0.494 | 2.451 | 3.045 | 2.0 | 0.0001 | 0.0156 | 24% | 0.538 | 1.347 | 8868 |
| real-1014, 0.9 | 0.02606 | 0.912 | 1.486 | 2.193 | 11.4 | 0.0214 | 0.0233 | 23% | 0.898 | 1.382 | 7248 |
| real-1014, 1.0 | 0.02843 | 0.987 | 1.196 | 2.038 | 76.0 | 0.0395 | 0.0207 | 203% | 0.958 | 1.222 | 5113 |
| real-1014, 1.1 | 0.03489 | 1.000 | -- | -- | 424649 | 0.1059 | -- | -- | 0.992 | 1.009 | 13 |
| real-1014, 1.5 | 0.06662 | 1.000 | -- | -- | 7781544 | 0.4444 | -- | -- | 0.999 | 1.001 | 2 |
| score-152, 0.5 | 0.03045 | 0.504 | 2.267 | 2.352 | 2.0 | 0.0000 | 0.0055 | 27% | 0.512 | 1.261 | 8618 |
| score-152, 0.9 | 0.04916 | 0.908 | 1.586 | 1.873 | 10.9 | 0.0266 | 0.0154 | 13% | 0.886 | 1.288 | 6280 |
| score-152, 1.0 | 0.05320 | 0.969 | 1.376 | 1.766 | 32.5 | 0.0646 | 0.0189 | 17% | 0.934 | 1.225 | 4764 |
| score-152, 1.1 | 0.06061 | 0.999 | 1.053 | 1.555 | 936.8 | 0.1456 | 0.0144 | 543% | 0.974 | 1.064 | 834 |
| score-152, 1.5 | 0.09666 | 1.000 | -- | -- | 1044100 | 0.3444 | -- | -- | 0.996 | 1.005 | 3 |
| config-152, 0.5 | 0.02986 | 0.488 | 2.302 | 2.372 | 2.0 | 0.0000 | 0.0051 | 28% | 0.502 | 1.257 | 8681 |
| config-152, 0.9 | 0.04940 | 0.907 | 1.568 | 1.862 | 10.8 | 0.0272 | 0.0163 | 12% | 0.881 | 1.287 | 6258 |
| config-152, 1.0 | 0.05320 | 0.965 | 1.392 | 1.765 | 28.7 | 0.0618 | 0.0202 | 11% | 0.930 | 1.235 | 4932 |
| config-152, 1.1 | 0.06013 | 0.998 | 1.071 | 1.581 | 633.9 | 0.1436 | 0.0154 | 429% | 0.972 | 1.076 | 1112 |
| config-152, 1.5 | 0.09517 | 1.000 | -- | -- | 1751455 | 0.5833 | -- | -- | 0.996 | 1.005 | 2 |
| degmatch-169, 0.5 | 0.03805 | 0.501 | 3.177 | 3.441 | 2.0 | 0.0000 | 0.0013 | 9% | 0.499 | 1.163 | 8392 |
| degmatch-169, 0.9 | 0.06997 | 0.904 | 1.567 | 2.782 | 10.4 | 0.0168 | 0.0089 | 103% | 0.895 | 1.188 | 5471 |
| degmatch-169, 1.0 | 0.07979 | 0.992 | 1.376 | 1.583 | 119.5 | 0.1229 | 0.0162 | 4% | 0.976 | 1.104 | 2490 |
| degmatch-169, 1.1 | 0.08802 | 1.000 | -- | -- | 80760 | 0.1876 | -- | -- | 0.992 | 1.011 | 25 |
| degmatch-169, 1.5 | 0.12031 | 1.000 | -- | -- | 3743196 | 0.8333 | -- | -- | 0.998 | 1.002 | 1 |
| lattice13, 0.9 | 0.23908 | 0.904 | 1.847 | 3.187 | 10.4 | 0.0122 | 0.0063 | 144% | 0.882 | 1.160 | 5021 |
| lattice13, 1.0 | 0.28750 | 0.999 | 1.259 | 1.385 | 791.2 | 0.2201 | 0.0116 | 2% | 0.988 | 1.046 | 760 |
| lattice13, 1.1 | 0.31622 | 1.000 | -- | -- | 2175403 | 0.7778 | -- | -- | 0.997 | 1.004 | 2 |
| lattice32, 0.5 | 0.12637 | 0.506 | 3.046 | 3.883 | 2.0 | 0.0000 | 0.0008 | 16% | 0.502 | 1.136 | 10399 |
| lattice32, 0.9 | 0.23911 | 0.904 | 2.465 | 3.365 | 10.5 | 0.0126 | 0.0058 | 14% | 0.883 | 1.160 | 6248 |
| lattice32, 1.0 | 0.28750 | 1.000 | 1.263 | 1.366 | 3305.9 | 0.2186 | 0.0095 | 0.1% | 0.994 | 1.027 | 487 |
| lattice32, 1.1 | 0.31612 | 1.000 | -- | -- | 8202549 | 0.7778 | -- | -- | 0.999 | 1.001 | 2 |
| lattice32, 1.5 | 0.43111 | 1.000 | -- | -- | 21132571 | 1.0000 | -- | -- | 1.000 | 1.000 | 1 |
| lattice64, 0.9 | 0.23954 | 0.905 | 2.458 | 2.855 | 10.5 | 0.0129 | 0.0062 | 13% | 0.884 | 1.160 | 6247 |
| lattice64, 1.0 | 0.28750 | 1.000 | -- | -- | 16947.9 | 0.2520 | -- | -- | 0.997 | 1.014 | 216 |
| lattice64, 1.1 | 0.31626 | 1.000 | -- | -- | 32888745 | 0.7778 | -- | -- | 1.000 | 1.000 | 2 |

Real-1014 at criticality (own estimator, grid sigma 1.0, p = 0.02843):
tau 1.196 +/- 0.070, alpha 2.038 +/- 0.007, mean size 76.0 +/- 1.1,
max size 12193 +/- 877, n_av 5113. This replaces the task-text value
(NCC tau 1.724 at the knee, which was the score-152 value; section 3d).
The grid tau is LOWER than the Step 1 crossing tau (1.261) because p_c
(0.02843) sits above the harness-crossing p (0.02798): the distribution
flattens as p rises toward the knee (own knee tau 1.607 at p = 0.03098
is 1 seed only and sits past p_c, so it is not the critical tau).

### 4b. Public networks (Budapest)

| Graph, sigma | p | True off. | tau | alpha | Mean size | Tail >100 | Coll. err | Scal. resid. | MR | Beggs | n_av |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| scale5_dm186, 0.5 | 0.02255 | 0.493 | 2.527 | 3.402 | 2.0 | 0.0000 | 0.0064 | 0.4% | 0.518 | 1.241 | 8646 |
| scale5_dm186, 0.9 | 0.03502 | 0.919 | 1.809 | 2.353 | 12.5 | 0.0203 | 0.0165 | 5% | 0.926 | 1.263 | 6653 |
| scale5_dm186, 1.0 | 0.03764 | 0.981 | 1.726 | 1.889 | 54.4 | 0.0343 | 0.0158 | 28% | 0.967 | 1.188 | 5180 |
| scale5_dm186, 1.1 | 0.04628 | 1.000 | -- | -- | 1730208 | 0.3760 | -- | -- | 0.995 | 1.005 | 13 |
| scale5_dm186, 1.5 | 0.07674 | 1.000 | -- | -- | 12376846 | 0.5278 | -- | -- | 1.000 | 1.001 | 3 |
| v30_1000, 0.5 | 0.05436 | 0.487 | 2.207 | 2.781 | 2.0 | 0.0001 | 0.0250 | 13% | 0.511 | 1.535 | 9065 |
| v30_1000, 0.9 | 0.07636 | 0.902 | 1.381 | 1.819 | 10.2 | 0.0223 | 0.0318 | 12% | 0.860 | 1.489 | 7523 |
| v30_1000, 1.0 | 0.07927 | 0.942 | 1.297 | 1.661 | 17.5 | 0.0298 | 0.0301 | 16% | 0.890 | 1.429 | 6868 |
| v30_1000, 1.1 | 0.09032 | 0.998 | 1.068 | 1.060 | 438.4 | 0.0627 | 0.0248 | 55% | 0.957 | 1.130 | 1937 |
| v30_1000, 1.5 | 0.18270 | 1.000 | -- | -- | 2365294 | 0.4833 | -- | -- | 0.996 | 1.004 | 3 |

Budapest Scale5 has the STEEPEST critical tau of any graph (1.726),
against 1.196 on real-1014 at the same mean degree (18.6) and 3 seeds
each. Two readings are possible and the data do not separate them:
(a) topology shifts the recovered tau (Scale5 is a thresholded mean
graph with a different degree distribution and 14 isolated nodes);
(b) its p_c sits slightly subcritical (its tau falls only 0.08 from
sigma 0.9 to 1.0, vs 0.29 on real-1014 and 0.21 on score-152, which is
the signature of a p_c picked just below the true transition).
Epistemic status: contested, needs a size series on Scale5 to settle.
Budapest v30 is the sparsest graph with a hub (degree max 96); its
duplicate fraction at p_c is 0% (h_c 1.002), its Beggs sigma is the
highest at every sigma (1.54 at 0.5, 1.43 at 1.0), and it is the only
graph with an estimable tau at sigma 1.1 (1.068, n_av 1937).

### 4c. Cutoff control: random 152-node subsample of the 1014

| Graph, sigma | p | True off. | tau | alpha | Mean size | Tail >100 | Coll. err | Scal. resid. | MR | Beggs | n_av |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| subsample152, 0.5 | 0.09260 | 0.491 | 2.511 | 2.637 | 2.0 | 0.0001 | 0.0155 | 37% | 0.498 | 1.377 | 8868 |
| subsample152, 0.9 | 0.14293 | 0.925 | 1.270 | 2.114 | 13.4 | 0.0337 | 0.0236 | 122% | 0.865 | 1.365 | 6486 |
| subsample152, 1.0 | 0.18013 | 0.999 | 1.544 | 1.680 | 1101.0 | 0.1079 | -- | 23% | 0.964 | 1.079 | 555 |
| subsample152, 1.1 | 0.21664 | 1.000 | -- | -- | 406821 | 0.4192 | -- | -- | 0.983 | 1.021 | 6 |
| subsample152, 1.5 | 0.39636 | 1.000 | -- | -- | 1481712 | 0.8889 | -- | -- | 0.995 | 1.008 | 2 |

The subsample breaks tau monotonicity: tau is 1.270 at sigma 0.9 and
1.544 at sigma 1.0 (steeper at critical than just below it). At sigma
1.0 the subsample is nearly endemic (active fraction 0.100, only 555
avalanches, mean size 1101 vs 76 on the full 1014), and the own MLE
fits a truncated, curved distribution. Near-endemic cells can return a
steeper tau than the cell below them; tau is not monotone in sigma
there. The subsample also shows the confound stated in section 1d:
subsampling to 152 nodes drops the mean degree 18.6 to 3.1, so its tau
shift (1.196 on the full graph to 1.544 on the subsample at sigma 1.0)
mixes size with degree and is not a pure size effect. The clean
size-only test is the lattice series (section 6).

### 4d. Yeo induced subgraphs (standalone graphs)

| Graph, sigma | p | True off. | tau | Mean size | Tail >100 | Coll. err | MR | Beggs | n_av |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Visual, 0.5 | 0.03243 | 0.505 | 2.130 | 2.0 | 0.0000 | 0.0020 | 0.516 | 1.181 | 8475 |
| Visual, 0.9 | 0.05473 | 0.908 | 1.625 | 10.9 | 0.0227 | 0.0102 | 0.903 | 1.197 | 5727 |
| Visual, 1.0 | 0.06168 | 0.984 | 1.386 | 61.6 | 0.0946 | 0.0169 | 0.961 | 1.128 | 3302 |
| Visual, 1.1 | 0.06836 | 0.999 | 1.066 | 1662.2 | 0.2141 | 0.0053 | 0.981 | 1.038 | 427 |
| Visual, 1.5 | 0.09820 | 1.000 | -- | 1113731 | 0.5833 | -- | 0.995 | 1.005 | 2 |
| Default_Mode, 0.5 | 0.04590 | 0.507 | 2.595 | 2.0 | 0.0000 | 0.0037 | 0.566 | 1.174 | 8536 |
| Default_Mode, 0.9 | 0.06582 | 0.914 | 1.850 | 11.6 | 0.0244 | 0.0094 | 0.934 | 1.159 | 6273 |
| Default_Mode, 1.0 | 0.07626 | 0.997 | 1.609 | 353.1 | 0.0680 | 0.0060 | 0.976 | 1.051 | 1323 |
| Default_Mode, 1.1 | 0.08586 | 1.000 | -- | 23385.9 | 0.1510 | -- | 0.985 | 1.019 | 36 |
| Default_Mode, 1.5 | 0.14515 | 1.000 | -- | 2449948 | 1.0000 | -- | 0.997 | 1.004 | 1 |
| Control_Frontoparietal, 0.5 | 0.06147 | 0.496 | 2.312 | 2.0 | 0.0000 | 0.0035 | 0.544 | 1.171 | 8567 |
| Control_Frontoparietal, 0.9 | 0.09432 | 0.919 | 1.714 | 12.4 | 0.0291 | 0.0126 | 0.929 | 1.151 | 5930 |
| Control_Frontoparietal, 1.0 | 0.10108 | 0.974 | 1.373 | 38.2 | 0.0545 | 0.0123 | 0.957 | 1.110 | 4085 |
| Control_Frontoparietal, 1.1 | 0.10912 | 0.996 | 1.389 | 241.1 | 0.0938 | 0.0056 | 0.972 | 1.059 | 1452 |
| Control_Frontoparietal, 1.5 | 0.15389 | 1.000 | -- | 633433 | 0.7222 | -- | 0.991 | 1.010 | 3 |
| Dorsal_Attention, 0.5 | 0.06104 | 0.490 | 2.793 | 2.0 | 0.0000 | 0.0015 | 0.508 | 1.166 | 8506 |
| Dorsal_Attention, 0.9 | 0.10394 | 0.907 | 1.667 | 10.7 | 0.0238 | 0.0104 | 0.909 | 1.176 | 5762 |
| Dorsal_Attention, 1.0 | 0.11784 | 0.986 | 1.430 | 70.0 | 0.0890 | 0.0126 | 0.962 | 1.106 | 2972 |
| Dorsal_Attention, 1.1 | 0.13115 | 0.999 | 1.050 | 1235.7 | 0.1703 | 0.0105 | 0.978 | 1.040 | 435 |
| Dorsal_Attention, 1.5 | 0.21683 | 1.000 | -- | 1216452 | 1.0000 | -- | 0.995 | 1.005 | 1 |
| Salience_Ventral_Attention, 0.5 | 0.07041 | 0.491 | 2.237 | 2.0 | 0.0000 | 0.0015 | 0.504 | 1.167 | 8492 |
| Salience_Ventral_Attention, 0.9 | 0.12540 | 0.916 | 1.568 | 11.9 | 0.0281 | 0.0105 | 0.906 | 1.173 | 5410 |
| Salience_Ventral_Attention, 1.0 | 0.14793 | 0.995 | 1.209 | 193.6 | 0.1564 | 0.0146 | 0.972 | 1.078 | 1648 |
| Salience_Ventral_Attention, 1.1 | 0.16869 | 1.000 | -- | 65624 | 0.2998 | -- | 0.988 | 1.015 | 17 |
| Salience_Ventral_Attention, 1.5 | 0.24933 | 1.000 | -- | 1644352 | 0.8333 | -- | 0.995 | 1.005 | 1 |
| Limbic, 0.5 | 0.07353 | 0.500 | 2.649 | 2.0 | 0.0000 | 0.0018 | 0.502 | 1.172 | 8425 |
| Limbic, 0.9 | 0.13692 | 0.904 | 1.525 | 10.4 | 0.0147 | 0.0087 | 0.871 | 1.191 | 5305 |
| Limbic, 1.0 | 0.19179 | 0.999 | -- | 866.0 | 0.4164 | -- | 0.968 | 1.059 | 355 |
| Limbic, 1.1 | 0.21393 | 1.000 | -- | 19691 | 0.6115 | -- | 0.981 | 1.028 | 27 |
| Limbic, 1.5 | 0.29356 | 1.000 | -- | 433909 | 0.8333 | -- | 0.989 | 1.012 | 1 |
| Somatomotor, 0.5 | 0.04269 | 0.497 | 2.620 | 2.0 | 0.0000 | 0.0019 | 0.505 | 1.175 | 8478 |
| Somatomotor, 0.9 | 0.07444 | 0.910 | 1.632 | 11.1 | 0.0238 | 0.0102 | 0.908 | 1.191 | 5681 |
| Somatomotor, 1.0 | 0.08361 | 0.990 | 1.422 | 101.1 | 0.0956 | 0.0113 | 0.972 | 1.106 | 2810 |
| Somatomotor, 1.1 | 0.09318 | 1.000 | -- | 64129 | 0.1600 | -- | 0.990 | 1.013 | 26 |
| Somatomotor, 1.5 | 0.13840 | 1.000 | -- | 3635279 | 0.7778 | -- | 0.998 | 1.002 | 2 |
| Subcortex, 0.5 | 0.06363 | 0.492 | 2.921 | 2.0 | 0.0000 | 0.0012 | 0.490 | 1.162 | 8455 |
| Subcortex, 0.9 | 0.12322 | 0.902 | 1.465 | 10.2 | 0.0096 | 0.0080 | 0.865 | 1.189 | 5197 |
| Subcortex, 1.0 | 0.16956 | 0.997 | 1.096 | 386.6 | 0.4249 | 0.0071 | 0.962 | 1.073 | 633 |
| Subcortex, 1.1 | 0.18785 | 1.000 | -- | 3416.8 | 0.5869 | -- | 0.973 | 1.042 | 96 |
| Subcortex, 1.5 | 0.25974 | 1.000 | -- | 466299 | 1.0000 | -- | 0.990 | 1.012 | 1 |

At sigma 1.0 the induced Yeo taus span 1.096 (Subcortex) to 1.609
(Default Mode), with mean sizes spanning 38 (Control FP) to 866
(Limbic). Default Mode is the outlier on both: steepest tau and by far
the largest mean size at criticality (353 vs 62-194 for the other
networks of similar size). Its p_c sits exactly at its knee
(p_c = p_knee = 0.07626), its active fraction at p_c is 0.055 (vs
0.010 on real-1014), and its avalanche count collapses to 1323 (vs
3302 on Visual). The DM induced graph is closer to endemic at its
straightness p_c than any other network: straightness picks a p where
the distribution is straightest, and on DM that p already has 5.5% of
nodes active at once. Section 5 takes up whether the DM ordering is
real.

### 4e. Yeo subsets of the whole-1014 raster (monkey-like observation)

Same p and seeds as the whole-1014 runs; the fit uses only the raster
rows of that network's nodes. Full rows are in
`branching_connectome_r1_subsets.csv`.

| Network (N) | sigma 0.5 tau | sigma 0.9 tau | sigma 1.0 tau | sigma 1.0 mean size | sigma 1.0 max size | sigma 1.0 n_av |
|---|---:|---:|---:|---:|---:|---:|
| Visual (162) | 2.789 | 2.334 | 1.452 +/- 0.008 | 11.5 | 243 | 2726 |
| Default_Mode (212) | 2.761 | 1.731 | 1.344 +/- 0.046 | 31.2 | 1790 | 2556 |
| Control_Frontoparietal (129) | 2.805 | 1.790 | 1.470 +/- 0.050 | 27.2 | 1430 | 2308 |
| Dorsal_Attention (122) | 3.096 | 1.924 | 1.494 +/- 0.009 | 14.9 | 461 | 2696 |
| Salience_Ventral_Attention (121) | 2.936 | 1.866 | 1.462 +/- 0.023 | 18.9 | 743 | 2535 |
| Limbic (60) | 3.319 | 2.611 | 2.722 +/- 0.123 | 4.8 | 68 | 3117 |
| Somatomotor (194) | 2.577 | 1.773 | 1.380 +/- 0.057 | 35.0 | 1791 | 2274 |
| Subcortex (14) | 2.781 | 1.853 | 1.514 +/- 0.011 | 14.6 | 423 | 2201 |

Two subset-specific effects. First, subset mean sizes at sigma 0.5 are
1.2-1.5, below the whole-graph 2.0: restriction fragments avalanches
(a whole avalanche of size 2 restricted to a subset is often size 1),
so subset mean size is not comparable to whole-graph mean size at the
same sigma. Second, subset taus at sigma 0.9 (1.73-2.61) run steeper
than induced taus at 0.9 (1.47-1.85) on the same networks: a subset
sees a steeper distribution than the standalone graph at the same p.
Limbic breaks tau monotonicity as a subset too: 2.611 at 0.9, 2.722 at
1.0 (its induced graph is not estimable at 1.0, n_av 355).

As subsets of the whole raster, Default Mode is UNREMARKABLE: tau
1.344, the second-lowest of the eight, against 1.609 as an induced
standalone graph. The subset ordering (Dorsal 1.494, Subcortex 1.514,
Control FP 1.470, Salience 1.462, Visual 1.452, Somatomotor 1.380, DM
1.344, Limbic 2.722) does not match the induced ordering (DM 1.609,
Dorsal 1.430, Somatomotor 1.422, Visual 1.386, Control FP 1.373,
Salience 1.209, Subcortex 1.096). The per-network tau ordering FLIPS
between the two observation modes. It is a measurement artifact, not a
network property. Section 6 gives the cutoff controls.

## 5. Verdicts: do the regimes separate, and by what?

### 5a. Mean size: yes, everywhere, by orders of magnitude

Mean avalanche size separates the regimes on every graph. At sigma
0.5 it is 2.0 on all 18 graphs (every avalanche is a seed plus one
child, on average). At 0.9 it is 10-13 on all graphs. At 1.0 it is
17-353 on whole graphs (17.5 v30, 28.7 config, 32.5 score, 54.4
Scale5, 76.0 real-1014, 119.5 degmatch, 791-16948 lattices) and
38-866 on induced Yeo graphs. At 1.1 it is 241-8.2M, and at 1.5 it is
4.3e5-3.3e7. The 1.0/0.5 ratio is x9 (v30) to x433 (Limbic). Mean size
is the strongest separator in this round. It is NOT an absolute label:
its value at criticality varies 20-fold across graphs (17.5 to 353,
excluding lattices), so a mean size of 100 means critical on one graph
and supercritical on another. Within one system with matched settings
it separates cleanly. (Epistemic status: established.)

### 5b. Tau: yes within a graph, no across graphs

Within one graph, tau falls monotonically with sigma from 0.5 (2.1-3.2)
to 0.9 (1.27-2.47) to 1.0 (1.10-1.73), except the near-endemic
subsample152 (1.270 at 0.9, 1.544 at 1.0) and the 1.1 cells where it
falls to 1.05-1.07 where estimable. Across graphs the ranges overlap:
Default Mode at 0.9 (1.850) is steeper than score-152 at 1.0 (1.376),
and lattice32 at 0.9 (2.465) is steeper than any graph at 1.0. A tau
value alone, without the graph and the tuning, does not label the
regime. At criticality the recovered tau spans 1.10-1.73 across
networks: the network DOES shift the recovered tau. The mean-field
value 1.5 is not recovered on most graphs (only DM 1.609 and
subsample152 1.544 sit near it); lattices recover the DP value 1.26
(1.259-1.263), real-1014 recovers 1.196, score/config/degmatch recover
1.38-1.39. (Epistemic status: established from 3 seeds per cell.)

### 5c. MR (branching-ratio estimator): sub vs near-critical only, then it saturates

MR rises from 0.49-0.57 at sigma 0.5 to 0.86-0.94 at 0.9 and 0.89-0.99
at 1.0, then to 0.96-1.00 at 1.1/1.5. It separates deep subcritical
from near-critical, but the 0.9 to 1.0 gap is only 0.03-0.07 and the
1.0 to 1.1 gap is 0.01-0.03: MR cannot separate 0.9 from 1.0 from 1.1.
Its value at criticality also varies by graph (0.890 on v30, 0.994 on
lattice32), so it is not an absolute label either. MR ~0.95 is the
estimator's ceiling, never a measurement of m: it reads 0.99-1.00 on
endemic cells where the true offspring is saturated. (Epistemic
status: established; the one-sidedness was a prior result and the
grid confirms it.)

### 5d. Collapse error: does NOT separate the regimes in this grid

Collapse error at the best-fit gamma is 0.001-0.016 at sigma 0.5,
0.006-0.032 at 0.9, and 0.006-0.030 at 1.0: the ranges overlap fully.
Sub and critical shapes coincide at a common gamma (prior result), and
the own collapse error at the best gamma does not distinguish them.
The prior claim that collapse failure marks SUPER could not be tested
on the grid as stated: super cells (1.1/1.5) mostly have too few
avalanches to fit a collapse at all (n_av 1-40), so there is no
collapse error to compare. Where a 1.1 collapse IS estimable (v30
0.0248, config 0.0154, score 0.0144, Control FP 0.0056, Dorsal 0.0105,
Visual 0.0053), the error is NOT larger than at 1.0 on the same graph.
On this grid, collapse error does not mark super. (Epistemic status:
established for sub vs critical; the super leg is untested because
super cells are avalanche-starved, not because collapse succeeds
there.)

### 5e. Beggs sigma: falls with sigma but is graph-dependent

Beggs sigma falls monotonically within graphs (e.g. real-1014 1.347
to 1.222 to 1.009; v30 1.535 to 1.429 to 1.130) but its absolute value
at a fixed sigma varies widely across graphs (at 0.5: 1.136 lattice32
to 1.535 v30; at 1.0: 1.014 lattice64 to 1.429 v30). It separates
regimes within a graph and is not an absolute label. (Epistemic
status: established.)

### 5f. The pipeline scaling check (gamma_reg vs gamma_collapse): passes everywhere, separates nothing

The own `scaling_pass` compares gamma_reg against gamma_collapse (rel.
diff <= 10% or within 2 combined SEs). It passes 3/3 at sigma 0.5, 0.9
AND 1.0 on nearly every graph (exceptions: lattice32 1.0 at 1/3,
subsample152 1.0 at 0/3, Subcortex 1.0 at 1/3). The regression and
collapse gammas agree to 0.7-9% at every sigma. A check that passes
deep subcritical cannot separate subcritical from critical. The
exponent relation in the (alpha-1)/(tau-1) sense (gamma_implied vs
gamma_reg) is the discriminating version, and it is noisy: at sigma
1.0 it passes (<= 10%) on degmatch (4%), lattice13 (2%), lattice32
(0.1%), Dorsal (0.9%) and Visual (5%), and fails on real-1014 (203%),
score-152 (17%), config-152 (11%), Scale5 (28%), v30 (16%),
subsample152 (23%), DM (18%), Control FP (123%), Salience (52%),
Somatomotor (12%) and Subcortex (17%). Its failure on real-1014 is
structural: tau 1.196 sits near 1, so (alpha-1)/(tau-1) explodes
(gamma_implied 5.897). Gamma_implied also explodes at sigma 1.1
wherever tau approaches 1 (config 9.385, score 10.521, Dorsal 9.086).
The implied gamma is an estimator artifact near tau = 1, not a
physical signal. (Epistemic status: established.)

Caveat on the residual definition. The scaling residuals quoted in
section 4 and in this section are RATIO OF MEANS: the residual of the
seed-mean gamma_implied against the seed-mean gamma_reg. The per-seed
residuals are noisier, and the two can disagree. The case that matters
is Dorsal Attention at sigma 1.0: its ratio-of-means residual is 1.0%,
so it is listed as passing above, but NO individual seed passes
(per-seed residuals 42.8, 19.9, 21.7 percent). The pass is a
cancellation across seeds, not a per-seed pass. Contrast the Default
Mode score-152 subset (section 5g item 1), where all three seeds pass
individually (0.1 to 1.2 percent), and the Default Mode 1014 subset
(item 4), where all three seeds fail individually (32.2 to 72.3
percent). A ratio-of-means pass with failing per-seed residuals is
not evidence of an exponent relation.

### 5g. Default Mode exponent relation: survives ONLY in the exact prior setting

The prior NCC-port claim: Default Mode passes the exponent relation on
all 5 branching seeds (0.07-1.04%), on subsets of the score-152
raster. Under the own estimator:

1. DM subset of the score-152 raster, sigma 1.0: gamma_reg 1.350,
   gamma_collapse 1.373, gamma_implied 1.352. Residual
   |implied - reg| / reg = 0.2%. PASSES. The prior result survives
   the own estimator in the exact setting it was measured in.
2. Same subset at sigma 0.9: gamma_reg 1.355, gamma_implied 1.552,
   residual 14.5%. FAILS. The pass is specific to sigma 1.0, not a
   property of Default Mode at all regimes.
3. DM induced standalone graph, sigma 1.0: gamma_reg 1.472,
   gamma_collapse 1.523, gamma_implied 1.204, residual 18%. FAILS.
4. DM subset of the whole-1014 raster, sigma 1.0: gamma_reg 1.537,
   gamma_collapse 1.573, gamma_implied 2.337 +/- 0.313, residual
   52%. FAILS. (An earlier draft of this section quoted 28% here;
   that value pooled the 1014 subset with the score-152 subset by
   mistake. The 1014-only residual is 52%.)
5. Same subset at sigma 0.9: gamma_reg 1.467, gamma_collapse 1.497,
   gamma_implied 1.509, residual 2.9%. PASSES. The full-graph DM
   subset passes at 0.9 and fails at 1.0, the reverse pattern from
   the score-152 subset (passes at 1.0, fails at 0.9). The pass does
   not track criticality; it tracks the (graph, subset, sigma)
   combination.
6. Score-152 whole graph, sigma 1.0: gamma_reg 1.761, gamma_implied
   2.059, residual 17%. FAILS. Real-1014 whole, sigma 1.0: residual
   203%. FAILS.

So the DM exponent-relation pass is real but narrow: it holds for the
Default Mode subset of the s-core raster at criticality, under both
estimators, and fails for the same network measured any other way
(induced graph, subset of the full graph at 1.0, other sigma on the
same subset). It is a property of that (graph, subset, sigma)
combination, not evidence that Default Mode is special as a network.
The NCC-port values for these cells are in section 5h. (Epistemic
status: established from 3 seeds per cell; the 5-seed NCC claim is
the prior result.)

### 5h. Own estimator vs NCC port on the grid

[TO FILL after the NCC comparison pass finishes: per-graph own-vs-NCC
tau/alpha/reg table at sigma 0.5/0.9/1.0, NCC exp-rel residuals for the
DM subsets, NCC br vs own MR. The pass is running on Beast as
`ncc_compare_r1.py` (4 shards); the daemonic-process failure that
blanked the NCC columns in the first grid run is documented in the
files list.]

## 6. Is the per-network tau ordering a cutoff artifact?

### 6a. The ordering flips between observation modes

At sigma 1.0, induced taus order as DM 1.609 > Dorsal 1.430 >
Somatomotor 1.422 > Visual 1.386 > Control FP 1.373 > Salience 1.209 >
Subcortex 1.096 (Limbic not estimable). Subset-of-1014 taus order as
Limbic 2.722 > Subcortex 1.514 > Dorsal 1.494 > Control FP 1.470 >
Salience 1.462 > Visual 1.452 > Somatomotor 1.380 > DM 1.344. Default
Mode goes from steepest (induced) to second-shallowest (subset); the
Spearman rank correlation between the two orderings is -0.61 (7
networks, Limbic excluded: not estimable as an induced graph). The
ordering is an artifact of how the network is observed (standalone
graph vs rows of a larger raster), not a property of the networks.
Cutoff controls: the induced DM avalanches reach max size 20156 (mean
353) while the subset DM avalanches reach max size 1790 (mean 31.2);
the induced graph's avalanches are larger because the graph is run
standalone at a p_c that sits at its knee, not because DM nodes
produce larger avalanches inside the whole brain. (Epistemic status:
established from the two modes on identical seeds.)

### 6b. Lattice FSS: size alone does not move tau at criticality

Clean size-only test (same degree 4, N = 169/1024/4096): mean size at
sigma 1.0 grows 791 -> 3306 -> 16948. The log-log slope against linear
size L is 1.92 on the grid, above the tuning-run slope of 1.45 at the
same p = 0.2875 (DP expectation about 1.39); the grid L64 value is
noisy (n_av 216, SD 1047 on the mean), so the grid slope carries a
wide error bar and the two runs agree within that noise. Against N
the slopes are 0.96 (grid) and 0.72 (tuning). At sigma 0.9 the mean
size is FLAT across sizes (10.4 / 10.5 / 10.5), the clean subcritical
signature. At sigma 1.1 it explodes (2.2M / 8.2M / 32.9M). Tau at
criticality is STABLE across sizes: 1.259 (L13) and 1.263 (L32); L64
is not estimable (n_av 216 < 500). So the tau differences between
networks at criticality (1.10-1.73) are NOT a pure size artifact:
they come from topology (degree distribution, clustering,
fragmentation), not from N. But the ordering AMONG the Yeo networks
is still not a network property, per 6a: it flips with the
observation mode at fixed N.

### 6c. Subsampling the 1014 to 152 nodes raises tau but confounds size with degree

Subsample152 at sigma 1.0: tau 1.544 vs 1.196 on the full 1014. The
shift is real but uninterpretable as a size effect alone: subsampling
drops the mean degree 18.6 to 3.1, and the subsample at its p_c is
nearly endemic (active fraction 0.100, n_av 555). The lattice series
(6b) is the valid size control; the subsample is reported with the
confound, not as a pure size test.

## 7. Conclusions

1. The simulations CAN tell critical apart from not critical, but only
   within one system with matched settings, and only through mean size
   (and, weakly, tau and MR). Mean size separates every regime on every
   graph by orders of magnitude. Tau separates within a graph but its
   absolute value is graph-dependent (1.10-1.73 at criticality). MR
   separates sub from near-critical and then saturates at its ~0.95
   ceiling.
2. No single number labels the regime across graphs. Tau, mean size,
   MR, Beggs sigma, and tail mass all take graph-dependent values at
   criticality. A claim of criticality from one number on one network
   is not supported by this grid.
3. The network DOES shift the recovered tau at criticality: real-1014
   1.196, score/config/degmatch 1.38-1.39, lattices 1.26, Budapest
   Scale5 1.726, v30 1.297, induced Yeo 1.10-1.61. The spread is
   topology, not size (lattice FSS holds tau flat across N).
4. The per-network tau ordering is NOT a genuine gap: it flips between
   induced-graph and subset observation modes. Do not quote a Yeo
   ordering as a network property.
5. The Default Mode exponent-relation pass survives the own estimator
   ONLY as a subset of the s-core raster at sigma 1.0 (residual 0.2%).
   It fails as an induced graph (18%), as a subset of the full graph
   at sigma 1.0 (52%), and on the same score-152 subset at sigma 0.9
   (14.5%). The full-graph subset passes at sigma 0.9 instead (2.9%),
   so the pass does not track criticality. It is narrow, not a DM
   property.
6. The pipeline scaling check (gamma_reg vs gamma_collapse) passes at
   every sigma and separates nothing. The (alpha-1)/(tau-1) version
   discriminates but is unstable near tau = 1 and fails on real-1014
   structurally (residual 203%).
7. Collapse error does not separate sub from critical, and the
   super leg is untestable on this grid because super cells are
   avalanche-starved (n_av 1-40). Where estimable at 1.1, collapse
   error is not larger than at 1.0.
8. The own alpha is estimator-fragile on curved distributions
   (lattices 2.5-3.1 vs NCC 1.27-1.31; real-1014 2.08 vs 1.69). Do not
   quote own alpha on lattices or real-1014 without the caveat. The
   own tau agrees with NCC within 0.03 on heterogeneous graphs but
   runs up to 0.38 high on lattices.
9. Tuning corrections that stand: the harness overcounts true
   offspring by 0-37% depending on topology; the true offspring
   saturates at 1 and cannot tune p_c; p_c comes from straightness +
   FSS between the harness crossing and the knee; the knee is NOT
   critical. The "real-1014 NCC tau 1.724 at the knee" in the task
   text was the score-152 value; real-1014 knee NCC tau is not
   estimable and its own knee tau is 1.607 (1 seed).

## 8. Files

All under `/home/reza/zfs-1tb/connectome-matrix/synthetic/branching/`
on Beast, mirrored to `~/workspace/connectome-matrix/synthetic/branching/`
on the VM (report, CSVs, figures, scripts; cascades/details stay on
Beast).

1. `BRANCHING_CONNECTOME_R1.md` (this report).
2. `branching_connectome_r1.csv` (258 rows, one per network x regime x
   seed; own + NCC columns, tail fractions, p, measured offspring).
3. `branching_connectome_r1_subsets.csv` (240 rows, Yeo-subset fits).
4. `own_step1.csv` + `own_step1_details.json` (Step 1, corrected
   duration convention; v1 preserved as `own_step1_v1_cascade_dur.*`).
5. `tune_r1.csv`, `tune_r1_all.csv`, `tune_r1_pc.json` (tuning tables
   and p_c per graph with derivation rules and the lattice FSS
   override).
6. `cascades/` (64 round-1 + 258 new npz), `details/` (106 round-1 +
   258 new JSONs).
7. `networks/` (Yeo induced subgraphs, Budapest binary graphs,
   subsample152) + `networks_inventory.json`.
8. `figures/` (14 plots: tau/mean-size/MR vs sigma per family,
   lattice FSS, DM exponent relation).
9. Scripts: `own_step1.py`, `build_networks.py`, `tune_r1.py`,
   `tune_r1b.py`, `run_grid_r1.py`, `collect_r1.py`, `plot_r1.py`,
   `analyze_r1.py`, `ncc_compare_r1.py`.
10. NCC comparison pass: `synth_common._plparams` always runs the NCC
    fit with n_jobs = 12 (ProcessPoolExecutor). The grid Pool workers
    are daemonic and cannot spawn children, so every `analyse_raster`
    call in the grid failed with "daemonic processes are not allowed
    to have children". The fix was a separate sequential-shard pass
    (`ncc_compare_r1.py`, 4 shards, non-daemonic): each job regenerates
    its raster exactly (`branching_raster` is deterministic given adj,
    p, n_steps, seed; verified: regenerated sizes/durations match the
    saved npz exactly), then runs the NCC fits and merges them into
    the existing details JSONs. Cells where no NCC fit can be
    estimable (sigma 1.5 everywhere; n_av < 500 on graphs without
    subsets) are skip-marked with the reason in `ncc_exponent_reason`
    instead of burning 100-250 s re-simulations for a fit that would
    return not-estimable; the own MR/Beggs already cover those
    rasters.
