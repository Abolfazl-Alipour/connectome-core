# Beggs-style avalanche size distributions

Log-log PDF plots with a fitted straight line, the way Beggs & Plenz
(2003) plot avalanche size distributions. Built so the bend (curvature)
is visible against a straight line. Our existing plots are CCDFs; these
show the same simulation data as PDFs.

## Files

- `beggs_style_avalanche_distributions.png` — the 4-panel figure (200 DPI).
- `beggs_style_pure.png`, `beggs_style_real1014_s1.0.png`,
  `beggs_style_score152_s1.0.png`, `beggs_style_real1014_s0.5.png` —
  the four panels as separate PNGs.
- `pooled_sizes_real-1014_r1.0.npz`, `pooled_sizes_real-1014_r0.5.npz`,
  `pooled_sizes_score-152_r1.0.npz` — the pooled avalanche sizes
  (3 seeds each) the plots are drawn from.
- `pure_control_sizes.npz`, `pure_control_fit.json` — the pure-control
  sizes and their MLE fit.
- `regen_report.json`, `plot_info.json` — the regeneration verification
  and the per-panel fit numbers.
- Scripts (one level up): `regen_beggs_cells.py`,
  `gen_pure_control.py`, `plot_beggs_style.py`.

## Data source

Beast was unreachable from the session that built these plots (tailnet
egress blocked), so the saved cascade npz files on Beast could not be
pulled. The network cascades were instead REGENERATED deterministically
on the VM with the same frozen harness (`synth_common.branching_raster`),
the same adjacency (`sc.load_edgelist` on the same edge files the grid
run used), the same p (read from `branching_connectome_r1.csv`), the
same n_steps (40,000) and the same seeds (1, 2, 3). Every regenerated
cell was verified against the CSV before use: n_cascades, mean size,
max size and harness mean offspring all match to full precision
(9/9 cells PASS, see `regen_report.json`). This is a bit-exact recovery
of the saved cascades, not a new simulation. The Beast sync of this
folder is PENDING (Beast unreachable from this session); the VM copy
here is the source of truth until it is synced.

The pure control was RE-RUN (no saved pure-control cascades exist):
Galton-Watson branching via `sim_branching.gen_avalanche_counts`,
sigma = 1.0, 30,000 avalanches, rng seed 0. Caps were raised far above
`sim_branching.py`'s defaults (200,000 events / 10,000 steps instead of
2,000 / 1,000) so the power-law tail is not truncated inside the plotted
range; 53 avalanches (0.18%) hit the cap and pile up at the far right
of panel (a). The MLE tau was fitted with the pipeline estimator
(`our_pipeline.fit_powerlaw_ours`, n_boot=100).

## Seeds pooled

3 seeds per network cell (seeds 1, 2, 3), pooled into one distribution
per panel. Pooling is stated on every panel.

## Fitted tau shown per panel

| Panel | Data | MLE tau (red line) | xmin | LSQ tau, sizes 10-300 (green dashed) |
|---|---|---|---|---|
| (a) Pure branching, no network, sigma 1.0 | 30,000 avalanches, re-run | 1.492 (pipeline fit; p = 0.22, accepted) | 2 | 1.54 (not shown: differs from MLE by 0.05 or less) |
| (b) Real 1014, sigma 1.0 | 15,339 avalanches, p = 0.0284 | 1.196 (CSV seed-mean) | 24 (median seed xmin) | 1.52 |
| (c) S-core 152, sigma 1.0 | 14,292 avalanches, p = 0.0532 | 1.376 (CSV seed-mean) | 6 (median seed xmin) | 1.31 |
| (d) Real 1014, sigma 0.5 | 26,605 avalanches, p = 0.0180 | 2.451 (CSV seed-mean) | 1 | 2.64 |

Sigma 1.5 (real-1014) is NOT plotted: only 7 avalanches in 3 seeds.
Per seed, one endemic avalanche (size about 1.75e7, 44% of all
node-steps) plus 1-2 tiny ones (sizes 1-2, derived from the CSV
mean/max/n). There is no distribution to fit. It is stated in the
figure caption instead.

Note: the pure-control MLE tau here (1.492) is slightly higher than the
1.44-1.46 quoted for the pipeline's capped raster runs. The difference
is the raised cap (200,000 vs 2,000 events): the 2,000-event cap
truncates the tail and pulls tau down slightly. Both are consistent
with a clean power law near the theoretical 1.5.

## One-line takeaway per panel

- (a) Pure branching: straight line. A clean power law (p = 0.22).
- (b) Real 1014, sigma 1.0: curved. The middle range (sizes 10-300)
  is steeper (tau 1.52) than the MLE line (tau 1.196); the points bend
  away from the line. At the largest well-populated bin (size about
  8,300) the data sits at 0.75x the MLE line.
- (c) S-core, sigma 1.0: curved. Steeper than the full network
  (tau 1.376 vs 1.196), and the tail bends down: at size about 1,650
  the data sits at 0.36x the MLE line (finite-size cutoff).
- (d) Real 1014, sigma 0.5: steep and short. No large avalanches
  (max size 153); the distribution is a steep line with a cutoff.

## Method notes

- PDF: log-binned (10 bins per decade, integer bin edges), density =
  count / (N x bin width), plotted at the geometric bin centre. Bins
  with zero count are not plotted.
- MLE line: the EXACT truncated power-law PDF with the stated tau,
  over [xmin, xmax], binned the same way as the data, and scaled by
  the fraction of avalanches with size >= xmin so it is directly
  comparable to the data PDF (the MLE fit is conditional on
  s >= xmin; without this factor the line would sit a factor
  1/fraction above the data even for a perfect power law). The line is
  drawn only inside its fit range.
- LSQ line: a free least-squares slope fitted to the log-binned points
  over sizes 10-300 (network panels) or 10-1000 (pure control), drawn
  only over that range and only when it differs from the MLE tau by
  more than 0.05. It shows what slope the straight-looking middle
  range actually has.
- The two lines diverging (panel b: MLE 1.196 vs LSQ 1.52) is the
  visual proof that no single straight line fits the network
  distributions: tau is range-dependent.
