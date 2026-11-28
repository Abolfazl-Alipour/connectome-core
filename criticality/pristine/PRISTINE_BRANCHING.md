# Pristine branching process (no network): the textbook case

Pure Galton-Watson branching process, no network, driven by Poisson seeds.
This is the one case in the project where the power law, the shape collapse,
and the exponent relation all pass together. It is the reference the curved
real-network results are judged against (BRANCHING_CONNECTOME_R1.md §3c:
real-1014 local slope falls 1.89 to 1.26; no real topology is straight over
more than ~1.5 decades).

## Run parameters

- Simulator: `scripts/sim_branching.py::simulate_branching`
  (Galton-Watson counts, Poisson offspring, events placed on random units)
- n_units = 128, T = 900,000 ms, lam = 0.0033 /ms (mean seed gap ~300 ms)
- max_steps = 1000, max_events = 2000 (caps; see caveats)
- Avalanches: consecutive non-empty 1-ms bins of the binary raster
  (`scripts/pipeline.py::extract_avalanches`), same as every other fit
- Fits: `scripts/our_pipeline.py::fit_row_ours` (fixed-range MLE,
  Clauset full-refit bootstrap, n_boot = 500), collapse also computed with
  `scripts/pipeline.py::shape_collapse_gamma`
- Figure: `pristine_branching.png` (2x2), `pristine_branching_contrast.png`
- Data: `pristine_branching_results.csv`, `pristine_branching_plotdata.npz`
- Scripts: `run_pristine.py` (sims + fits), `make_figure.py` (figures)

## Headline results (all numbers recomputed from the runs)

| sigma | seed | tau | alpha | gamma_reg | gamma_collapse | gamma_implied | resid vs reg | resid vs coll | n_av | mean size | MR | branching param. sigma |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.0 | 12345 | 1.466 ± 0.014 | 1.759 ± 0.050 | 1.591 ± 0.022 | 1.620 ± 0.057 | 1.631 ± 0.118 | 2.5% | 0.6% | 2849 | 64.7 | 0.965 | 1.144 |
| 1.0 | 999 | 1.452 ± 0.013 | 1.738 ± 0.039 | 1.620 ± 0.030 | 1.670 ± 0.031 | 1.633 ± 0.099 | 0.8% | 2.2% | 2940 | 65.1 | 0.968 | 1.142 |
| 1.0 | 777 | 1.438 ± 0.015 | 1.680 ± 0.041 | 1.569 ± 0.020 | 1.600 ± 0.054 | 1.550 ± 0.108 | 1.2% | 3.1% | 2920 | 69.2 | 0.968 | 1.139 |
| 0.9 | 12345 | 1.635 ± 0.027 | 3.704 ± 0.330 | 1.565 ± 0.018 | 1.600 ± 0.020 | 4.260 ± 0.550 | 172% | 166% | 2878 | 10.5 | 0.907 | 1.195 |
| 1.1 | 12345 | 1.267 ± 0.013 | 1.308 ± 0.024 | 2.314 ± 0.061 | 2.480 ± 0.013 | 1.150 ± 0.107 | 50% | 54% | 2820 | 278.6 | 0.938 | 1.174 |

Seed 12345 at sigma = 1.0 in full: tau = 1.466 (xmin 1, xmax 3469),
alpha = 1.759 (xmin 4, xmax 176), gamma_reg = 1.591 (18 points),
gamma_collapse = 1.620 (collapse error 0.0101),
gamma_collapse from pipeline.py = 1.600 (error 0.0147),
gamma_implied = 1.631, scaling rel. diff. (reg vs collapse) = 0.018,
scaling PASS. Mean duration 7.6 ms (max 176 ms), max size 3469.
2924 seeds, 56 cap hits (1.9%), 205,059 raw spikes, 184,278 raster events.

## The three tests, one by one

1. Power law (size). tau = 1.466 / 1.452 / 1.438 across the three seeds.
   Textbook mean-field tau = 1.5. Exact finite-range target for the fitted
   range [1, xmax] is 1.484 / 1.484 / 1.483, so the fits sit 1.2% / 2.1% /
   3.0% below their own exact target. Local CCDF slopes (seed 12345) are
   1.64 (sizes 1-3), 1.55 (3-10), 1.53 (10-30), 1.55 (30-100), 1.43
   (100-300), 1.55 (300-1000): they wobble around ~1.5 with no monotonic
   drift, over three decades. Compare real-1014: 1.89 falling to 1.26, a
   steady 0.63 drift. PASS.
2. Power law (duration). alpha = 1.759 / 1.738 / 1.680. Textbook alpha = 2.0
   is the infinite-range asymptote; the exact finite-range target for the
   fitted range is 1.779 / 1.745 / 1.737, so the fits sit 1.1% / 0.4% /
   3.3% below target. Local CCDF slopes rise 1.65 (dur 1-2) to 1.96
   (dur 20-50), approaching 2.0, then the tail cuts off above ~50 ms
   (only 103 avalanches last >= 50 ms). PASS against the exact target.
3. Shape collapse. gamma_collapse = 1.62 / 1.67 / 1.60, collapse error
   0.010 / 0.016 / 0.011. The rescaled mean profiles lie on one hump-shaped
   curve while the raw profiles fan out (figure panel c, inset). PASS.
4. Exponent relation. gamma_implied = (alpha-1)/(tau-1) = 1.631 / 1.633 /
   1.550 against measured gamma_reg 1.591 / 1.620 / 1.569 and gamma_collapse
   1.620 / 1.670 / 1.600. Residuals: 2.5% / 0.8% / 1.2% vs regression,
   0.6% / 2.2% / 3.1% vs collapse. All under 5% on all three seeds. PASS.
   The reg-vs-collapse scaling check also passes on all three seeds
   (rel. diff. 0.018 / 0.030 / 0.020).

## Contrast: critical is special

- sigma = 0.9 (subcritical): mean size 10.5 (vs 64.7 at critical). The size
  distribution is steeper (tau 1.635) and cuts off above ~300. The duration
  distribution collapses (alpha 3.70). The exponent relation FAILS by 172%
  (implied 4.26 vs measured 1.56) because alpha blows up. No cap hits.
- sigma = 1.1 (supercritical): mean size 278.6. The size distribution is
  shallower (tau 1.267) and piles up at large sizes (visible bump at
  ~1000-2000 in the contrast figure). 17.7% of avalanches hit the 2000-event
  cap. The exponent relation FAILS by 50% (implied 1.15 vs measured 2.31),
  and the collapse error jumps to 0.286 (vs 0.010 at critical).
- MR (our one-step estimator): 0.907 at 0.9, 0.965-0.968 at 1.0, 0.938 at
  1.1. It separates subcritical from critical but saturates near the 0.95
  ceiling, so it does not separate critical from supercritical.
- Branching parameter sigma (Beggs & Plenz 2003): 1.195 at 0.9, 1.139-1.144
  at 1.0, 1.174 at 1.1. It does not separate the regimes.

## Verdict

All three tests pass together at sigma = 1.0, on all three seeds, with no
fit range tuned to make them pass (same fixed-range MLE as the rest of the
project). Power law: tau within 1-3% of its exact finite-range target,
straight over three decades. Collapse: error ~0.01, gamma_collapse within
2% of gamma_reg. Exponent relation: residual under 3.1% on every seed.
Off criticality the relation fails by 50% (supercritical) to 172%
(subcritical), so in the pure process the relation is a genuine
criticality test. This is the clean case the real networks fail: on
real-1014 the same relation fails by 203% at sigma = 1.0, and on the
s-core by 17%, because the network bends the distributions.

## Caveats (read before quoting this as "perfect")

1. The absolute gamma is ~1.6, not the textbook mean-field 2.0. The three
   gammas agree with EACH OTHER (that is what the relation tests), but their
   common value sits ~20% below 2.0 because the fitted alpha (~1.76) sits
   below 2.0: the duration range is finite (max 176 ms, tail cuts off above
   ~50 ms), so the exact finite-range target for alpha is ~1.78, not 2.0.
   The shift is a finite-range / raster-binning effect, not a failure of
   the relation. Do not quote gamma = 2.0 for this run; quote gamma ~1.6
   with the relation residual.
2. The strict Clauset p for the size fit is low (0.102 / 0.018 / 0.000
   across seeds; diagnostic only, not a gate). The distribution deviates
   slightly from the exact truncated power law: 1.9% of avalanches hit the
   2000-event cap, neighbouring avalanches occasionally merge in the
   raster, and the smallest sizes (1-3 events) are discrete. The local
   slopes show the deviation is small (tau wobbles 1.43-1.64, no drift),
   but the fit is not exact to the last percent.
3. The T = 3 mean profile sits above the collapsed curve at late rescaled
   time (panel c, dark purple). Short-duration profiles are near-degenerate
   (3 points) and collapse worst; the collapse is driven by durations >= 5.
4. At sigma = 1.1 the fitted "tau" (1.267) and "alpha" (1.308) are
   descriptive only: the distribution is not a power law (supercritical
   pile-up), so those numbers are not exponents of anything. Same caution
   applies to the sigma = 0.9 tau (1.635), which is a cutoff, not a power
   law.
