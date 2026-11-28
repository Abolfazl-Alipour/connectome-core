# Criticality — Connectome Simulations

Criticality analysis for the Connectome Simulations project (Dec 1, 2026 meeting).
This directory holds the analysis code, reports, and summary tables for testing
whether the brain — and the structural connectome that models it — sits at a
critical point. It does **not** touch the core-extraction pipeline in `src/`,
`configs/`, or `data/`; it is a new, self-contained addition.

## Live report

The compiled, shareable report covering the branching run and the monkey
NCC / avalanche work lives as a Google Doc (editable, shared on request):

https://docs.google.com/document/d/1GUHdLDPc7QoE3NRwfCkbcXU79jpSz4uqVCAooiXnjII/edit

The `.docx` source of that report is in `report/` in this directory.

## Layout

```text
criticality/
├── README.md                    # this file
├── DEC1_MEETING_BRIEF.md        # Dec 1 meeting brief (v2.36)
├── ITERATION_LOG.md             # append-only work log for the iteration loop
├── BEST_PRACTICES_ICA.md        # rules-only + per-condition ICA cleaning protocol
├── scripts/                     # analysis code (all .py; see below)
├── branching/                   # branching process on the connectome networks
│   ├── BRANCHING_CONNECTOME_R1.md
│   ├── SCORE_SUBSET_R1.md
│   ├── branching_connectome_r1.csv            # 258 runs
│   ├── branching_connectome_r1_subsets.csv    # 240 subset rows
│   ├── branching_connectome_r1_score_subset.csv  # 15 rows
│   └── figures/                 # separation plots + Beggs-style distributions
├── monkey/                      # real monkey ECoG (per-condition cleaning)
│   ├── MR_PERCONDITION.md       # MR estimator, 60 cells
│   ├── NCC_BRESTIMATE.md        # NCC toolbox brestimate, 60 cells
│   ├── AVALANCHE_FITS.md        # avalanche fits + shape collapse, 60 cells
│   ├── mr_results.csv / ncc_brestimate.csv / avalanche_fits.csv
│   └── avalanche_plots/         # CCDF + collapse plots
├── pristine/                    # pure branching process (no network), sigma = 1.0
│   ├── PRISTINE_BRANCHING.md
│   ├── pristine_branching_results.csv
│   └── run_pristine.py / make_figure.py   # repro scripts
└── report/
    └── connectome-criticality-report.docx   # report source (see Google Doc above)
```

`scripts/` holds the pipeline used throughout: `pipeline.py` and
`our_pipeline.py` (avalanche fitting, fixed-range MLE, shape collapse),
`sim_branching.py` (pure branching process), `ncc.py` / `ncc_matlab.py`
(NCC toolbox port), `run_mr_percondition.py`, `run_ncc_brestimate_percondition.py`,
`run_pathb_new_raster.py`, `recompute_ica_rules_only.py`, `build_report.py`,
and the round-1 / round-2 diagnostic and control runners.

## Headline results (verified from the files in this directory)

1. **Branching on the connectome (258 runs, 18 graphs x 5 regimes x 3 seeds).**
   Regimes separate *within* one system, not across graphs. Mean avalanche
   size is the strongest separator. The fitted size exponent tau at
   criticality is network-dependent: real-1014 tau 1.196, s-core / config /
   degree-matched lattice 1.38–1.39, 2D lattices 1.26, Budapest v30 1.297,
   Budapest Scale5 1.726. Collapse error does not separate subcritical from
   critical. The distributions are curved, not power laws, on every real
   network. Details: `branching/BRANCHING_CONNECTOME_R1.md`.
2. **S-core as a subset of the full-1014 raster.** At sigma 1.0 the s-core
   observed inside the full run gives tau 1.188, matching the full network
   (1.196), not the isolated s-core (1.376). The exponent relation fails on
   the subset at 1.0 (152%) and passes at 0.9 (0.9%), so it does not track
   criticality. The fitted tau is an observation-mode quantity, not a
   network property. Details: `branching/SCORE_SUBSET_R1.md`.
3. **Monkey ECoG, per-condition cleaning (60 cells).** Our one-step MR
   estimator reads 0.190–0.567 (whole128); the NCC toolbox delay-decay
   version (brestimate) reads 0.973–0.988 on the same data, because the
   slope curve is not a single exponential — it drops fast over the first
   few ms, then has a long slowly-decaying tail, and the fit follows the
   tail. The branching parameter sigma (Beggs & Plenz 2003) reads
   1.159–1.273. Avalanche fits: 56 of 60 cells fitted, tau whole128
   2.08–2.88; size distributions bend down at large sizes. Details:
   `monkey/MR_PERCONDITION.md`, `monkey/NCC_BRESTIMATE.md`,
   `monkey/AVALANCHE_FITS.md`.
4. **Pristine positive control (pure branching, no network, sigma = 1.0).**
   The only clean case: tau 1.466, alpha 1.759, shape-collapse error
   0.0101, exponent-relation residual 2.5% vs regression and 0.6% vs
   collapse. Off criticality the relation fails by 172% (0.9) and 50%
   (1.1). Caveat: absolute gamma is ~1.6, not the textbook 2.0, because
   fitted alpha sits below 2.0 on the finite duration range. Details:
   `pristine/PRISTINE_BRANCHING.md`.
5. **Gate.** Monkey local-field work stays gated until the branching
   control is super clean (wide-sigma separation, 2.0 recovery or a named
   plateau cause, finite-size scaling passing on the known-critical
   control). No criticality verdict about the brain is made here.

## What is NOT in this repo

Large data are deliberately excluded: the monkey ECoG rasters and raw
recordings, the HCP connectome raw edge files, the saved branching
cascades (`.npz`), and the per-condition ICA fit objects. Those live on
the lab compute server (Beast) and the analysis VM. Only summary tables
(CSVs), reports, and code are committed here. The figure PNGs and the
report `.docx` are also absent from this push, for a tooling reason, not
a policy one: the GitHub connector used for this upload transports UTF-8
text only, and its single-file tool double-encodes binary content
(verified with a probe file, since removed). The PNGs are referenced by
name in the reports above and live on the analysis VM; they can be added
later with a plain `git` push from a cloned checkout.

## Terminology

The number computed by our pipeline as the mean of a(t+1)/a(t) within
avalanches is the **branching parameter σ (Beggs & Plenz 2003)**. It is
never called "Beggs ratio", "Beggs estimator", or "Beggs sigma". The NCC
toolbox `brestimate` is the Wilting–Priesemann MR estimator (a delay-decay
fit), not a branching ratio.
