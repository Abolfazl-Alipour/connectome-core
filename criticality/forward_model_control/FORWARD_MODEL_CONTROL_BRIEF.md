# Forward-Model Control Brief: Does ECoG Measurement Produce the Monkey's Subcritical Numbers?

## Status
PREPARED Nov 28, 2026; UPDATED Nov 29 with the third hostile reviewer's spec and the eyes-open-only overturn ranges. NOT launched. Launch needs Reza's yes (Dec 1 brief item 35, decision 18).

## Question
The monkey ECoG data reads subcritical (awake whole128: tau 2.516, MR 0.409, mean size 1.84) while the matched subsampled-128 critical simulation reads tau 1.440, MR 0.808, mean size 18.50. Three external hostile reviews (Nov 28-29) all identify the same gap: the subsampling control is node-subsampling, not a realistic ECoG measurement model. The third reviewer independently proposes this exact experiment as the one most likely to change the monkey headline, with a detailed spec (realistic forward operator, matched spectra and covariance, multiple simulated subjects, eyes-open-like and eyes-closed-like nuisance conditions, preregistered positive-control standard). Real ECoG is a field measurement with volume conduction, spatial mixing, and a different noise model, plus a detection stage (matched filter) that loses 38% of events to peak merging. This experiment asks: does the measurement operator itself produce the monkey's numbers from critical dynamics?

## Method

### Step 1: Source activity
Use the existing branching cascades on the real 1014-node connectome (branching_connectome_r1.csv, saved cascades). Two regimes:
- Critical: sigma 1.0 (3 seeds, the same seeds as the branching run: 1, 2, 3).
- Subcritical: sigma 0.9 (3 seeds, same seeds).
- Supercritical: sigma 1.1 (3 seeds, same seeds), reported for completeness; the primary decision rule uses critical vs subcritical only. Define each regime by the unit expected offspring before observation and censoring, not by the avalanche statistics being tested.
If the saved cascades do not cover the needed grid, generate new cascades with the same harness (p tuned on measured mean offspring).

### Step 2: Forward model (field projection)
Project the spatiotemporal spike activity onto 128 virtual ECoG channels:
- Place the 1014 nodes on a 2D cortical sheet using their real connectome coordinates (or a 2D embedding if coordinates are unavailable; state which was used).
- Place 128 virtual electrodes on the sheet in a grid matching the monkey's 8x16 layout.
- Each channel's signal is the sum over nodes of node activity weighted by an inverse-distance kernel, w = 1 / (d + d0), where d is node-to-electrode distance and d0 is a small regularisation (state the value).
- Sensitivity: run two kernel widths (narrow and wide) and report both. The kernel width is the main free parameter; do not tune it to hit a target tau.

### Step 3: Noise
Add realistic measurement noise at the measured SNR:
- Pink (1/f) noise, matched to the monkey data's noise spectrum.
- Set the noise level so the virtual channel SNR matches the measured monkey SNR (state the measured SNR and how it was computed).
- Match sampling rate, recording lengths, condition durations, channel covariance, event widths, and amplitudes to the monkey recordings.
- Include multiple independent simulated subjects/sessions and both eyes-open-like and eyes-closed-like nuisance conditions.
- Calibrate nuisance parameters (noise level, kernel width, event width) from the measured monkey data without tuning tau, alpha, MR, or mean avalanche size.
- Report the noise model and level in the report; do not tune noise to hit a target tau.

### Step 4: Detection pipeline (identical to the monkey pipeline)
Apply the EXACT best monkey pipeline to the virtual channels:
- Real MNE filter (same settings as the monkey run).
- Matched filter plus peak detection, empirical SD, 3.0 SD threshold.
- Per-condition ICA cleaning (rules-only, same rules R1, R2, R3, R5, R6, R7).
- Raster construction: the same settings as the monkey_bust best pipeline (threshold, binarization, correlation step, bin width). State the exact settings and confirm they match monkey_bust step 2.
- Compute tau, alpha, one-step MR, branching parameter σ (Beggs & Plenz 2003), mean size, using the same fixed-range MLE and the same fitting code as the monkey run.

### Step 5: Controls (pre-registered)
- Identity control: run the forward model with NO noise and an identity operator (each virtual channel reads one node directly). This must recover the direct-raster numbers (tau ~1.196, mean size ~76 for sigma 1.0). If it does not, the projection code is broken; fix it before proceeding.
- Noise-only control: run the forward model with noise but no volume conduction (each channel reads one node plus noise). This separates the noise effect from the mixing effect.
- Kernel-width sensitivity: narrow vs wide kernel, report both.

## Decision rule (pre-registered, before running)
- PRIMARY OVERTURN TEST (Varley-comparable, eyes-open only, n=4): if the forward-model CRITICAL (sigma 1.0) simulation, through the full pipeline, lands inside the monkey eyes-open-only ranges (tau 2.317-2.851, MR 0.311-0.475, mean size 1.541-2.059, alpha 2.659-3.037), then the monkey numbers are consistent with critical dynamics observed through ECoG. The subsampling ladder is the wrong comparator. Verdict (b) is OVERTURNED: the data cannot distinguish critical from subcritical through this measurement.
- SECONDARY CHECK (8-segment aggregate, eyes-open plus eyes-closed, n=8): the same test against the wider monkey ranges (tau 2.315-2.851, MR 0.311-0.499, mean size 1.54-2.13, alpha 2.651-3.037). Report both; the eyes-open-only test is primary because Varley's awake condition was eyes-open resting state.
- If the forward-model CRITICAL simulation still reads near the direct-raster values (tau 1.3-1.7, MR 0.7-1.0, mean size above 10), then the measurement operator does NOT produce the monkey numbers. The monkey is genuinely subcritical. Verdict (b) STANDS.
- If it lands in between (tau 1.8-2.3, mean size 3-10), the measurement explains part but not all of the gap. Report the fraction of the gap explained by the measurement (in tau units and in mean-size log units) and state plainly that the verdict is weakened but not overturned.
- Report every regime (critical, subcritical, supercritical), not only the successful critical control. A positive criticality claim would additionally require critical and subcritical controls to remain distinguishable with preregistered error rates.

## Deliverables
- `forward_model_control/FORWARD_MODEL_CONTROL.md`: full report with the decision-rule outcome stated first.
- `forward_model_control/forward_model_results.csv`: one row per (regime, seed, kernel width, noise level) with tau, alpha, MR, σ, mean size, recall, precision.
- `forward_model_control/figures/`: decisive comparison figure (monkey vs forward-model critical vs forward-model subcritical vs direct-raster critical), same format as monkey_bust fig_decisive_comparison.png.
- `ITERATION_LOG.md` append.
- Sync to Beast, verify md5s.

## Rules
- Do not tune the kernel width, noise level, or any parameter to hit a target tau or mean size. The kernel width and noise level are set from the measured monkey data (SNR, electrode geometry) before the first run, and reported.
- Do not invent terminology. Use the established terms (branching parameter σ (Beggs & Plenz 2003), MR, tau, alpha, mean size).
- Every headline number recomputed from the output CSVs before writing it in the report.
- The monkey_bust report (MONKEY_CRITICALITY_OR_BUST.md) is the comparator; quote its numbers exactly. 8-segment aggregate (awake-open plus awake-closed, n=8): tau 2.516 [2.315, 2.851], MR 0.409 [0.311, 0.499], mean size 1.84 [1.54, 2.13], alpha 2.800 [2.651, 3.037]. Eyes-open-only (Varley-comparable, n=4): tau 2.604 [2.317, 2.851], MR 0.394 [0.311, 0.475], mean size 1.782 [1.541, 2.059], alpha 2.850 [2.659, 3.037]. The eyes-open-only ranges are the primary overturn test.
- If the identity control fails, stop and report the failure; do not proceed to the full pipeline.

## Compute
Beast, /home/reza/zfs-1tb/connectome-neurotycho/forward_model_control/. Reuse the existing branching cascades where possible. Python, same environment as the monkey_bust run. No new data downloads needed.
