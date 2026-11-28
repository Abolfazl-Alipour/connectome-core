# Allen Neuropixels R1: per-region spike avalanches, session 1079018622

Round 1 spike arm of the subnetwork-criticality test. Status: data, region
map, rasters and avalanche arrays are DONE and saved. NCC fits below are
COMPARISON ONLY (direction change Nov 26 18:23 PT: NCC is dropped as the
primary pipeline). The primary numbers will come from OUR pipeline
(spec `OUR_PIPELINE_SPEC_R1.md`) refitting the saved rasters and
avalanche arrays. Nothing in this file is a final verdict.

## 1. Session

1. Session 1079018622, Allen Institute Visual Behavior Neuropixels dataset,
   version 0.5.0, accessed through AllenSDK 2.16.2 on Beast.
2. Mouse 548717, female, genotype wt/wt (wild type, no optogenetic line).
   Date 2021-01-27. Session type EPHYS_1_images_G_3uL_reward, experience
   level Familiar (familiar image set G, change-detection task).
3. Pick rule: best wt/wt session by bottleneck score, the smallest of
   VISp, higher-visual and thalamic good-unit counts. This session scores
   105 (VISp 156, higher visual 627, thalamus 129) and has the most good
   units of any wt/wt session in the top set.
4. File: `cache/visual-behavior-neuropixels-0.5.0/behavior_ecephys_sessions/1079018622/ecephys_session_1079018622.nwb`
   (3.6 GB in cache). Kilosort2 sorted units, as shipped by the Allen
   Institute.
5. Units: 2896 total, 2381 good quality, 515 noise. Spikes: 164,936,471
   total, 139,701,822 on good units. Spike times span 5.1 to 9442.1 s
   (about 2 h 37 min). Session length used: 0 to 9443 s.

## 2. Access route and blockers hit

1. AllenSDK installs only under Python 3.11, not the system Python 3.12.
   Cause: allensdk 2.16.2 pins numpy below 1.24, and numpy 1.23.5 has no
   Python 3.12 wheel, so pip tries a source build that fails on removed
   `pkgutil.ImpImporter`. Fix: conda env `allen311` (Python 3.11,
   allensdk 2.16.2, numpy 1.23.5, scipy 1.10.1, pynwb 2.8.3) at
   `/home/reza/miniconda3/envs/allen311`.
2. The AllenSDK session object does NOT construct in this env: pynwb
   2.8.3 with hdmf 6.2.0 fails with `Can't instantiate abstract class
   NWBFile with abstract method external_resources`. The NWB file itself
   is valid, so it was read directly with h5py instead. No data was
   fabricated; every number below comes from that file.
3. Unit-to-region join: the cache `units.csv` carries `unit_id`, so units
   join to NWB unit ids exactly. Row-order join was tested first and
   REJECTED (quality match 0.889, channel match 0.668). The unit_id join
   validates 1.000 on quality and 1.000 on peak channel for all 2896
   units.
4. Correction to the picker: the first pick script summed the wrong
   columns, so its TOTAL column was inflated. Per-structure counts were
   unaffected. True good-unit total for this session is 2381, not 3089.
5. No session in the dataset has dorsal lateral geniculate nucleus (LGN)
   sub-nuclei LGd-co, LGd-sh or LGd-ip (0 of 153 sessions). The thalamic
   visual coverage here is plain LGd (24 units), LGv (36) and LP (69).

## 3. Regions

Good-unit counts by Allen Common Coordinate Framework structure acronym.
VISp is primary visual cortex. VISl, VISal, VISrl, VISam and VISpm are
higher visual areas. LGd, LGv and LP are visual thalamus. The anatomical
hierarchy used for the ordering test is: LGd/LGv (thalamus, lowest),
VISp (primary cortex), then higher visual areas in the order VISl, VISal,
VISrl, VISam, VISpm (mouse visual hierarchy, low to high: VISl and VISal
are lower, VISam and VISpm are higher; VISrl sits between).

| Region | Units | Role |
|---|---:|---|
| VISp | 156 | Primary visual cortex |
| VISl | 166 | Higher visual, lateral |
| VISal | 131 | Higher visual, anterolateral |
| VISrl | 91 | Higher visual, rostrolateral |
| VISam | 147 | Higher visual, anteromedial |
| VISpm | 92 | Higher visual, posteromedial |
| VIShigher (pooled) | 627 | All five higher areas |
| LP | 69 | Thalamus, lateral posterior |
| LGd | 24 | Thalamus, dorsal LGN |
| LGv | 36 | Thalamus, ventral LGN |
| THAL (pooled) | 129 | LGd + LGv + LP |
| WHOLE (pooled) | 2381 | All good units, reference only |

## 4. Time windows

1. FULL: 0 to 9443 s, the whole recording.
2. TASK: stimulus block 0, 27.105 to 3627.998 s (3600.9 s). Active
   change-detection task, 4797 presentations, 607 trials.
3. PASSIVE: stimulus block 5, 5182.799 to 8783.492 s (3600.7 s). Same
   familiar images, same presentation count (4797), active flag false:
   passive replay, no task, no trials. The TASK vs PASSIVE pair is
   duration-matched and stimulus-matched.
4. SPONT: spontaneous gray-screen blocks 1 and 3, 3647.832 to 3657.840 s
   plus 4569.853 to 4858.845 s (299.0 s true). Avalanches cannot cross
   the gap: the asdf2 span covers the gap with empty bins, which split
   avalanches exactly as a gap of 2 or more empty bins does.
5. Blocks 2 (gabors, 3657.840 to 4569.853 s) and 4 (flashes, 4858.845 to
   5157.344 s) are passive probe stimuli and are NOT in any window.

## 5. Method (frozen for this round)

1. Path A only: per-region spike raster at 1-ms bins, straight into the
   avalanche fit. No field-potential preprocessing, no coherence raster, no
   thresholding, no ICA. This is the path that passes the positive
   control (tau 1.438 to 1.456 vs 1.5).
2. Avalanche definition: maximal runs of non-empty 1-ms bins. Size is
   total events in the run, duration is run length in bins, profiles are
   per-bin event counts. This matches NCC avprops and OUR pipeline
   Stage 2 exactly.
3. Extraction is vectorized (np.unique plus reduceat). It was checked
   against ncc_matlab avprops on VISp FULL: sizes, durations and shapes
   are EXACTLY equal on 1,995,617 avalanches (CROSS-CHECK PASS).
4. NCC comparison fits use scripts/ncc_matlab.py (gold standard port),
   seed 12345 primary plus seeds 999 and 777 for spread on FULL rows,
   no 4/20 pre-cuts, minimum gates 500 avalanches, 100 fitted points,
   16 channels. Collapse primary is cutoffs (3,10) with the minimum
   10-avalanches-per-duration guard; cutoffs (3,2) is recorded for
   comparison only. Alpha target is the finite-range value (about 1.66
   over durations [2,103]), computed per accepted range by the exact
   Galton-Watson survival recurrence, not the 2.0 asymptote.
5. Scaling line: the Friedman scaling line through (1,1) in (tau,
   alpha) space, slope from the measured size-vs-duration regression
   (1/sigma-nu-z) of the VIShigher FULL row. WHOLE cannot supply the
   reference: it is degenerate at 1-ms bins (see section 6). Each
   region reports its perpendicular distance to that line and its
   position along it (tau-coordinate of the projection). Widom-line
   position proxy is event rate (events per second).
6. Controls: size-matched random-unit subsets (same unit count, units
   drawn across all regions, seed 20261126), FULL window only. NOTE:
   these are NOT rate-matched (see section 7). Rate-matched controls
   (random units drawn until the FULL event total matches the region,
   10 of 11 within 1 percent, VISrl 94.3 percent, seed 20261127) were
   added as a second control set; their NCC fits run in phase 2.
7. Quotability rule (per exponent, applied after the fit). An exponent
   is quotable only if its own fitted-point count is at least 100 AND
   its final p is at least 0.2 AND it is not at the 1.0 floor or the
   5.0 ceiling of the search lattice (a ceiling/floor hit is a
   boundary artifact, not a measurement). The fit script applies the
   100-point gate JOINTLY and blanks a whole row when either exponent
   fails; the solid exponent in such a row was recovered from the
   worker logs (allen_log_recovered.csv) and its regression/collapse
   recomputed from the saved arrays with the same ncc_matlab calls
   (allen_reg_recovered.csv). Recovered rows are marked as such in the
   table. Scaling distance/position are computed only when BOTH
   exponents are quotable. The accepted flag in the raw files means
   the greedy search found p at least 0.2; the final p is what counts,
   and the two differ on several rows (see section 7).
8. NCC greedy-search cap (comparison method note, added 2026-11-27).
   The NCC search is unbounded: VIShigher FULL has 345,696 ranked
   (xmin, xmax) pairs and its first about 15,000 all failed (p = 0,
   KS about 0.17), so the uncapped fit ran 105 min without accepting.
   Every accepted row so far accepted within 3972 candidates (max
   over 34 rows). The fit script now passes max_candidates = 6000 to
   plparams (size and duration). A capped non-acceptance still writes
   a row (last tried range, accepted = False) through the same code
   path. The cap applies to the remaining phase-1 rows (VIShigher and
   THAL regions, 5 size-matched controls) and to phase 2.
9. Duplicate-controls incident (2026-11-27). The phase-1 relaunch
   left the old controls main alive beside the new one (pkill pattern
   missed it); both appended to raw_w6b.csv, so 6 control groups
   appear twice and one mid-file header row sits in the file. The
   merge and the fit script both skip non-numeric seed rows and
   dedupe by (group, window, seed, control kind), so no result is
   affected. The stale main and its pool children were killed by PID.

## 6. Pipeline-independent results (from the saved arrays, no fit)

These numbers need no fit and will not change under OUR pipeline.

### 6.1 FULL window (9443 s)

| Region | Units | Events | Rate (/s) | Avalanches | Mean size | Mean dur (ms) |
|---|---:|---:|---:|---:|---:|---:|
| VISp | 156 | 6,807,415 | 721 | 1,995,617 | 3.41 | 2.20 |
| VISl | 166 | 4,583,174 | 485 | 1,910,858 | 2.40 | 1.76 |
| VISal | 131 | 5,095,392 | 540 | 1,935,318 | 2.63 | 1.87 |
| VISrl | 91 | 3,396,009 | 360 | 1,772,202 | 1.92 | 1.50 |
| VISam | 147 | 5,040,568 | 534 | 2,130,763 | 2.37 | 1.77 |
| VISpm | 92 | 2,246,254 | 238 | 1,525,688 | 1.47 | 1.29 |
| VIShigher | 627 | 20,361,397 | 2156 | 1,149,624 | 17.71 | 6.83 |
| LP | 69 | 4,508,494 | 477 | 2,086,698 | 2.16 | 1.68 |
| LGd | 24 | 2,693,812 | 285 | 1,582,444 | 1.70 | 1.44 |
| LGv | 36 | 5,164,864 | 547 | 2,214,972 | 2.33 | 1.76 |
| THAL | 129 | 12,367,170 | 1310 | 1,826,266 | 6.77 | 3.67 |
| WHOLE | 2381 | 139,621,278 | 14786 | 205 | 681,079 | 46033 |

1. WHOLE is degenerate at 1-ms bins: 14,786 events per second leaves
   almost no gap of 2 or more empty bins, so the whole session is 205
   avalanches of about 46 s each. It fails the 500-avalanche gate in
   every window (FULL 205, TASK 196, PASSIVE 3, SPONT 2). The pooled
   whole-brain raster is not an analyzable avalanche object at this bin
   width. This is a property of the pooled rate, not of the brain.
2. Mean size tracks event rate almost exactly, within and across
   regions. Pooling raises the rate and merges avalanches: VIShigher
   pooled mean size 17.71 vs 1.47 to 2.63 for its five areas singly;
   THAL pooled 6.77 vs 1.70 to 2.33 singly. Mean size therefore cannot
   separate regimes across regions with different rates; only the
   distribution shape (exponents) can.
3. Among single areas, VISp has the highest mean size (3.41) and VISpm
   the lowest (1.47). The ordering VISpm < VISrl < LGd < LP < LGv <
   VISam < VISl < VISal < VISp follows the firing-rate ordering, not
   the anatomical hierarchy. Any hierarchy claim must survive
   rate-matching.

### 6.2 TASK vs PASSIVE (both about 3601 s, same images)

| Region | TASK rate (/s) | PASSIVE rate (/s) | TASK mean size | PASSIVE mean size |
|---|---:|---:|---:|---:|
| VISp | 561 | 873 | 2.82 | 4.10 |
| VISl | 368 | 579 | 2.05 | 2.67 |
| VISal | 425 | 632 | 2.34 | 2.88 |
| VISrl | 270 | 420 | 1.67 | 2.06 |
| VISam | 428 | 613 | 2.05 | 2.58 |
| VISpm | 181 | 285 | 1.34 | 1.55 |
| VIShigher | 1672 | 2528 | 10.27 | 27.29 |
| LP | 343 | 583 | 1.77 | 2.43 |
| LGd | 118 | 386 | 1.41 | 1.76 |
| LGv | 606 | 491 | 2.58 | 2.10 |
| THAL | 1067 | 1460 | 4.89 | 8.15 |

1. Firing rates are about 55 percent HIGHER in passive replay than in
   the active task in every visual area and in LP and LGd. The single
   exception is LGv, whose rate FALLS in passive (606 to 491 per
   second). Spontaneous gray-screen rates sit between TASK and PASSIVE
   for most areas.
2. Mean sizes follow the rates. The TASK vs PASSIVE exponent comparison
   (section 8) is therefore a comparison at different drives, which is
   exactly the quasicriticality question: do the exponents move ALONG
   the scaling line as drive changes, or OFF it.

### 6.3 Size-matched controls are rate-mismatched (confound, measured)

| Region | Region events (FULL) | Control events (FULL) | Control mean size | Region mean size |
|---|---:|---:|---:|---:|
| VISp | 6,807,415 | 8,319,891 | 3.65 | 3.41 |
| VISl | 4,583,174 | 9,469,179 | 4.33 | 2.40 |
| VISal | 5,095,392 | 9,275,773 | 4.20 | 2.63 |
| VISrl | 3,396,009 | 4,932,664 | 2.15 | 1.92 |
| VISam | 5,040,568 | 8,474,652 | 3.71 | 2.37 |
| VISpm | 2,246,254 | 4,747,781 | 2.11 | 1.47 |
| VIShigher | 20,361,397 | 38,859,567 | 193.77 | 17.71 |
| THAL | 12,367,170 | 8,991,339 | 4.12 | 6.77 |
| LP | 4,508,494 | 2,566,629 | 1.50 | 2.16 |
| LGd | 2,693,812 | 2,212,187 | 1.38 | 1.70 |
| LGv | 5,164,864 | 1,077,751 | 1.20 | 2.33 |

1. Random units drawn across the brain include high-firing hippocampal
   units, so most visual controls fire MORE than their region (up to
   2.1x for VISl), while LGv and THAL controls fire LESS (LGv control
   is 0.21x its region). A control-vs-region exponent gap therefore
   partly reflects rate, not anatomy.
2. The VIShigher control is extreme: 38.9M events give mean size
   193.77 vs 17.71 for the region. Any VIShigher control comparison
   must use the rate-matched set.
3. Rate-matched controls (same FULL event total, seed 20261127) are
   saved alongside for the OUR-pipeline refit. Match achieved: 10 of 11
   within 1 percent (VISp 99.3, VISl 99.7, VISal 99.6, VISam 99.8,
   VISpm 100.5, VIShigher 99.6, THAL 100.0, LP 99.9, LGd 99.9,
   LGv 100.6); VISrl is 94.3 percent (one unit adds about 100k events,
   so the greedy cut cannot land closer). Their mean sizes land within
   2 to 16 percent of the regions (VIShigher 20.04 vs 17.71, THAL 6.67
   vs 6.77, VISp 2.87 vs 3.41), which confirms mean size is
   rate-driven: match the rate and the mean size follows. NCC
   comparison fits on them run in phase 2 if time allows.

## 7. NCC comparison fits (NOT the result)

Seed 12345, phase 1 complete: 59 rows (48 region rows plus 11
size-matched controls). Phase 2 complete: region FULL 3-seed
spreads (section 7.7) and rate-matched control fits at all
three seeds (33 rows). The table below uses the
per-exponent quotability rule of section 5 item 7.
"Q" means quotable. "Recovered" means the value came from the worker
log / recomputation after the joint gate blanked the row. A tau or
alpha printed without Q is shown for completeness only and is NOT a
measurement to quote. Full numbers are in
allen_region_results_gated.csv.

VISp FULL was computed TWICE by independent code paths, the original
avprops path (pilot) and the saved-arrays path (batch), and the numbers
are IDENTICAL (tau 4.309, alpha 3.823): the refactor and the pvcalc
patch change no number.

### 7.1 FULL window (9443 s), regions

1. VISp: 156 units, 6,807,415 events, 721 events/s, 1,995,617
   avalanches, mean size 3.41, max 282, mean duration 2.20 ms, max
   91 ms. Tau 4.309 [55,282] final p 0.282, KS 0.0179, sigmaTau
   0.071, Q, 3972 ranges tested, 2565 fitted points. The exponent
   describes only the extreme tail (sizes 55 to 282, 0.13 percent of
   avalanches). Alpha 3.823 [12,34] final p 0.172 (BELOW the 0.2 bar),
   18,676 fitted points, target 1.827, +109 percent. Regression
   1.273 plus or minus 0.005; collapse (3,10) 1.254 (45 profiles);
   collapse (3,2) 1.251 (61 profiles). Predicted (alpha minus 1)
   divided by (tau minus 1) is 0.853, 39.5 percent from regression.
   Branching 0.986, simple branching 0.242.
2. VISl: 166 units, 4,583,174 events, 485 events/s, 1,910,858
   avalanches, mean size 2.40. Tau 3.437 [12,130] final p 0.200, Q,
   27,034 fitted points. Alpha 4.094 [8,29] final p 0.244, Q,
   19,785 fitted points, target 1.781, +130 percent. Regression
   1.316, collapse 1.268, predicted 1.270, 3.6 percent from
   regression. Branching 0.981. Scaling distance 0.080, position
   3.499.
3. VISal: 131 units, 5,095,392 events, 540 events/s, 1,935,318
   avalanches, mean size 2.63. Tau 3.401 [12,199] final p 0.178
   (search-p accepted, final p below the bar), 36,700 fitted points.
   Alpha 5.000 [18,70] final p 0.146, at the ceiling, 1870 fitted
   points. Regression 1.278, collapse 1.287, predicted 1.666,
   26.3 percent from regression. Branching 0.983.
4. VISrl: 91 units, 3,396,009 events, 360 events/s, 1,772,202
   avalanches, mean size 1.92. Tau 3.586 [33,128] final p 0.276, Q,
   1610 fitted points. Alpha 4.377 [11,38] final p 0.280, Q, 2954
   fitted points, target 1.825, +140 percent. Regression 1.317,
   collapse 1.400, predicted 1.306, 0.9 percent from regression.
   Branching 0.963 (lowest of any region). Scaling distance 0.144,
   position 3.697.
5. VISam: 147 units, 5,040,568 events, 534 events/s, 2,130,763
   avalanches, mean size 2.37. Tau 4.347 [10,165] final p 0.380, Q,
   recovered, 29,722 fitted points. Alpha 5.000 [27,65] final p
   0.724, at the ceiling, duration fitted points 24 (gate failed).
   Regression 1.373, recovered over the narrow duration range
   [27,65]; collapse 1.226, recovered. Branching 0.988.
6. VISpm: 92 units, 2,246,254 events, 238 events/s, 1,525,688
   avalanches, mean size 1.47 (lowest). Tau 5.000 [14,25] final p
   0.466, at the ceiling, 25 fitted points. Alpha 5.000 [11,15]
   final p 0.728, at the ceiling, 11 fitted points. Regression
   0.581, recovered over [11,15], unreliable; collapse 1.082,
   recovered. Branching 0.995.
7. VIShigher (pooled 5 higher areas): 627 units, 20,361,397 events,
   2156 events/s, 1,149,624 avalanches, mean size 17.71, max 2715.
   Tau 1.840 [8,493] final p 0.000, REJECTED (capped at 6000
   candidates), 542,569 fitted points. Alpha 2.307 [10,53] final p
   0.000, REJECTED, 215,235 fitted points, target 1.832, +26
   percent. Regression 1.218 (the scaling-line reference), collapse
   1.230, predicted 1.556, 24.4 percent from regression. Branching
   0.985. This row is the closest to the critical VALUES (tau 1.5,
   alpha about 1.66) and both of its fits are rejected: the size
   distribution is not a power law over any of the first 6000 ranked
   ranges (KS 0.061).
8. THAL (pooled LP plus LGd plus LGv): 129 units, 12,367,170 events,
   1310 events/s, 1,826,266 avalanches, mean size 6.77. Tau 4.123
   [31,361] final p 0.202, Q, 33,997 fitted points. Alpha 4.605
   [17,45] final p 0.148 (below the bar), 22,510 fitted points,
   target 1.864, +147 percent. Regression 1.223, collapse 1.166,
   predicted 1.154, 5.8 percent from regression. Branching 0.996.
9. LP: 69 units, 4,508,494 events, 477 events/s, 2,086,698
   avalanches, mean size 2.16. Tau 4.204 [32,181] final p 0.296, Q,
   recovered, 106 fitted points (marginal). Alpha 4.768 [18,71]
   final p 0.480, duration fitted points 80 (gate failed).
   Regression 1.454, recovered; collapse 1.187, recovered.
   Branching 0.993.
10. LGd: 24 units, 2,693,812 events, 285 events/s, 1,582,444
    avalanches, mean size 1.70. Tau 5.000 [17,30] final p 0.186, at
    the ceiling, 82 fitted points. Alpha 5.000 [15,20] final p
    0.222, at the ceiling, 16 fitted points. Regression 1.176,
    recovered; collapse 1.130, recovered. Branching 0.999.
11. LGv: 36 units, 5,164,864 events, 547 events/s, 2,214,972
    avalanches, mean size 2.33. Tau 5.000 [34,63] final p 0.236, at
    the ceiling, 15 fitted points. Alpha 5.000 [21,34] final p
    0.376, at the ceiling, 7 fitted points. Regression 1.418,
    recovered; collapse 1.105, recovered. Branching 0.997.
12. WHOLE (all 2381 good units pooled): 205 avalanches in FULL (mean
    size 681,079, mean duration 46,033 ms). Fails the 500-avalanche
    gate in every window. No exponents. Branching 0.993. The pooled
    whole-brain raster is not an analyzable avalanche object at
    1-ms bins.

Quotable FULL tau: LP 4.204, THAL 4.123, VISam 4.347, VISl 3.437,
VISp 4.309, VISrl 3.586. Quotable FULL alpha: VISl 4.094, VISrl
4.377 only. No region has a quotable tau near 1.5 or a quotable
alpha near its finite-range target (errors +130 and +140 percent
for the two quotable alphas). Tau does not track firing rate
(VISrl 360 events/s gives 3.586, LP 477 gives 4.204, VISl 485
gives 3.437, VISam 534 gives 4.347, VISp 721 gives 4.309, THAL
1310 gives 4.123) and it does not track the anatomical hierarchy
either (see section 8).

### 7.2 TASK vs PASSIVE (both about 3601 s, same images, same count)

Quotable (tau, alpha) pairs in both windows: VISl TASK (3.869,
4.629) to PASSIVE (3.325, 3.958), both fall; VISrl TASK (2.556,
3.824) to PASSIVE (2.757, 3.934), both rise slightly; LP TASK
(4.664, 4.018) quotable, PASSIVE neither quotable (tau 5.000,
final p 0.184); VISp PASSIVE (4.499, 3.717) quotable, TASK tau
3.779 (final p 0.196, just below the bar) with alpha 4.427
quotable. VISam: TASK tau 4.403 Q and PASSIVE tau 4.263 Q, alpha
at the ceiling in both. VISal: TASK tau 3.569 Q, alpha final p
0.144; PASSIVE alpha 4.144 Q, tau final p 0.140. THAL: TASK alpha
4.633 Q, tau final p 0.194 (just below); PASSIVE neither quotable
(tau 3.880 p 0.162, alpha 4.926 p 0.192). VIShigher: TASK tau
2.362 rejected (p 0.000), alpha 2.725 Q; PASSIVE tau 1.891
rejected (p 0.000), alpha 2.452 Q. LGd TASK: tau at the ceiling,
alpha 4.585 Q. LGv TASK tau 4.849 Q and PASSIVE tau 4.439 Q,
alpha not quotable in either. VISpm and WHOLE: no quotable
exponent in either window.

Direction is mixed: tau falls from task to passive in VISl,
VISam, THAL and VIShigher, and rises in VISp and VISrl. Alpha
falls in VISl, VISp and VIShigher, and rises in VISrl. There is
no consistent task-engagement effect on the exponents, and both
states sit far from critical (all quotable tau 2.56 to 4.66, all
quotable alpha 3.72 to 4.63).

### 7.3 SPONT (299 s of gray screen)

Quotable pairs: LGv (2.313, 4.623), VISal (4.396, 4.991),
VIShigher (3.398, 4.053), VISl (4.223, 4.976), VISrl (2.421,
3.989). VISp tau 4.675 Q, alpha at the ceiling. THAL tau 1.217
[6,18] final p 0.262, Q, 20,560 fitted points: the ONLY sub-1.5
tau in the whole dataset. Its alpha is at the ceiling (5.000,
duration fitted points 347), so no joint criticality claim can
be made from it; the range is narrow (sizes 6 to 18), the window
is 299 s, and the same region's FULL tau is 4.123. LP, LGd and
VISam tau are at the ceiling. VISpm tau 4.703 Q over the tiny
range [3,5]. WHOLE has 2 avalanches.

### 7.4 Size-matched controls (FULL, seed 12345)

No control has a quotable tau or alpha. Ten of 11 fail the joint
gate (mostly the duration side: duration fitted points 4 to 130).
The VIShigher control passes the gate (191,506 size and 124,411
duration fitted points) with tau 1.000 [2,875] and alpha 1.000
[1,34], both final p 0.000, rejected at the lattice floor. The
other controls sit at the 5.000 ceiling on narrow ranges with
small fitted counts (for example VISp control tau 5.000 [42,78],
75 fitted points; VISl control tau 5.000 [19,29], 20,116 fitted
points). Mean sizes: VISp control 3.65 vs region 3.41, VISl 4.33
vs 2.40, VISal 4.20 vs 2.63, VISrl 2.15 vs 1.92, VISam 3.71 vs
2.37, VISpm 2.11 vs 1.47, VIShigher 193.77 vs 17.71, THAL 4.12 vs
6.77, LP 1.50 vs 2.16, LGd 1.38 vs 1.70, LGv 1.20 vs 2.33.
Branching 0.985 to 1.002, same range as the regions. Collapse
(recovered) 1.03 to 1.11, below most regions, except the
VIShigher control at 5.100, which is the collapse optimizer
running to its bound (no collapse), not a measurement. The
control-versus-region exponent gap cannot be measured with NCC:
the controls yield no quotable exponent to compare against.
Rate-matched control fits (phase 2) are covered in section 7.7.

### 7.7 Phase 2: 3-seed spreads and rate-matched controls

Region FULL spreads (seeds 12345, 999, 777): tau spread is 0.000
for every estimable region (THAL, VISal, VIShigher, VISl, VISp,
VISrl all return the identical tau at all three seeds). The size
fit is fully seed-stable. Alpha spreads: THAL 0.062 (4.543 to
4.605), VISl 0.012 (4.094 to 4.106), VISp 0.133 (3.690 to 3.823),
VISrl 0.584 (3.793 to 4.377, seed 999 finds a different duration
range), VISal 0.000, VIShigher 0.000. Regression spreads are at
most 0.01 except VISrl (1.317 to 1.527, following its alpha
range change); collapse and branching spreads are 0.000 to
within rounding. The spreads do not move any conclusion: the
largest alpha spread (VISrl, 0.584) is small next to the distance
from its finite-range target (1.825).

Rate-matched controls, FULL, all 11 groups, seed 12345: only one
group yields a quotable tau. VISam rate control (103 units, same
event total as the region): tau 4.928, final p 0.410, quotable,
24,920 fitted points, spread 0.000 across seeds; alpha at the
5.000 ceiling. The region's tau is 4.347, so the control sits 0.58
HIGHER at the same event rate. THAL rate control (196 units):
tau 4.525, final p 0.186 (just below the bar, not quotable),
23,568 fitted points, spread 0.015; the region's tau is 4.123
(+0.40). VIShigher rate control (340 units): tau 2.396, final p
0.000, rejected, 319,047 fitted points, spread 0.000; alpha at
the 5.000 ceiling. The region's tau is 1.840, also rejected
(+0.56). The other eight rate controls yield no quotable exponent
(size fitted points 5 to 110; LP rate tau 5.000 at the ceiling
with 110 points; VISl rate tau at the 1.000 floor with 5 points).
Alpha sits at the 5.000 ceiling in 10 of 11 rate controls (the
exception, VISpm rate alpha 4.043, rests on 8 fitted points).
Collapse (recovered) runs 1.03 to 1.15, branching 0.988 to 0.999,
the same bands as the size-matched controls. In all three cases
where both sides can be measured, the rate-matched control has a
STEEPER size tail (higher tau) than the anatomical region at the
same event rate: the exponent depends on which units are pooled,
not only on the rate. That does not rescue criticality (both
sides sit far above 1.5); it shows the NCC tau is sensitive to
unit composition.

### 7.5 Scaling line (slope 1.218, VIShigher FULL regression)

Distances and positions are computed only for quotable (tau,
alpha) pairs. VISl sits closest to the line in every window
(FULL 0.080, TASK 0.085, PASSIVE 0.080, SPONT 0.032), then
VISrl FULL (0.144). VIShigher SPONT (0.084) and VISal SPONT
(0.092) are also close. Far from the line: VISp PASSIVE (0.980),
LP TASK (0.917), LGv SPONT (1.284), VISrl TASK (0.589) and
PASSIVE (0.504), VISrl SPONT (0.798). Positions along the line
are 3.0 to 4.3 for every quotable pair; the critical point
(tau 1.5, alpha about 1.66) sits at position about 1.5. The
exponent RELATION holds closely for VISl in all windows and for
VISrl FULL, but at positions far from critical. The relation test
and the value test give different answers: a pair can sit on the
line and still be far from criticality.

### 7.6 What the NCC comparison says

1. No region is near critical by exponent value. Quotable tau
   runs 3.44 to 4.35 in FULL (plus VIShigher 1.84 rejected);
   quotable alpha runs 3.82 to 4.63 against finite-range targets
   1.71 to 1.92.
2. The exponent relation holds for VISl and VISrl FULL but fails
   for VISp (39.5 percent), VISal (26.3 percent), VIShigher
   (24.4 percent) and the THAL alpha leg.
3. Regression and collapse agree to within a few percent almost
   everywhere (VISl 1.316 vs 1.268, VISrl 1.317 vs 1.400, THAL
   1.223 vs 1.166, VISp 1.273 vs 1.254, VIShigher 1.218 vs
   1.230), including in the size-matched controls (collapse
   1.03 to 1.11). That agreement is generic, not evidence of
   criticality.
4. Branching is 0.96 to 1.00 in every region, every window and
   every control, including WHOLE (0.993) and the degenerate
   controls. It does not separate regions, states or controls,
   so it carries no criticality signal here.
5. The duration exponent is the weak leg everywhere: durations
   are concentrated at 1 to 2 ms, so the duration fit has few
   points above any range floor. Five of 12 FULL region rows fail the joint gate, all on the
   duration side alone (VISam 24, LP 80, VISpm 11, LGd 16, LGv 7
   duration fitted points).

## 8. Hierarchy answer

All six brief questions, answered from the phase-1 NCC comparison
numbers in section 7 (seed 12345; phase-2 spreads pending). These
are comparison numbers, not the result: the OUR-pipeline refit of
the same saved arrays is the result, and it may move them.

1. Do exponents vary systematically across regions (hierarchy)?
   They vary, but not systematically with hierarchy. Quotable FULL
   tau: VISl 3.437, VISrl 3.586, THAL 4.123, LP 4.204, VISp 4.309,
   VISam 4.347 (plus VIShigher 1.840, rejected, and VISal 3.401,
   final p below the bar). The anatomical order is thalamus (LGd,
   LGv, LP) lowest, then VISp, then higher visual low to high
   (VISl, VISal, VISrl, VISam, VISpm). The measured order is
   nothing like that: VISp, the primary area, has one of the
   highest tau values (4.309); VISl and VISrl, the lower higher
   areas, have the lowest quotable tau (3.437, 3.586); VISam, a
   higher area, has the highest (4.347); THAL sits in the middle
   (4.123). No monotonic trend along the hierarchy, in FULL or in
   any other window.
2. Does any region sit near critical (tau about 1.5, alpha about
   finite-range 1.66, regression about collapse, branching about
   1)? No. The closest values are VIShigher FULL (tau 1.840,
   alpha 2.307) and its TASK/PASSIVE rows (tau 2.362/1.891, alpha
   2.725/2.452), but every VIShigher tau fit is rejected (final p
   0.000). All quotable tau are 2.31 to 4.66 across all windows;
   all quotable alpha are 3.72 to 4.99 against finite-range
   targets 1.62 to 1.92 (errors +102 to +195 percent). The
   3-seed spreads do not change this: tau spread is 0.000 in
   every estimable FULL region, and the largest alpha spread
   (VISrl, 0.584) is small next to the distance from target.
   Regression
   and collapse agree closely almost everywhere, but that
   agreement is generic (it holds in the size-matched controls
   too) and the exponent-relation prediction fails for VISp
   (39.5 percent), VISal (26.3 percent) and VIShigher (24.4
   percent) in FULL. Branching is 0.96 to 1.00 in every region,
   window and control, so it carries no signal here. The one
   sub-1.5 tau, THAL SPONT 1.217, has its alpha at the ceiling
   and a narrow range [6,18] in 299 s of data; it is not a
   criticality finding.
3. Does the region ordering match the known anatomical hierarchy?
   No (see item 1). It does not match firing rate either: tau
   does not rise or fall monotonically with events per second
   across single areas.
4. Single most informative next session/region to add? A second
   animal, not a second region: every visual area and thalamus
   in this session is already covered, and the open question is
   whether any per-region pattern replicates across animals. Best
   candidate by the same pick rule: session 1128520325 (VISp 138,
   higher visual 478, thalamus 103, Familiar, mouse 585326).
   Within this session, the most informative next test is the
   OUR-pipeline refit of the saved arrays, which is a separate
   worker's job and may change the exponent values.
5. Per-region table: section 7 and allen_region_results_gated.csv
   (59 rows, per-exponent quotability flags, scaling distances
   for quotable pairs).
6. Passive vs task-engaged splits: no consistent effect (section
   7.2). Tau falls from task to passive in VISl, VISam, THAL and
   VIShigher, and rises in VISp and VISrl; alpha falls in VISl,
   VISp and VIShigher, and rises in VISrl. Both states sit far
   from critical.

## 9. Files (Beast /home/reza/zfs-1tb/connectome-allen/, VM copies in ~/workspace/connectome-neurotycho/)

1. `spikes_1079018622.npz` (850 MB): good-unit spike times, unit ids,
   structures, counts. Source for everything below.
2. `session_1079018622_verify.json`, `stimulus_blocks_1079018622.json`:
   session verification and stimulus-block inventory.
3. `session_table.csv`, `session_pick.csv`: all 153 sessions and the
   ranked pick list.
4. `rasters/` (140 files, about 1.4 GB): per region x window raster npz
   (unit ids, 1-ms bin indices, counts, n_bins) plus avalanche npz
   (sizes, durations, shape_counts, shape_offsets, start_bin).
   Manifest: `manifest.json` (70 entries: 48 region rows + 11
   size-matched controls + 11 rate-matched controls).
   Rate-matched controls: `*_FULL_ratecontrol.npz`, manifest kind
   `rate_random`.
5. `allen_region_results_raw.csv` / `raw_w*.csv`: per-seed NCC
   comparison rows (phase 1). `allen_region_results.csv`: summary
   (seed 12345 + scaling-line metrics + finite-range alpha
   targets; scaling columns include rejected points, so use
   `allen_region_results_gated.csv` instead for quotable pairs).
   `allen_region_results_merged.csv`: deduped merge of all phase-1
   rows (61 rows: 59 seed-12345 + 1 seed-999 + 1 seed-777 pilot
   leftovers). `allen_region_results_gated.csv`: the report table
   (59 rows, per-exponent quotability flags, recovered values,
   scaling distances for quotable pairs only).
   `allen_log_recovered.csv`: per-exponent values parsed back from
   the worker logs (55 rows). `allen_reg_recovered.csv`:
   recomputed regression/collapse for joint-gate-blanked rows
   (22 rows). `raw_p2*.csv` / `fit_p2*.log`: phase-2 rows (in
   progress).
6. Scripts (VM `~/workspace/connectome-neurotycho/`, copied to Beast):
   `allen_list_sessions.py`, `allen_pick_session.py`,
   `allen_pick_wt.py`, `allen_download_session.py`,
   `allen_extract_session.py`, `allen_inspect_nwb.py`,
   `allen_extract_rasters.py`, `allen_run_avalanches.py`
   (now with max_candidates = 6000 and `--rate-controls`),
   `allen_launch_batch.sh`, `allen_launch_p1.sh`,
   `allen_launch_p1b.sh`, `allen_launch_p2.sh`,
   `allen_summarize.py`, `allen_recover_log.py`,
   `allen_reg_recover.py`, `allen_build_gated.py`,
   `allen_patch_headtohead.py`, `allen_patch_headtohead_big.py`.
7. NCC patch: `scripts/ncc_matlab.py` carries one performance-only
   change in pvcalc (search phase skips the O(n) rldecode plus histc
   and uses the multinomial counts directly; bit-identical pdf and
   KS, RNG stream untouched). Validated: 28/28 module tests pass,
   sample_data head-to-head identical (sizes tau 1.408, durations
   tau 1.442), 300k-point synthetic head-to-head identical
   (tau 1.482 [10,499] p 0.278, 2261 ranges) with 3.6x speedup
   (344 s vs 1230 s). The patch changes no number; it only makes
   million-avalanche fits finish. The pristine copy is `/tmp/ncc_matlab_orig.py`
   on the VM (note: /tmp is ephemeral; the authoritative record is
   this section plus the test logs).

## 10. Open items and next steps

1. Phase 1 is DONE (seed 12345, all regions x windows +
   size-matched controls; sections 7 and 8). Phase 2 is DONE
   (launched 2026-11-27 about 06:13 UTC, finished about 08:55
   UTC): region FULL 3-seed spreads complete (seeds 999 and
   777, 22 rows; WHOLE 999/777 were already present from a
   pilot) and rate-matched control fits complete at all three
   seeds (33 rows). Final tables: `allen_region_results.csv`
   (66 rows), `allen_region_results_gated.csv` (70 rows).
2. OUR pipeline refit of the saved rasters and avalanches is a separate
   worker's job (spec OUR_PIPELINE_SPEC_R1.md). Its inputs are files
   listed in section 9 items 1 and 4. It must NOT reuse NCC's greedy
   search, cutoffs, collapse bounds or pvcalc early-stop rule.
   The NCC numbers in section 7 must not be presented as the
   result; they are the comparison column only.
3. If a per-region pattern appears in the NCC comparison, the first
   replication is session 1128520325 (see section 8). No such
   pattern appeared in phase 1, so the replication tests the
   NULL (no hierarchy trend) as much as any positive claim.
4. The WHOLE pooled raster is not analyzable at 1-ms bins. Any
   whole-brain claim needs a different bin width or a subsampled unit
   set, and that choice must be pre-registered before fitting.
5. The duration exponent is the weak leg of this design:
   durations concentrate at 1 to 2 ms, so most duration fits fail
   the 100-point gate. A bin-width sensitivity check (for
   example 2-ms and 5-ms bins) is worth running before the
   OUR-pipeline refit is treated as final; it needs new saved
   rasters and avalanches, not just a refit.
