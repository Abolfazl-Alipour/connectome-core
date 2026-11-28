# Best practices for ICA artifact removal: NeuroTycho ECoG

PER-CONDITION PROTOCOL, per Reza Nov 27, 2026: ICA is fitted
independently per condition. Cut the time series to each condition
segment FIRST, then run FastICA on that segment alone, and clean up
independently within each condition. 20 separate fits (4 days x 5
conditions). The per-session fit (one fit per session, shared mixing
vector) is retired; do not reuse its fits, feature CSVs, or removal
sets. Component identities do not match across conditions at all.
Rules-only still applies (R1, R2, R3, R5 numeric only, R6, R7; R4
deleted; no floor, no override, no hand forcing). The MR run waits
for the per-condition cleaning.

Written 2026-11-26. Sources read as primary documents (not summaries):
MNE-Python ICA docs and muscle-ICA tutorial, EEGLAB / ICLabel,
ADJUST, SASICA, FASTER, and the EEGLAB high-order-statistics work.
Every rule below is a FEATURE rule (topography, spectrum, time
course, kurtosis, autocorrelation, variance explained). No rule uses
any avalanche, raster, tau, or alpha value. Classification is blind
to exponents, exactly as Reza's visual picks were.

## 0. Scope: scalp EEG rules adapted to intracranial ECoG

1. The sources below are written for scalp EEG. This data is 128-channel
   ECoG (electrocorticography, electrodes on the brain surface) from one
   monkey (Chibi), 1000 Hz. Two adaptations follow from that.
2. EOG / ECG classes are NOT scored here. MNE `find_bads_eog` and
   `find_bads_ecg` and the ADJUST blink / eye-movement classes all need
   a reference channel (EOG or ECG) or a frontal scalp topography.
   NeuroTycho has no EOG or ECG channel, and a blink or heartbeat does
   not project onto intracranial electrodes the way it projects onto
   the scalp. No component is labelled blink, eye-movement, or cardiac
   in this track, and no rule below needs a reference channel.
3. The classes that do transfer to ECoG are: muscle / high-frequency
   bursts, spike or discontinuity transients, slow drift, line noise,
   and single-channel (bad-electrode) noise. Those are the classes
   scored below. "Brain" is the keep class: smooth dipolar topography,
   1/f-like spectrum with a peak, continuous modulated time course.

## 1. Sources

1. MNE-Python 1.13.2, `mne.preprocessing.ICA`: `find_bads_eog`
   (correlation with EOG), `find_bads_ecg` (correlation / CTPS),
   `find_bads_muscle` (high-frequency power score, z-score threshold),
   `score_sources`. https://mne.tools/stable/generated/mne.preprocessing.ICA.html
2. MNE-Python 1.13.2 tutorial "Removing muscle ICA components":
   manual muscle criteria are (a) positive slope of the log-log power
   spectrum between 7 and 75 Hz, (b) peripheral focus or dipole /
   multi-pole foci, (c) single focal point (low spatial smoothness),
   and a time course that looks like EMG (fuzzy, spikes when motor
   units fire); the spectrum typically has a minimum near 10 Hz and a
   maximum near 25 Hz. `find_bads_muscle` automates the same idea and
   agrees with the manual pick on the tutorial data.
   https://mne.tools/1.13/auto_examples/preprocessing/muscle_ica.html
3. Pion-Tonachini, Kreutz-Delgado, Makeig (2019), "ICLabel: An
   automated electroencephalographic independent component classifier,
   dataset, and website", NeuroImage 198:181-197.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC6592775/
   Seven classes: Brain, Muscle, Eye, Heart, Line Noise, Channel
   Noise, Other. Features per component: scalp topography image,
   median power spectral density (PSD) 1-100 Hz, autocorrelation
   function, equivalent-current-dipole fits. Lesson used here: a
   component is identified from the CONVERGENCE of topography,
   spectrum, and time course, never from one view alone; the
   classifier is a second opinion and triage, not an oracle.
   Dataset paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC6595408/
4. Mognon, Jovicich, Bruzzone, Buiatti (2011), "ADJUST: An automatic
   EEG artifact detector based on the joint use of spatial and
   temporal features", Psychophysiology 48:229-240.
   https://pubmed.ncbi.nlm.nih.gov/20636297/
   Identifies artifact components by combining stereotyped
   artifact-specific spatial AND temporal features, optimized to
   capture blinks, eye movements, and generic discontinuities, with
   no reference channel. Lesson used here: a rule must pair a spatial
   feature with a temporal feature; one alone is not enough.
   Full text: https://r.unitn.it/filesresearch/images/common/mognon_et_al_psychophys_2011_adjust.pdf
5. Chaumon, Bishop, Busch (2015), "A practical guide to the selection
   of independent components of the electroencephalogram for artifact
   correction", J Neurosci Methods 250:47-63 (SASICA). SASICA scores
   each component on: autocorrelation (brain components are strongly
   autocorrelated; muscle is not; threshold r = auto, lag 20 ms),
   focal components (focal topography, z threshold, auto / 3.5),
   focal trial activity (z = 10), signal-to-noise ratio, correlation
   with EOG/EMG (r = 0.2), plus ADJUST and FASTER as sub-methods.
   Lesson used here: low autocorrelation + focal topography + extreme
   trial amplitude together mark an artifact; any one alone does not.
6. Nolan, Whelan, Reilly (2010), "FASTER: Fully Automated Statistical
   Thresholding for EEG artifact Rejection", J Neurosci Methods
   192:152-162. FASTER thresholds, per channel / epoch / component,
   the z-scores of: correlation with EOG, spatial kurtosis, power
   spectrum slope, and Hurst exponent, and rejects outliers beyond
   about 3 standard deviations. Lesson used here: kurtosis and
   spectrum slope are the two statistical workhorses, and thresholds
   are set from the distribution of the components themselves
   (z-scores), not from fixed universal cutoffs.
7. Delorme, Makeig, Sejnowski (2001), "Automatic artifact rejection
   for EEG data using high-order statistics and independent component
   analysis" (EEGLAB). Kurtosis detects peaky activity distributions
   characteristic of some artifacts; entropy detects unusual activity
   patterns. Lesson used here: kurtosis is the spike detector.
   https://cerco.cnrs.fr/pagesp/arno/abstracts/ICA2001delorme.pdf
8. General guidance used throughout (MNE docs, EEGLAB/ICLabel
   tutorials): if it is unclear whether a component is artifact,
   KEEP it. Over-rejection removes brain signal because ICA is not
   perfect source separation. Every component here is therefore
   removed only on converging evidence, and every removal carries
   its reason.

## 2. Features computed per component per scan

Script: `scripts/run_ica_bestpractice_phaseA.py` (per-session version,
retired Nov 27, 2026). Per-condition version: cut to the condition
segment first, then fit FastICA independently on that segment alone
(n_components=128, random_state=0, max_iter=500, tol=1e-4,
whiten='unit-variance', fitted on a random 100,000-point subsample,
seed 0, of the MNE-filtered condition segment: 1-120 Hz bandpass +
50-250 Hz notches, FIR, zero-phase, per-channel z-score; if the
segment is shorter than 100,000 points, use the full segment and
flag it; if a segment is too short for a stable 128-component fit,
record it as a missing cell with its duration and reason, and do
not silently pool conditions to fix it). Features are scored on
that condition's segment sources only.
Output: `outputs/ica_percondition/ica_percondition_features_<day>_<session>_<condition>.csv`
(128 rows, all features below plus 1-based ranks). The per-session
feature CSVs in `outputs/ica_bestpractice_features_*.csv` are
retired; do not reuse them.

1. hi/lo ratio: power above 100 Hz / power below 30 Hz (rfft over the
   full segment). The Varley "brief bursts of high-frequency noise"
   proxy, and the MNE `find_bads_muscle` idea in ratio form.
2. kurtosis: Fisher kurtosis of the source (Delorme spike detector;
   FASTER spatial kurtosis). Gaussian noise has kurtosis near 0;
   the median component here sits near 1-1.5.
3. max 1-s peak-to-peak amplitude (ptp), its median across 1-s
   windows, and burstiness = max / median 1-s ptp (SASICA focal
   trial activity in ratio form).
4. variance explained: ||mixing column||^2 share (sources are
   unit-variance, so this is the exact share of reconstructed
   variance).
5. spectral slope 7-75 Hz: slope of the log-log Welch PSD fit
   (MNE muscle rule: muscle has a positive / flat slope where brain
   falls; brain PSD falls steeply).
6. low-frequency share: power 1-4 Hz / power 1-120 Hz (drift).
   The 0 Hz bin is EXCLUDED: FastICA sources can carry a small
   segment-mean offset, and the DC bin then dominates the sum
   (the first version of this feature included it and returned
   shares above 1, which is impossible for a power share; fixed
   2026-11-26, column recomputed for all 20 scans).
7. HF share: power above 100 Hz / power 1-120 Hz; band 30-120 Hz
   share.
8. line-noise peak ratio: Welch PSD at 50 Hz / median PSD of
   neighbouring bins (notch residual check).
9. lag-1 autocorrelation (SASICA: brain is strongly autocorrelated,
   muscle / white noise is not).
10. focality: top-1 mixing-weight share, L1 and squared, and the
    count of channels above half the max weight (SASICA focal
    components; MNE single-focal-point rule; ICLabel channel noise
    is one hot channel and nothing around it).

## 3. Operational removal rules (numeric only — rules-only protocol per Reza Nov 27, 2026; no visual check)

Thresholds are set from the literature above and calibrated on
Reza's frozen picks BY FEATURES ONLY (never tau): his 11 frozen
components are the calibration set, and §5 lists what each of them
scores, so the thresholds are anchored to an expert eye, not to an
outcome. A rule fires on numbers alone: every component meeting a
rule's numeric thresholds is removed, with no visual check and no
figure. (Changed Nov 27, 2026: the visual-check clause is retired
per Reza's rules-only order. The Reza floor, the visual-spike
override, and any cross-condition rule are retired with it.)

1. R1 SPIKE / DISCONTINUITY (ADJUST generic discontinuity; SASICA
   focal trial activity; Delorme kurtosis): kurtosis >= 10 AND
   max 1-s peak-to-peak rank <= 12. Time course: isolated huge
   excursions (single spikes or a few spikes) on a quiet baseline.
   Topography: focal, often one hot channel or a small patch.
   Spectrum: broadband, no peak.
2. R2 HF-BURST / MUSCLE (MNE muscle; Varley's "brief bursts of
   high-frequency noise"): hi/lo ratio >= 0.03 AND hi/lo rank <= 4
   AND kurtosis >= 4 AND max 1-s peak-to-peak rank <= 8 AND
   variance explained >= 1%. Time course: dense bursts of fast
   activity. Spectrum: flat or rising high-frequency shelf, power
   held up to 120 Hz. Topography: broad or multi-pole, not a
   single hot channel.
3. R3 LARGE-BURST: max 1-s peak-to-peak rank <= 2 AND variance
   explained >= 2% AND kurtosis >= 4. A component that carries
   several percent of the total variance in a few huge bursts.
   Time course: one or a few enormous excursions. Spectrum:
   broadband with a high-frequency shelf.
4. R4 PURE HF-NOISE: DELETED as an addition rule (2026-11-26, after
   the Phase A features came back). It was written for Reza's
   0813KT component 74 (hi/lo rank 3, ratio 0.0336), but 74's other
   features are brain-like: spectral slope 7-75 Hz -1.28 (steeply
   falling, like brain) and lag-1 autocorrelation 0.98. Worse, the
   two components with HIGHER hi/lo ratios on that day, 127 (0.046,
   rank 1) and 66 (0.041, rank 2), were NOT picked by Reza, so
   hi/lo rank alone does not replicate his eye: he saw all three
   and picked only 74, on grounds no computed feature separates.
   No discriminating second feature was found, so no rule is
   written for this profile. Consequence: a pure high-hi/lo-ratio
   component is NEVER added by rule alone. Component 74 itself
   stays removed only as Reza floor, not by rule. (RETIRED Nov 27,
   2026 per Reza's rules-only order, coordinator correction: the
   floor is retired; under rules-only, 74 is removed only where a
   numeric rule flags it, R1 in 0813 anesthetized.) If a future
   feature separates 74 from 127/66, the rule can be re-proposed
   with that feature named.
   NOTE on autocorrelation: lag-1 autocorrelation at 1000 Hz is
   0.97-1.00 for nearly every component here, including spikes
   (a spike lasts several ms), so it does not discriminate at this
   sampling rate. SASICA's lag (20 ms) would be the discriminating
   version; it was not computed in this track. R5's ac1 >= 0.95
   condition is therefore nearly always true and R5 rests on the
   low-share rank plus the ac1 condition as written in item 5.
   (Changed Nov 27, 2026 per Reza's rules-only order, coordinator
   correction: the visual-check clause is retired; R5 fires on its
   numeric thresholds alone.)
5. R5 SLOW DRIFT: low-frequency share in the top 5 of the scan AND
   lag-1 autocorrelation >= 0.95 AND kurtosis < 20 AND max 1-s
   peak-to-peak rank <= 20. Time course: slow large swings.
   Spectrum: power concentrated below 4 Hz. (Changed Nov 27, 2026:
   the visual-confirmation clause is retired per Reza's rules-only
   order. R5 fires on its numeric thresholds alone. Brain
   components also carry low-frequency power, so R5 will remove
   some components that look brain-like on a figure; that is
   reported, not fixed by hand.)
6. R6 LINE NOISE: line-50 peak ratio >= 3 AND (hi/lo rank <= 12 OR
   band 30-120 Hz share in the top 12). Spectrum: a sharp spike at
   50 Hz (and harmonics) standing out of the notch residual. The
   50-250 Hz notches should leave nothing here; the rule is
   recorded so a residual is caught, and zero firings is the
   expected result.
7. R7 SINGLE-CHANNEL NOISE (ICLabel channel noise): top-1 squared
   mixing-weight share >= 0.50 AND (kurtosis >= 5 OR max 1-s
   peak-to-peak rank <= 8). Topography: one hot channel and nothing
   around it. Time course: that channel's noise alone.
8. VISUAL-SPIKE OVERRIDE (RETIRED Nov 27, 2026 — Reza rules-only
   order; never applied under the rules-only protocol. The text
   below is the historical record only.)
   (added 2026-11-26, after the first visual checks): a candidate component that NO rule above flags is still
   removed IF its 60-s figure shows discrete sharp spikes (one
   spike, a burst cluster, or a repeated spike train) with peak
   amplitude at least about 4x the baseline noise on an otherwise
   quiet baseline, AND at least one other panel supports artifact
   (focal or common-mode topography, or a broadband/flat spectrum).
   Screen: every candidate with max 1-s peak-to-peak rank <= 4 OR
   kurtosis rank <= 4 that no rule flagged gets this visual check;
   the check is the same 60-s shared-y figure, zoomed to the
   single-component PNG when the contact sheet is unclear. Reason:
   kurtosis over a ~900-s segment is insensitive to rare spikes. A
   single spike of amplitude A in T samples adds about A^4/T to the
   fourth moment, so one huge spike in 900,000 samples leaves
   kurtosis near 3 (example: 0813KT awake-closed comp 61, ptp 30.6
   rank 2, kurtosis 3.6, one spike of +15/-16 on the figure). The
   ptp-rank boundary in R1 (<= 12) is also arbitrary: components at
   ptp rank 13-21 with kurtosis >= 8.5 and visible spikes are
   near-misses (example: 0813KT awake-open comp 53, kurtosis 8.7
   rank 3, ptp rank 13; 0813KT awake-closed comp 72, kurtosis 12.5
   rank 2, ptp rank 21). The override is recorded per component
   with rule "VISUAL-SPIKE" and the screen that selected it (ptp
   rank or kurtosis rank). It never fires on numbers alone: the
   figure decides, and if the figure is ambiguous the component is
   KEPT (see section 4 tie-break). Vetoes under this screen are
   recorded with reasons (examples: 0813KT recovery-closed comp 30,
   one spike on a flat baseline but broad uniform topography and
   13.23% variance explained, only 1 of 3 panels reads artifact;
   0802PF recovery-closed comp 38, continuous low-amplitude
   spikiness with no discrete event, excursions under 3x baseline).
   NOTE on R5 flags that read as spikes: several R5-flagged
   components showed discrete spikes, not slow drift, on their
   figures (0730PF awake-open 116, 0730PF awake-closed 51, 0719KT
   awake-open 116, 0813KT recovery-open 51). They were removed as
   spike class, with R5 as the flagging rule and the spike visual as
   the reason. R5's low-share rank is a screen, not a diagnosis;
   the figure decides the class.

## 4. Visual check (RETIRED as a decision step Nov 27, 2026 — figures are documentation only)

RETIRED Nov 27, 2026 per Reza's rules-only order. No decision
reads a figure. The section below is the historical record of the
retired protocol.

1. Every rule-flagged component is checked on its 3-panel figure
   (60-s time course centred on the worst burst with the day's
   shared y-axis, 0-250 Hz log spectrum with the 100 Hz line,
   topography with top-3 channels labelled), per
   FILTERING_PROTOCOL.md figure-spec revision 2026-11-26.
2. Remove only on CONVERGENCE (ICLabel): at least two of the three
   panels must read as artifact (for example a spike time course
   plus a focal topography, or a flat high-frequency spectrum plus
   a fuzzy burst time course). A single extreme number with a
   brain-like figure does not remove a component.
3. If unclear, KEEP the component and record the veto with the
   reason. No component is removed on a single feature.
4. Candidate figures exist for the union of top 12 hi/lo, top 8
   kurtosis, top 8 peak-to-peak per scan. If a rule fires for a
   component outside that union, its figure is generated first and
   checked the same way before freezing.

## 5. Calibration: what Reza's frozen picks score (features, not tau)

RETIRED Nov 27, 2026: the floor is retired per Reza's rules-only
order. His lists no longer force any removal; the thresholds in §3
stay as calibrated (they were set from his picks' features), but a
component is removed only if a numeric rule fires on it. The text
below is the historical calibration record.

Reza's three lists are a FLOOR, not a ceiling (his correction
2026-11-26): his named components definitely stay removed, and the
rules above ADD further components that meet the criteria. His
components and the additions are labelled separately in each picks
JSON (`reza_picks` vs `agent_additions`, each with a per-component
reason), and the additions are reported explicitly in REPORT.md
section 12.

1. 20120730PF [1, 6, 56, 114]: all four are R1, and nothing else.
   Kurtosis 189.5 / 97.9 / 610.2 / 125.8 (ranks 2 / 4 / 1 / 3),
   ptp 54.5 / 47.5 / 89.6 / 47.8 (ranks 2 / 4 / 1 / 3), hi/lo
   ratio low (ranks 81 / 87 / 124 / 52). Pure spike class.
2. 20120813KT [61, 74, 124]: 124 is R1 (kurtosis 12.7 rank 1, ptp
   22.0 rank 4). 61 is R3 (ptp rank 1 at 33.8, variance explained
   4.33% rank 2, kurtosis 4.4 rank 5, hi/lo rank 10). 74 is caught
   by NO rule (hi/lo ratio 0.0336 rank 3, kurtosis 0.6, ptp rank
   83, variance explained 0.05%): continuous fuzzy noise, flat
   spectrum, diffuse topography; see §3.4 for why its rule was
   deleted. It stays removed only as Reza floor. Three different
   artifact classes in one pick, which is why no single rule
   covers an expert eye.
3. 20120719KT [3, 7, 26, 62]: all four are R1. Kurtosis 29.8 /
   601.7 / 14.5 / 374.9 (ranks 3 / 1 / 7 / 2), ptp 28.1 / 71.8 /
   26.3 / 39.8 (ranks 9 / 1 / 12 / 2). Component 26 is the
   slow-wave member of the class (smooth large swings in the
   60-s window); it still clears R1 on kurtosis and ptp.
4. The R1 thresholds (kurtosis >= 10, ptp rank <= 12) are set so
   that all eight of his spike picks clear them and the median
   component (kurtosis about 1-1.5, ptp about 11-13) is far below
   them. The R2 thresholds are set so that the component-101
   profile clears them on all three days where it was measured in
   the sensitivity run (hi/lo rank 1-2, ratio 0.043-0.056,
   kurtosis 6.3-11.3, ptp rank 3-5, variance explained 5.0-5.6%):
   that profile is the published "brief bursts of high-frequency
   noise" shape, and the rule is written from the shape, not from
   any exponent. Whether that profile's component is removed on a
   given scan is decided by the rule and the visual check, per
   scan, and reported per scan in section 12.

## 6. Blinding rule (explicit)

1. No tau, alpha, raster, or avalanche quantity is computed, looked
   up, or quoted for any candidate removal set before that scan's
   pick is frozen and recorded. The feature CSVs and figures
   contain no exponent.
2. The calibration in §5 uses Reza's picks and their FEATURES only.
   Section 11's sensitivity numbers are prior work about a
   different question (which automated sets move tau); they are
   not used to choose any component here, and no component here
   is chosen because of what it did to tau there.
3. If a pick is changed after any exponent for that pick has been
   seen, the change, the reason, and the earlier result are all
   recorded in REPORT.md, and the new result is reported alongside
   the old one. A changed pick never silently replaces the first
   pick (FILTERING_PROTOCOL.md §2.7).
4. A scan with no component meeting any rule records an empty
   list with the reason; removals are never forced. (Changed Nov
   27, 2026: floor reference removed per the rules-only order.)

## 7. Per-scan application (what the classifier does)

1. For each of the 20 scans (4 days x awake-open, awake-closed,
   anesthetized, recovery-open, recovery-closed), cut to the
   condition segment first, fit FastICA independently on that
   segment alone (per-condition protocol, Nov 27, 2026; the
   per-session fit is retired), score all 128 components, apply
   R1-R3, R5-R7 numerically only (R4 deleted, see section 3.4),
   with no visual check, no floor, no override, and no
   cross-condition rule, and write ONE list per scan in
   `outputs/ica_percondition/ica_percondition_picks_<day>_<condition>.json`
   with the rule that fired per component. (Changed Nov 27, 2026:
   per-condition fits per Reza, replacing the per-session fits.
   The old frozen files in `outputs/ica_visual_picks_<day>_<condition>.json`
   are the retired floor-plus-override sets, and the per-session
   rules-only sets in `outputs/ica_rules_only/` are superseded for
   the MR run by the per-condition sets; both are kept for the
   diff, never used as input.) All 20 scans are fitted, including
   20120802PF recovery-open (the empty-file note was a stale-cache
   slicing bug, corrected Nov 26; the segment exists, about 1000 s).
   The frozen file for a scan is written BEFORE any raster or fit
   for that scan.
2. The classifier applies numeric rules only; figures are
   documentation only and no decision reads them. Record per fit:
   the ICA parameters and seeds, each condition segment's duration
   and sample count, convergence, and any segment too short for a
   stable 128-component fit.
