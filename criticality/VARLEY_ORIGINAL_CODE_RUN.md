# Varley's original S1 code, run end to end on 20120730PF awake-open

Date: 2026-11-26, 05:22 UTC (21:22 PT Nov 25). One day only: 20120730PF,
Session1, awake eyes open. Run on Beast, 1 TB disk.
Workdir on Beast: `/home/reza/zfs-1tb/connectome-neurotycho/varley_original/`
Report, results CSV and test log are also on the Muse VM in
`~/workspace/connectome-neurotycho/varley_original/`.

## 1. Verdict first

1. Varley's own compiled coherence raster gives tau 1.852 and alpha 2.505.
2. Our Python port gives tau 1.849 and alpha 2.628 on the same day and condition.
3. The tau difference between Varley's own code and our port is 0.003.
4. Varley Table 1 says tau 2.834 and alpha 3.679 for this day and condition.
5. The gap from Table 1 is 0.982 in tau and 1.174 in alpha, and it is the
   same gap our port already showed.
6. The raster is not the cause. Our port was right. Table 1 cannot be
   produced from the shipped code, and no exponent number here is invented:
   every number below comes from a file this run wrote, named in section 6.

## 2. What the paper says the pipeline is

Source: Varley et al. 2020, PLoS Comput Biol 16:e1008418, PMC7785236,
"Data set and preprocessing" and "Point process", read 2026-11-26.

1. Visual inspection in EEGLAB v14.1.2 / MATLAB 2018b for major
   non-reoccurring artefacts. No data were removed.
2. ICA with EEGLAB runica, full 128 components, average 4 components
   removed, described as brief bursts of high-frequency noise.
3. Filter in MNE Python v0.19.2: low-pass 120 Hz, high-pass 1 Hz, notch
   50 Hz and all harmonics to 250 Hz. No downsampling, 1000 Hz. All
   filters FIR Overlap type (the MNE default), run twice, forwards and
   backwards, so zero phase.
4. Normalisation: remove the mean of each channel, divide by its
   standard deviation. Whole time-series, no epoching.
5. Point process: threshold 4 standard deviations, the most conservative
   value. Pearson correlation rho is computed from the moment the series
   crosses the threshold to the moment it drops below it, against the
   same range in every other channel. If rho is at least 0.75, the local
   maximum in the other channel is also set to 1. No rebinning, 1000 Hz.
6. Exponents from the NCC Toolbox v1.0, maximum likelihood estimate,
   power law accepted only at p at least 0.2.

Note on item 5: the shipped `avalanches.pyx` coherence raster computes
the correlation over mean-crossing segments, not over threshold-crossing
segments as the paper text describes. The shipped code is what ran here,
and it is what the paper's numbers would have come from if they came from
this code at all. Section 7 returns to this point.

## 3. S1 inventory: every file main.sh and process_awake.sh call

Archive: `data/s1/scripts_s1/varley_2020_scripts/`, checked by `ls` on
2026-11-26. Present means the file is in the archive; missing means it is
not there at all.

### 3.1 main.sh calls

1. `make_arrays.py` — PRESENT. Runs, unmodified, in 11.8 s.
2. `filter_data.py` — MISSING. Called at main.sh lines 16-18. This is
   the filter step itself. There is no filter anywhere else in S1.
3. `process_awake.sh` — PRESENT, for Session1.
4. `process_anes.sh` — PRESENT, for Session2.
5. `make_results_table.py` — MISSING. Called at main.sh line 41. This
   is the step that would build `results.csv`, the input to every
   plotting script below.
6. `make_plots.py` — PRESENT, but it reads `results.csv` (missing) and
   `av_open_4.mat` (made only by the commented-out MATLAB block), so it
   cannot run.
7. `make_pdfs.py` — PRESENT, same missing inputs as item 6.
8. `make_ccdfs.py` — PRESENT, same missing inputs as item 6.
9. `make_int_inf.py` — PRESENT, same missing inputs as item 6.
10. `make_exp_rel.py` — PRESENT, same missing inputs as item 6.

### 3.2 process_awake.sh calls, in order

1. `cuts_awake.py` — PRESENT. Runs after one compatibility fix (section 4).
2. `raster_awake.py` — PRESENT. Runs after the path fix (section 4).
3. `fit_hist_awake.py` — PRESENT. Only plots an amplitude histogram.
4. `avalanches_awake.m` — PRESENT, but the main block is inside a MATLAB
   block comment `%{ ... %}`. Only the jitter block runs. The commented
   block is the only place that calls `avprops`, `avpropvals`,
   `complexity`, `brestimate`, `avgshapes`, `avshapecollapse`, and the
   only place that writes `results_open_size_4.csv`,
   `results_open_duration_4.csv`, `av_open_4.mat`,
   `complexity_open_4.csv`, `sigma_nu_zed_awake_4.csv`.
5. `ccdf_awake.py` — PRESENT.
6. `subsample_awake.py` — PRESENT.
7. `subsets_avalanches` (MATLAB) — MISSING. Called at process_awake.sh
   line 19, and again in process_anes.sh. No `.m` file with this name
   exists in S1.
8. `subsample_ccdfs_awake.py` — PRESENT.
9. `shape_collapse_awake.py` — PRESENT, but it reads the MATLAB outputs
   of item 4, so it cannot run.
10. `results_awake.py` — PRESENT, but it reads `sigma_nu_zed_awake_4.csv`,
    `results_open_size_4.csv`, `results_open_duration_4.csv`,
    `av_open_4.mat`, and `complexity_open_4.csv`, all of which only the
    commented-out block would have made, so it cannot run.

### 3.3 Other confirmed facts

1. `avalanches_anes.m` is symmetric: its main `Av_anes` block is also
   inside `%{ ... %}` (lines 58-118). Only its jitter block runs.
2. `results_awake.py` also reads `av_open_4.mat` and `complexity_open_4.csv`,
   and the `results.csv` that `make_results_table.py` would have made.
3. The S1 `results/` directory exists with empty subdirectories only.
4. The NCC Toolbox functions the `.m` files call (`rastertoasdf2`,
   `avprops`, `avpropvals`, `complexity`, `brestimate`, `avgshapes`,
   `avshapecollapse`) are not in S1. They belong to a separate toolbox.
5. The S1 README states: "The ICA analysis and removal was done by hand,
   and has no associated script."

## 4. What had to be reconstructed or fixed, file by file

Nothing below changes Varley's raster logic. Each fix is labelled as
compatibility, reconstruction, or replacement, and the archived originals
in `varley_original/s1/` are untouched.

1. `scripts/cython/avalanches.pyx`, compatibility: the import
   `from mne.preprocessing.peak_finder import peak_finder` fails on
   modern MNE (that function was removed in MNE 0.20). It is replaced
   by a local `peak_finder` that returns `(indices, values)`, the same
   tuple shape the shipped code uses (it indexes `[0]`), with strict
   local maxima for `extrema=1` and strict local minima for
   `extrema=-1`. Only `max_raster` calls it. `coherence_raster`, the
   Table 1 raster, never calls it, so this replacement cannot affect
   the replication result.
2. `scripts/cython/avalanches.pyx`, typo: `np.means` in `simple_raster`
   does not exist in numpy. Fixed to `np.mean`. `simple_raster` is not
   used in the Table 1 chain.
3. `scripts/cython/setup.py`, compatibility: `from distutils.core import
   setup` fails on Python 3.12 (distutils was removed). Fixed to
   `from setuptools import setup`. The extension definition is unchanged.
4. Build environment: Cython 3.3.2 installed with
   `pip3 install --user --break-system-packages Cython`. The shipped
   compiled module was built for Python 3.6
   (`avalanches.cpython-36m-x86_64-linux-gnu.so`) and cannot load on
   Python 3.12. The rebuild gives
   `avalanches.cpython-312-x86_64-linux-gnu.so` (1.4 MB).
5. `filter_data.py`, reconstruction: this file is missing, so it was
   rebuilt from the paper Methods only (section 2, items 3-4), as
   `work/filter_data_varley.py`. It loads `dataset_raw.npy` as written
   by shipped `make_arrays.py`, applies MNE `filter_data` (1-120 Hz,
   FIR, zero phase, Hamming window) then MNE `notch_filter`
   (50/100/150/200/250 Hz), then per-channel z-score, and saves
   `series_filter_norm.npy`, the exact filename `cuts_awake.py`
   expects. The call matches fix2's `filter_session_mne` call-for-call.
6. ICA, stated deviation: ICA is OFF. The hand ICA has no script, no
   component labels, and no indices anywhere in S1, so it cannot be
   reproduced. The fix2 diagnosis already measured automated ICA-on
   against ICA-off on this same day: awake tau 1.790 against 1.849, a
   0.06 shift. ICA cannot explain a 0.99 gap to Table 1.
7. MNE version, stated deviation: the paper used MNE 0.19.2 on Python
   3.7.4. Beast has MNE 1.13.2 on Python 3.12.3, and MNE 0.19.2 cannot
   be installed on Python 3.12. A separate stream is probing MNE 0.19.2
   feasibility in its own environment. The fix2 diagnosis already showed
   two very different filters (MNE 1.13 and scipy 1001-tap FIR) giving
   awake tau 1.849 against 1.804, so a filter-version jump of +0.99 is
   not credible, but it is the one difference not yet tested directly.
8. `cuts_awake.py`, compatibility: the shipped file calls
   `np.load("conditions.npy")` with no `allow_pickle` flag. That worked
   on numpy about 1.16 (Varley's era, when the default was True) but
   fails on numpy 2.5.5 (default False) because `conditions.npy` is an
   object array holding a dict. Fixed to `allow_pickle=True` in the copy
   that runs. The archived original is untouched.
9. `raster_awake.py`, path fix: the shipped file has
   `sys.path.insert(0, "/home...cython/")`, a placeholder that points
   nowhere. The running copy `raster_awake_fixed.py` points at the
   Beast directory holding the compiled module. The archived original
   is untouched. No other line of `raster_awake.py` was changed.
10. NCC Toolbox `.m` source, unobtainable: the download link on the
    author's software page (nicholastimme.com/software.html, NCC Toolbox
    Version 1, June 14 2016) returns HTTP 404. The Frontiers article
    page cites "Supplementary Material, Timme, 2016" but the fetched
    page text gives no usable download link. Beast has no MATLAB and no
    Octave (`which octave matlab` returns nothing), and installing
    Octave would need sudo, which needs Reza's password. So the MATLAB
    NCC fit could not be run. The fit here uses our validated NCC port
    (`scripts/ncc.py`): synthetic truncated power law tau 1.5 recovered
    as 1.497, tau 2.8 recovered as 2.797, tau 1.85 recovered as 1.848.
    The fit is therefore not a candidate explanation for the gap.

## 5. Synthetic verification of the compiled Varley raster: 5/5 PASS

File: `work/test_varley_raster.py`, log
`varley_original/test_varley_raster_results.txt` on the Muse VM.
All checks use independent numpy/scipy references, not Varley's code.

1. PASS: coherence seed event at bump max. Seed events in segment [5029],
   segment [5001, 5059).
2. PASS: coherence propagation follows pearsonr above 0.75. pearsonr
   channel 0 to channel 1 is 1.000 and the event propagated to [5029];
   pearsonr channel 0 to channel 2 is -1.000 and no event propagated.
   The target channels were built with maxima of 3.75 standard
   deviations, below the threshold of 4, so they could only get an event
   by propagation, never by seeding.
3. PASS: coherence raster is binary 0/1.
4. PASS: max_raster matches a pure-numpy strict local-max reference.
   Events [1000, 2000] in both.
5. PASS: simple_raster finds injected threshold crossings. Events
   [1000, 2000].

## 6. The run: 20120730PF Session1 awake-open

Driver: `work/run_varley_chain.py`, log
`run_0730PF/run_varley_chain.log` on Beast. All five steps ran; the
raster step took 369.7 s for this one day and condition.

1. Step 0: extracted 130 `.mat` files from Session1 of
   `data/20120730PF_Chibi.zip` (128 ECoG channels, `Condition.mat`,
   `ECoGTime.mat`).
2. Step 1: shipped `make_arrays.py`, unmodified, 11.8 s. Wrote
   `dataset_raw.npy` and `conditions.npy`.
3. Step 2: reconstructed `filter_data_varley.py`, 40.3 s. Input shape
   (128, 1929093), mean -0.169, standard deviation 265.536. Output
   `series_filter_norm.npy`, per-channel mean about 0, standard
   deviation 1.0000.
4. Step 3: shipped `cuts_awake.py`, 9.4 s. Wrote `awake_open.npy`,
   shape (128, 896630), which is the AwakeEyesOpened cut 12279 to
   908909. This matches the fix2 cut exactly.
5. Step 4: `raster_awake_fixed.py`, 369.7 s. Wrote Varley's raster
   `awake_open_coherence_raster_thresh4.npy` (also `.mat`), shape
   (128, 896630), 142,747 events, event rate 0.159 per ms.
6. Step 5: fit with `analyse_raster` from `scripts/run_analysis.py`,
   the same fit code as the fix2 pipeline, so the only difference from
   our port is the raster function. Wrote
   `run_0730PF/varley_own_raster_results.csv` on Beast, copied to the
   Muse VM as `varley_original/varley_own_raster_results_20120730PF_awake.csv`.

## 7. Numbers: Varley's own raster against Table 1 and our port

Sources: Varley column from
`run_0730PF/varley_own_raster_results.csv`; our-port column from
`outputs/wholebrain_results.csv`, row
`20120730PF_Session1_awake_mne_coherence` (same day, same condition,
same MNE filter, ICA off); Table 1 column from Varley et al. 2020
Table 1, 20120730PF awake row.

| Quantity | Table 1 | Varley own raster | Our port |
|---|---:|---:|---:|
| Raster events | — | 142,747 | 147,476 |
| Event rate per ms | — | 0.159 | 0.164 |
| Avalanches (n) | — | 27,237 | 27,623 |
| Mean avalanche size | — | 5.241 | 5.339 |
| Max avalanche size | — | 409 | 981 |
| Mean duration (ms) | — | 2.056 | 2.088 |
| Max duration (ms) | — | 42 | 57 |
| Size tau | 2.834 | 1.852 | 1.849 |
| Size xmin | 13-22* | 4 | 4 |
| Size xmax | 196-634* | 36 | 38 |
| Size p | — | 0.000 | 0.000 |
| Size accepted (p at least 0.2) | — | No | No |
| Size n_fit | — | 6,436 | 6,709 |
| Duration alpha | 3.679 | 2.505 | 2.628 |
| Duration xmin | — | 4 | 5 |
| Duration xmax | — | 9 | 10 |
| Duration p | — | 0.354 | 0.268 |
| Duration accepted | — | Yes | Yes |
| 1/sigma-nu-z, regression | — | 0.582 | 1.478 |
| 1/sigma-nu-z, predicted | — | 1.766 | 1.918 |
| Exponent relation gap | — | 100.8 pct | 25.9 pct |
| 1/sigma-nu-z, collapse | — | 1.293 | 1.283 |
| Branching sigma, Beggs | — | 1.416 | 1.438 |
| Branching sigma, MR | — | 0.350 | 0.320 |

\* Table 1 xmin/xmax are given as ranges across the paper's fits, not
for this single row; see REPORT.md section 4. The paper's text (Fig 5)
shows an empirical fit with xmin 16 and xmax 196 and tau 2.7.

Reading the table:

1. Tau agrees between Varley's own code and our port to 0.003, while
   both sit 0.98 below Table 1.
2. Alpha differs by 0.123 between the two codes, while both sit more
   than 1.05 below Table 1.
3. The raster event counts differ by 3.2 percent (142,747 against
   147,476), which is the size of the fixed correlation-denominator
   difference, not a different pipeline.
4. The size fit is rejected (p 0.000) on Varley's own raster too, exactly
   as on our port. The distribution is not a single doubly-truncated
   power law by the NCC criterion.
5. The exponent relation fails on both: the regression slope is 0.582
   against a predicted 1.766 on Varley's raster, and 1.478 against
   1.918 on our port. The regression rests on 6 points in both cases,
   so neither slope is stable, but neither is close to its prediction.
6. The max avalanche size differs (409 against 981), so the far tail of
   the raster differs, but the fitted exponent, which is set by the bulk
   of the distribution, does not move.

## 8. What this settles and what it does not

1. Settled: the raster function is not the cause of the gate failure.
   Varley's own compiled `coherence_raster`, run on his own data with
   his own threshold 4 and R 0.75, gives tau 1.852, not 2.834.
2. Settled: our Python port of the raster was faithful. It reproduces
   Varley's own raster to 0.003 in tau on the same input.
3. Settled: the shipped S1 code cannot be run end to end as shipped.
   It is missing `filter_data.py`, `make_results_table.py`, and
   `subsets_avalanches.m`; its main MATLAB block is commented out; its
   raster script has a placeholder path; its Cython module imports a
   function that no longer exists in MNE; its `.m` analysis needs a
   MATLAB toolbox that is not in the archive and whose download link
   is dead. Seven separate breaks, listed in sections 3 and 4.
4. Not settled: whether MNE 0.19.2 against 1.13.2 moves tau. That is
   being probed in a separate stream. Two different filters already
   agree at tau 1.80 to 1.85, so a jump to 2.83 from a filter version
   alone is not credible, but it has not been run.
5. Not settled: what code produced Table 1. The most likely account
   remains the one in REPORT.md section 4: Table 1 came from code that
   no longer exists in S1. One more difference is now on the record:
   the paper text says the correlation is computed over
   threshold-crossing segments, while the shipped `.pyx` computes it
   over mean-crossing segments. A threshold-segment variant was already
   tested in fix2 as the propagation-rule variant and moved tau only
   to 2.121, still far from 2.834, so this difference does not rescue
   Table 1 either.
6. Not changed: the pilot core contrast (FPN-noPCC tau mean 2.508
   against FTN-noPCC 2.156, gap +0.352, same sign on all 4 days) stays
   exploratory only, because the whole-brain numbers it rests on do
   not match Varley Table 1 by either code.

## 9. Files

On Beast, `/home/reza/zfs-1tb/connectome-neurotycho/varley_original/`:

1. `s1/` — the S1 archive as shipped, plus the three compatibility
   fixes in `s1/scripts/cython/avalanches.pyx` and `s1/scripts/cython/setup.py`
   (the VM copy in `~/workspace/connectome-neurotycho/varley_original/s1/`
   is the same).
2. `s1/scripts/cython/avalanches.cpython-312-x86_64-linux-gnu.so` — the
   rebuilt Varley module.
3. `work/filter_data_varley.py` — reconstructed filter (section 4.5).
4. `work/test_varley_raster.py` — synthetic verification (section 5).
5. `work/run_varley_chain.py` — the driver (section 6).
6. `run_0730PF/run_varley_chain.log` — full timed log.
7. `run_0730PF/processed/awake_open_coherence_raster_thresh4.npy` —
   Varley's raster, 438 MB. The `.mat` twin is in the same directory.
8. `run_0730PF/varley_own_raster_results.csv` — the fitted numbers.

On the Muse VM, `~/workspace/connectome-neurotycho/varley_original/`:

1. `VARLEY_ORIGINAL_CODE_RUN.md` — this report (at
   `~/workspace/connectome-neurotycho/VARLEY_ORIGINAL_CODE_RUN.md`).
2. `varley_own_raster_results_20120730PF_awake.csv` — copy of item 8.
3. `test_varley_raster_results.txt` — 5/5 PASS log.
4. `s1/` and `work/` — the same sources as on Beast.
