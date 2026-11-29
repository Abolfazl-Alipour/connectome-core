# Per-condition ICA fits + rules-only removal sets

Reza direct order Nov 27, 2026 (WhatsApp): cut the time series to each condition FIRST, then run ICA independently within each condition and clean up independently within each condition. 20 separate ICA fits (4 days x 5 conditions). This SUPERSEDES the per-session ICA (one fit per session, shared mixing vector) and the rules-only recompute on it (outputs/ica_rules_only/, 164 -> 137) for the MR run. Component identities no longer match across conditions at all; the 74/101 cross-condition questions dissolve into per-condition rule decisions.

## Method

- Filter: MNE filter_data 1-120 Hz + 50-250 Hz notches (FIR, zero-phase) + per-channel z-score, applied to the full session exactly as in Phase A and the MR worker, then the condition segment is cut. Filtering a cut segment directly would put FIR edge transients at both cut boundaries. The CUT this order changes is the ICA fit: it sees only the condition segment, never the rest of the session.
- ICA fit per condition: FastICA(n_components=128, random_state=0, max_iter=500, tol=1e-4, whiten='unit-variance') on a random 100,000-point subsample (seed 0) of the segment alone. Segments shorter than 100,000 points use the full segment (flagged); segments shorter than 16,384 points (128x128, the number of free parameters in the unmixing matrix) are NOT fitted and are recorded as missing cells.
- Features: identical code to scripts/run_ica_bestpractice_phaseA.py (score_features, same columns and ranks).
- Rules: identical numeric rules to scripts/recompute_ica_rules_only.py (R1, R2, R3, R5 numeric only, R6, R7; R4 deleted; no floor, no override, no cross-condition rule, no hand forcing, no tuning).
- Fitted ICA objects saved (mixing_, components_, mean_) under outputs/ica_percondition/ica_fits/ so the MR worker reuses them WITHOUT refitting. Reuse identity, verified numerically per scan: S = (Z - mean_) @ components_.T; Z_clean = S_clean @ mixing_.T + mean_.
- No tau, no alpha, no MR, no exponent was computed for these sets.

## Verification

- Feature CSVs: 20 (expected 20). Picks JSONs: 20 (expected 20). Fit npz files: 20 (expected 20). Pickle fallbacks: 0 (expected 0).
- Feature CSV row counts: all 128 rows
- Scans fitted: 20 of 20.
- Algebra identity (direct vs sklearn transform, roundtrip): all pass
- FastICA convergence: all converged
- Total removed (per-condition rules-only): 122 (per-session rules-only was 137).

## Per-scan table

| scan | segment s | points | subsample | full-seg | converged | n_iter | removed | algebra_ok |
|---|---|---|---|---|---|---|---|---|
| 20120730PF awake_open | 896.6 | 896630 | 100000 | no | yes | 198 | 10 | yes |
| 20120730PF awake_closed | 920.3 | 920320 | 100000 | no | yes | 183 | 5 | yes |
| 20120730PF anesthetized | 544.5 | 544545 | 100000 | no | yes | 272 | 8 | yes |
| 20120730PF recovery_closed | 1201.2 | 1201201 | 100000 | no | yes | 226 | 8 | yes |
| 20120730PF recovery_open | 1239.3 | 1239306 | 100000 | no | yes | 168 | 4 | yes |
| 20120802PF awake_open | 929.8 | 929796 | 100000 | no | yes | 234 | 9 | yes |
| 20120802PF awake_closed | 905.4 | 905405 | 100000 | no | yes | 253 | 13 | yes |
| 20120802PF anesthetized | 650.6 | 650650 | 100000 | no | yes | 222 | 3 | yes |
| 20120802PF recovery_closed | 900.9 | 900901 | 100000 | no | yes | 185 | 3 | yes |
| 20120802PF recovery_open | 1000.9 | 1000901 | 100000 | no | yes | 180 | 4 | yes |
| 20120719KT awake_open | 888.1 | 888122 | 100000 | no | yes | 170 | 12 | yes |
| 20120719KT awake_closed | 895.7 | 895663 | 100000 | no | yes | 126 | 6 | yes |
| 20120719KT anesthetized | 585.5 | 585519 | 100000 | no | yes | 125 | 6 | yes |
| 20120719KT recovery_closed | 600.6 | 600601 | 100000 | no | yes | 150 | 4 | yes |
| 20120719KT recovery_open | 610.5 | 610544 | 100000 | no | yes | 178 | 3 | yes |
| 20120813KT awake_open | 682.0 | 682015 | 100000 | no | yes | 187 | 5 | yes |
| 20120813KT awake_closed | 698.9 | 698932 | 100000 | no | yes | 163 | 4 | yes |
| 20120813KT anesthetized | 574.0 | 574007 | 100000 | no | yes | 143 | 5 | yes |
| 20120813KT recovery_closed | 600.6 | 600600 | 100000 | no | yes | 134 | 5 | yes |
| 20120813KT recovery_open | 898.2 | 898198 | 100000 | no | yes | 200 | 5 | yes |

## Removal sets

- 20120730PF awake_open (10): [8, 9, 13, 27, 32, 61, 106, 108, 111, 122] — comp 8: R1; comp 9: R1,R7; comp 13: R1; comp 27: R1; comp 32: R1; comp 61: R1,R2; comp 106: R1; comp 108: R1,R7; comp 111: R1,R7; comp 122: R1,R7
- 20120730PF awake_closed (5): [2, 19, 41, 53, 119] — comp 2: R1,R7; comp 19: R1; comp 41: R1; comp 53: R1; comp 119: R1,R7
- 20120730PF anesthetized (8): [1, 3, 9, 11, 17, 32, 81, 93] — comp 1: R1,R7; comp 3: R1; comp 9: R1; comp 11: R7; comp 17: R1; comp 32: R1; comp 81: R1; comp 93: R1,R7
- 20120730PF recovery_closed (8): [2, 4, 10, 77, 83, 95, 106, 124] — comp 2: R7; comp 4: R1; comp 10: R7; comp 77: R1; comp 83: R1,R7; comp 95: R1; comp 106: R1; comp 124: R7
- 20120730PF recovery_open (4): [36, 60, 76, 106] — comp 36: R1; comp 60: R1; comp 76: R1,R7; comp 106: R1,R2,R3
- 20120802PF awake_open (9): [36, 38, 56, 57, 62, 66, 92, 101, 124] — comp 36: R1; comp 38: R1,R5,R7; comp 56: R1; comp 57: R1; comp 62: R7; comp 66: R7; comp 92: R1,R7; comp 101: R2; comp 124: R7
- 20120802PF awake_closed (13): [26, 27, 37, 43, 45, 58, 59, 60, 78, 79, 91, 94, 124] — comp 26: R1; comp 27: R7; comp 37: R1,R2; comp 43: R1,R7; comp 45: R5; comp 58: R1; comp 59: R7; comp 60: R7; comp 78: R1,R3,R7; comp 79: R1; comp 91: R7; comp 94: R7; comp 124: R1
- 20120802PF anesthetized (3): [48, 88, 121] — comp 48: R7; comp 88: R5; comp 121: R7
- 20120802PF recovery_closed (3): [42, 59, 111] — comp 42: R1,R7; comp 59: R1,R3; comp 111: R7
- 20120802PF recovery_open (4): [7, 15, 16, 26] — comp 7: R1,R7; comp 15: R1; comp 16: R1,R7; comp 26: R7
- 20120719KT awake_open (12): [9, 24, 32, 36, 37, 40, 52, 54, 61, 77, 93, 127] — comp 9: R1,R5; comp 24: R1,R7; comp 32: R1,R7; comp 36: R2; comp 37: R7; comp 40: R1; comp 52: R1; comp 54: R1,R7; comp 61: R1; comp 77: R7; comp 93: R1; comp 127: R5,R7
- 20120719KT awake_closed (6): [12, 18, 21, 41, 110, 117] — comp 12: R1,R7; comp 18: R1,R5,R7; comp 21: R7; comp 41: R1; comp 110: R1,R7; comp 117: R5,R7
- 20120719KT anesthetized (6): [31, 40, 52, 53, 66, 94] — comp 31: R1; comp 40: R1; comp 52: R1; comp 53: R1; comp 66: R7; comp 94: R7
- 20120719KT recovery_closed (4): [16, 19, 87, 107] — comp 16: R1,R3; comp 19: R1,R7; comp 87: R5; comp 107: R1
- 20120719KT recovery_open (3): [11, 64, 84] — comp 11: R1; comp 64: R1; comp 84: R5
- 20120813KT awake_open (5): [30, 38, 75, 101, 117] — comp 30: R7; comp 38: R7; comp 75: R1,R7; comp 101: R3; comp 117: R5
- 20120813KT awake_closed (4): [21, 29, 34, 61] — comp 21: R1; comp 29: R7; comp 34: R1; comp 61: R3
- 20120813KT anesthetized (5): [26, 32, 75, 82, 108] — comp 26: R1; comp 32: R1; comp 75: R1; comp 82: R1; comp 108: R1
- 20120813KT recovery_closed (5): [47, 61, 69, 76, 86] — comp 47: R1,R7; comp 61: R1,R3; comp 69: R1; comp 76: R1; comp 86: R1
- 20120813KT recovery_open (5): [41, 51, 69, 102, 124] — comp 41: R7; comp 51: R1,R5; comp 69: R7; comp 102: R1; comp 124: R1,R7

## Comparison vs superseded per-session rules-only counts

| scan | per-session rules-only | per-condition | delta |
|---|---|---|---|
| 20120730PF awake_open | 9 | 10 | +1 |
| 20120730PF awake_closed | 6 | 5 | -1 |
| 20120730PF anesthetized | 9 | 8 | -1 |
| 20120730PF recovery_closed | 6 | 8 | +2 |
| 20120730PF recovery_open | 5 | 4 | -1 |
| 20120802PF awake_open | 10 | 9 | -1 |
| 20120802PF awake_closed | 13 | 13 | +0 |
| 20120802PF anesthetized | 6 | 3 | -3 |
| 20120802PF recovery_closed | 6 | 3 | -3 |
| 20120802PF recovery_open | 5 | 4 | -1 |
| 20120719KT awake_open | 11 | 12 | +1 |
| 20120719KT awake_closed | 6 | 6 | +0 |
| 20120719KT anesthetized | 9 | 6 | -3 |
| 20120719KT recovery_closed | 4 | 4 | +0 |
| 20120719KT recovery_open | 4 | 3 | -1 |
| 20120813KT awake_open | 5 | 5 | +0 |
| 20120813KT awake_closed | 4 | 4 | +0 |
| 20120813KT anesthetized | 12 | 5 | -7 |
| 20120813KT recovery_closed | 2 | 5 | +3 |
| 20120813KT recovery_open | 5 | 5 | +0 |

Total: per-session rules-only 137 -> per-condition 122 (delta -15).

Note: component identities differ between the two fits, so per-scan count deltas are counts only — a component number in the per-condition fit is NOT the same source as the same number in the per-session fit. Do not compare component numbers across the two fits.

## Short-segment flags

None. All 20 segments are longer than 100,000 points and were fitted on a 100,000-point subsample (seed 0).

## For the MR worker (reuse without refitting)

Per scan, load outputs/ica_percondition/ica_fits/ica_<day>_<sess>_<cond>.npz (mixing_, components_, mean_) and the removal set from outputs/ica_percondition/ica_percondition_picks_<day>_<cond>.json (components_removed). Do NOT refit ICA. Do NOT use the per-session fits (ncc_matlab_runs/ica_bestpractice/) or the per-session rules-only sets (outputs/ica_rules_only/). Reconstruction, verified per scan (max abs diff 0.0 on the transform, ~1e-14 on the roundtrip):

    S = (Z - mean_[:, None]).T @ components_.T   # (T, 128)
    S_clean = S copy with removed rows zeroed
    Z_clean = (S_clean @ mixing_.T + mean_[None, :]).T

then build the raster from Z_clean with the new per-pulse coherence_raster (threshold 4 SD, R 0.75), exactly as in scripts/run_mr_cleaned_monkey.py. The 24 retired old-pick MR cells stay retired and are never reused.

## Files

- Feature CSVs: outputs/ica_percondition/ica_percondition_features_<day>_<session>_<condition>.csv (128 rows, same columns as Phase A).
- Picks JSONs: outputs/ica_percondition/ica_percondition_picks_<day>_<condition>.json (components_removed + per_component_rules + fit provenance).
- Fitted ICA objects: outputs/ica_percondition/ica_fits/ica_<day>_<session>_<condition>.npz (mixing_, components_, mean_, n_iter, converged, subsample_n, seed).
- Per-day summaries: outputs/ica_percondition/summary_<day>.json.
- Runner: scripts/run_ica_percondition.py.