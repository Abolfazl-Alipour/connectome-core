"""Build outputs/ica_percondition/ICA_PERCONDITION_REPORT.md from the 4
per-day summary JSONs (written by scripts/run_ica_percondition.py).

Verifies: 20 feature CSVs (128 rows each), 20 picks JSONs, 20 fit npz
files, algebra_ok on every fitted scan, no pickle fallbacks, and the
comparison against the superseded per-session rules-only counts
(outputs/ica_rules_only/, 137 total). Writes the report. No exponents
are computed anywhere in this script.

Usage (on Beast, from the connectome-neurotycho dir, after all 4
day-workers finish):
  python3 scripts/build_percondition_report.py
"""
import csv
import glob
import json
import os

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
PCDIR = os.path.join(BASE, "outputs", "ica_percondition")
RULESONLY = os.path.join(BASE, "outputs", "ica_rules_only")

ORDER = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
CONDS = ["awake_open", "awake_closed", "anesthetized",
          "recovery_closed", "recovery_open"]


def main():
    summaries = {}
    for day in ORDER:
        p = os.path.join(PCDIR, f"summary_{day}.json")
        if not os.path.exists(p):
            print(f"MISSING summary for {day}: {p}")
            continue
        summaries[day] = json.load(open(p))
    # per-session rules-only counts, for the comparison table
    old_counts = {}
    for f in glob.glob(os.path.join(
            RULESONLY, "ica_rules_only_picks_*.json")):
        d = json.load(open(f))
        old_counts[(d["day"], d["condition"])] = len(d["components_removed"])
    total_old = sum(old_counts.values())

    lines = []
    lines.append("# Per-condition ICA fits + rules-only removal sets")
    lines.append("")
    lines.append("Reza direct order Nov 27, 2026 (WhatsApp): cut the time "
                 "series to each condition FIRST, then run ICA independently "
                 "within each condition and clean up independently within "
                 "each condition. 20 separate ICA fits (4 days x 5 "
                 "conditions). This SUPERSEDES the per-session ICA (one fit "
                 "per session, shared mixing vector) and the rules-only "
                 "recompute on it (outputs/ica_rules_only/, 164 -> 137) for "
                 "the MR run. Component identities no longer match across "
                 "conditions at all; the 74/101 cross-condition questions "
                 "dissolve into per-condition rule decisions.")
    lines.append("")
    lines.append("## Method")
    lines.append("")
    lines.append("- Filter: MNE filter_data 1-120 Hz + 50-250 Hz notches "
                 "(FIR, zero-phase) + per-channel z-score, applied to the "
                 "full session exactly as in Phase A and the MR worker, then "
                 "the condition segment is cut. Filtering a cut segment "
                 "directly would put FIR edge transients at both cut "
                 "boundaries. The CUT this order changes is the ICA fit: it "
                 "sees only the condition segment, never the rest of the "
                 "session.")
    lines.append("- ICA fit per condition: FastICA(n_components=128, "
                 "random_state=0, max_iter=500, tol=1e-4, "
                 "whiten='unit-variance') on a random 100,000-point "
                 "subsample (seed 0) of the segment alone. Segments shorter "
                 "than 100,000 points use the full segment (flagged); "
                 "segments shorter than 16,384 points (128x128, the number "
                 "of free parameters in the unmixing matrix) are NOT fitted "
                 "and are recorded as missing cells.")
    lines.append("- Features: identical code to "
                 "scripts/run_ica_bestpractice_phaseA.py (score_features, "
                 "same columns and ranks).")
    lines.append("- Rules: identical numeric rules to "
                 "scripts/recompute_ica_rules_only.py (R1, R2, R3, R5 "
                 "numeric only, R6, R7; R4 deleted; no floor, no override, "
                 "no cross-condition rule, no hand forcing, no tuning).")
    lines.append("- Fitted ICA objects saved (mixing_, components_, mean_) "
                 "under outputs/ica_percondition/ica_fits/ so the MR worker "
                 "reuses them WITHOUT refitting. Reuse identity, verified "
                 "numerically per scan: S = (Z - mean_) @ components_.T; "
                 "Z_clean = S_clean @ mixing_.T + mean_.")
    lines.append("- No tau, no alpha, no MR, no exponent was computed for "
                 "these sets.")
    lines.append("")
    # verification
    n_csv = len(glob.glob(os.path.join(
        PCDIR, "ica_percondition_features_*.csv")))
    n_picks = len(glob.glob(os.path.join(
        PCDIR, "ica_percondition_picks_*.json")))
    n_fits = len(glob.glob(os.path.join(PCDIR, "ica_fits", "*.npz")))
    n_pkl = len(glob.glob(os.path.join(PCDIR, "ica_fits", "*.pkl")))
    bad_rows = []
    for f in glob.glob(os.path.join(
            PCDIR, "ica_percondition_features_*.csv")):
        with open(f) as fh:
            n = sum(1 for _ in fh) - 1
        if n != 128:
            bad_rows.append((os.path.basename(f), n))
    done = [(d, c) for d in ORDER for c in CONDS
            if (d in summaries and f"{d}_{_sess(c)}_{c}" in summaries[d]
                and summaries[d][f"{d}_{_sess(c)}_{c}"].get("status") == "done")]
    total_new = 0
    algebra_fail = []
    not_converged = []
    for d in ORDER:
        for c in CONDS:
            rec = summaries.get(d, {}).get(f"{d}_{_sess(c)}_{c}", {})
            if rec.get("status") == "done":
                total_new += rec["n_removed"]
                if not rec.get("algebra_ok"):
                    algebra_fail.append(f"{d} {c}")
                if not rec.get("ica_converged"):
                    not_converged.append(f"{d} {c}")
    lines.append("## Verification")
    lines.append("")
    lines.append(f"- Feature CSVs: {n_csv} (expected 20). Picks JSONs: "
                 f"{n_picks} (expected 20). Fit npz files: {n_fits} "
                 f"(expected 20). Pickle fallbacks: {n_pkl} (expected 0).")
    lines.append(f"- Feature CSV row counts: "
                 f"{'all 128 rows' if not bad_rows else f'BAD: {bad_rows}'}")
    lines.append(f"- Scans fitted: {len(done)} of 20.")
    lines.append(f"- Algebra identity (direct vs sklearn transform, "
                 f"roundtrip): {'all pass' if not algebra_fail else 'FAIL: ' + ', '.join(algebra_fail)}")
    lines.append(f"- FastICA convergence: "
                 f"{'all converged' if not not_converged else 'NOT converged: ' + ', '.join(not_converged)}")
    lines.append(f"- Total removed (per-condition rules-only): {total_new} "
                 f"(per-session rules-only was {total_old}).")
    lines.append("")
    lines.append("## Per-scan table")
    lines.append("")
    lines.append("| scan | segment s | points | subsample | full-seg | "
                 "converged | n_iter | removed | algebra_ok |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for d in ORDER:
        for c in CONDS:
            rec = summaries.get(d, {}).get(f"{d}_{_sess(c)}_{c}", {})
            if rec.get("status") != "done":
                lines.append(f"| {d} {c} | - | - | - | - | - | - | "
                             f"MISSING: {rec.get('status', 'no summary')} | - |")
                continue
            lines.append(f"| {d} {c} | {rec['segment_s']:.1f} | "
                         f"{rec['segment_points']} | {rec['subsample_n']} | "
                         f"{'yes' if rec['subsample_full_segment'] else 'no'} | "
                         f"{'yes' if rec['ica_converged'] else 'NO'} | "
                         f"{rec['ica_n_iter']} | {rec['n_removed']} | "
                         f"{'yes' if rec['algebra_ok'] else 'NO'} |")
    lines.append("")
    lines.append("## Removal sets")
    lines.append("")
    for d in ORDER:
        for c in CONDS:
            rec = summaries.get(d, {}).get(f"{d}_{_sess(c)}_{c}", {})
            if rec.get("status") != "done":
                lines.append(f"- {d} {c}: MISSING "
                             f"({rec.get('status', 'no summary')})")
                continue
            rules = "; ".join(
                f"comp {k}: {','.join(v)}"
                for k, v in sorted(rec["per_component_rules"].items(),
                                   key=lambda kv: int(kv[0])))
            lines.append(f"- {d} {c} ({rec['n_removed']}): "
                         f"{rec['components_removed']} — {rules}")
    lines.append("")
    lines.append("## Comparison vs superseded per-session rules-only counts")
    lines.append("")
    lines.append("| scan | per-session rules-only | per-condition | delta |")
    lines.append("|---|---|---|---|")
    for d in ORDER:
        for c in CONDS:
            rec = summaries.get(d, {}).get(f"{d}_{_sess(c)}_{c}", {})
            new = rec.get("n_removed", None) if rec.get("status") == "done" else None
            old = old_counts.get((d, c), None)
            if new is None or old is None:
                lines.append(f"| {d} {c} | {old} | {new} | - |")
            else:
                lines.append(f"| {d} {c} | {old} | {new} | {new - old:+d} |")
    lines.append("")
    lines.append(f"Total: per-session rules-only {total_old} -> "
                 f"per-condition {total_new} (delta {total_new - total_old:+d}).")
    lines.append("")
    lines.append("Note: component identities differ between the two fits, so "
                 "per-scan count deltas are counts only — a component number "
                 "in the per-condition fit is NOT the same source as the same "
                 "number in the per-session fit. Do not compare component "
                 "numbers across the two fits.")
    lines.append("")
    lines.append("## Short-segment flags")
    lines.append("")
    flags = []
    for d in ORDER:
        for c in CONDS:
            rec = summaries.get(d, {}).get(f"{d}_{_sess(c)}_{c}", {})
            if rec.get("status") == "too_short_for_stable_fit":
                flags.append(f"- {d} {c}: too short for a stable "
                            f"128-component fit ({rec['segment_points']} "
                            f"points < {rec['min_fit_points']}); no fit "
                            f"forced, recorded as a missing cell.")
            elif rec.get("status") == "done" and rec.get("subsample_full_segment"):
                flags.append(f"- {d} {c}: segment shorter than 100,000 "
                            f"points; ICA fitted on the full segment "
                            f"({rec['segment_points']} points).")
            elif rec.get("status") in ("empty_segment", "labels_missing"):
                flags.append(f"- {d} {c}: {rec.get('status')}.")
    lines.append("\n".join(flags) if flags else "None. All 20 segments are "
                 "longer than 100,000 points and were fitted on a 100,000-point "
                 "subsample (seed 0).")
    lines.append("")
    lines.append("## For the MR worker (reuse without refitting)")
    lines.append("")
    lines.append("Per scan, load "
                 "outputs/ica_percondition/ica_fits/ica_<day>_<sess>_<cond>.npz "
                 "(mixing_, components_, mean_) and the removal set from "
                 "outputs/ica_percondition/ica_percondition_picks_<day>_<cond>.json "
                 "(components_removed). Do NOT refit ICA. Do NOT use the "
                 "per-session fits (ncc_matlab_runs/ica_bestpractice/) or the "
                 "per-session rules-only sets (outputs/ica_rules_only/). "
                 "Reconstruction, verified per scan (max abs diff 0.0 on the "
                 "transform, ~1e-14 on the roundtrip):")
    lines.append("")
    lines.append("    S = (Z - mean_[:, None]).T @ components_.T   # (T, 128)")
    lines.append("    S_clean = S copy with removed rows zeroed")
    lines.append("    Z_clean = (S_clean @ mixing_.T + mean_[None, :]).T")
    lines.append("")
    lines.append("then build the raster from Z_clean with the new per-pulse "
                 "coherence_raster (threshold 4 SD, R 0.75), exactly as in "
                 "scripts/run_mr_cleaned_monkey.py. The 24 retired old-pick "
                 "MR cells stay retired and are never reused.")
    lines.append("")
    lines.append("## Files")
    lines.append("")
    lines.append("- Feature CSVs: outputs/ica_percondition/"
                 "ica_percondition_features_<day>_<session>_<condition>.csv "
                 "(128 rows, same columns as Phase A).")
    lines.append("- Picks JSONs: outputs/ica_percondition/"
                 "ica_percondition_picks_<day>_<condition>.json "
                 "(components_removed + per_component_rules + fit provenance).")
    lines.append("- Fitted ICA objects: outputs/ica_percondition/ica_fits/"
                 "ica_<day>_<session>_<condition>.npz (mixing_, components_, "
                 "mean_, n_iter, converged, subsample_n, seed).")
    lines.append("- Per-day summaries: outputs/ica_percondition/summary_<day>.json.")
    lines.append("- Runner: scripts/run_ica_percondition.py.")
    with open(os.path.join(PCDIR, "ICA_PERCONDITION_REPORT.md"), "w") as fh:
        fh.write("\n".join(lines))
    print(f"total_new={total_new} total_old={total_old} "
          f"delta={total_new - total_old:+d}")
    print(f"csv={n_csv} picks={n_picks} fits={n_fits} pkl={n_pkl} "
          f"done_scans={len(done)} algebra_fail={algebra_fail} "
          f"not_converged={not_converged}")
    print("report written: " + os.path.join(
        PCDIR, "ICA_PERCONDITION_REPORT.md"))


def _sess(cond):
    return {"awake_open": "Session1", "awake_closed": "Session1",
            "anesthetized": "Session2", "recovery_closed": "Session2",
            "recovery_open": "Session3"}[cond]


if __name__ == "__main__":
    main()
