"""Classify ICA components by the BEST_PRACTICES_ICA.md rules (R1-R3, R5-R7; R4 deleted).

Two modes:
  --report : read outputs/ica_bestpractice_features_<day>_<sess>_<cond>.csv
             for every scan, apply R1-R3, R5-R7, print every flagged component
             with its features and the rule(s) it met. Writes nothing.
             This is the input to the visual check (figures in
             figures/ica_bestpractice/<day>_<sess>_<cond>/, new spec:
             60-s window, shared y-axis per scan).
  --freeze --decisions <file> : write one frozen pick JSON per scan in
             outputs/ica_visual_picks_<day>_<condition>.json from a
             decisions file. The decisions file is written by hand
             AFTER the visual check, one entry per scan:
               {"day": ..., "session": ..., "condition": ...,
                "reza_picks": [...],           # frozen lists, never edited
                "agent_additions": [{"component": n, "class": "...",
                                     "rules": ["R1"], "reason": "...",
                                     "visual": "..."}, ...],
                "vetoed": [{"component": n, "rules": ["R2"],
                            "reason": "..."}, ...],
                "empty_reason": "..." }        # only if no removals at all
             A component is frozen as an addition ONLY if it is listed
             in the decisions file with a rule AND a visual reason.
             Reza's picks are copied verbatim from the existing
             outputs/ica_visual_picks_<day>.json files and are never
             dropped or edited by this script. Scans with no Reza pick
             get "reza_picks": [].

RULES (BEST_PRACTICES_ICA.md section 3; all features from the CSV):
  R1 spike: kurtosis >= 10 and ptp rank <= 12
  R2 HF-burst/muscle: hi/lo >= 0.03 and rank_a <= 4 and kurtosis >= 4
                      and ptp rank <= 8 and var_exp >= 0.01
  R3 large-burst: ptp rank <= 2 and var_exp >= 0.02 and kurtosis >= 4
  R4 DELETED (no discriminating second feature; see BEST_PRACTICES_ICA.md 3.4)
  R5 slow drift: low_freq_share in top 5 of the scan and ac1 >= 0.95
                 and kurtosis < 20 and ptp rank <= 20 (visual mandatory)
  R6 line noise: line50_peak_ratio >= 3 and (rank_a <= 12 or
                 band30_120_share in top 12)
  R7 single-channel: top1_l2_share >= 0.50 and (kurtosis >= 5 or
                     ptp rank <= 8)

BLINDING: this script reads feature CSVs only. No tau, alpha, raster,
or avalanche quantity is read or computed here.

Usage (on Beast):
  python3 scripts/classify_ica_bestpractice.py --report
  python3 scripts/classify_ica_bestpractice.py --freeze --decisions outputs/ica_bestpractice_decisions.json
"""
import argparse
import csv
import glob
import json
import os
import sys

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "outputs")
FIGDIR = os.path.join(BASE, "figures", "ica_bestpractice")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
SESSIONS = ["Session1", "Session2", "Session3"]
CONDITIONS = {"Session1": ["awake_open", "awake_closed"],
              "Session2": ["anesthetized", "recovery_closed"],
              "Session3": ["recovery_open"]}
# Reza's frozen floor lists (awake-open only). Copied verbatim from the
# outputs/ica_visual_picks_<day>.json files; this script never edits them.
REZA_FLOOR = {"20120730PF": [1, 6, 56, 114],
              "20120813KT": [61, 74, 124],
              "20120719KT": [3, 7, 26, 62]}


def scan_tag(day, sess, cond):
    return f"{day}_{sess}_{cond}"


def load_features(tag):
    path = os.path.join(OUTDIR, f"ica_bestpractice_features_{tag}.csv")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in list(r.items()):
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
        r["component"] = int(r["component"])
    return rows


def topk_set(rows, key, k):
    return set(r["component"] for r in sorted(rows, key=lambda r: -r[key])[:k])


def apply_rules(rows):
    """Return {component: [rules]} for all components meeting >=1 rule."""
    top5_low = topk_set(rows, "low_freq_share_lt4hz", 5)
    top12_band = topk_set(rows, "band30_120_share", 12)
    hits = {}
    for r in rows:
        c = r["component"]
        rules = []
        if r["kurtosis"] >= 10 and r["rank_c"] <= 12:
            rules.append("R1")
        if (r["hi_lo_ratio"] >= 0.03 and r["rank_a"] <= 4
                and r["kurtosis"] >= 4 and r["rank_c"] <= 8
                and r["variance_explained"] >= 0.01):
            rules.append("R2")
        if (r["rank_c"] <= 2 and r["variance_explained"] >= 0.02
                and r["kurtosis"] >= 4):
            rules.append("R3")
        # R4 DELETED (BEST_PRACTICES_ICA.md section 3.4): the pure
        # hi/lo-ratio profile has no discriminating second feature.
        if (c in top5_low and r["autocorr_lag1"] >= 0.95
                and r["kurtosis"] < 20 and r["rank_c"] <= 20):
            rules.append("R5")
        if (r["line50_peak_ratio"] >= 3
                and (r["rank_a"] <= 12 or c in top12_band)):
            rules.append("R6")
        if (r["top1_l2_share"] >= 0.50
                and (r["kurtosis"] >= 5 or r["rank_c"] <= 8)):
            rules.append("R7")
        if rules:
            hits[c] = rules
    return hits


def fmt_row(r):
    return (f"comp {r['component']:3d} hilo={r['hi_lo_ratio']:.4f}(r{int(r['rank_a'])}) "
            f"kurt={r['kurtosis']:.1f}(r{int(r['rank_b'])}) "
            f"ptp={r['ptp']:.1f}(r{int(r['rank_c'])}) "
            f"ve={100*r['variance_explained']:.2f}% "
            f"slope={r['spectral_slope_7_75hz']:.2f} ac1={r['autocorr_lag1']:.2f} "
            f"lowshare={r['low_freq_share_lt4hz']:.2f} "
            f"top1l2={r['top1_l2_share']:.2f} line50={r['line50_peak_ratio']:.1f} "
            f"burst={r['burstiness']:.1f}")


def report():
    n_scans = 0
    for day in DAYS:
        for sess in SESSIONS:
            for cond in CONDITIONS[sess]:
                tag = scan_tag(day, sess, cond)
                rows = load_features(tag)
                if rows is None:
                    print(f"{tag}: NO FEATURE CSV (scan missing/empty)")
                    continue
                n_scans += 1
                hits = apply_rules(rows)
                by_comp = {r["component"]: r for r in rows}
                reza = REZA_FLOOR.get(day, []) if cond == "awake_open" else []
                print(f"== {tag}: {len(hits)} rule-flagged "
                      f"(reza floor: {reza})")
                for c in sorted(hits):
                    print(f"   {'RULE ' + ','.join(hits[c]):10s} {fmt_row(by_comp[c])}"
                          f"{'  <-- REZA FLOOR' if c in reza else ''}")
                # Reza floor components not flagged by any rule (expected:
                # they stay regardless; list their features for the record).
                for c in reza:
                    if c not in hits:
                        print(f"   REZA-ONLY (no rule) {fmt_row(by_comp[c])}")
    print(f"report done: {n_scans} scans with feature CSVs")


def freeze(decisions_path):
    with open(decisions_path) as f:
        decisions = json.load(f)
    by_scan = {(d["day"], d["session"], d["condition"]): d for d in decisions}
    written = []
    for day in DAYS:
        for sess in SESSIONS:
            for cond in CONDITIONS[sess]:
                tag = scan_tag(day, sess, cond)
                d = by_scan.get((day, sess, cond))
                if d is None:
                    print(f"SKIP {tag}: no decision entry (not frozen)")
                    continue
                reza = list(d.get("reza_picks", []))
                # Verify Reza floor is intact (never drop his components).
                floor = REZA_FLOOR.get(day, []) if cond == "awake_open" else []
                missing = [c for c in floor if c not in reza]
                assert not missing, f"{tag}: Reza floor components missing from decisions: {missing}"
                additions = d.get("agent_additions", [])
                add_comps = [a["component"] for a in additions]
                assert len(add_comps) == len(set(add_comps)), f"{tag}: duplicate additions"
                assert not (set(add_comps) & set(reza)), f"{tag}: addition overlaps Reza floor"
                for a in additions:
                    assert a.get("rules") and a.get("reason") and a.get("visual"), \
                        f"{tag} comp {a['component']}: addition needs rules + reason + visual"
                total = sorted(reza + add_comps)
                out = {
                    "day": day,
                    "session": sess,
                    "condition": cond,
                    "reza_picks": reza,
                    "reza_pick_reasons": d.get("reza_pick_reasons", {}),
                    "agent_additions": additions,
                    "components_removed": total,
                    "n_components_removed": len(total),
                    "n_reza": len(reza),
                    "n_agent_additions": len(add_comps),
                    "vetoed": d.get("vetoed", []),
                    "empty_reason": d.get("empty_reason", ""),
                    "method": "best-practice feature rules R1-R3, R5-R7 "
                              "(BEST_PRACTICES_ICA.md) plus VISUAL-SPIKE "
                              "override (doc section 3.8) and visual check "
                              "on 60-s shared-y figures; "
                              "Reza floor picks kept as-is (floor, not ceiling)",
                    "frozen_note": "Frozen before any raster/tau/alpha for this scan. "
                                   "Blind to exponents.",
                }
                path = os.path.join(OUTDIR, f"ica_visual_picks_{day}_{cond}.json")
                with open(path, "w") as f:
                    json.dump(out, f, indent=1)
                written.append((tag, total))
                print(f"FROZE {tag}: removed={total} "
                      f"(reza {reza} + added {add_comps}) -> {path}")
    print(f"freeze done: {len(written)} pick files written")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--decisions", default="")
    args = ap.parse_args()
    if args.report:
        report()
    elif args.freeze:
        assert args.decisions, "--freeze needs --decisions <file>"
        freeze(args.decisions)
    else:
        ap.print_help()
        sys.exit(2)


if __name__ == "__main__":
    main()
