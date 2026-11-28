"""Recompute ICA removal sets RULES-ONLY (Reza order Nov 27, 2026).

Applies numeric rules R1, R2, R3, R5 (numeric only), R6, R7 to the frozen
feature CSVs. No visual check, no Reza floor, no visual-spike override,
no cross-condition rule, no hand forcing. R4 stays deleted.
Reads frozen CSVs + old per-condition pick JSONs (diff only).
Writes new sets to outputs/ica_rules_only/ + diff report.
Run on Beast from the connectome-neurotycho dir.
"""
import csv
import glob
import json
import os
import re
import sys

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "outputs", "ica_rules_only")


def desc_rank(values):
    """Rank 1 = largest. Ties get min-rank (1 + count strictly greater)."""
    out = []
    for v in values:
        out.append(1 + sum(1 for x in values if x > v))
    return out


def apply_rules(r):
    """r: dict of features for one component. Returns list of rules fired."""
    fired = []
    kurt = r["kurtosis"]
    rank_c = r["rank_c"]  # ptp rank
    rank_a = r["rank_a"]  # hi/lo rank
    # R1 SPIKE
    if kurt >= 10 and rank_c <= 12:
        fired.append("R1")
    # R2 HF-BURST
    if (r["hi_lo_ratio"] >= 0.03 and rank_a <= 4 and kurt >= 4
            and rank_c <= 8 and r["variance_explained"] >= 0.01):
        fired.append("R2")
    # R3 LARGE-BURST
    if rank_c <= 2 and r["variance_explained"] >= 0.02 and kurt >= 4:
        fired.append("R3")
    # R5 SLOW DRIFT, numeric only (visual clause dropped)
    if (r["lowfreq_rank"] <= 5 and r["autocorr_lag1"] >= 0.95
            and kurt < 20 and rank_c <= 20):
        fired.append("R5")
    # R6 LINE NOISE
    if r["line50_peak_ratio"] >= 3 and (rank_a <= 12 or r["band_rank"] <= 12):
        fired.append("R6")
    # R7 SINGLE-CHANNEL
    if r["top1_l2_share"] >= 0.50 and (kurt >= 5 or rank_c <= 8):
        fired.append("R7")
    return fired


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    csv_files = sorted(glob.glob(os.path.join(
        BASE, "outputs", "ica_bestpractice_features_*.csv")))
    pat = re.compile(r"ica_bestpractice_features_(.+?)_(Session\d)_(\w+)\.csv$")
    scans = []
    for f in csv_files:
        m = pat.search(os.path.basename(f))
        if not m:
            print(f"SKIP unparsable filename: {f}")
            continue
        scans.append((m.group(1), m.group(2), m.group(3), f))
    print(f"scans found: {len(scans)}")
    results = {}
    for day, sess, cond, f in scans:
        rows = list(csv.DictReader(open(f)))
        if len(rows) != 128:
            print(f"WARNING {day} {cond}: {len(rows)} rows (expected 128)")
        feats = {}
        for row in rows:
            comp = int(row["component"])
            feats[comp] = {
                "hi_lo_ratio": float(row["hi_lo_ratio"]),
                "rank_a": int(row["rank_a"]),
                "kurtosis": float(row["kurtosis"]),
                "rank_b": int(row["rank_b"]),
                "ptp": float(row["ptp"]),
                "rank_c": int(row["rank_c"]),
                "variance_explained": float(row["variance_explained"]),
                "low_freq_share": float(row["low_freq_share_lt4hz"]),
                "band30_120_share": float(row["band30_120_share"]),
                "top1_l2_share": float(row["top1_l2_share"]),
                "autocorr_lag1": float(row["autocorr_lag1"]),
                "line50_peak_ratio": float(row["line50_peak_ratio"]),
            }
        comps = sorted(feats)
        lf_ranks = desc_rank([feats[c]["low_freq_share"] for c in comps])
        band_ranks = desc_rank([feats[c]["band30_120_share"] for c in comps])
        for c, lr, br in zip(comps, lf_ranks, band_ranks):
            feats[c]["lowfreq_rank"] = lr
            feats[c]["band_rank"] = br
        new_rules = {}
        for c in comps:
            fired = apply_rules(feats[c])
            if fired:
                new_rules[c] = fired
        new_set = sorted(new_rules)
        # old set
        pick_path = os.path.join(
            BASE, "outputs", f"ica_visual_picks_{day}_{cond}.json")
        old = json.load(open(pick_path))
        old_set = sorted(old.get("components_removed", []))
        reza = set(old.get("reza_picks", []))
        add_reasons = {}
        for a in old.get("agent_additions", []):
            add_reasons[a["component"]] = {
                "rules": a.get("rules", []),
                "reason": a.get("reason", ""),
                "class": a.get("class", ""),
            }
        vetoed = {v["component"]: v for v in old.get("vetoed", [])}
        results[(day, sess, cond)] = {
            "new_set": new_set, "new_rules": new_rules,
            "old_set": old_set, "reza": reza,
            "reza_reasons": old.get("reza_pick_reasons", {}),
            "add_reasons": add_reasons, "vetoed": vetoed,
            "feats": feats,
        }
        # write per-scan JSON
        out = {
            "day": day, "session": sess, "condition": cond,
            "method": ("rules-only numeric R1,R2,R3,R5,R6,R7 "
                       "(BEST_PRACTICES_ICA.md sec 3); R4 deleted; "
                       "R5 visual clause dropped; no floor, no "
                       "visual-spike override, no cross-condition rule, "
                       "no hand forcing; Reza order Nov 27 2026"),
            "components_removed": new_set,
            "n_components_removed": len(new_set),
            "per_component_rules": {str(c): new_rules[c] for c in new_set},
        }
        with open(os.path.join(
                OUTDIR, f"ica_rules_only_picks_{day}_{cond}.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    # ---- diff ----
    total_old = sum(len(v["old_set"]) for v in results.values())
    total_new = sum(len(v["new_set"]) for v in results.values())
    lines = []
    lines.append("# ICA removal sets, RULES-ONLY (Reza order Nov 27, 2026)")
    lines.append("")
    lines.append("Rules-only numeric R1, R2, R3, R5 (numeric only, visual "
                 "clause dropped), R6, R7. R4 stays deleted. No Reza floor, "
                 "no visual-spike override, no cross-condition rule, no "
                 "hand forcing, no visual check as a decision step. Applied "
                 "identically to all 20 scans from the frozen feature CSVs. "
                 "No thresholds were adjusted.")
    lines.append("")
    lines.append(f"Total removed: old {total_old} -> new {total_new} "
                 f"(delta {total_new - total_old:+d}).")
    lines.append("")
    lines.append("## Per-scan counts (old -> new)")
    lines.append("")
    lines.append("| scan | old | new | delta |")
    lines.append("|---|---|---|---|")
    for key in sorted(results):
        v = results[key]
        day, sess, cond = key
        lines.append(f"| {day} {cond} | {len(v['old_set'])} | "
                     f"{len(v['new_set'])} | "
                     f"{len(v['new_set']) - len(v['old_set']):+d} |")
    lines.append("")
    # full changed-status list
    lines.append("## Full changed-status list")
    lines.append("")
    returned = []
    added = []
    for key in sorted(results):
        v = results[key]
        day, sess, cond = key
        scan = f"{day} {cond}"
        old_s, new_s = set(v["old_set"]), set(v["new_set"])
        for c in sorted(old_s - new_s):
            if c in v["reza"]:
                rr = v.get("reza_reasons", {}).get(str(c), "")
                why = ("floor only: Reza pick, no numeric rule fires"
                       + (f"; reza reason: {rr}" if rr else ""))
            elif c in v["add_reasons"]:
                ar = v["add_reasons"][c]
                why = (f"override only: agent addition rules "
                       f"{ar['rules']}, no numeric rule fires now; "
                       f"old reason: {ar['reason']}")
            else:
                why = "in old set, no recorded reason found"
            returned.append((scan, c, why))
        for c in sorted(new_s - old_s):
            rules = v["new_rules"][c]
            if c in v["vetoed"]:
                why = (f"fires {rules} now; was visually VETOED under old "
                       f"protocol: {v['vetoed'][c].get('reason', '')}")
            else:
                why = (f"fires {rules} now; was not in old set "
                       f"(rule fired but visual check did not confirm, "
                       f"or never removed)")
            added.append((scan, c, rules, why))
    lines.append(f"RETURNED (in old set, out of new set): {len(returned)}")
    lines.append("")
    for scan, c, why in returned:
        lines.append(f"- {scan} comp {c}: {why}")
    lines.append("")
    lines.append(f"ADDED (in new set, out of old set): {len(added)}")
    lines.append("")
    for scan, c, rules, why in added:
        lines.append(f"- {scan} comp {c}: {why}")
    lines.append("")
    # R5 flips
    lines.append("## R5 flips (status changes from dropping the R5 visual clause)")
    lines.append("")
    r5_added = []
    r5_returned = []
    r5_reason_changed = []
    for key in sorted(results):
        v = results[key]
        day, sess, cond = key
        scan = f"{day} {cond}"
        old_s, new_s = set(v["old_set"]), set(v["new_set"])
        for c in sorted(new_s - old_s):
            if "R5" in v["new_rules"][c]:
                r5_added.append((scan, c, v["new_rules"][c]))
        for c in sorted(old_s - new_s):
            ar = v["add_reasons"].get(c, {})
            if "R5" in ar.get("rules", []):
                r5_returned.append((scan, c, ar))
        for c in sorted(old_s & new_s):
            ar = v["add_reasons"].get(c, {})
            if "R5" in ar.get("rules", []) and "R5" in v["new_rules"].get(c, []):
                r5_reason_changed.append((scan, c, v["new_rules"][c], ar))
    lines.append(f"R5-ADDED (R5 numeric fires, not in old set): {len(r5_added)}")
    for scan, c, rules in r5_added:
        lines.append(f"- {scan} comp {c}: fires {rules}")
    lines.append("")
    lines.append(f"R5-RETURNED (old set via R5 screen + visual, no numeric "
                 f"rule fires now): {len(r5_returned)}")
    for scan, c, ar in r5_returned:
        lines.append(f"- {scan} comp {c}: old rules {ar.get('rules')}; "
                     f"old reason: {ar.get('reason')}")
    lines.append("")
    lines.append(f"R5-REASON-CHANGED (stays removed, was spike-class via R5 "
                 f"screen, now removed by R5 numeric): "
                 f"{len(r5_reason_changed)}")
    for scan, c, rules, ar in r5_reason_changed:
        lines.append(f"- {scan} comp {c}: fires {rules}; old rules "
                     f"{ar.get('rules')}")
    lines.append("")
    # resolved calls: 74 and 101 across all scans
    lines.append("## Resolved calls: components 74 and 101 across all 20 scans")
    lines.append("")
    for comp in (74, 101):
        lines.append(f"### Component {comp}")
        lines.append("")
        lines.append("| scan | old | new | rules fired (new) |")
        lines.append("|---|---|---|---|")
        for key in sorted(results):
            v = results[key]
            day, sess, cond = key
            old = "OUT" if comp in v["old_set"] else "in"
            new = "OUT" if comp in v["new_set"] else "in"
            rules = ",".join(v["new_rules"].get(comp, [])) or "-"
            lines.append(f"| {day} {cond} | {old} | {new} | {rules} |")
        lines.append("")
    # expected-call checks
    lines.append("## Expected-call checks (from the order)")
    lines.append("")
    checks = []
    def status(day, cond, comp):
        for key, v in results.items():
            if key[0] == day and key[2] == cond:
                return ("OUT" if comp in v["new_set"] else "in",
                        v["new_rules"].get(comp, []))
        return ("MISSING", [])
    s, r = status("20120813KT", "anesthetized", 74)
    checks.append((f"74 OUT in 0813 anesthetized (R1 expected)", s == "OUT" and "R1" in r, f"{s} rules={r}"))
    s, r = status("20120813KT", "awake_open", 74)
    checks.append((f"74 IN in 0813 awake_open (returns)", s == "in", f"{s} rules={r}"))
    s, r = status("20120813KT", "awake_closed", 74)
    checks.append((f"74 IN in 0813 awake_closed (stays in)", s == "in", f"{s} rules={r}"))
    for day, cond in [("20120730PF", "awake_open"), ("20120802PF", "awake_open"),
                      ("20120719KT", "awake_open")]:
        s, r = status(day, cond, 101)
        checks.append((f"101 OUT in {day} {cond} (rule-flagged)", s == "OUT", f"{s} rules={r}"))
    s, r = status("20120730PF", "awake_closed", 101)
    checks.append((f"101 IN in 0730 awake_closed (returns, override-only)", s == "in", f"{s} rules={r}"))
    for day in ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]:
        for cond in ["awake_open", "awake_closed"]:
            s, r = status(day, cond, 101)
            if day == "20120813KT":
                checks.append((f"101 IN in 0813 {cond} (no forcing)", s == "in", f"{s} rules={r}"))
    for name, ok, detail in checks:
        lines.append(f"- {'PASS' if ok else 'FAIL'}: {name} -> {detail}")
    lines.append("")
    nfail = sum(1 for _, ok, _ in checks if not ok)
    lines.append(f"Expected-call checks: {len(checks) - nfail}/{len(checks)} pass.")
    if nfail:
        lines.append("FAILURES ABOVE ARE REPORTED AS FOUND, NOT FORCED.")
    lines.append("")
    lines.append("## Notes")
    lines.append("")
    lines.append("- No thresholds were adjusted. No exponents were computed.")
    lines.append("- Component numbering is the CSV `component` column (0-127), "
                 "identical to the pick JSON numbering (verified: 0730 pick 1 "
                 "has kurtosis 189.5 in both).")
    lines.append("- Ranks in the CSVs are 1-based, 1 = largest. Low-frequency "
                 "share rank and band 30-120 Hz share rank were computed from "
                 "the CSV values (rank 1 = largest, ties by min-rank).")
    lines.append("- Variance explained is a fraction in the CSVs (0.0433 = "
                 "4.33%); R2 uses >= 0.01, R3 uses >= 0.02.")
    with open(os.path.join(OUTDIR, "ICA_RULES_ONLY_DIFF.md"), "w") as fh:
        fh.write("\n".join(lines))
    # stdout summary
    print(f"total old={total_old} new={total_new} delta={total_new - total_old:+d}")
    print(f"RETURNED={len(returned)} ADDED={len(added)}")
    print(f"R5-ADDED={len(r5_added)} R5-RETURNED={len(r5_returned)} "
          f"R5-REASON-CHANGED={len(r5_reason_changed)}")
    for scan, c, why in returned:
        print(f"RETURNED {scan} comp {c}: {why}")
    for scan, c, rules, why in added:
        print(f"ADDED {scan} comp {c}: {why}")
    for name, ok, detail in checks:
        print(f"{'PASS' if ok else 'FAIL'}: {name} -> {detail}")


if __name__ == "__main__":
    main()
