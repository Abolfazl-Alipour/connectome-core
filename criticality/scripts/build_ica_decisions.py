"""Build outputs/ica_bestpractice_decisions.json from the recorded visual
verdicts (contact sheets + single-component zooms, 60-s shared-y figures).

Input: feature CSVs + rule application (imported from
classify_ica_bestpractice.py, same rules R1-R3/R5-R7) + the VERDICTS
table below, which is the hand-recorded outcome of the visual checks.
Output: one decisions entry per scan, in the format
classify_ica_bestpractice.py --freeze expects (reza_picks,
agent_additions with component/class/rules/reason/visual, vetoed,
empty_reason), plus reza_pick_reasons for the record.

Blinding: only feature CSVs are read. No tau/alpha/raster is read.

Run on Beast:
  python3 scripts/build_ica_decisions.py
  python3 scripts/classify_ica_bestpractice.py --freeze \
      --decisions outputs/ica_bestpractice_decisions.json
"""
import csv
import json
import os
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(BASE, "scripts"))
from classify_ica_bestpractice import load_features, apply_rules, REZA_FLOOR

OUTDIR = os.path.join(BASE, "outputs")

# VERDICTS: per scan, rule-flagged ADDs ("R"), VISUAL-SPIKE override ADDs
# ("O", with the screen that selected them), and vetoes ("V").
# Visual phrases are the short record of what the 60-s figure showed.
# Classes: default "spike"; HF-burst only for the 101-profile equivalents.
# The 0813KT anesthetized extras (0, 61, 78, 121) are filled in after
# their figures are read; this script asserts every rule-flagged
# component is accounted for (add or veto) before writing.
VERDICTS = {
    ("20120730PF", "Session1", "awake_open"): {
        "reza": [1, 6, 56, 114],
        "R": [41, 81, 99, 101, 116],
        "O": {},
        "V": {},
        "visual": {
            41: "spike burst, discrete excursions to +/-20, focal topo",
            81: "spike burst, discrete excursions to +/-25, focal topo",
            99: "spike burst confirmed on zoom, focal topo (ch 55/127/128)",
            101: "dense HF burst, hi/lo rank 1; 101-profile equivalent",
            116: "R5 flag is low-share rank only; figure shows a single sharp spike +12/-8 at ~30 s and a second at ~21 s, no slow waves; focal patch topo",
        },
    },
    ("20120730PF", "Session1", "awake_closed"): {
        "reza": [],
        "R": [6, 41, 51, 81, 95, 99],
        "O": {101: "ptp rank 4"},
        "V": {},
        "visual": {
            6: "spike burst, focal topo",
            41: "spike burst, focal topo",
            51: "R5 flag is low-share rank only; figure shows spike burst, no slow waves; ve 7.68%",
            81: "spike burst, focal topo",
            95: "spike burst, focal topo",
            99: "spike burst, focal topo",
            101: "single spike at ~29 s; same Session1 source as awake-open 101",
        },
    },
    ("20120730PF", "Session2", "anesthetized"): {
        "reza": [],
        "R": [3, 17, 47, 56, 63, 73, 81, 99, 109],
        "O": {},
        "V": {},
        "visual": {
            3: "spike burst, focal topo",
            17: "spike burst, focal topo",
            47: "spike burst, focal topo",
            56: "repeated sharp spikes at ~5/21/30/35/40/46/57 s to +/-10 on quiet baseline, focal topo",
            63: "repeated sharp spikes confirmed on zoom, focal topo",
            73: "spike burst, focal topo",
            81: "spike burst, focal topo",
            99: "spike burst, focal topo",
            109: "spike burst, focal topo",
        },
    },
    ("20120730PF", "Session2", "recovery_closed"): {
        "reza": [],
        "R": [3, 11, 17, 47, 73, 112],
        "O": {78: "kurtosis 9.997, 0.003 below R1 threshold; ptp rank 3"},
        "V": {},
        "visual": {
            3: "spike burst, focal topo",
            11: "spike burst, focal topo",
            17: "spike burst, focal topo",
            47: "spike burst, focal topo",
            73: "spike burst, focal topo",
            78: "discrete spikes on quiet baseline; R1 near-miss on kurtosis only",
            112: "spike burst, focal topo",
        },
    },
    ("20120730PF", "Session3", "recovery_open"): {
        "reza": [],
        "R": [10, 31, 43, 60, 61],
        "O": {},
        "V": {},
        "visual": {
            10: "spike burst, focal topo",
            31: "spike burst, focal topo",
            43: "spike burst, focal topo",
            60: "spike burst, focal topo",
            61: "R2 HF-burst profile (hi/lo rank 1, kurt, ptp, ve); Session3 101-profile equivalent",
        },
    },
    ("20120802PF", "Session1", "awake_open"): {
        "reza": [],
        "R": [0, 11, 19, 34, 35, 48, 96, 101, 119],
        "O": {},
        "V": {30: "R7-only; zoomed: smooth slow oscillation about 1 Hz turning on 25-47 s plus a faster ripple after 47 s, no spikes; only focality flags it; single-channel slow waves are not an artifact class on their own; KEEP"},
        "visual": {
            0: "spike burst confirmed on zoom, ve 5.70% but discrete spikes, focal topo",
            11: "spike burst, focal topo",
            19: "spike burst, focal topo",
            34: "perfectly regular identical downward spikes about every 2 s for the whole 60 s, focal topo; periodic pulse artifact",
            35: "spike burst, focal topo",
            48: "spike burst, focal topo",
            96: "spike burst, focal topo",
            101: "dense HF burst, hi/lo rank 1; 101-profile equivalent",
            119: "spike burst, focal topo",
        },
    },
    ("20120802PF", "Session1", "awake_closed"): {
        "reza": [],
        "R": [0, 5, 7, 11, 13, 25, 31, 34, 35, 48, 91, 101, 119],
        "O": {},
        "V": {},
        "visual": {
            0: "spike burst, focal topo",
            5: "spike burst, focal topo",
            7: "spike burst, focal topo",
            11: "spike burst, focal topo",
            13: "spike cluster at ~28-36 s to +/-13 on a near-flat baseline, focal topo",
            25: "spike burst, focal topo",
            31: "spike burst, focal topo",
            34: "same periodic spike train as awake-open comp 34, same ICA component",
            35: "repeated small biphasic spikes at ~6/17/30/41/52 s to +/-8 on flat baseline, focal topo",
            48: "spike burst, focal topo",
            91: "one clear spike at ~30 s (+13/-15) plus a smaller one at ~28 s, focal topo",
            101: "dense HF burst; 101-profile equivalent",
            119: "spike burst, focal topo",
        },
    },
    ("20120802PF", "Session2", "anesthetized"): {
        "reza": [],
        "R": [22, 43, 45, 54, 81, 120],
        "O": {},
        "V": {},
        "visual": {
            22: "spike burst, focal topo",
            43: "spike burst, focal topo",
            45: "spike burst, focal topo",
            54: "dense repeated spikes throughout the whole 60 s (excursions to +/-14, no quiet baseline), right-side patch topo",
            81: "spike burst, focal topo",
            120: "visibly spiky time course with focal topo; dense spikes give low kurtosis 1.8",
        },
    },
    ("20120802PF", "Session2", "recovery_closed"): {
        "reza": [],
        "R": [22, 34, 44, 70, 98, 120],
        "O": {18: "kurtosis rank 4", 61: "ptp rank 4"},
        "V": {38: "VISUAL-SPIKE screen (kurtosis rank 2); zoomed: continuous low-amplitude spikiness, dense small spikes throughout, excursions under 3x baseline, no discrete event; could be genuine burst-like brain activity; KEEP"},
        "visual": {
            22: "spike burst, focal topo",
            34: "periodic spike train with the same ~2 s period as awake-open comp 34; different session fit, so the index match does not prove it is the same ICA component",
            44: "spike burst, focal topo",
            70: "spike burst, focal topo",
            98: "spike burst, focal topo",
            120: "spike burst, focal topo",
            18: "spikes to +/-9 on quiet baseline, focal topo",
            61: "single spike at ~31 s (+7/-10), focal topo",
        },
    },
    ("20120802PF", "Session3", "recovery_open"): {
        "reza": [],
        "R": [7, 12, 41, 53, 61],
        "O": {94: "ptp rank 4"},
        "V": {},
        "visual": {
            7: "spike burst, focal topo",
            12: "spike burst, focal topo",
            41: "spike burst, focal topo",
            53: "spike burst, focal topo",
            61: "spike burst, focal topo",
            94: "repeated sharp spikes throughout the 60 s (many excursions to +/-13, every 2-4 s), hi/lo rank 2; spike train + HF",
        },
    },
    ("20120719KT", "Session1", "awake_open"): {
        "reza": [3, 7, 26, 62],
        "R": [8, 34, 37, 65, 98, 101, 116],
        "O": {},
        "V": {},
        "visual": {
            8: "spike burst, focal topo",
            34: "spike burst, focal topo",
            37: "spike burst, focal topo",
            65: "spike burst, focal topo",
            98: "spike bursts at ~19-25/28-33/44-47 s to +/-15 on quiet baseline, focal topo (ch 55/127/128)",
            101: "dense HF burst, hi/lo rank 1; 101-profile equivalent",
            116: "R5 flag is low-share rank only; figure shows a single sharp spike, not drift; focal topo",
        },
    },
    ("20120719KT", "Session1", "awake_closed"): {
        "reza": [],
        "R": [3, 7, 26, 34, 37, 62],
        "O": {101: "ptp rank 4"},
        "V": {},
        "visual": {
            3: "spike burst, focal topo",
            7: "spike burst, focal topo",
            26: "spike burst, focal topo",
            34: "spike burst, focal topo",
            37: "spike burst, focal topo",
            62: "spike burst, focal topo",
            101: "single spike at ~29 s; same Session1 source as awake-open 101",
        },
    },
    ("20120719KT", "Session2", "anesthetized"): {
        "reza": [],
        "R": [14, 33, 44, 51, 53, 75, 95, 118, 122],
        "O": {7: "ptp rank 3", 21: "ptp rank 4"},
        "V": {},
        "visual": {
            14: "spike burst, focal topo",
            33: "spike burst, focal topo",
            44: "repeated biphasic spike waveforms at ~13/17/30/45/57 s to +/-8, focal topo",
            51: "spike burst, focal topo",
            53: "spike burst, focal topo",
            75: "spike burst, focal topo",
            95: "spike burst, focal topo",
            118: "discrete spikes at ~15 s (+11) and ~30 s (+13/-4), focal topo",
            122: "discrete spikes at ~12/18/30/55 s to -12, focal topo",
            7: "spike burst, focal topo",
            21: "spike burst, focal topo",
        },
    },
    ("20120719KT", "Session2", "recovery_closed"): {
        "reza": [],
        "R": [33, 104, 118, 122],
        "O": {27: "kurtosis rank 2", 35: "kurtosis rank 4", 59: "kurtosis rank 3", 92: "ptp rank 1"},
        "V": {},
        "visual": {
            33: "spike burst, focal topo",
            104: "spike burst, focal topo",
            118: "spike burst, focal topo",
            122: "spike burst, focal topo",
            27: "two discrete downward spikes at ~5 s (-3.5) and ~30 s (-5.5, +4 rebound); broad uniform-sign topo, common-mode-like; ve 13.75%",
            35: "spikes to +/-7 on quiet baseline, focal topo",
            59: "single huge spike at ~30 s (+8/-5) plus smaller spikes at ~17/33/57 s, broad positive topo",
            92: "spike burst cluster at ~28-33 s to +6.5/-8, broad negative topo",
        },
    },
    ("20120719KT", "Session3", "recovery_open"): {
        "reza": [],
        "R": [3, 6, 64, 68],
        "O": {33: "kurtosis rank 4", 78: "ptp rank 3 and kurtosis rank 3"},
        "V": {},
        "visual": {
            3: "spike burst, focal topo",
            6: "spike burst, focal topo",
            64: "spike burst, focal topo",
            68: "spike burst, focal topo",
            33: "spikes to +/-10 on quiet baseline, focal topo",
            78: "spikes at ~28-35 s to +/-11, focal topo",
        },
    },
    ("20120813KT", "Session1", "awake_open"): {
        "reza": [61, 74, 124],
        "R": [31, 44, 72],
        "O": {53: "kurtosis rank 3", 103: "ptp rank 2"},
        "V": {},
        "visual": {
            31: "discrete spike cluster at 28-32 s, focal topo (zoomed)",
            44: "discrete spike cluster at 28-32 s, focal topo (zoomed)",
            72: "spike bursts, ve 7.32%, focal topo",
            53: "spikes at ~28-33 s to +/-8, focal topo; R1 near-miss on ptp rank (13 vs 12)",
            103: "spike bursts at ~28-33 s to +/-13, focal topo",
        },
    },
    ("20120813KT", "Session1", "awake_closed"): {
        "reza": [],
        "R": [31, 44, 103, 119],
        "O": {61: "ptp rank 2", 72: "kurtosis rank 2", 79: "kurtosis rank 3", 82: "ptp rank 4", 100: "ptp rank 3"},
        "V": {},
        "visual": {
            31: "spike burst, focal topo",
            44: "spike burst, focal topo",
            103: "spike burst, focal topo",
            119: "R5 flag is low-share rank only; figure shows spike burst, not drift",
            61: "huge spike at ~30 s (+15/-16); same Session1 source as Reza floor comp 61 in awake-open",
            72: "spike burst cluster at ~28-33 s to +/-10; same component as awake-open 72 (R1+R5 there)",
            79: "single spike at ~30 s (+14/-10), focal topo",
            82: "spike burst at ~28-33 s to +/-13, focal topo",
            100: "huge spike at ~30 s (+21/-8), focal topo",
        },
    },
    ("20120813KT", "Session2", "anesthetized"): {
        "reza": [],
        "R": [0, 11, 35, 53, 61, 68, 74, 78, 94, 117, 121, 124],
        "O": {},
        "V": {},
        "visual": {
            0: "small discrete spikes at ~30 s (+6), ~41 s (+4), ~48 s (-3.5) on quiet baseline, focal topo",
            11: "dense spikes throughout (+/-20), focal topo",
            35: "spikes to +/-20, several big ones at ~30 s, focal topo",
            53: "dense spikes throughout (+/-18), focal topo",
            61: "repeated spikes throughout (many excursions to +/-12), right-side patch topo",
            68: "dense spikes throughout (+/-14), focal topo",
            74: "single spike at ~30 s (+19/-5) on quiet baseline, focal topo",
            78: "R5 flag is low-share rank only; figure shows repeated spikes throughout (excursions to +/-10), no slow waves; ve 3.88%",
            94: "single spike at ~30 s (+10/-11) plus smaller ones, focal topo",
            117: "dense spikes throughout (+/-17), focal topo",
            121: "repeated spikes throughout (excursions to +/-11), right-side patch topo",
            124: "dense spikes throughout (+/-15), focal topo",
        },
    },
    ("20120813KT", "Session2", "recovery_closed"): {
        "reza": [],
        "R": [61, 66],
        "O": {9: "ptp rank 3", 48: "kurtosis rank 3", 80: "ptp rank 2", 110: "kurtosis rank 4"},
        "V": {30: "VISUAL-SPIKE screen (kurtosis rank 2); zoomed: one spike at ~30 s (+7/-5) on a nearly flat baseline, broad uniform topo, brain-like steep 1/f spectrum, ve 13.23%; only 1 of 3 panels reads artifact; KEEP per conservative tie-break"},
        "visual": {
            61: "spike burst, focal topo",
            66: "spike burst, focal topo",
            9: "spike cluster at 28-35 s, focal topo",
            48: "repeated sharp downward spikes throughout the 60 s (many excursions to -5..-8, every 1-3 s), right-side patch topo; spike train",
            80: "single spike at ~30 s, focal topo",
            110: "several discrete sharp spikes at ~4/11/22/26/30/37 s to -8.5, lower-patch topo",
        },
    },
    ("20120813KT", "Session3", "recovery_open"): {
        "reza": [],
        "R": [30, 51, 69, 93, 124],
        "O": {3: "ptp rank 4", 61: "kurtosis rank 4"},
        "V": {},
        "visual": {
            30: "huge spike at ~30 s (+11/-17), focal topo",
            51: "R5 flag is low-share rank only; figure shows a single spike at ~30 s (+5/-14), no slow waves",
            69: "spike burst at ~28-33 s (+13/-9), focal topo",
            93: "spike burst at ~28-35 s (+/-17), focal topo",
            124: "huge spike at ~30 s (+18/-24), focal topo",
            3: "spike at ~30 s (+14/-13), focal topo",
            61: "repeated sharp spikes throughout the 60 s (many excursions to +/-8, every 2-5 s), broad positive topo; spike train",
        },
    },
}

# 101-profile equivalents: class HF-burst (all other additions are spike class).
HF_BURST = {
    ("20120730PF", "Session1", "awake_open"): [101],
    ("20120802PF", "Session1", "awake_open"): [101],
    ("20120802PF", "Session1", "awake_closed"): [101],
    ("20120719KT", "Session1", "awake_open"): [101],
    ("20120730PF", "Session3", "recovery_open"): [61],
}

# Reza floor pick reasons (features only; numbers auto-filled below).
REZA_REASONS = {
    ("20120730PF", "Session1", "awake_open"): {
        1: "Reza floor: pure spike class; kurtosis rank 2, ptp rank 2",
        6: "Reza floor: pure spike class; kurtosis rank 4, ptp rank 4",
        56: "Reza floor: pure spike class; kurtosis rank 1, ptp rank 1",
        114: "Reza floor: pure spike class; kurtosis rank 3, ptp rank 3",
    },
    ("20120719KT", "Session1", "awake_open"): {
        3: "Reza floor: spike class; kurtosis rank 3, ptp rank 9",
        7: "Reza floor: spike class; kurtosis rank 1, ptp rank 1",
        26: "Reza floor: spike class, slow-wave member; kurtosis rank 7, ptp rank 12",
        62: "Reza floor: spike class; kurtosis rank 2, ptp rank 2",
    },
    ("20120813KT", "Session1", "awake_open"): {
        61: "Reza floor: large-burst class (R3); ptp rank 1, variance explained 4.33% rank 2, kurtosis rank 5",
        74: "Reza floor: pure high-frequency-noise profile (hi/lo rank 3); no rule separates it from higher-ratio components 127/66, stays as floor only (R4 deleted)",
        124: "Reza floor: spike class; kurtosis rank 1, ptp rank 4",
    },
}

CONDITIONS = {"Session1": ["awake_open", "awake_closed"],
              "Session2": ["anesthetized", "recovery_closed"],
              "Session3": ["recovery_open"]}
DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
SESSIONS = ["Session1", "Session2", "Session3"]


def fmt_feats(r):
    return (f"hi/lo={r['hi_lo_ratio']:.4f} (rank {int(r['rank_a'])}), "
            f"kurt={r['kurtosis']:.1f} (rank {int(r['rank_b'])}), "
            f"ptp={r['ptp']:.1f} (rank {int(r['rank_c'])}), "
            f"ve={100 * r['variance_explained']:.2f}%")


def main():
    decisions = []
    for day in DAYS:
        for sess in SESSIONS:
            for cond in CONDITIONS[sess]:
                tag = f"{day}_{sess}_{cond}"
                rows = load_features(tag)
                assert rows is not None, f"{tag}: no feature CSV"
                by_comp = {r["component"]: r for r in rows}
                hits = apply_rules(rows)
                v = VERDICTS.get((day, sess, cond))
                assert v is not None, f"{tag}: no verdict entry"
                # Completeness check: every rule-flagged component must be
                # added or vetoed, and every listed addition must be
                # rule-flagged (or an override) and visually checked.
                r_add = set(v["R"])
                o_add = set(v["O"])
                veto = set(v["V"])
                flagged = set(hits)
                # Reza floor components are already removed regardless of
                # whether a rule flags them; they need no add/veto entry.
                unaccounted = flagged - r_add - veto - set(v["reza"])
                assert not unaccounted, f"{tag}: rule-flagged but undecided: {sorted(unaccounted)}"
                bad = (r_add - flagged) | (r_add & veto) | (o_add & flagged) | (o_add & veto)
                assert not bad, f"{tag}: bad verdict sets: {sorted(bad)}"
                for c in r_add | o_add:
                    assert c in v["visual"], f"{tag} comp {c}: missing visual phrase"
                # Reza floor check.
                floor = REZA_FLOOR.get(day, []) if cond == "awake_open" else []
                assert v["reza"] == floor, f"{tag}: reza list {v['reza']} != floor {floor}"
                additions = []
                for c in sorted(r_add):
                    cls = "HF-burst" if c in HF_BURST.get((day, sess, cond), []) else "spike"
                    if c == 34 and day == "20120802PF":
                        cls = "spike (periodic pulse)"
                    additions.append({
                        "component": c,
                        "class": cls,
                        "rules": hits[c],
                        "reason": f"{cls} artifact: {fmt_feats(by_comp[c])}; rules {','.join(hits[c])}",
                        "visual": v["visual"][c],
                    })
                for c in sorted(o_add):
                    cls = "spike"
                    additions.append({
                        "component": c,
                        "class": cls,
                        "rules": ["VISUAL-SPIKE"],
                        "reason": (f"VISUAL-SPIKE override, screen {v['O'][c]}: "
                                   f"{fmt_feats(by_comp[c])}; no R-rule fired"),
                        "visual": v["visual"][c],
                    })
                additions.sort(key=lambda a: a["component"])
                reza_reasons = {}
                for c in v["reza"]:
                    reza_reasons[str(c)] = (f"{REZA_REASONS[(day, sess, cond)][c]}; "
                                            f"{fmt_feats(by_comp[c])}")
                vetoed = [{"component": c, "rules": hits.get(c, ["VISUAL-SPIKE"]),
                           "reason": v["V"][c]} for c in sorted(veto)]
                total = len(v["reza"]) + len(additions)
                decisions.append({
                    "day": day, "session": sess, "condition": cond,
                    "reza_picks": v["reza"],
                    "reza_pick_reasons": reza_reasons,
                    "agent_additions": additions,
                    "vetoed": vetoed,
                    "empty_reason": "" if total else "No component met any artifact rule and the VISUAL-SPIKE screen found nothing; nothing removed.",
                })
                print(f"{tag}: reza {len(v['reza'])} + added {len(additions)} "
                      f"(R {len(r_add)}, O {len(o_add)}) + vetoed {len(veto)} "
                      f"= {total} removed")
    out = os.path.join(OUTDIR, "ica_bestpractice_decisions.json")
    with open(out, "w") as f:
        json.dump(decisions, f, indent=1)
    print(f"wrote {out} ({len(decisions)} scans)")


if __name__ == "__main__":
    main()
