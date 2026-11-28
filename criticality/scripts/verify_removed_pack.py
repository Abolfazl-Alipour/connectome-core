"""Independent verification for the REMOVED-components visual pack.

Checks, programmatically (no eyeballing):
  1. Exactly 164 single figures and 20 sheets exist on disk, non-empty.
  2. The set of (day, condition, component) in the manifest equals exactly
     the union of the 20 per-scan pick files' components_removed, and equals
     the decisions JSON (reza_picks + agent_additions); no extras, no missing.
  3. Every figure's read-back ylim equals (-global_ymax, +global_ymax) and
     every read-back xlim equals (0, 60); sheets' ylim_ok all true.
  4. Every figure's 60-s window length is 60000 samples (60 s at 1000 Hz).
  5. Every index row's figure path exists; per-scan counts match.
  6. The global ymax equals the max of the recorded per-component 60-s max
     amplitudes, and the dominant/median ratio is recomputed.

Usage (on Beast): python3 scripts/verify_removed_pack.py
Exit code 0 = all checks pass.
"""
import json
import os
import sys

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
FIGDIR = os.path.join(BASE, "figures", "removed")
OUTDIR = os.path.join(BASE, "outputs")


def main():
    fails = []
    man = json.load(open(os.path.join(FIGDIR, "removed_pack_manifest.json")))
    g = man["global_ymax"]
    figs = man["figures"]
    sheets = man["sheets"]
    print(f"manifest: {len(figs)} figures, {len(sheets)} sheets, global_ymax={g:.4f}")

    # 1. counts + files on disk
    if len(figs) != 164:
        fails.append(f"figure count {len(figs)} != 164")
    if len(sheets) != 20:
        fails.append(f"sheet count {len(sheets)} != 20")
    for f in figs:
        p = os.path.join(BASE, f["path"])
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            fails.append(f"missing/empty figure file {p}")
    for s in sheets:
        p = os.path.join(BASE, s["path"])
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            fails.append(f"missing/empty sheet file {p}")

    # 2. exact set match vs pick files and decisions
    want = set()
    for day in ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]:
        for cond in ["awake_open", "awake_closed", "anesthetized",
                     "recovery_closed", "recovery_open"]:
            pf = json.load(open(os.path.join(
                OUTDIR, f"ica_visual_picks_{day}_{cond}.json")))
            for c in pf["components_removed"]:
                want.add((day, cond, int(c)))
    got = {(f["day"], f["condition"], f["component"]) for f in figs}
    if got != want:
        fails.append(f"figure set != pick files: missing {sorted(want - got)} "
                     f"extra {sorted(got - want)}")
    dec = json.load(open(os.path.join(OUTDIR, "ica_bestpractice_decisions.json")))
    want2 = set()
    for e in dec:
        for c in list(e["reza_picks"]) + [a["component"] for a in e["agent_additions"]]:
            want2.add((e["day"], e["condition"], int(c)))
    if got != want2:
        fails.append("figure set != decisions JSON")
    if len(got) != 164:
        fails.append(f"unique (day, cond, comp) triples {len(got)} != 164")

    # 3. ylim / xlim read-backs identical everywhere
    for f in figs:
        if [float(v) for v in f["ylim_readback"]] != [-g, g]:
            fails.append(f"ylim mismatch {f['day']} {f['condition']} comp "
                         f"{f['component']}: {f['ylim_readback']} != [-{g}, {g}]")
        if [float(v) for v in f["xlim_readback"]] != [0.0, 60.0]:
            fails.append(f"xlim mismatch {f['day']} {f['condition']} comp "
                         f"{f['component']}: {f['xlim_readback']}")
    for s in sheets:
        if not s.get("ylim_ok"):
            fails.append(f"sheet ylim_ok False: {s['day']} {s['condition']}")

    # 4. 60-s windows
    for f in figs:
        if f["window_len"] != 60000:
            fails.append(f"window_len {f['window_len']} != 60000: "
                         f"{f['day']} {f['condition']} comp {f['component']}")

    # 5. per-scan sheet component lists match figures; index paths exist
    for s in sheets:
        sc = {(f["day"], f["condition"], f["component"]) for f in figs
              if f["day"] == s["day"] and f["condition"] == s["condition"]}
        if sorted(c for _, _, c in sc) != sorted(s["components"]):
            fails.append(f"sheet components != figures: {s['day']} {s['condition']}")
    idx = open(os.path.join(FIGDIR, "REMOVED_COMPONENTS_INDEX.md")).read()
    for f in figs:
        if f["path"] not in idx:
            fails.append(f"index missing figure path {f['path']}")

    # 6. global ymax / ratio recomputed
    amps = sorted(f["max_amp_60s"] for f in figs)
    import statistics
    med = statistics.median(amps)
    if abs(max(amps) - g) > 1e-9:
        fails.append(f"global_ymax {g} != max per-comp amplitude {max(amps)}")
    if abs(g / med - man["dominant_ratio"]) > 1e-9:
        fails.append("dominant_ratio mismatch")
    print(f"per-comp 60-s max ampl: min={amps[0]:.2f} median={med:.2f} "
          f"max={amps[-1]:.2f} ratio={g / med:.2f}")

    if fails:
        print(f"VERIFY FAILED ({len(fails)} failures):")
        for x in fails:
            print("  FAIL:", x)
        sys.exit(1)
    print("VERIFY PASSED: 164 figures, 20 sheets, one global y range, "
          "all 60-s windows, exact set match vs pick files + decisions.")
    sys.exit(0)


if __name__ == "__main__":
    main()
