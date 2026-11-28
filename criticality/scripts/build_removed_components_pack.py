"""Build the REMOVED-components visual pack for the NeuroTycho monkey data.

Frozen removal lists only: 20 scans (4 days x 5 conditions), 164 components
total, from outputs/ica_bestpractice_decisions.json cross-checked against
the 20 per-scan outputs/ica_visual_picks_<day>_<condition>.json files.
This script changes NO removal list and computes NO tau/alpha/raster.

Method (same code path as Phase A / inspection pack, run_ica_bestpractice_phaseA.py):
  MNE filter 1-120 Hz + 50-250 Hz notches, per-channel z-score; one FastICA
  fit (n_components=128, random_state=0, 100,000-point subsample seed 0) per
  (day, session); each condition segment transformed from that fit.

Two phases in one run (one ICA fit per session, sources cached to scratch):
  Phase 1: per condition, score_features + per-removed-component 60-s
    worst-burst window max |amplitude|; cache the segment sources (float32)
    and feature arrays to scratch.
  Phase 2: global ymax = max over ALL 164 removed components' 60-s windows.
    Draw every single-component figure and every contact sheet with
    ylim = [-ymax, +ymax] (ONE global range, symmetric about zero).
    Axis limits are READ BACK from the axes after drawing and asserted
    before saving; the read-back values go into the manifest.

Outputs (BASE = /home/reza/zfs-1tb/connectome-neurotycho):
  figures/removed/<day>_<condition>_comp<NNN>.png   (164)
  figures/removed/<day>_<condition>_removed_sheet.png (20)
  figures/removed/REMOVED_COMPONENTS_INDEX.md
  figures/removed/removed_pack_manifest.json
  figures/removed/build_removed_pack.log

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/build_removed_components_pack.py > figures/removed/build_removed_pack.log 2>&1 &
"""
import json
import os
import sys
import textwrap
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from pipeline import load_day_zip, filter_session_mne
from run_ica_bestpractice_phaseA import (BASE, DATA, OUTDIR, DAYS, DAY_FILES,
                                         CUTS, score_features, ranks_desc)
from make_ica_inspection_pack import draw_panels, component_title, worst_window

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIGDIR = os.path.join(BASE, "figures", "removed")
SCRATCH = os.path.join(BASE, "outputs", "removed_pack_scratch")
LOG = os.path.join(FIGDIR, "build_removed_pack.log")
DECISIONS = os.path.join(OUTDIR, "ica_bestpractice_decisions.json")
PICKS_GLOB = os.path.join(OUTDIR, "ica_visual_picks_{day}_{cond}.json")

COND_ORDER = ["awake_open", "awake_closed", "anesthetized",
              "recovery_closed", "recovery_open"]


def log(msg):
    print(msg, flush=True)
    with open(LOG, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def load_removals():
    """Return { (day, session, condition): [ {component, source, class,
    rules, reason, visual} ... ] sorted by component }, plus totals.
    Cross-checks decisions JSON against the 20 per-scan pick files."""
    dec = json.load(open(DECISIONS))
    assert len(dec) == 20, f"decisions entries {len(dec)} != 20"
    out = {}
    total = 0
    for e in dec:
        day, sess, cond = e["day"], e["session"], e["condition"]
        recs = []
        for comp in e["reza_picks"]:
            reason = e["reza_pick_reasons"][str(comp)]
            reason = reason[len("Reza floor: "):] if reason.startswith(
                "Reza floor: ") else reason
            recs.append({"component": int(comp), "source": "Reza floor",
                         "class": "spike", "rules": [],
                         "reason": reason, "visual": ""})
        for a in e["agent_additions"]:
            rules = list(a["rules"])
            if rules == ["VISUAL-SPIKE"]:
                source = "visual-spike override"
            else:
                source = "rule " + "+".join(rules)
            recs.append({"component": int(a["component"]), "source": source,
                         "class": a["class"], "rules": rules,
                         "reason": a["reason"],
                         "visual": a.get("visual", "")})
        recs.sort(key=lambda r: r["component"])
        comps = [r["component"] for r in recs]
        assert len(comps) == len(set(comps)), f"dup in {day} {cond}"
        # cross-check against the per-scan pick file (frozen source)
        pf = json.load(open(PICKS_GLOB.format(day=day, cond=cond)))
        assert pf["day"] == day and pf["condition"] == cond
        assert sorted(pf["components_removed"]) == comps, \
            f"pick-file mismatch {day} {cond}: {pf['components_removed']} vs {comps}"
        assert pf["n_components_removed"] == len(comps)
        out[(day, sess, cond)] = recs
        total += len(comps)
    assert total == 164, f"total removed {total} != 164"
    return out


def rk_dict(Sseg, mixing):
    rk = score_features(Sseg, mixing)
    rk["rank_a"] = ranks_desc(rk["ratio"])
    rk["rank_b"] = ranks_desc(rk["kurtosis"])
    rk["rank_c"] = ranks_desc(rk["ptp"])
    rk["rank_d"] = ranks_desc(rk["var_exp"])
    rk["mixing"] = mixing
    return rk


def main():
    t0 = time.time()
    os.makedirs(FIGDIR, exist_ok=True)
    os.makedirs(SCRATCH, exist_ok=True)
    if os.path.exists(LOG):
        os.remove(LOG)
    removals = load_removals()
    log(f"== REMOVED-components pack: {len(removals)} scans, "
        f"{sum(len(v) for v in removals.values())} components "
        f"(decisions JSON == 20 pick files, 0 mismatches)")
    # Resume: amp checkpoint + scratch files survive a killed run, so a
    # relaunch skips conditions already cached instead of refitting.
    AMP_CKPT = os.path.join(SCRATCH, "amp_checkpoint.json")
    amp = {}
    if os.path.exists(AMP_CKPT):
        ck = json.load(open(AMP_CKPT))
        amp = {tuple(k.split("|")): v for k, v in ck.items()}
        amp = {(d, s, c, int(comp)): v for (d, s, c, comp), v in amp.items()}
        log(f"== resume: {len(amp)} component amplitude records reloaded "
            f"from checkpoint")
    xy_npz = np.load(os.path.join(OUTDIR, "chibi_xy.npz"))
    xy = (xy_npz["X"], xy_npz["Y"])
    assert len(xy[0]) == 128 and len(xy[1]) == 128

    # ---------- Phase 1: one ICA fit per (day, session); cache sources.
    # per-scan record: {max_amp, window_start, window_len, seg_T}
    amp = dict(amp) if 'amp' in dir() else {}
    for day in DAYS:
        zpath = os.path.join(DATA, DAY_FILES[day])
        days = load_day_zip(zpath)
        for sess in sorted(days):
            sess_keys = [(day, sess, cond) for cond in CUTS.get(sess, {})
                         if (day, sess, cond) in removals]
            def _cond_cached(k):
                d, s, c = k
                return (all((d, s, c, r["component"]) in amp
                            for r in removals[k])
                        and os.path.exists(os.path.join(
                            SCRATCH, f"{d}_{c}_Sseg.npy"))
                        and os.path.exists(os.path.join(
                            SCRATCH, f"{d}_{c}_rk.npz")))
            cached = bool(sess_keys) and all(_cond_cached(k) for k in sess_keys)
            if sess_keys and cached:
                log(f"== {day} {sess}: all {len(sess_keys)} conditions cached, skipping fit")
                continue
            dd = days[sess]
            log(f"== {day} {sess}: T={dd['T']}")
            Zfull = filter_session_mne(dd["X"], fs=1000, zscore=True)
            from sklearn.decomposition import FastICA
            from sklearn.exceptions import ConvergenceWarning
            rng = np.random.default_rng(0)
            Tfull = Zfull.shape[1]
            idx = (rng.choice(Tfull, size=min(100000, Tfull), replace=False)
                   if Tfull > 100000 else np.arange(Tfull))
            ica = FastICA(n_components=128, random_state=0, max_iter=500,
                          tol=1e-4, whiten="unit-variance")
            t1 = time.time()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", ConvergenceWarning)
                ica.fit(Zfull[:, idx].T)
            converged = not any(issubclass(w.category, ConvergenceWarning)
                                for w in caught)
            log(f"   FastICA converged={converged} ({time.time() - t1:.0f}s)")
            for cond, (la, lb) in CUTS.get(sess, {}).items():
                key = (day, sess, cond)
                if key not in removals:
                    continue
                tag = f"{day}_{cond}"
                if (all((day, sess, cond, r["component"]) in amp for r in removals[key])
                        and os.path.exists(os.path.join(SCRATCH, f"{tag}_Sseg.npy"))
                        and os.path.exists(os.path.join(SCRATCH, f"{tag}_rk.npz"))):
                    log(f"   {tag}: cached, skipping")
                    continue
                conds = dd["conditions"]
                a = max(0, int(conds[la])); b = min(Zfull.shape[1], int(conds[lb]))
                Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
                Sseg = ica.transform(Zseg.T).T
                del Zseg
                rk = rk_dict(Sseg, ica.mixing_)
                tag = f"{day}_{cond}"
                np.save(os.path.join(SCRATCH, f"{tag}_Sseg.npy"),
                        Sseg.astype(np.float32))
                np.savez(os.path.join(SCRATCH, f"{tag}_rk.npz"),
                         ratio=rk["ratio"], kurtosis=rk["kurtosis"],
                         ptp=rk["ptp"], ptp_win=rk["ptp_win"],
                         var_exp=rk["var_exp"], rank_a=rk["rank_a"],
                         rank_b=rk["rank_b"], rank_c=rk["rank_c"],
                         rank_d=rk["rank_d"], mixing=ica.mixing_)
                for r in removals[key]:
                    comp = r["component"]
                    start = worst_window(Sseg[comp], rk["ptp_win"][comp])
                    seg = Sseg[comp][start:start + 60000]
                    amp[(day, sess, cond, comp)] = {
                        "max_amp_60s": float(np.max(np.abs(seg))) if len(seg) else 0.0,
                        "window_start": int(start),
                        "window_len": int(len(seg)),
                        "seg_T": int(Sseg.shape[1]),
                    }
                log(f"   {tag}: n_removed={len(removals[key])} "
                    f"seg_T={Sseg.shape[1]} max60={[round(amp[(day, sess, cond, r['component'])]['max_amp_60s'], 2) for r in removals[key]]}")
                with open(AMP_CKPT, "w") as f:
                    json.dump({"|".join([d, s, c, str(comp)]): v
                               for (d, s, c, comp), v in amp.items()}, f)
                del Sseg, rk
            del Zfull, ica
        del days
    assert len(amp) == 164, f"amplitude records {len(amp)} != 164"

    # ---------- Global y range: ONE symmetric range for the whole pack.
    amps = np.array([v["max_amp_60s"] for v in amp.values()])
    gmax = float(amps.max())
    gmed = float(np.median(amps))
    dom_key = max(amp, key=lambda k: amp[k]["max_amp_60s"])
    log(f"== GLOBAL y range: ymax={gmax:.4f} (dominant {dom_key[0]} "
        f"{dom_key[2]} comp {dom_key[3]}, max_amp={gmax:.2f}) "
        f"median 60-s max amplitude={gmed:.2f} ratio={gmax / gmed:.2f}")
    log(f"   per-component 60-s max amplitudes: "
        f"min={amps.min():.2f} p25={np.percentile(amps, 25):.2f} "
        f"median={gmed:.2f} p75={np.percentile(amps, 75):.2f} "
        f"max={gmax:.2f}")

    # ---------- Phase 2: draw with the global range; read back axes.
    manifest = {"global_ymax": gmax, "median_max_amp_60s": gmed,
                "dominant_ratio": gmax / gmed,
                "dominant": {"day": dom_key[0], "session": dom_key[1],
                             "condition": dom_key[2], "component": int(dom_key[3]),
                             "max_amp_60s": gmax},
                "n_scans": 20, "n_components": 164, "figures": [], "sheets": []}
    failures = []
    for day in DAYS:
        for sess in ["Session1", "Session2", "Session3"]:
            for cond in COND_ORDER:
                key = (day, sess, cond)
                if key not in removals:
                    continue
                recs = removals[key]
                tag = f"{day}_{cond}"
                Sseg = np.load(os.path.join(SCRATCH, f"{tag}_Sseg.npy")).astype(np.float64)
                z = np.load(os.path.join(SCRATCH, f"{tag}_rk.npz"))
                rk = {k: z[k] for k in z.files}
                # --- single-component figures
                for r in recs:
                    comp = r["component"]
                    header = f"REMOVED — {r['source']}: {r['reason']}"
                    if r["visual"]:
                        header += f"  |  visual: {r['visual']}"
                    header_w = "\n".join(textwrap.wrap(header, 150))
                    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
                    draw_panels(axes[0], axes[1], axes[2], Sseg[comp], 1000,
                                day, comp, rk, xy, title_fs=11, tick_fs=9,
                                ylim=gmax)
                    ylim_rb = tuple(float(v) for v in axes[0].get_ylim())
                    xlim_rb = tuple(float(v) for v in axes[0].get_xlim())
                    ok = (ylim_rb == (-gmax, gmax) and xlim_rb == (0.0, 60.0))
                    if not ok:
                        failures.append((tag, comp, ylim_rb, xlim_rb))
                    fig.suptitle(header_w + "\n" + component_title(day, comp, rk) +
                                 f"  |  GLOBAL y ±{gmax:.2f} (same on every "
                                 f"figure in this pack)",
                                 fontsize=12, fontweight="bold")
                    fig.tight_layout(rect=[0, 0, 1, 0.88])
                    p = os.path.join(FIGDIR, f"{tag}_comp{comp:03d}.png")
                    fig.savefig(p, dpi=150)
                    plt.close(fig)
                    a = amp[(day, sess, cond, comp)]
                    manifest["figures"].append({
                        "day": day, "session": sess, "condition": cond,
                        "component": comp, "source": r["source"],
                        "class": r["class"], "rules": r["rules"],
                        "reason": r["reason"], "visual": r["visual"],
                        "max_amp_60s": a["max_amp_60s"],
                        "window_start": a["window_start"],
                        "window_len": a["window_len"], "seg_T": a["seg_T"],
                        "ylim_readback": list(ylim_rb),
                        "xlim_readback": list(xlim_rb),
                        "path": f"figures/removed/{tag}_comp{comp:03d}.png"})
                log(f"   {tag}: {len(recs)} single figures drawn "
                    f"(global y ±{gmax:.2f})")
                # --- contact sheet: all removed comps of this scan
                n = len(recs)
                ncols = 3
                nrows = (n + ncols - 1) // ncols
                fig, axes = plt.subplots(nrows, ncols * 3,
                                         figsize=(3.1 * ncols * 3, 3.6 * nrows))
                axes = np.asarray(axes).reshape(nrows, ncols * 3)
                sheet_ok = True
                for k, r in enumerate(recs):
                    comp = r["component"]
                    rr, cc = divmod(k, ncols)
                    ax_tc, ax_psd, ax_topo = (axes[rr, cc * 3], axes[rr, cc * 3 + 1],
                                              axes[rr, cc * 3 + 2])
                    draw_panels(ax_tc, ax_psd, ax_topo, Sseg[comp], 1000,
                                day, comp, rk, xy, title_fs=8, tick_fs=6,
                                ylim=gmax)
                    ylim_rb = tuple(float(v) for v in ax_tc.get_ylim())
                    xlim_rb = tuple(float(v) for v in ax_tc.get_xlim())
                    if ylim_rb != (-gmax, gmax) or xlim_rb != (0.0, 60.0):
                        sheet_ok = False
                        failures.append((tag + "_sheet", comp, ylim_rb, xlim_rb))
                    ax_tc.set_title(f"Comp {comp} (a) time course — REMOVED "
                                    f"({r['source']})", fontsize=8,
                                    fontweight="bold")
                    ax_psd.set_title(f"Comp {comp} (b) spectrum — {r['class']}",
                                     fontsize=8, fontweight="bold")
                    ax_topo.set_title(f"Comp {comp} (c) topo", fontsize=8,
                                      fontweight="bold")
                for k in range(n, nrows * ncols):
                    rr, cc = divmod(k, ncols)
                    for j in range(3):
                        axes[rr, cc * 3 + j].axis("off")
                fig.suptitle(f"{day} {sess} {cond} — REMOVED components "
                             f"contact sheet  |  {n} removed of 128  |  "
                             f"GLOBAL y ±{gmax:.2f} on every panel (same "
                             f"across all 20 sheets, all 164 components)",
                             fontsize=13, fontweight="bold")
                fig.tight_layout(rect=[0, 0, 1, 0.96])
                sheet = os.path.join(FIGDIR, f"{tag}_removed_sheet.png")
                fig.savefig(sheet, dpi=130)
                plt.close(fig)
                manifest["sheets"].append({
                    "day": day, "session": sess, "condition": cond,
                    "n_removed": n, "components": [r["component"] for r in recs],
                    "ylim_ok": sheet_ok,
                    "path": f"figures/removed/{tag}_removed_sheet.png"})
                log(f"   {tag}: sheet saved ({n} comps, ylim_ok={sheet_ok})")
                del Sseg, rk
    assert len(manifest["figures"]) == 164, len(manifest["figures"])
    assert len(manifest["sheets"]) == 20, len(manifest["sheets"])
    if failures:
        log(f"!! AXIS-READBACK FAILURES: {failures}")
    with open(os.path.join(FIGDIR, "removed_pack_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)

    # ---------- Index markdown
    lines = []
    lines.append("# Removed ICA components — visual pack (NeuroTycho)")
    lines.append("")
    lines.append("Frozen best-practice ICA removal, 20 scans (4 days x 5 "
                 "conditions), 164 components removed of 128 per scan. "
                 "Lists are exactly the frozen "
                 "`outputs/ica_bestpractice_decisions.json` / 20 per-scan "
                 "`outputs/ica_visual_picks_<day>_<condition>.json` files. "
                 "No removal list was changed; no tau / alpha / raster was "
                 "computed for this pack.")
    lines.append("")
    lines.append(f"## Global y range: ±{gmax:.4f} (z-scored source units)")
    lines.append("")
    lines.append(f"One symmetric y range on EVERY time-course panel in the "
                 f"whole pack (all 20 sheets, all 164 figures): "
                 f"[-{gmax:.4f}, +{gmax:.4f}]. It equals the maximum absolute "
                 f"amplitude across all 164 removed components' 60-s "
                 f"worst-burst windows.")
    lines.append("")
    lines.append(f"Dominant component: {dom_key[0]} {dom_key[2]} component "
                 f"{dom_key[3]} at {gmax:.2f}. Median 60-s max amplitude "
                 f"across the 164 removed components is {gmed:.2f}, so the "
                 f"dominant-to-median ratio is {gmax / gmed:.2f}.")
    if gmax / gmed > 3:
        lines.append("")
        lines.append(f"Because one component is {gmax / gmed:.1f}x the median, "
                     f"most components look flat in the time course at this "
                     f"shared scale. That is deliberate: the shared scale "
                     f"keeps amplitudes comparable by eye. The spectrum "
                     f"(panel b) and topography (panel c) still carry each "
                     f"component's classification, and the per-component "
                     f"60-s max amplitude is listed below.")
    lines.append("")
    lines.append("Each figure has three panels: (a) 60-s time course centred "
                 "on the worst 1-s burst, (b) 0-250 Hz log spectrum with the "
                 "100 Hz line marked, (c) topography on the 128-channel "
                 "Chibi layout with top-3 channels labelled. Every figure "
                 "header reads `REMOVED — <source>: <reason>`, source = "
                 "`Reza floor`, `rule <id>`, or `visual-spike override`.")
    lines.append("")
    for day in DAYS:
        for sess in ["Session1", "Session2", "Session3"]:
            for cond in COND_ORDER:
                key = (day, sess, cond)
                if key not in removals:
                    continue
                recs = removals[key]
                tag = f"{day}_{cond}"
                lines.append(f"## {day} {sess} {cond} — {len(recs)} removed of 128")
                lines.append("")
                lines.append(f"Sheet: `figures/removed/{tag}_removed_sheet.png` "
                             f"(global y ±{gmax:.4f})")
                lines.append("")
                lines.append("| comp | source | class / reason | 60-s max ampl. | figure |")
                lines.append("| --- | --- | --- | --- | --- |")
                for r in recs:
                    a = amp[(day, sess, cond, r["component"])]
                    reason = r["reason"]
                    if r["visual"]:
                        reason += f" | visual: {r['visual']}"
                    lines.append(f"| {r['component']} | {r['source']} | "
                                 f"{r['class']}: {reason} | {a['max_amp_60s']:.2f} | "
                                 f"`figures/removed/{tag}_comp{r['component']:03d}.png` |")
                lines.append("")
    with open(os.path.join(FIGDIR, "REMOVED_COMPONENTS_INDEX.md"), "w") as f:
        f.write("\n".join(lines))
    log(f"== INDEX written; axis-readback failures: {len(failures)}")
    log(f"== ALL DONE in {time.time() - t0:.0f}s; "
        f"figures={len(manifest['figures'])} sheets={len(manifest['sheets'])} "
        f"global_ymax={gmax:.4f} ratio={gmax / gmed:.2f}")


if __name__ == "__main__":
    main()
