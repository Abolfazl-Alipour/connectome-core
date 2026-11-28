"""Review-response recomputation 6 (HOSTILE_REVIEW_R1.md objection 8):
FPN vs FTN event-count gap on the monkey EM rasters.

From the monkey details JSONs (front_end_info: em/v1 peak_z, v2
peak_z, n_events_v1_refined, n_events_v2_refined, iso median amp,
split_min -- per DAY, from the single whole128 EM run; FPN/FTN are
subsets of that raster, so the kernel numbers are shared per day and
this script verifies the FPN/FTN detail files carry identical
front_end_info) and from the saved monkey EM rasters + group channel
lists: per-network event counts, channels, events per channel,
per-channel event-count distribution, fitted-law and RAW singleton
fractions, mean size, tau.

Question: do FPN channels produce fewer/weaker stereotyped pulses
than FTN -- i.e. could the density gap itself be a real network
difference in pulse content, which would qualify (not erase) the
"density artifact" reading of the tau gap?

Output: our_pipeline_control/monkey_gap.json.
"""
import csv
import hashlib
import json
import os
import sys

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline  # noqa: E402


def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def _fitted_singleton_frac(tau, xmax):
    ks = np.arange(1, xmax + 1, dtype=np.float64)
    return float(1.0 / np.sum(ks ** (-tau)))


def _load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in [("FPN-noPCC", "ALT-B_FPN-noPCC.csv"),
                     ("FTN-noPCC", "ALT-B_FTN-noPCC.csv")]:
        chs = []
        with open(os.path.join(BASE, "outputs", "alternative_sets", fn)) as f:
            for r in csv.DictReader(f):
                chs.append(int(r["channel"]) - 1)
        groups[name] = np.sort(np.array(chs, dtype=int))
    return groups


def main():
    code_hash = _hash(os.path.join(BASE, "scripts", "our_pipeline.py"))
    groups = _load_groups()
    csv_path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    with open(csv_path) as f:
        crows = {(r["day"], r["group"]): r
                 for r in csv.DictReader(f) if r["control"] == "monkey"}
    days = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
    out_days = []
    for day in days:
        # preprocessing info (whole128 detail; verify group details agree)
        det_dir = os.path.join(OUTDIR, "details_monkey")
        fe = {}
        fe_agree = True
        for g in ("whole128", "FPN-noPCC", "FTN-noPCC"):
            with open(os.path.join(
                    det_dir, f"monkey_{day}_awake_{g}_ours.json")) as f:
                d = json.load(f)
            if g == "whole128":
                fe = d["front_end_info"]
            elif d["front_end_info"] != fe:
                fe_agree = False
        R = np.load(os.path.join(OUTDIR, "monkey_rasters",
                                 f"monkey_{day}_awake_em_refined.npy"))
        per_group = {}
        for g, chs in groups.items():
            Rg = R[chs]
            S, T, _ = pipeline.extract_avalanches(Rg)
            crow = crows[(day, g)]
            per_ch = Rg.sum(axis=1)
            raw_single = float(np.mean(S == 1)) if len(S) else float("nan")
            per_group[g] = {
                "n_channels": int(len(chs)),
                "n_events_csv": int(crow["n_events"]),
                "n_events_raster": int(Rg.sum()),
                "events_per_channel_mean": round(float(np.mean(per_ch)), 1),
                "events_per_channel_median": float(np.median(per_ch)),
                "channels_with_zero_events": int(np.sum(per_ch == 0)),
                "channels_with_le5_events": int(np.sum(per_ch <= 5)),
                "n_avalanches": int(len(S)),
                "mean_size": round(float(np.mean(S)), 3) if len(S) else None,
                "tau_csv": float(crow["tau"]),
                "tau_xmax_csv": int(crow["tau_xmax"]),
                "singleton_frac_fitted_law": round(
                    _fitted_singleton_frac(float(crow["tau"]),
                                           int(crow["tau_xmax"])), 3),
                "singleton_frac_raw": round(raw_single, 3),
                "br_mr_csv": float(crow["br_mr"]),
                "event_rate_per_ms": float(crow["event_rate_per_ms"]),
            }
        fpn = per_group["FPN-noPCC"]
        ftn = per_group["FTN-noPCC"]
        out_days.append({
            "day": day,
            "front_end_info": {
                "v1_peak_z": fe["em"]["v1"]["peak_z"],
                "v1_n_windows": fe["em"]["v1"]["n_windows"],
                "v2_peak_z": fe["em"]["v2"]["peak_z"],
                "v2_n_windows": fe["em"]["v2"]["n_windows"],
                "iso_median_amp": fe["iso_median_amp"],
                "split_min": fe["split_min"],
                "n_events_v1_refined": fe["n_events_v1_refined"],
                "n_events_v2_refined": fe["n_events_v2_refined"],
                "v1_to_v2_change_pct": round(
                    100 * (fe["n_events_v2_refined"]
                           - fe["n_events_v1_refined"])
                    / fe["n_events_v1_refined"], 1),
                "identical_across_group_details": fe_agree,
            },
            "front_end_note": "kernel peak / iso amp / split_min are "
                              "per-DAY (single whole128 EM run); FPN/FTN "
                              "are channel subsets of that raster, so no "
                              "separate per-network kernel exists.",
            "per_group": per_group,
            "fpn_minus_ftn": {
                "n_events": fpn["n_events_raster"] - ftn["n_events_raster"],
                "events_per_channel_mean": round(
                    fpn["events_per_channel_mean"]
                    - ftn["events_per_channel_mean"], 1),
                "channels": fpn["n_channels"] - ftn["n_channels"],
            },
        })
        print(f"{day}: v1 peak {fe['em']['v1']['peak_z']:.2f} v2 peak "
              f"{fe['em']['v2']['peak_z']:.2f} iso_med "
              f"{fe['iso_median_amp']:.2f} split_min "
              f"{fe['split_min']:.2f} v1n {fe['n_events_v1_refined']} "
              f"v2n {fe['n_events_v2_refined']} | FPN "
              f"{fpn['n_channels']}ch {fpn['n_events_raster']}ev "
              f"{fpn['events_per_channel_mean']}/ch raw_single "
              f"{fpn['singleton_frac_raw']} | FTN "
              f"{ftn['n_channels']}ch {ftn['n_events_raster']}ev "
              f"{ftn['events_per_channel_mean']}/ch raw_single "
              f"{ftn['singleton_frac_raw']}", flush=True)
    out = {"code": "r2_monkey_gap.py",
           "our_pipeline_sha256_16": code_hash,
           "group_channel_counts": {g: int(len(c))
                                    for g, c in groups.items()},
           "days": out_days}
    with open(os.path.join(OUTDIR, "monkey_gap.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
    print("WROTE monkey_gap.json", flush=True)


if __name__ == "__main__":
    main()
