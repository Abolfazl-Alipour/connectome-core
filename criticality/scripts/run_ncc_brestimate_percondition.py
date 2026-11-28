"""NCC toolbox brestimate (Wilting-Priesemann MR, canonical version) on the
60 per-condition cleaned monkey cells, for comparison with our MR and sigma.

DESCRIPTIVE ONLY. No criticality verdict language anywhere. The gate still
blocks any monkey criticality claim.

Inputs: mr_percondition/rasters/*_percond_thr4.0.npy (binary 0/1, 128 x n_bins,
1-ms bins), channel lists from outputs/alternative_sets/ALT-B_*.csv.
Channel lists are loaded by the same code as run_mr_percondition.load_groups
(1-indexed channel column, minus 1, sorted); whole128 is all 128 channels.

Estimator: ncc_matlab.brestimate on nm.rastertoasdf2(R_sub, 1, "Ecog",
"Spikes", tag), default actrange/delayrange. Returns (br, slopevals,
brsimple, amplitude). br is the canonical MR: slope(k) = amplitude * br^k
fit over delays k=1..100. brsimple is the one-step OLS slope.

Too-few-events rule: a cell is recorded as nan (not forced) when it has 0
events, or fewer than 3 distinct POSITIVE activity levels. This is the same
rule our MR uses (branching_estimates needs >= 3 distinct a[t] > 0 values);
it flags exactly the two sparse anesthetized cells (0802 FPN 308 events,
FTN 154 events; positive levels {1, 2} only).

Outputs: mr_percondition/ncc_brestimate.csv (60 rows) and
mr_percondition/ncc_brestimate_slopevals.npz (per-cell slopevals, delays
1..100, keyed by day_session_condition_subnetwork).

Usage (on Beast, from the connectome-neurotycho dir):
  python3 scripts/run_ncc_brestimate_percondition.py
"""
import csv
import glob
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncc_matlab as nm  # noqa: E402

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "mr_percondition")
RASTERDIR = os.path.join(OUTDIR, "rasters")
ALT = os.path.join(BASE, "outputs", "alternative_sets")
GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]
SET_FILES = {"FPN-noPCC": "ALT-B_FPN-noPCC.csv",
             "FTN-noPCC": "ALT-B_FTN-noPCC.csv"}
CSV_COLS = ["day", "session", "condition", "subnetwork", "br", "brsimple",
            "amplitude", "n_events", "n_channels", "duration_s"]


def load_groups():
    # Identical to run_mr_percondition.load_groups (same files, same rule).
    groups = {"whole128": np.arange(128)}
    for name, fn in SET_FILES.items():
        chs = []
        with open(os.path.join(ALT, fn)) as f:
            r = csv.DictReader(f)
            for row in r:
                chs.append(int(row["channel"]) - 1)
        groups[name] = np.sort(np.array(chs, dtype=int))
    return groups


def main():
    groups = load_groups()
    for name in GROUPS:
        print(f"group {name}: N={len(groups[name])}", flush=True)
    files = sorted(glob.glob(os.path.join(RASTERDIR, "*_percond_thr4.0.npy")))
    print(f"rasters: {len(files)}", flush=True)
    assert len(files) == 20, f"expected 20 rasters, got {len(files)}"
    rows = []
    slopevals = {}
    n_nan = 0
    t_start = time.time()
    for path in files:
        fn = os.path.basename(path)
        m = re.match(r"(\d+[A-Z]{2})_(Session\d)_(\w+)_percond_thr4\.0\.npy", fn)
        assert m, f"unparseable raster filename {fn}"
        day, sess, cond = m.group(1), m.group(2), m.group(3)
        R = np.load(path)
        n_bins = R.shape[1]
        duration_s = n_bins / 1000.0
        for gname in GROUPS:
            chs = groups[gname]
            Rsub = R[chs, :]
            n_events = int(Rsub.sum())
            tag = f"{day}_{sess}_{cond}_{gname}"
            act = Rsub.sum(axis=0)
            pos_levels = np.unique(act[act > 0])
            if n_events == 0 or len(pos_levels) < 3:
                reason = ("0 events" if n_events == 0
                          else f"only {len(pos_levels)} distinct positive "
                               f"activity levels (need >=3, same rule as our MR)")
                print(f"  {tag}: NAN ({reason})", flush=True)
                rows.append({"day": day, "session": sess, "condition": cond,
                             "subnetwork": gname, "br": "", "brsimple": "",
                             "amplitude": "", "n_events": n_events,
                             "n_channels": len(chs),
                             "duration_s": round(duration_s, 1)})
                slopevals[tag] = np.full(100, np.nan)
                n_nan += 1
                continue
            t0 = time.time()
            asdf2 = nm.rastertoasdf2(Rsub, 1, "Ecog", "Spikes", tag)
            br, sv, brs, amp = nm.brestimate(asdf2)
            finite = all(np.isfinite(x) for x in (br, brs, amp))
            print(f"  {tag}: br={br:.4f} brsimple={brs:.4f} amp={amp:.4f} "
                  f"events={n_events} pos_levels={len(pos_levels)} "
                  f"finite={finite} ({time.time() - t0:.0f}s)", flush=True)
            rows.append({"day": day, "session": sess, "condition": cond,
                         "subnetwork": gname,
                         "br": f"{br:.6f}" if np.isfinite(br) else "",
                         "brsimple": f"{brs:.6f}" if np.isfinite(brs) else "",
                         "amplitude": f"{amp:.6f}" if np.isfinite(amp) else "",
                         "n_events": n_events, "n_channels": len(chs),
                         "duration_s": round(duration_s, 1)})
            slopevals[tag] = np.asarray(sv, dtype=float)
    assert len(rows) == 60, f"expected 60 rows, got {len(rows)}"
    csv_path = os.path.join(OUTDIR, "ncc_brestimate.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        w.writerows(rows)
    npz_path = os.path.join(OUTDIR, "ncc_brestimate_slopevals.npz")
    np.savez(npz_path, **slopevals)
    print(f"WROTE {csv_path} ({len(rows)} rows, {n_nan} nan)",
          flush=True)
    print(f"WROTE {npz_path} ({len(slopevals)} slopevals)",
          flush=True)
    print(f"total {time.time() - t_start:.0f}s", flush=True)


if __name__ == "__main__":
    main()
