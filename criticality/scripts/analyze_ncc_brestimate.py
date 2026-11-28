"""One-off analysis for NCC_BRESTIMATE.md. Reads ncc_brestimate.csv,
mr_results.csv and ncc_brestimate_slopevals.npz on Beast and prints the
numbers the report needs. Run on Beast from /tmp."""
import csv
import os

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho/mr_percondition"
ncc = list(csv.DictReader(open(os.path.join(BASE, "ncc_brestimate.csv"))))
mr = list(csv.DictReader(open(os.path.join(BASE, "mr_results.csv"))))
key = lambda r: (r["day"], r["session"], r["condition"], r["subnetwork"])
mrd = {key(r): r for r in mr}
assert len(ncc) == 60 and len(mr) == 60, (len(ncc), len(mr))
z = np.load(os.path.join(BASE, "ncc_brestimate_slopevals.npz"))
assert len(z.files) == 60

print("== br ranges by subnetwork (finite cells only) ==")
for sub in ["whole128", "FPN-noPCC", "FTN-noPCC"]:
    brs = [float(r["br"]) for r in ncc if r["subnetwork"] == sub and r["br"] != ""]
    brs_s = [float(r["brsimple"]) for r in ncc if r["subnetwork"] == sub and r["brsimple"] != ""]
    amps = [float(r["amplitude"]) for r in ncc if r["subnetwork"] == sub and r["amplitude"] != ""]
    print(f"{sub}: br n={len(brs)} min={min(brs):.4f} max={max(brs):.4f} "
          f"mean={np.mean(brs):.4f} | brsimple min={min(brs_s):.4f} max={max(brs_s):.4f} "
          f"mean={np.mean(brs_s):.4f} | amp min={min(amps):.4f} max={max(amps):.4f} mean={np.mean(amps):.4f}")

print("== br ranges by condition (all subnetworks, finite cells) ==")
for cond in ["awake_open", "awake_closed", "anesthetized", "recovery_closed", "recovery_open"]:
    brs = [float(r["br"]) for r in ncc if r["condition"] == cond and r["br"] != ""]
    print(f"{cond}: br n={len(brs)} min={min(brs):.4f} max={max(brs):.4f} mean={np.mean(brs):.4f}")

print("== our MR ranges by subnetwork (for reference) ==")
for sub in ["whole128", "FPN-noPCC", "FTN-noPCC"]:
    ms = [float(mrd[key(r)]["mr"]) for r in ncc if r["subnetwork"] == sub and mrd[key(r)]["mr"] != ""]
    ss = [float(mrd[key(r)]["beggs"]) for r in ncc if r["subnetwork"] == sub and mrd[key(r)]["beggs"] != ""]
    print(f"{sub}: ourMR n={len(ms)} min={min(ms):.4f} max={max(ms):.4f} mean={np.mean(ms):.4f} | "
          f"sigma min={min(ss):.4f} max={max(ss):.4f} mean={np.mean(ss):.4f}")

print("== whole128 comparison: day sess cond | ourMR NCCbr brsimple sigma amp ==")
for r in ncc:
    if r["subnetwork"] != "whole128":
        continue
    m = mrd[key(r)]
    print(f'{r["day"]} {r["session"]} {r["condition"]:16s} '
          f'MR={m["mr"] or "nan":>8s} br={r["br"] or "nan":>8s} '
          f'brs={r["brsimple"] or "nan":>8s} sig={m["beggs"] or "nan":>8s} '
          f'amp={r["amplitude"] or "nan":>8s}')

print("== brsimple vs our MR (one-step slopes) ==")
diffs = []
for r in ncc:
    m = mrd[key(r)]
    if r["brsimple"] == "" or m["mr"] == "":
        continue
    d = float(r["brsimple"]) - float(m["mr"])
    diffs.append((abs(d), d, key(r)))
diffs.sort(reverse=True)
print(f"n={len(diffs)} mean|diff|={np.mean([d[0] for d in diffs]):.4f} "
      f"max|diff|={diffs[0][0]:.4f} at {diffs[0][2]} (diff={diffs[0][1]:+.4f})")
print("cells |diff|>0.05:", [(k, round(d, 3)) for _, d, k in diffs if abs(d) > 0.05])
print("cells |diff|>0.10:", [(k, round(d, 3)) for _, d, k in diffs if abs(d) > 0.10])

print("== br minus brsimple (delay-fit gap) ==")
gaps = [(float(r["br"]) - float(r["brsimple"]), key(r)) for r in ncc
        if r["br"] != "" and r["brsimple"] != ""]
print(f"n={len(gaps)} min={min(gaps)[0]:.4f} max={max(gaps)[0]:.4f} "
      f"mean={np.mean([g[0] for g in gaps]):.4f}")
print("smallest gaps:", sorted(gaps)[:3])
print("largest gaps:", sorted(gaps, reverse=True)[:3])

print("== slopevals shape: observed slope(k) vs fitted amp*br^k ==")
ks = [1, 2, 3, 5, 10, 20, 50, 100]
for tag in ["20120730PF_Session1_awake_open_whole128",
            "20120719KT_Session1_awake_closed_FPN-noPCC",
            "20120730PF_Session2_anesthetized_whole128",
            "20120730PF_Session1_awake_open_FPN-noPCC",
            "20120813KT_Session1_awake_open_whole128"]:
    sv = z[tag]
    row = [r for r in ncc
           if f"{r['day']}_{r['session']}_{r['condition']}_{r['subnetwork']}" == tag][0]
    br, amp = float(row["br"]), float(row["amplitude"])
    fit = amp * br ** np.array(ks)
    resid = sv - amp * br ** np.arange(1, 101)
    r2 = 1 - float(np.sum(resid ** 2)) / float(np.sum((sv - np.mean(sv)) ** 2))
    print(tag)
    print("  k     ", ks)
    print("  slope ", [round(float(sv[k - 1]), 4) for k in ks])
    print("  fit   ", [round(float(f), 4) for f in fit])
    print(f"  R2={r2:.3f} RMSE={np.sqrt(np.mean(resid ** 2)):.4f} "
          f"slope(1)={sv[0]:.4f} slope(100)={sv[99]:.4f}")

print("== exponential-fit R2 across all finite cells ==")
r2s = []
for r in ncc:
    if r["br"] == "":
        continue
    tag = f"{r['day']}_{r['session']}_{r['condition']}_{r['subnetwork']}"
    sv = z[tag]
    br, amp = float(r["br"]), float(r["amplitude"])
    resid = sv - amp * br ** np.arange(1, 101)
    r2s.append(1 - float(np.sum(resid ** 2)) / float(np.sum((sv - np.mean(sv)) ** 2)))
r2s = np.array(r2s)
print(f"n={len(r2s)} min={r2s.min():.3f} median={np.median(r2s):.3f} "
      f"mean={r2s.mean():.3f} max={r2s.max():.3f} | R2<0.5: {int((r2s < 0.5).sum())} "
      f"| R2<0: {int((r2s < 0).sum())}")

print("== slope(100) across finite cells (tail level) ==")
tails = []
for r in ncc:
    if r["br"] == "":
        continue
    tag = f"{r['day']}_{r['session']}_{r['condition']}_{r['subnetwork']}"
    tails.append((float(z[tag][99]), tag))
tails.sort()
print(f"n={len(tails)} min={tails[0][0]:.4f} median={np.median([t[0] for t in tails]):.4f} "
      f"max={tails[-1][0]:.4f}")
print("lowest tails:", [(round(v, 3), t) for v, t in tails[:3]])
print("highest tails:", [(round(v, 3), t) for v, t in tails[-3:]])

print("== nan cells ==")
for r in ncc:
    if r["br"] == "":
        m = mrd[key(r)]
        print(f"{r['day']} {r['session']} {r['condition']} {r['subnetwork']}: "
              f"n_events={r['n_events']} ourMR={m['mr'] or 'nan'} sigma={m['beggs'] or 'nan'}")

print("== slopevals sanity: slopevals[0] == brsimple? ==")
bad = 0
for r in ncc:
    if r["brsimple"] == "":
        continue
    tag = f"{r['day']}_{r['session']}_{r['condition']}_{r['subnetwork']}"
    if abs(float(z[tag][0]) - float(r["brsimple"])) > 1e-9:
        bad += 1
        print("MISMATCH", tag, z[tag][0], r["brsimple"])
print(f"mismatches: {bad} of 58")
