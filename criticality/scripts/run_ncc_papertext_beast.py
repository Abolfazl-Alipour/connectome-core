"""Paper-text variant of the NCC fit (scripts/ncc_matlab.py) on Beast.

Runs the TRUE .m plparams/pvcalc search (scripts/ncc_matlab.py, line-by-line
port of NCC Toolbox V1, 2016-06-14) on CUT data, Varley's own raster for
20120730PF awake-open. This is the variant the paper TEXT describes
(Marshall et al. 2016, Sec 3.2) but the .m code does NOT apply:
plparams/avpropvals in the toolbox apply no cuts, and Varley's driver
applies none either. The code-faithful (uncut) numbers are in
ncc_matlab_runs/varley_raster/results.json (tau 2.073, alpha 3.747).

Cut definition (PRIMARY, variant A) -- paper Sec 3.2 + demoempdata.m:
  Marshall et al. 2016 Sec 3.2 (beggslab PDF p.5-6): "Prior to fitting
  the distributions, we applied cuts to the data. For a given type of
  distribution (size or duration), we removed avalanches with sizes or
  durations less than 4 as well as data for which less than 20 avalanches
  of that size or duration were observed."
  demoempdata.m L79-83 (size only; the demo does NOT cut durations):
      UniqSizes = unique(Av.size);
      Occurances = hist(Av.size,UniqSizes);
      AllowedSizes = UniqSizes(Occurances >= 20);
      AllowedSizes(AllowedSizes < 4) = [];
      LimSize = Av.size(ismember(Av.size,AllowedSizes));
  So: keep an avalanche's value only if value >= 4 AND that value occurs
  >= 20 times. "20" is an OCCURRENCE count, NOT a maximum value: there is
  no upper bound of 20 on size or duration. The cut restricts the DATA
  (the sample passed to avpropvals/plparams), not just the candidate
  range. Paper text applies the cuts to BOTH size and duration; the demo
  applies them to size only (duration fit at L88-89 is on full
  Av.duration). This script follows the PAPER TEXT for variant A: cuts
  on both size (LimSize) and duration (LimDur, built the same way).

Variant C (SECONDARY sensitivity check) -- the interval reading
[4,20]: restrict the sample to values in [4,20] for both size and
duration, then the same true .m search. This reading treats 20 as a
maximum value; it contradicts Sec 3.2 and demoempdata.m and is reported
only so the Dec 1 brief can show what that reading gives.

Everything else is identical to the code-faithful run
(scripts/run_ncc_matlab_beast.py): same raster, same rastertoasdf2 /
avprops, same plparams (n_jobs=12, per-candidate seeds seed+idx),
seeds 12345 / 999 / 777. Size-given-duration uses the demo form
(sizegivdurwls on full sizes/durations, durmin/durmax from the variant-A
duration fit). Shape collapse uses the paper/demo avgshapes
'cutoffs', 4, 20 (demoempdata.m L98; Varley used 3, 2). brestimate is
raster-level and independent of the cuts, so it is NOT re-run here; the
code-faithful value (br 0.969) stands.

Usage (on Beast, from the connectome-neurotycho dir):
  python3 scripts/run_ncc_papertext_beast.py
Outputs: ncc_matlab_runs/papertext_variant/results.json,
  summary.csv, run.log (candidates stream to candidates.jsonl).
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import ncc_matlab as nm

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
VARLEY_RASTER = os.path.join(
    BASE, "varley_original/run_0730PF/processed/"
    "awake_open_coherence_raster_thresh4.npy")
OUTDIR = os.path.join(BASE, "ncc_matlab_runs", "papertext_variant")
SEEDS = (12345, 999, 777)
MIN_VAL = 4
MIN_OCC = 20


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def apply_paper_cuts(values, label, log):
    """Sec 3.2 / demoempdata.m L79-83: keep values >= 4 whose value
    occurs >= 20 times. Returns the restricted sample."""
    values = np.asarray(values)
    uniq, counts = np.unique(values, return_counts=True)
    allowed = uniq[(counts >= MIN_OCC) & (uniq >= MIN_VAL)]
    kept = values[np.isin(values, allowed)]
    log(f"cuts {label}: n={len(values)} -> {len(kept)} kept "
        f"({len(values) - len(kept)} dropped); allowed values "
        f"[{int(allowed.min())},{int(allowed.max())}] "
        f"n_unique {len(uniq)} -> {len(allowed)}")
    return kept


def run_pl(log, clog, prop, values, seed):
    t = time.time()
    res = nm.plparams(values, seed=seed, n_jobs=12,
                      log=lambda m: (open(clog, "a").write(
                          json.dumps({"prop": prop, "seed": seed,
                                      "msg": m}) + "\n"),
                          print(f"[{prop} s{seed}] {m}", flush=True)))
    search_p = res["tried"][-1][3] if res["tried"] else None
    log(f"plparams {prop} seed {seed}: tau={res['tau']:.3f} "
        f"[{res['xmin']},{res['xmax']}] search_p={search_p} "
        f"final_p={res['p']:.3f} ks={res['ks']:.4f} "
        f"sigmaTau={res['sigmaTau']:.4f} accepted={res['accepted']} "
        f"tested={res['ranges_tested']} ({time.time() - t:.1f}s)")
    return res


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    clog = os.path.join(OUTDIR, "candidates.jsonl")
    t0 = time.time()
    log = lambda m: logline(os.path.join(OUTDIR, "run.log"), m)  # noqa: E731
    log("== paper-text variant: loading Varley raster")
    raster = np.load(VARLEY_RASTER)
    log(f"raster shape={raster.shape} dtype={raster.dtype} "
        f"events={int(raster.sum())} load={time.time() - t0:.1f}s")
    asdf2 = nm.rastertoasdf2(raster, 1, "Ecog", "Spikes", "Open")
    av = nm.avprops(asdf2)
    log(f"avprops: n_avs={len(av['size'])} mean_size={np.mean(av['size']):.2f} "
        f"max_size={int(np.max(av['size']))} "
        f"mean_dur={np.mean(av['duration']):.2f} "
        f"max_dur={int(np.max(av['duration']))}")
    np.save(os.path.join(OUTDIR, "sizes.npy"), av["size"])
    np.save(os.path.join(OUTDIR, "durations.npy"), av["duration"])

    sizes = np.asarray(av["size"])
    durations = np.asarray(av["duration"])

    # Variant A: paper-text cuts (value >= 4 AND occurrences >= 20).
    lim_size = apply_paper_cuts(sizes, "A-size", log)
    lim_dur = apply_paper_cuts(durations, "A-duration", log)
    # Variant C: interval reading, values restricted to [4, 20].
    int_size = sizes[(sizes >= 4) & (sizes <= 20)]
    int_dur = durations[(durations >= 4) & (durations <= 20)]
    log(f"cuts C-size: n={len(sizes)} -> {len(int_size)} kept, range [4,20]")
    log(f"cuts C-duration: n={len(durations)} -> {len(int_dur)} kept, "
        f"range [4,20]")

    result = {
        "tag": "papertext_variant", "raster": VARLEY_RASTER,
        "raster_shape": list(raster.shape),
        "n_events": int(raster.sum()),
        "n_avalanches": int(len(sizes)),
        "cut_definition": {
            "A_paper_text": "keep value v iff v >= 4 AND count(v) >= 20; "
            "paper Sec 3.2 + demoempdata.m L79-83; applies to size and "
            "duration (paper text); demo cuts size only",
            "C_interval": "keep value v iff 4 <= v <= 20; secondary "
            "sensitivity check only; contradicts Sec 3.2/demo",
            "A_lim_size_n": int(len(lim_size)),
            "A_lim_size_range": [int(lim_size.min()), int(lim_size.max())],
            "A_lim_dur_n": int(len(lim_dur)),
            "A_lim_dur_range": [int(lim_dur.min()), int(lim_dur.max())],
            "C_int_size_n": int(len(int_size)),
            "C_int_dur_n": int(len(int_dur)),
        },
        "variants": {},
    }

    for vtag, svals, dvals in (("A_paper_text", lim_size, lim_dur),
                               ("C_interval_4_20", int_size, int_dur)):
        vres = {}
        for seed in SEEDS:
            s = run_pl(log, clog, f"{vtag}-size", svals, seed)
            d = run_pl(log, clog, f"{vtag}-duration", dvals, seed)
            key = f"seed{seed}"
            vres[key] = {
                "size": {k: s[k] for k in
                         ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                          "ks", "accepted", "ranges_tested")},
                "size_search_p": s["tried"][-1][3],
                "size_tried": [list(map(float, t)) for t in s["tried"]],
                "duration": {k: d[k] for k in
                             ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                              "ks", "accepted", "ranges_tested")},
                "duration_search_p": d["tried"][-1][3],
                "duration_tried": [list(map(float, t)) for t in d["tried"]],
            }
        result["variants"][vtag] = vres

    # Size-given-duration, demo form: full sizes/durations, durmin/durmax
    # from the variant-A (paper-text) duration fit, seed 12345.
    dur_a = result["variants"]["A_paper_text"]["seed12345"]["duration"]
    t1 = time.time()
    sgd = nm.avpropvals((sizes, durations), "sizgivdur",
                        durmin=dur_a["xmin"], durmax=dur_a["xmax"])
    log(f"sizgivdur (A dur range [{dur_a['xmin']},{dur_a['xmax']}]): "
        f"1/svz={sgd['tau']:.4f} +- {sgd['sigmaTau']:.4f} "
        f"({time.time() - t1:.1f}s)")
    result["sizgivdur_reg"] = {"inv_svz": sgd["tau"], "se": sgd["sigmaTau"],
                               "durmin": sgd["durmin"],
                               "durmax": sgd["durmax"]}

    # Shape collapse, paper/demo form: avgshapes 'cutoffs', 4, 20
    # (demoempdata.m L98; Varley used 3, 2 in the code-faithful run).
    t1 = time.time()
    profiles, prof_durs = nm.avgshapes(av["shape"], av["duration"],
                                       "cutoffs", 4, 20)
    log(f"avgshapes cutoffs 4,20: n_profiles={len(profiles)} "
        f"durations={prof_durs} ({time.time() - t1:.1f}s)")
    col = nm.avshapecollapse(profiles)
    log(f"collapse: 1/svz={col['sigmaNuZInv']:.4f} "
        f"err={col['best_error']:.3e} 2ndDrv={col['secondDrv']:.3f} "
        f"({time.time() - t1:.1f}s)")
    t1 = time.time()
    col_std, col_vals = nm.avshapecollapsestd(profiles, seed=12345)
    log(f"collapse std: {col_std:.4f} over {len(col_vals)} trials "
        f"({time.time() - t1:.1f}s)")
    result["shape_collapse"] = {"inv_svz": col["sigmaNuZInv"],
                                "error": col["best_error"],
                                "secondDrv": col["secondDrv"],
                                "std": col_std,
                                "trial_values": col_vals,
                                "n_profiles": len(profiles),
                                "profile_durations": prof_durs}
    result["elapsed_s"] = time.time() - t0

    with open(os.path.join(OUTDIR, "results.json"), "w") as f:
        json.dump(result, f, indent=1)
    import csv
    with open(os.path.join(OUTDIR, "summary.csv"), "w",
              newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant", "seed", "tau", "tau_xmin", "tau_xmax",
                    "tau_p_final", "tau_p_search", "tau_ks", "tau_sigma",
                    "tau_tested", "alpha", "alpha_xmin", "alpha_xmax",
                    "alpha_p_final", "alpha_p_search", "alpha_ks",
                    "alpha_sigma", "alpha_tested"])
        for vtag, vres in result["variants"].items():
            for seed in SEEDS:
                r = vres[f"seed{seed}"]
                w.writerow([vtag, seed,
                            r["size"]["tau"], r["size"]["xmin"],
                            r["size"]["xmax"], r["size"]["p"],
                            r["size_search_p"], r["size"]["ks"],
                            r["size"]["sigmaTau"],
                            r["size"]["ranges_tested"],
                            r["duration"]["tau"], r["duration"]["xmin"],
                            r["duration"]["xmax"], r["duration"]["p"],
                            r["duration_search_p"], r["duration"]["ks"],
                            r["duration"]["sigmaTau"],
                            r["duration"]["ranges_tested"]])
    log(f"== paper-text variant done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
