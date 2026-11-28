"""Run the faithful NCC MATLAB port (scripts/ncc_matlab.py) on Beast.

Varley .m call sequence (avalanches_awake.m, commented-out open block;
the live code runs the same calls on the jittered raster):
  open = rastertoasdf2(raster, 1, 'Ecog', 'Spikes', 'Open')
  Av = avprops(open)                       # 'duration','shape','size' args
                                           # in the .m are invalid flags
  avpropvals(Av.size, 'size')
  avpropvals(Av.duration, 'duration')
  avpropvals({Av.size, Av.duration}, 'sizgivdur',
             'durmin', xminDR, 'durmax', xmaxDR)   # demoempdata.m form;
                                           # avalanches_awake.m references
                                           # an undefined 'snz' here
  avgshapes(Av.shape, Av.duration, 'cutoffs', 3, 2)
  avshapecollapse(profiles)
  avshapecollapsestd(profiles)
  brestimate(open)
Plus the live jitter branch: randomizeasdf2(open,'jitter','stdtime',500)
then avpropvals size/duration on the jittered avalanches.

Usage (on Beast, from the connectome-neurotycho dir):
  python3 scripts/run_ncc_matlab_beast.py --mode probe --raster varley
  python3 scripts/run_ncc_matlab_beast.py --mode full --raster both
  python3 scripts/run_ncc_matlab_beast.py --mode full --raster both --jitter
Outputs: ncc_matlab_runs/<tag>/results.json (+ candidates.jsonl progress
log while plparams runs) and ncc_matlab_runs/<tag>/summary.csv row.
"""
import argparse
import csv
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
OURS_RASTER = os.path.join(
    BASE, "outputs/cache/"
    "raster_20120730PF_Session1_awake_mne_whole128_coherence_thr4.0.npy")
SEED = 12345


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def run_one(tag, raster_path, outdir, mode, do_jitter, n_jobs=12):
    os.makedirs(outdir, exist_ok=True)
    clog = os.path.join(outdir, "candidates.jsonl")
    t0 = time.time()
    log = lambda m: logline(os.path.join(outdir, "run.log"), m)  # noqa: E731
    log(f"== {tag}: loading {raster_path}")
    raster = np.load(raster_path)
    log(f"raster shape={raster.shape} dtype={raster.dtype} "
        f"events={int(raster.sum())} load={time.time() - t0:.1f}s")
    asdf2 = nm.rastertoasdf2(raster, 1, "Ecog", "Spikes", "Open")
    t1 = time.time()
    av = nm.avprops(asdf2)
    log(f"avprops: n_avs={len(av['size'])} mean_size={np.mean(av['size']):.2f} "
        f"max_size={np.max(av['size'])} mean_dur={np.mean(av['duration']):.2f} "
        f"max_dur={np.max(av['duration'])} ({time.time() - t1:.1f}s)")
    np.save(os.path.join(outdir, "sizes.npy"), av["size"])
    np.save(os.path.join(outdir, "durations.npy"), av["duration"])

    def _pl(prop, values, max_cand=None):
        t = time.time()
        res = nm.plparams(values, seed=SEED, n_jobs=n_jobs,
                          max_candidates=max_cand,
                          log=lambda m: (open(clog, "a").write(
                              json.dumps({"prop": prop, "msg": m}) + "\n"),
                              print(f"[{prop}] {m}", flush=True)))
        search_p = res["tried"][-1][3] if res["tried"] else None
        log(f"plparams {prop}: tau={res['tau']:.3f} "
            f"[{res['xmin']},{res['xmax']}] search_p={search_p} "
            f"final_p={res['p']:.3f} ks={res['ks']:.4f} "
            f"sigmaTau={res['sigmaTau']:.4f} accepted={res['accepted']} "
            f"tested={res['ranges_tested']} ({time.time() - t:.1f}s)")
        return res

    if mode == "probe":
        # First 40 ranked candidates, sequential timing, per-candidate seed.
        for prop, values in (("size", av["size"]),
                             ("duration", av["duration"])):
            support = nm.ranked_support(values)
            log(f"probe {prop}: n_unique={len(np.unique(values))} "
                f"n_support_pairs={len(support)}")
            for i, (lo, hi) in enumerate(support[:40]):
                tt = time.time()
                tau = nm.plmle(values, xmin=float(lo), xmax=float(hi))[0]
                p, ks, _s, det = nm.pvcalc(
                    values, tau, xmin=float(lo), xmax=float(hi),
                    p_crit=0.2, seed=SEED + i)
                log(f"probe {prop} cand {i + 1}: [{int(lo)},{int(hi)}] "
                    f"tau={tau:.3f} p={p:.4f} ks={ks:.4f} "
                    f"n_done={det['n_done']} stop={det['stop_reason']} "
                    f"({time.time() - tt:.1f}s)")
        return None

    size_res = _pl("size", av["size"])
    dur_res = _pl("duration", av["duration"])

    t1 = time.time()
    sgd = nm.avpropvals((av["size"], av["duration"]), "sizgivdur",
                        durmin=dur_res["xmin"], durmax=dur_res["xmax"])
    log(f"sizgivdur: 1/svz={sgd['tau']:.4f} +- {sgd['sigmaTau']:.4f} "
        f"[{sgd['durmin']},{sgd['durmax']}] ({time.time() - t1:.1f}s)")

    t1 = time.time()
    profiles, prof_durs = nm.avgshapes(av["shape"], av["duration"],
                                       "cutoffs", 3, 2)
    log(f"avgshapes cutoffs 3,2: n_profiles={len(profiles)} "
        f"durations={prof_durs} ({time.time() - t1:.1f}s)")
    col = nm.avshapecollapse(profiles)
    log(f"collapse: 1/svz={col['sigmaNuZInv']:.4f} "
        f"err={col['best_error']:.3e} 2ndDrv={col['secondDrv']:.3f} "
        f"({time.time() - t1:.1f}s)")
    t1 = time.time()
    col_std, col_vals = nm.avshapecollapsestd(profiles, seed=SEED)
    log(f"collapse std: {col_std:.4f} over {len(col_vals)} trials "
        f"({time.time() - t1:.1f}s)")

    t1 = time.time()
    br, slopevals, brsimple, amp = nm.brestimate(asdf2)
    log(f"brestimate: br={br:.4f} brsimple={brsimple:.4f} amp={amp:.4f} "
        f"({time.time() - t1:.1f}s)")

    result = {
        "tag": tag, "raster": raster_path,
        "raster_shape": list(raster.shape), "n_events": int(raster.sum()),
        "n_avalanches": int(len(av["size"])),
        "mean_size": float(np.mean(av["size"])),
        "max_size": int(np.max(av["size"])),
        "mean_duration": float(np.mean(av["duration"])),
        "max_duration": int(np.max(av["duration"])),
        "size": {k: size_res[k] for k in
                 ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit", "ks",
                  "accepted", "ranges_tested")},
        "size_search_p": size_res["tried"][-1][3],
        "size_tried": [list(map(float, t)) for t in size_res["tried"]],
        "duration": {k: dur_res[k] for k in
                     ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit", "ks",
                      "accepted", "ranges_tested")},
        "duration_search_p": dur_res["tried"][-1][3],
        "duration_tried": [list(map(float, t)) for t in dur_res["tried"]],
        "sizgivdur_reg": {"inv_svz": sgd["tau"], "se": sgd["sigmaTau"],
                          "durmin": sgd["durmin"], "durmax": sgd["durmax"]},
        "shape_collapse": {"inv_svz": col["sigmaNuZInv"],
                           "error": col["best_error"],
                           "secondDrv": col["secondDrv"],
                           "std": col_std,
                           "trial_values": col_vals,
                           "n_profiles": len(profiles),
                           "profile_durations": prof_durs},
        "brestimate": {"br": br, "brsimple": brsimple, "amplitude": amp},
        "elapsed_s": time.time() - t0,
    }

    if do_jitter:
        t1 = time.time()
        jit = nm.randomizeasdf2(asdf2, "jitter", stdtime=500, seed=SEED)
        av_j = nm.avprops(jit)
        log(f"jitter: n_avs={len(av_j['size'])} "
            f"mean_size={np.mean(av_j['size']):.2f} ({time.time() - t1:.1f}s)")
        jsize = _pl("jitter_size", av_j["size"])
        jdur = _pl("jitter_duration", av_j["duration"])
        result["jitter"] = {
            "n_avalanches": int(len(av_j["size"])),
            "size": {k: jsize[k] for k in
                     ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit", "ks",
                      "accepted", "ranges_tested")},
            "size_search_p": jsize["tried"][-1][3],
            "duration": {k: jdur[k] for k in
                         ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                          "ks", "accepted", "ranges_tested")},
            "duration_search_p": jdur["tried"][-1][3],
        }

    with open(os.path.join(outdir, "results.json"), "w") as f:
        json.dump(result, f, indent=1)
    log(f"== {tag} done in {time.time() - t0:.0f}s")
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["probe", "full"], default="probe")
    ap.add_argument("--raster", choices=["varley", "ours", "both"],
                    default="varley")
    ap.add_argument("--jitter", action="store_true")
    ap.add_argument("--n-jobs", type=int, default=12)
    args = ap.parse_args()
    tags = []
    if args.raster in ("varley", "both"):
        tags.append(("varley_raster", VARLEY_RASTER))
    if args.raster in ("ours", "both"):
        tags.append(("ours_raster", OURS_RASTER))
    for tag, path in tags:
        outdir = os.path.join(BASE, "ncc_matlab_runs", tag)
        run_one(tag, path, outdir, args.mode, args.jitter, args.n_jobs)


if __name__ == "__main__":
    main()
