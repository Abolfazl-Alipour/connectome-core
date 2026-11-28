"""Code-faithful core-network contrast (scripts/ncc_matlab.py ONLY).

Re-runs the NeuroTycho subnetwork test under the CODE-FAITHFUL NCC fit
(line-by-line port of NCC Toolbox V1, 2016-06-14), per Reza's order:
take Varley's numbers as reference and test whether the subnetwork
idea holds. Paper-text pilot numbers (scripts/ncc.py, REPORT.md s.5)
are NOT overwritten and are NOT re-reported here except as labelled
comparison values.

Method (NCC_MATLAB_PORT.md s.5, gold standard):
  * ONE whole-brain coherence raster per day/condition (threshold 4 SD,
    R 0.75, MNE 1-120 Hz + 50-250 Hz notches, per-channel z-score,
    ICA off), subset rows extracted (R[chs, :]). NO isolated-subset
    raster. Varley's compiled coherence raster used for 20120730PF
    awake-open (the only day/condition Varley compiled); our
    verified-equivalent port raster for every other day/condition.
  * Avalanches: rastertoasdf2 + avprops.
  * Fits: avpropvals/plparams/pvcalc, greedy search over all
    non-adjacent unique pairs in descending log-range order, first
    p >= 0.2 wins, final full pvcalc, p denominator 500, NO 4/20
    pre-cuts. Report seed, accepted range, ranges tested, final p,
    search p, KS, sigmaTau for every fit.
  * Size-given-duration: sizegivdurwls, durmin/durmax from the duration
    fit (demoempdata form). Shape collapse: avgshapes 'cutoffs', 3, 2
    (Varley's call) + avshapecollapse bounds [0,4] + avshapecollapsestd
    (subsample without replacement, half the shapes, up to 100 trials).
  * Branching: toolbox brestimate (Wilting-Priesemann MR).
  * Minimum-N rule (pre-registered, run_analysis.py): no exponent fit
    for N < 16 channels, or < 500 avalanches, or < 100 fitted points.
    Such rows carry descriptive stats + branching only; tau/alpha are
    left blank in the CSV (the underlying fit, if run, is kept in the
    per-row JSON for audit).

Groups (NODE_SELECTION_HOSTILE_REVIEW.md s.6):
  primary: FPN-noPCC 34 vs FTN-noPCC 34 (disjoint);
  secondary: PHZ-DISJOINT 38 vs GNW-DISJOINT 35 (same axis, NOT an
  independent replication); sensitivity: FTN-noPCC-noHV 26;
  descriptive only (N < 16, no exponents): POST-WALL-8, VIS-CONTROL-11.
  whole128 is the same-day/condition reference, refit code-faithfully.

Conditions: awake-open + anesthetized (primary); awake-closed +
recovery-open (checks, primary contrasts + whole128 only).
Seeds: 12345 for every fit; 999 and 777 extra for the primary
FPN-noPCC vs FTN-noPCC contrast only (plparams size/duration only,
no sgd/collapse/br recompute -- those do not depend on the fit seed
except through the duration-fit range, and duration alpha was stable
across seeds in the whole-brain head-to-head).

Varley Table 1 reference (run_analysis.VARLEY_TABLE1; the 719KT
ketamine row is an exact duplicate of its awake row and is omitted
as a target):
  20120719KT awake (2.93, 4.029); 20120730PF awake (2.834, 3.679),
  propofol (2.299, 2.446); 20120802PF awake (2.484, 4.783),
  propofol (2.295, 3.407); 20120813KT awake (2.709, 4.422),
  ketamine (2.225, 3.007).

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_core_codefaithful_beast.py > ncc_matlab_runs/core_codefaithful/run.log 2>&1 &
Outputs:
  outputs/core_codefaithful_results.csv (one row per day/condition/
    group/seed; rewritten after every fit so partial progress survives)
  outputs/core_codefaithful_results.jsonl (same rows, append-only)
  ncc_matlab_runs/core_codefaithful/<day>_<cond>_<group>_seed<seed>.json
    (full plparams tried lists, sgd, collapse trial values)
  ncc_matlab_runs/core_codefaithful/run.log
Resume: rows whose per-row JSON already exists are skipped unless
  --force is passed. The 20120730PF awake whole128 Varley-raster row
  is ingested from ncc_matlab_runs/varley_raster/results.json, NOT
  re-run (verified head-to-head run, seed 12345); the ours-raster
  whole128 row for the same day/condition is ingested from
  ncc_matlab_runs/ours_raster/results.json as a labelled sensitivity
  row (raster_source=ours_port).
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
OUTDIR = os.path.join(BASE, "ncc_matlab_runs", "core_codefaithful")
CACHE = os.path.join(BASE, "outputs", "cache")
ALT = os.path.join(BASE, "outputs", "alternative_sets")
CSV_PATH = os.path.join(BASE, "outputs", "core_codefaithful_results.csv")
JSONL_PATH = os.path.join(BASE, "outputs", "core_codefaithful_results.jsonl")

SEED_MAIN = 12345
SEEDS_SPREAD = (999, 777)
N_JOBS = 6
MIN_N_CHANNELS = 16
MIN_AVALANCHES = 500
MIN_FIT_POINTS = 100

DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
VARLEY_TABLE1 = {
    ("20120719KT", "awake"): (2.93, 4.029),
    ("20120730PF", "awake"): (2.834, 3.679),
    ("20120730PF", "propofol"): (2.299, 2.446),
    ("20120802PF", "awake"): (2.484, 4.783),
    ("20120802PF", "propofol"): (2.295, 3.407),
    ("20120813KT", "awake"): (2.709, 4.422),
    ("20120813KT", "ketamine"): (2.225, 3.007),
    # 20120719KT ketamine: Table 1 row is an exact duplicate of its
    # awake row; omitted as a replication target.
}
SET_FILES = {
    "FPN-noPCC": "ALT-B_FPN-noPCC.csv",
    "FTN-noPCC": "ALT-B_FTN-noPCC.csv",
    "FTN-noPCC-noHV": "ALT-B_FTN-noPCC-noHV.csv",
    "PHZ-DISJOINT": "ALT-C_PHZ-DISJOINT.csv",
    "GNW-DISJOINT": "ALT-C_GNW-DISJOINT.csv",
    "POST-WALL-8": "ALT-A_POST-WALL-8.csv",
    "VIS-CONTROL-11": "VIS-CONTROL-11.csv",
}
PRIMARY_GROUPS = ["FPN-noPCC", "FTN-noPCC", "PHZ-DISJOINT", "GNW-DISJOINT",
                  "FTN-noPCC-noHV", "POST-WALL-8", "VIS-CONTROL-11"]
CHECK_GROUPS = ["FPN-noPCC", "FTN-noPCC"]
# 20120802PF recovery raster is an empty (128, 0) file on Beast
# (persisted from the pilot run, 0 events); handled as n_av=0.


def drug_of(day):
    return "propofol" if "PF" in day else "ketamine"


def raster_path(day, condition):
    """condition in awake/propofol/ketamine/awake_closed/recovery."""
    if day == "20120730PF" and condition == "awake":
        return os.path.join(
            BASE, "varley_original/run_0730PF/processed/"
            "awake_open_coherence_raster_thresh4.npy"), "varley"
    if condition == "awake":
        fn = f"raster_{day}_Session1_awake_mne_whole128_coherence_thr4.0.npy"
    elif condition in ("propofol", "ketamine"):
        fn = (f"raster_{day}_Session2_{condition}_mne_whole128_"
              f"coherence_thr4.0.npy")
    elif condition == "awake_closed":
        fn = (f"raster_{day}_Session1_awake_closed_mne_whole128_"
              f"coherence_thr4.0.npy")
    elif condition == "recovery":
        fn = (f"raster_{day}_Session3_recovery_mne_whole128_"
              f"coherence_thr4.0.npy")
    else:
        raise ValueError(condition)
    return os.path.join(CACHE, fn), "ours_port"


def load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in SET_FILES.items():
        chs = []
        with open(os.path.join(ALT, fn)) as f:
            r = csv.DictReader(f)
            for row in r:
                chs.append(int(row["channel"]) - 1)
        assert len(chs) == len(set(chs)), f"duplicate channels in {name}"
        assert min(chs) >= 0 and max(chs) <= 127, name
        groups[name] = np.sort(np.array(chs, dtype=int))
    assert len(set(groups["FPN-noPCC"]) & set(groups["FTN-noPCC"])) == 0
    assert len(set(groups["PHZ-DISJOINT"]) & set(groups["GNW-DISJOINT"])) == 0
    return groups


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def run_pl(log, clog, prop, values, seed):
    t = time.time()
    res = nm.plparams(values, seed=seed, n_jobs=N_JOBS,
                      log=lambda m: (open(clog, "a").write(
                          json.dumps({"prop": prop, "seed": seed,
                                      "msg": m}) + "\n")))
    search_p = res["tried"][-1][3] if res["tried"] else None
    log(f"  plparams {prop} seed {seed}: tau={res['tau']:.3f} "
        f"[{res['xmin']},{res['xmax']}] search_p={search_p} "
        f"final_p={res['p']:.3f} ks={res['ks']:.4f} "
        f"sigmaTau={res['sigmaTau']:.4f} accepted={res['accepted']} "
        f"tested={res['ranges_tested']} ({time.time() - t:.1f}s)")
    return res


def fit_row(day, session, condition, kind, group, chs, R_full,
            raster_source, raster_path_str, seed, log, clog,
            do_full=True):
    """One row: subset rows from the whole-brain raster, code-faithful
    NCC fit. do_full=False (seed-spread rows) runs size/duration
    plparams only. Returns (row_dict, detail_dict)."""
    tag = f"{day}_{condition}_{group}_seed{seed}"
    t0 = time.time()
    R_sub = np.ascontiguousarray(R_full[np.asarray(chs), :])
    n_bins = int(R_sub.shape[1])
    n_events = int(R_sub.sum())
    row = {
        "day": day, "session": session, "condition": condition,
        "kind": kind, "group": group, "n_channels": int(len(chs)),
        "raster_source": raster_source, "raster_path": raster_path_str,
        "method": "wholebrain_rows", "filter": "mne", "ica": False,
        "threshold": 4.0, "seed": int(seed),
        "n_events": n_events, "n_bins": n_bins,
        "event_rate_per_ms": (n_events / n_bins) if n_bins else float("nan"),
        "exponent_not_estimable": False, "exponent_reason": "",
    }
    vt = VARLEY_TABLE1.get((day, condition))
    row["varley_tau"] = vt[0] if vt else None
    row["varley_alpha"] = vt[1] if vt else None
    detail = {"tag": tag, "day": day, "condition": condition,
              "group": group, "seed": seed,
              "raster_source": raster_source,
              "raster_path": raster_path_str}
    if n_bins == 0 or n_events == 0:
        row.update(n_avalanches=0, mean_size=None, max_size=0,
                   mean_duration_ms=None, max_duration_ms=0,
                   exponent_not_estimable=True,
                   exponent_reason="empty raster (0 events)",
                   brestimate_br=None, brestimate_brsimple=None,
                   brestimate_amplitude=None)
        log(f"  {tag}: EMPTY raster, 0 events")
        return row, detail
    asdf2 = nm.rastertoasdf2(R_sub, 1, "Ecog", "Spikes", tag)
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    durations = np.asarray(av["duration"])
    row.update(
        n_avalanches=int(len(sizes)),
        mean_size=float(np.mean(sizes)),
        max_size=int(np.max(sizes)),
        mean_duration_ms=float(np.mean(durations)),
        max_duration_ms=int(np.max(durations)),
    )
    detail.update(n_avalanches=int(len(sizes)),
                  mean_size=float(np.mean(sizes)),
                  max_size=int(np.max(sizes)),
                  mean_duration_ms=float(np.mean(durations)),
                  max_duration_ms=int(np.max(durations)))
    # Branching (toolbox brestimate) is raster-level, always reported.
    t1 = time.time()
    br, _sl, brsimple, amp = nm.brestimate(asdf2)
    row.update(brestimate_br=float(br),
               brestimate_brsimple=float(brsimple),
               brestimate_amplitude=float(amp))
    detail["brestimate"] = {"br": float(br), "brsimple": float(brsimple),
                            "amplitude": float(amp)}
    log(f"  {tag}: n_av={len(sizes)} mean_size={np.mean(sizes):.2f} "
        f"max_size={np.max(sizes)} br={br:.3f} ({time.time() - t1:.1f}s)")
    # Minimum-N rule, gates 1-2 (mirror run_analysis.analyse_raster).
    if len(chs) < MIN_N_CHANNELS:
        row["exponent_not_estimable"] = True
        row["exponent_reason"] = f"N={len(chs)}<{MIN_N_CHANNELS}"
        log(f"  {tag}: NOT ESTIMABLE ({row['exponent_reason']})")
        return row, detail
    if len(sizes) < MIN_AVALANCHES:
        row["exponent_not_estimable"] = True
        row["exponent_reason"] = f"n_avalanches={len(sizes)}<{MIN_AVALANCHES}"
        log(f"  {tag}: NOT ESTIMABLE ({row['exponent_reason']})")
        return row, detail
    size_res = run_pl(log, clog, "size", sizes, seed)
    dur_res = run_pl(log, clog, "duration", durations, seed)
    n_fit_size = int(np.count_nonzero(
        (sizes >= size_res["xmin"]) & (sizes <= size_res["xmax"])))
    n_fit_dur = int(np.count_nonzero(
        (durations >= dur_res["xmin"]) & (durations <= dur_res["xmax"])))
    detail["size"] = {k: size_res[k] for k in
                      ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                       "ks", "accepted", "ranges_tested")}
    detail["size_search_p"] = size_res["tried"][-1][3]
    detail["size_n_fit"] = n_fit_size
    detail["size_tried"] = [list(map(float, t)) for t in size_res["tried"]]
    detail["duration"] = {k: dur_res[k] for k in
                          ("tau", "xmin", "xmax", "sigmaTau", "p", "pCrit",
                           "ks", "accepted", "ranges_tested")}
    detail["duration_search_p"] = dur_res["tried"][-1][3]
    detail["duration_n_fit"] = n_fit_dur
    detail["duration_tried"] = [list(map(float, t))
                                for t in dur_res["tried"]]
    row.update(size_n_fit=n_fit_size, dur_n_fit=n_fit_dur)
    # Minimum-N rule, gate 3: fitted points.
    if n_fit_size < MIN_FIT_POINTS or n_fit_dur < MIN_FIT_POINTS:
        row["exponent_not_estimable"] = True
        row["exponent_reason"] = (
            f"n_fit size={n_fit_size} dur={n_fit_dur}<{MIN_FIT_POINTS}")
        log(f"  {tag}: NOT ESTIMABLE ({row['exponent_reason']}); "
            f"fit kept in JSON only")
        return row, detail
    row.update(
        tau=float(size_res["tau"]), tau_xmin=int(size_res["xmin"]),
        tau_xmax=int(size_res["xmax"]), tau_p_final=float(size_res["p"]),
        tau_p_search=float(size_res["tried"][-1][3]),
        tau_ks=float(size_res["ks"]),
        tau_sigmaTau=float(size_res["sigmaTau"]),
        tau_accepted=bool(size_res["accepted"]),
        tau_ranges_tested=int(size_res["ranges_tested"]),
        alpha=float(dur_res["tau"]), alpha_xmin=int(dur_res["xmin"]),
        alpha_xmax=int(dur_res["xmax"]),
        alpha_p_final=float(dur_res["p"]),
        alpha_p_search=float(dur_res["tried"][-1][3]),
        alpha_ks=float(dur_res["ks"]),
        alpha_sigmaTau=float(dur_res["sigmaTau"]),
        alpha_accepted=bool(dur_res["accepted"]),
        alpha_ranges_tested=int(dur_res["ranges_tested"]),
    )
    if not do_full:
        log(f"  {tag}: seed-spread row done "
            f"({time.time() - t0:.1f}s)")
        return row, detail
    # Size-given-duration, demo form (durmin/durmax from duration fit).
    t1 = time.time()
    sgd = nm.avpropvals((sizes, durations), "sizgivdur",
                        durmin=dur_res["xmin"], durmax=dur_res["xmax"])
    pred = (dur_res["tau"] - 1) / (size_res["tau"] - 1) \
        if size_res["tau"] != 1 else float("nan")
    row.update(
        inv_svz_reg=float(sgd["tau"]), inv_svz_reg_se=float(sgd["sigmaTau"]),
        inv_svz_reg_durmin=sgd["durmin"], inv_svz_reg_durmax=sgd["durmax"],
        inv_svz_pred=float(pred),
        exp_rel_pct_diff=float(
            100 * abs(sgd["tau"] - pred) / ((sgd["tau"] + pred) / 2))
        if np.isfinite(pred) else None,
    )
    detail["sizgivdur_reg"] = {"inv_svz": float(sgd["tau"]),
                               "se": float(sgd["sigmaTau"]),
                               "durmin": sgd["durmin"],
                               "durmax": sgd["durmax"],
                               "pred": float(pred)}
    log(f"  {tag}: sizgivdur 1/svz={sgd['tau']:.4f} +- "
        f"{sgd['sigmaTau']:.4f} pred={pred:.4f} ({time.time() - t1:.1f}s)")
    # Shape collapse, Varley's avgshapes 'cutoffs', 3, 2.
    t1 = time.time()
    profiles, prof_durs = nm.avgshapes(av["shape"], av["duration"],
                                       "cutoffs", 3, 2)
    detail["shape_collapse"] = {"n_profiles": len(profiles),
                                "profile_durations": prof_durs}
    if len(profiles) < 2:
        row.update(inv_svz_collapse=None, collapse_error=None,
                   collapse_secondDrv=None, collapse_std=None,
                   collapse_n_profiles=len(profiles))
        detail["shape_collapse"]["reason"] = (
            f"only {len(profiles)} profile(s), collapse not computed")
        log(f"  {tag}: collapse skipped, {len(profiles)} profile(s)")
    else:
        col = nm.avshapecollapse(profiles)
        col_std, col_vals = nm.avshapecollapsestd(profiles, seed=seed)
        row.update(inv_svz_collapse=float(col["sigmaNuZInv"]),
                   collapse_error=float(col["best_error"]),
                   collapse_secondDrv=float(col["secondDrv"]),
                   collapse_std=float(col_std),
                   collapse_n_profiles=len(profiles))
        detail["shape_collapse"].update(
            inv_svz=float(col["sigmaNuZInv"]),
            error=float(col["best_error"]),
            secondDrv=float(col["secondDrv"]), std=float(col_std),
            trial_values=[float(v) for v in col_vals])
        log(f"  {tag}: collapse 1/svz={col['sigmaNuZInv']:.4f} "
            f"+- {col_std:.4f} ({len(profiles)} profiles, "
            f"{time.time() - t1:.1f}s)")
    log(f"  {tag}: DONE tau={row.get('tau')} alpha={row.get('alpha')} "
        f"({time.time() - t0:.1f}s)")
    return row, detail


def ingest_existing(tag, path, day, condition, session, group,
                    raster_source, kind, log):
    """Ingest an already-run whole-brain code-faithful results.json
    (varley_raster / ours_raster, seed 12345) as a CSV row instead of
    re-running it. Returns (row, detail) or None."""
    with open(path) as f:
        d = json.load(f)
    vt = VARLEY_TABLE1.get((day, condition))
    row = {
        "day": day, "session": session, "condition": condition,
        "kind": kind, "group": group, "n_channels": 128,
        "raster_source": raster_source, "raster_path": d["raster"],
        "method": "wholebrain_rows", "filter": "mne", "ica": False,
        "threshold": 4.0, "seed": SEED_MAIN,
        "n_events": d["n_events"], "n_bins": d["raster_shape"][1],
        "event_rate_per_ms": d["n_events"] / d["raster_shape"][1],
        "n_avalanches": d["n_avalanches"],
        "mean_size": d["mean_size"], "max_size": d["max_size"],
        "mean_duration_ms": d["mean_duration"],
        "max_duration_ms": d["max_duration"],
        "exponent_not_estimable": False, "exponent_reason": "",
        "tau": d["size"]["tau"], "tau_xmin": d["size"]["xmin"],
        "tau_xmax": d["size"]["xmax"],
        "tau_p_final": d["size"]["p"],
        "tau_p_search": d["size_search_p"],
        "tau_ks": d["size"]["ks"],
        "tau_sigmaTau": d["size"]["sigmaTau"],
        "tau_accepted": d["size"]["accepted"],
        "tau_ranges_tested": d["size"]["ranges_tested"],
        "size_n_fit": None,
        "alpha": d["duration"]["tau"],
        "alpha_xmin": d["duration"]["xmin"],
        "alpha_xmax": d["duration"]["xmax"],
        "alpha_p_final": d["duration"]["p"],
        "alpha_p_search": d["duration_search_p"],
        "alpha_ks": d["duration"]["ks"],
        "alpha_sigmaTau": d["duration"]["sigmaTau"],
        "alpha_accepted": d["duration"]["accepted"],
        "alpha_ranges_tested": d["duration"]["ranges_tested"],
        "dur_n_fit": None,
        "inv_svz_reg": d["sizgivdur_reg"]["inv_svz"],
        "inv_svz_reg_se": d["sizgivdur_reg"]["se"],
        "inv_svz_reg_durmin": d["sizgivdur_reg"]["durmin"],
        "inv_svz_reg_durmax": d["sizgivdur_reg"]["durmax"],
        "inv_svz_pred": (d["duration"]["tau"] - 1) / (d["size"]["tau"] - 1),
        "inv_svz_collapse": d["shape_collapse"]["inv_svz"],
        "collapse_error": d["shape_collapse"]["error"],
        "collapse_secondDrv": d["shape_collapse"]["secondDrv"],
        "collapse_std": d["shape_collapse"]["std"],
        "collapse_n_profiles": d["shape_collapse"]["n_profiles"],
        "brestimate_br": d["brestimate"]["br"],
        "brestimate_brsimple": d["brestimate"]["brsimple"],
        "brestimate_amplitude": d["brestimate"]["amplitude"],
        "varley_tau": vt[0] if vt else None,
        "varley_alpha": vt[1] if vt else None,
    }
    row["exp_rel_pct_diff"] = float(
        100 * abs(row["inv_svz_reg"] - row["inv_svz_pred"])
        / ((row["inv_svz_reg"] + row["inv_svz_pred"]) / 2))
    # n_fit: count sizes/durations inside the accepted ranges.
    sizes = np.load(os.path.join(os.path.dirname(path), "sizes.npy"))
    durs = np.load(os.path.join(os.path.dirname(path), "durations.npy"))
    row["size_n_fit"] = int(np.count_nonzero(
        (sizes >= d["size"]["xmin"]) & (sizes <= d["size"]["xmax"])))
    row["dur_n_fit"] = int(np.count_nonzero(
        (durs >= d["duration"]["xmin"]) & (durs <= d["duration"]["xmax"])))
    detail = {"tag": tag, "ingested_from": path,
              "size_tried": d.get("size_tried"),
              "duration_tried": d.get("duration_tried"),
              "shape_collapse": d["shape_collapse"],
              "sizgivdur_reg": d["sizgivdur_reg"],
              "brestimate": d["brestimate"]}
    log(f"  INGESTED {tag} from {path}: tau={row['tau']} "
        f"alpha={row['alpha']}")
    return row, detail


CSV_COLS = [
    "day", "session", "condition", "kind", "group", "n_channels",
    "raster_source", "raster_path", "method", "filter", "ica",
    "threshold", "seed", "n_events", "n_bins", "event_rate_per_ms",
    "n_avalanches", "mean_size", "max_size", "mean_duration_ms",
    "max_duration_ms", "exponent_not_estimable", "exponent_reason",
    "tau", "tau_xmin", "tau_xmax", "tau_p_final", "tau_p_search",
    "tau_ks", "tau_sigmaTau", "tau_accepted", "tau_ranges_tested",
    "size_n_fit", "alpha", "alpha_xmin", "alpha_xmax", "alpha_p_final",
    "alpha_p_search", "alpha_ks", "alpha_sigmaTau", "alpha_accepted",
    "alpha_ranges_tested", "dur_n_fit", "inv_svz_reg", "inv_svz_reg_se",
    "inv_svz_reg_durmin", "inv_svz_reg_durmax", "inv_svz_pred",
    "exp_rel_pct_diff", "inv_svz_collapse", "collapse_error",
    "collapse_secondDrv", "collapse_std", "collapse_n_profiles",
    "brestimate_br", "brestimate_brsimple", "brestimate_amplitude",
    "varley_tau", "varley_alpha",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--pass", dest="passes", default="A,B,C",
                    help="comma list of passes: A=primary seed12345, "
                    "B=seed spread 999/777 FPN/FTN, C=checks")
    args = ap.parse_args()
    passes = [p.strip() for p in args.passes.split(",") if p.strip()]
    os.makedirs(OUTDIR, exist_ok=True)
    clog = os.path.join(OUTDIR, "candidates.jsonl")
    runlog = os.path.join(OUTDIR, "run.log")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log("== code-faithful core contrast: passes "
        f"{passes} force={args.force}")
    groups = load_groups()
    for name, chs in sorted(groups.items()):
        log(f"group {name}: N={len(chs)}")

    # Resume state: per-row JSON files already on disk.
    def row_path(day, condition, group, seed):
        return os.path.join(
            OUTDIR, f"{day}_{condition}_{group}_seed{seed}.json")

    def done(day, condition, group, seed):
        return (not args.force) and os.path.exists(
            row_path(day, condition, group, seed))

    rows = []
    if os.path.exists(JSONL_PATH) and not args.force:
        with open(JSONL_PATH) as f:
            for line in f:
                if line.strip():
                    rows.append(json.loads(line))
        log(f"resumed {len(rows)} rows from {JSONL_PATH}")

    def save_row(row, detail):
        with open(row_path(row["day"], row["condition"], row["group"],
                           row["seed"]), "w") as f:
            json.dump(detail, f, indent=1)
        rows.append(row)
        with open(JSONL_PATH, "a") as f:
            f.write(json.dumps(row) + "\n")
        with open(CSV_PATH, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CSV_COLS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in CSV_COLS})
        log(f"  SAVED {row['day']} {row['condition']} {row['group']} "
            f"seed{row['seed']} tau={row.get('tau')} "
            f"alpha={row.get('alpha')}")

    def primary_conditions(day):
        return [("awake", "Session1"), (drug_of(day), "Session2")]

    def check_conditions(day):
        return [("awake_closed", "Session1"), ("recovery", "Session3")]

    # Pass A: primary, seed 12345. 20120730PF awake whole128 is
    # ingested (Varley raster, already run); its subsets use the
    # Varley raster too. The ours-raster whole128 row for the same
    # day/condition is ingested as a labelled sensitivity row.
    if "A" in passes:
        for day in DAYS:
            for condition, session in primary_conditions(day):
                rpath, rsrc = raster_path(day, condition)
                log(f"== PASS A {day} {condition} raster={rsrc} "
                    f"{os.path.basename(rpath)}")
                if day == "20120730PF" and condition == "awake":
                    if not done(day, condition, "whole128", SEED_MAIN):
                        row, det = ingest_existing(
                            "20120730PF_awake_whole128_seed12345",
                            os.path.join(BASE, "ncc_matlab_runs",
                                        "varley_raster", "results.json"),
                            day, condition, session, "whole128",
                            "varley", "primary", log)
                        save_row(row, det)
                    if not done(day, condition, "whole128-ours",
                                SEED_MAIN):
                        row, det = ingest_existing(
                            "20120730PF_awake_whole128-ours_seed12345",
                            os.path.join(BASE, "ncc_matlab_runs",
                                        "ours_raster", "results.json"),
                            day, condition, session, "whole128-ours",
                            "ours_port", "raster_sensitivity", log)
                        # group label for the sensitivity row
                        row["group"] = "whole128-ours"
                        det["group"] = "whole128-ours"
                        save_row(row, det)
                R_full = np.load(rpath)
                log(f"  raster shape={R_full.shape} "
                    f"events={int(R_full.sum())}")
                glist = ["whole128"] + PRIMARY_GROUPS
                if day == "20120730PF" and condition == "awake":
                    glist = PRIMARY_GROUPS  # whole128 ingested above
                for gname in glist:
                    if done(day, condition, gname, SEED_MAIN):
                        log(f"  SKIP done {day} {condition} {gname}")
                        continue
                    row, det = fit_row(
                        day, session, condition, "primary", gname,
                        groups[gname], R_full, rsrc, rpath, SEED_MAIN,
                        log, clog, do_full=True)
                    save_row(row, det)
                del R_full

    # Pass B: seed spread for the primary contrast only.
    if "B" in passes:
        for day in DAYS:
            for condition, session in primary_conditions(day):
                rpath, rsrc = raster_path(day, condition)
                log(f"== PASS B {day} {condition} raster={rsrc}")
                R_full = np.load(rpath)
                for gname in ("FPN-noPCC", "FTN-noPCC"):
                    for seed in SEEDS_SPREAD:
                        if done(day, condition, gname, seed):
                            log(f"  SKIP done {day} {condition} "
                                f"{gname} seed{seed}")
                            continue
                        row, det = fit_row(
                            day, session, condition, "seed_spread",
                            gname, groups[gname], R_full, rsrc, rpath,
                            seed, log, clog, do_full=False)
                        save_row(row, det)
                del R_full

    # Pass C: checks (awake_closed, recovery), whole128 + primary.
    if "C" in passes:
        for day in DAYS:
            for condition, session in check_conditions(day):
                rpath, rsrc = raster_path(day, condition)
                log(f"== PASS C {day} {condition} raster={rsrc} "
                    f"{os.path.basename(rpath)}")
                R_full = np.load(rpath)
                log(f"  raster shape={R_full.shape} "
                    f"events={int(R_full.sum())}")
                for gname in ["whole128"] + CHECK_GROUPS:
                    if done(day, condition, gname, SEED_MAIN):
                        log(f"  SKIP done {day} {condition} {gname}")
                        continue
                    row, det = fit_row(
                        day, session, condition, "check", gname,
                        groups[gname], R_full, rsrc, rpath, SEED_MAIN,
                        log, clog, do_full=True)
                    save_row(row, det)
                del R_full

    log(f"== ALL DONE in {time.time() - t0:.0f}s; "
        f"{len(rows)} rows in {CSV_PATH}")


if __name__ == "__main__":
    main()
