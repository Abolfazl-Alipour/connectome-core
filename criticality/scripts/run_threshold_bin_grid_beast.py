"""Threshold x time-bin sensitivity grid, CODE-FAITHFUL fit ONLY.

Reza named threshold and time bin as factors that change the result;
this grid measures exactly how much they move the numbers, under the
code-faithful NCC fit (scripts/ncc_matlab.py: avpropvals/plparams/
pvcalc, no 4/20 pre-cuts, pvcalc denominator 500). scripts/ncc.py is
never used for any reported number here.

Design
  * Rasters: ONE whole-brain coherence raster per day/threshold
    (MNE 1-120 Hz + 50-250 Hz notches, per-channel z-score, ICA off,
    coherence R 0.75, thresholds 3, 4, 5 SD). Threshold-4 rasters are
    reused from outputs/cache where they exist; threshold 3 and 5 are
    built the same way (run_analysis.get_segments +
    wholebrain_raster). The 20120730PF awake threshold-4 Varley raster
    is NOT the grid raster: the grid uses the ours_port raster at all
    three thresholds so threshold movement is measured on one
    pipeline. The three Varley-raster threshold-4/bin-1 rows are
    ingested from outputs/core_codefaithful_results.csv as labelled
    reference-anchor rows (kind=reference_varley_raster).
  * Binning rule: a k-ms binned raster is the sum of consecutive
    1-ms bins, bins [0:k], [k:2k], ... (0-based). A trailing partial
    bin is DROPPED (its events are lost; the count is logged).
    The binned raster holds integer event COUNTS, not bits, so total
    events are conserved exactly apart from the dropped tail.
  * Avalanches: subsets take rows from the binned whole-brain raster
    (never an isolated-subset raster). The count raster is turned
    into an asdf2 by repeating each (channel, bin) time by its count,
    so avprops/brestimate see the true event multiplicities; bin
    size is k ms and durations are reported in ms (bins x k).
  * Conditions: awake-open only, all 4 Chibi days. Groups: whole128,
    FPN-noPCC 34, FTN-noPCC 34. Seed 12345 only.
  * Minimum-N rule (pre-registered): no exponent fit for N < 16
    channels, or < 500 avalanches, or < 100 fitted points. Such rows
    carry descriptive stats + branching only; tau/alpha blank in CSV,
    fit kept in the per-row JSON for audit.
  * Fits: size/duration plparams, size-given-duration regression
    (durmin/durmax from the duration fit), shape collapse
    (avgshapes 'cutoffs', 3, 2 + avshapecollapse [0,4] +
    avshapecollapsestd), branching brestimate -- exactly as in
    run_core_codefaithful_beast.fit_row.

Outputs (on Beast):
  outputs/threshold_bin_grid_results.csv (108 grid rows + 3 Varley
    anchor rows; rewritten after every fit so partial progress
    survives)
  outputs/threshold_bin_grid_results.jsonl (same rows, append-only)
  ncc_matlab_runs/threshold_bin_grid/<day>_awake_<group>_thr<thr>_bin<k>_seed12345.json
  ncc_matlab_runs/threshold_bin_grid/run.log
Resume: rows whose per-row JSON already exists are skipped unless
  --force is passed. A final verification compares the 10
  threshold-4/bin-1 ours_port rows against
  outputs/core_codefaithful_results.csv (same raster, same fit code,
  same seed) and prints max |delta tau| / |delta alpha|.

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_threshold_bin_grid_beast.py > ncc_matlab_runs/threshold_bin_grid/run.log 2>&1 &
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
import run_analysis as ra

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "ncc_matlab_runs", "threshold_bin_grid")
CACHE = os.path.join(BASE, "outputs", "cache")
ALT = os.path.join(BASE, "outputs", "alternative_sets")
CSV_PATH = os.path.join(BASE, "outputs", "threshold_bin_grid_results.csv")
JSONL_PATH = os.path.join(BASE, "outputs", "threshold_bin_grid_results.jsonl")
CORE_CSV = os.path.join(BASE, "outputs", "core_codefaithful_results.csv")

SEED = 12345
N_JOBS = 6
MIN_N_CHANNELS = 16
MIN_AVALANCHES = 500
MIN_FIT_POINTS = 100
THRESHOLDS = (3.0, 4.0, 5.0)
BIN_MS = (1, 2, 5)
DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]
VARLEY_TABLE1 = {
    ("20120719KT", "awake"): (2.93, 4.029),
    ("20120730PF", "awake"): (2.834, 3.679),
    ("20120802PF", "awake"): (2.484, 4.783),
    ("20120813KT", "awake"): (2.709, 4.422),
}
SET_FILES = {
    "FPN-noPCC": "ALT-B_FPN-noPCC.csv",
    "FTN-noPCC": "ALT-B_FTN-noPCC.csv",
}
BIN_RULE = ("sum of consecutive 1-ms bins, bins [0:k],[k:2k],...; "
            "trailing partial bin dropped")


def drug_of(day):
    return "propofol" if "PF" in day else "ketamine"


def raster_path_1ms(day, threshold):
    fn = (f"raster_{day}_Session1_awake_mne_whole128_coherence_"
          f"thr{threshold}.npy")
    return os.path.join(CACHE, fn)


def load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in SET_FILES.items():
        chs = []
        with open(os.path.join(ALT, fn)) as f:
            r = csv.DictReader(f)
            for row in r:
                chs.append(int(row["channel"]) - 1)
        assert len(chs) == len(set(chs)), f"duplicate channels in {name}"
        groups[name] = np.sort(np.array(chs, dtype=int))
    assert len(set(groups["FPN-noPCC"]) & set(groups["FTN-noPCC"])) == 0
    return groups


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def bin_raster_counts(R1, k):
    """Sum consecutive 1-ms bins. Returns (Rb int16 counts, n_dropped,
    tail_events_lost). Rb shape (n_ch, n_bins // k)."""
    n_bins = R1.shape[1]
    n_full = n_bins // k
    n_dropped = n_bins - n_full * k
    tail_lost = int(R1[:, n_full * k:].sum()) if n_dropped else 0
    Rb = R1[:, :n_full * k].reshape(R1.shape[0], n_full, k).sum(axis=2)
    return Rb.astype(np.int16), n_dropped, tail_lost


def asdf2_from_counts(Rc, bin_ms, tag):
    """asdf2 with one time entry per event (multiplicity preserved)."""
    raster = []
    for i in range(Rc.shape[0]):
        row = Rc[i]
        nz = np.flatnonzero(row)
        if len(nz) == 0:
            raster.append(np.zeros(0, dtype=np.int64))
        else:
            raster.append(np.repeat(nz.astype(np.int64) + 1,
                                    row[nz].astype(np.int64)))
    return {
        "raster": raster,
        "binsize": int(bin_ms), "binSize": int(bin_ms),
        "nbins": int(Rc.shape[1]), "nBins": int(Rc.shape[1]),
        "nchannels": int(Rc.shape[0]), "nChannels": int(Rc.shape[0]),
        "expsys": "Ecog", "expSys": "Ecog",
        "datatype": "Spikes", "dataType": "Spikes",
        "dataID": tag, "dataid": tag,
    }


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


def fit_row(day, group, chs, Rc, bin_ms, threshold, raster_source,
            raster_path_str, n_dropped, tail_lost, log, clog):
    """One grid cell. Rc is the binned whole-brain count raster."""
    tag = f"{day}_awake_{group}_thr{threshold}_bin{bin_ms}_seed{SEED}"
    t0 = time.time()
    R_sub = np.ascontiguousarray(Rc[np.asarray(chs), :])
    n_bins = int(R_sub.shape[1])
    n_events = int(R_sub.sum())
    vt = VARLEY_TABLE1[(day, "awake")]
    row = {
        "day": day, "session": "Session1", "condition": "awake",
        "kind": "threshold_bin_grid", "group": group,
        "n_channels": int(len(chs)), "raster_source": raster_source,
        "raster_path": raster_path_str, "method": "wholebrain_rows",
        "filter": "mne", "ica": False, "threshold": float(threshold),
        "bin_ms": int(bin_ms), "bin_rule": BIN_RULE,
        "seed": int(SEED), "n_events": n_events, "n_bins": n_bins,
        "event_rate_per_ms": (n_events / (n_bins * bin_ms)) if n_bins else float("nan"),
        "exponent_not_estimable": False, "exponent_reason": "",
        "varley_tau": vt[0], "varley_alpha": vt[1],
        "binned_tail_bins_dropped": int(n_dropped),
        "binned_tail_events_lost": int(tail_lost),
    }
    detail = {"tag": tag, "day": day, "condition": "awake",
              "group": group, "seed": SEED, "threshold": threshold,
              "bin_ms": bin_ms, "bin_rule": BIN_RULE,
              "raster_source": raster_source,
              "raster_path": raster_path_str,
              "binned_tail_bins_dropped": int(n_dropped),
              "binned_tail_events_lost": int(tail_lost)}
    if n_bins == 0 or n_events == 0:
        row.update(n_avalanches=0, mean_size=None, max_size=0,
                   mean_duration_ms=None, max_duration_ms=0,
                   exponent_not_estimable=True,
                   exponent_reason="empty raster (0 events)",
                   brestimate_br=None, brestimate_brsimple=None,
                   brestimate_amplitude=None)
        log(f"  {tag}: EMPTY raster, 0 events")
        return row, detail
    asdf2 = asdf2_from_counts(R_sub, bin_ms, tag)
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    durations_bins = np.asarray(av["duration"])
    durations_ms = durations_bins * bin_ms
    row.update(
        n_avalanches=int(len(sizes)),
        mean_size=float(np.mean(sizes)),
        max_size=int(np.max(sizes)),
        mean_duration_ms=float(np.mean(durations_ms)),
        max_duration_ms=int(np.max(durations_ms)),
    )
    detail.update(n_avalanches=int(len(sizes)),
                  mean_size=float(np.mean(sizes)),
                  max_size=int(np.max(sizes)),
                  mean_duration_ms=float(np.mean(durations_ms)),
                  max_duration_ms=int(np.max(durations_ms)))
    t1 = time.time()
    br, _sl, brsimple, amp = nm.brestimate(asdf2)
    row.update(brestimate_br=float(br),
               brestimate_brsimple=float(brsimple),
               brestimate_amplitude=float(amp))
    detail["brestimate"] = {"br": float(br), "brsimple": float(brsimple),
                            "amplitude": float(amp)}
    log(f"  {tag}: n_av={len(sizes)} mean_size={np.mean(sizes):.2f} "
        f"max_size={np.max(sizes)} br={br:.3f} ({time.time() - t1:.1f}s)")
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
    # Fits run on integer sizes and integer durations-in-bins (the
    # duration fit is scale-free in log space; ms = bins x bin_ms).
    size_res = run_pl(log, clog, "size", sizes, SEED)
    dur_res = run_pl(log, clog, "duration", durations_bins, SEED)
    n_fit_size = int(np.count_nonzero(
        (sizes >= size_res["xmin"]) & (sizes <= size_res["xmax"])))
    n_fit_dur = int(np.count_nonzero(
        (durations_bins >= dur_res["xmin"]) & (durations_bins <= dur_res["xmax"])))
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
    # Duration xmin/xmax reported in ms (bins x bin_ms).
    row.update(size_n_fit=n_fit_size, dur_n_fit=n_fit_dur)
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
        alpha=float(dur_res["tau"]),
        alpha_xmin=int(dur_res["xmin"] * bin_ms),
        alpha_xmax=int(dur_res["xmax"] * bin_ms),
        alpha_p_final=float(dur_res["p"]),
        alpha_p_search=float(dur_res["tried"][-1][3]),
        alpha_ks=float(dur_res["ks"]),
        alpha_sigmaTau=float(dur_res["sigmaTau"]),
        alpha_accepted=bool(dur_res["accepted"]),
        alpha_ranges_tested=int(dur_res["ranges_tested"]),
    )
    t1 = time.time()
    sgd = nm.avpropvals((sizes, durations_bins), "sizgivdur",
                        durmin=dur_res["xmin"], durmax=dur_res["xmax"])
    pred = (dur_res["tau"] - 1) / (size_res["tau"] - 1) \
        if size_res["tau"] != 1 else float("nan")
    row.update(
        inv_svz_reg=float(sgd["tau"]), inv_svz_reg_se=float(sgd["sigmaTau"]),
        inv_svz_reg_durmin=int(sgd["durmin"] * bin_ms),
        inv_svz_reg_durmax=int(sgd["durmax"] * bin_ms),
        inv_svz_pred=float(pred),
        exp_rel_pct_diff=float(
            100 * abs(sgd["tau"] - pred) / ((sgd["tau"] + pred) / 2))
        if np.isfinite(pred) else None,
    )
    detail["sizgivdur_reg"] = {"inv_svz": float(sgd["tau"]),
                               "se": float(sgd["sigmaTau"]),
                               "durmin_ms": int(sgd["durmin"] * bin_ms),
                               "durmax_ms": int(sgd["durmax"] * bin_ms),
                               "pred": float(pred)}
    log(f"  {tag}: sizgivdur 1/svz={sgd['tau']:.4f} +- "
        f"{sgd['sigmaTau']:.4f} pred={pred:.4f} ({time.time() - t1:.1f}s)")
    t1 = time.time()
    profiles, prof_durs = nm.avgshapes(av["shape"], durations_bins,
                                       "cutoffs", 3, 2)
    detail["shape_collapse"] = {"n_profiles": len(profiles),
                                "profile_durations_bins": prof_durs}
    if len(profiles) < 2:
        row.update(inv_svz_collapse=None, collapse_error=None,
                   collapse_secondDrv=None, collapse_std=None,
                   collapse_n_profiles=len(profiles))
        detail["shape_collapse"]["reason"] = (
            f"only {len(profiles)} profile(s), collapse not computed")
        log(f"  {tag}: collapse skipped, {len(profiles)} profile(s)")
    else:
        col = nm.avshapecollapse(profiles)
        col_std, col_vals = nm.avshapecollapsestd(profiles, seed=SEED)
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


CSV_COLS = [
    "day", "session", "condition", "kind", "group", "n_channels",
    "raster_source", "raster_path", "method", "filter", "ica",
    "threshold", "bin_ms", "bin_rule", "seed", "n_events", "n_bins",
    "event_rate_per_ms", "n_avalanches", "mean_size", "max_size",
    "mean_duration_ms", "max_duration_ms", "exponent_not_estimable",
    "exponent_reason", "tau", "tau_xmin", "tau_xmax", "tau_p_final",
    "tau_p_search", "tau_ks", "tau_sigmaTau", "tau_accepted",
    "tau_ranges_tested", "size_n_fit", "alpha", "alpha_xmin",
    "alpha_xmax", "alpha_p_final", "alpha_p_search", "alpha_ks",
    "alpha_sigmaTau", "alpha_accepted", "alpha_ranges_tested",
    "dur_n_fit", "inv_svz_reg", "inv_svz_reg_se", "inv_svz_reg_durmin",
    "inv_svz_reg_durmax", "inv_svz_pred", "exp_rel_pct_diff",
    "inv_svz_collapse", "collapse_error", "collapse_secondDrv",
    "collapse_std", "collapse_n_profiles", "brestimate_br",
    "brestimate_brsimple", "brestimate_amplitude", "varley_tau",
    "varley_alpha", "binned_tail_bins_dropped",
    "binned_tail_events_lost",
]
CORE_COLS = [c for c in CSV_COLS if c not in
             ("bin_ms", "bin_rule", "binned_tail_bins_dropped",
              "binned_tail_events_lost")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    clog = os.path.join(OUTDIR, "candidates.jsonl")
    runlog = os.path.join(OUTDIR, "run.log")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log("== threshold x time-bin grid (code-faithful): "
        f"thresholds {THRESHOLDS} bins {BIN_MS} seed {SEED} "
        f"force={args.force}")
    groups = load_groups()
    for name, chs in sorted(groups.items()):
        log(f"group {name}: N={len(chs)}")

    def row_path(day, group, thr, bin_ms):
        return os.path.join(
            OUTDIR, f"{day}_awake_{group}_thr{thr}_bin{bin_ms}_seed{SEED}.json")

    def done(day, group, thr, bin_ms):
        return (not args.force) and os.path.exists(
            row_path(day, group, thr, bin_ms))

    rows = []
    if os.path.exists(JSONL_PATH) and not args.force:
        with open(JSONL_PATH) as f:
            for line in f:
                if line.strip():
                    rows.append(json.loads(line))
        log(f"resumed {len(rows)} rows from {JSONL_PATH}")

    def save_row(row, detail):
        with open(row_path(row["day"], row["group"], row["threshold"],
                           row["bin_ms"]), "w") as f:
            json.dump(detail, f, indent=1)
        rows.append(row)
        with open(JSONL_PATH, "a") as f:
            f.write(json.dumps(row) + "\n")
        with open(CSV_PATH, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CSV_COLS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in CSV_COLS})
        log(f"  SAVED {row['day']} {row['group']} thr{row['threshold']} "
            f"bin{row['bin_ms']} tau={row.get('tau')} "
            f"alpha={row.get('alpha')}")

    # Phase 1: rasters. Build missing thr3/thr5 whole-brain coherence
    # rasters; reuse cached thr4 (and existing thr3) files.
    for day in DAYS:
        for thr in THRESHOLDS:
            rp = raster_path_1ms(day, thr)
            if os.path.exists(rp):
                R = np.load(rp, mmap_mode="r")
                log(f"raster REUSE {day} thr{thr}: shape={R.shape} "
                    f"events={int(R.sum())}")
                del R
                continue
            log(f"raster BUILD {day} thr{thr} ...")
            tb = time.time()
            segs = ra.get_segments(day, filter_method="mne", ica=False,
                                   zscore_mode="session")
            Z = segs["Session1__awake_open"]
            tag = f"{day}_Session1_awake_mne"
            R = ra.wholebrain_raster(Z, "coherence", tag, threshold=thr)
            log(f"raster BUILT {day} thr{thr}: shape={R.shape} "
                f"events={int(R.sum())} ({time.time() - tb:.0f}s)")
            del segs, Z, R

    # Phase 2: grid fits (ours_port rasters throughout).
    for day in DAYS:
        for thr in THRESHOLDS:
            rp = raster_path_1ms(day, thr)
            R1 = np.load(rp)
            log(f"== GRID {day} thr{thr} raster shape={R1.shape} "
                f"events={int(R1.sum())}")
            for bin_ms in BIN_MS:
                if bin_ms == 1:
                    Rb, n_drop, tail_lost = R1.astype(np.int16), 0, 0
                else:
                    Rb, n_drop, tail_lost = bin_raster_counts(R1, bin_ms)
                log(f"  bin {bin_ms}ms: shape={Rb.shape} "
                    f"events={int(Rb.sum())} dropped_bins={n_drop} "
                    f"tail_events_lost={tail_lost}")
                for gname in GROUPS:
                    if done(day, gname, thr, bin_ms):
                        log(f"  SKIP done {day} {gname} thr{thr} "
                            f"bin{bin_ms}")
                        continue
                    row, det = fit_row(day, gname, groups[gname], Rb,
                                       bin_ms, thr, "ours_port", rp,
                                       n_drop, tail_lost, log, clog)
                    save_row(row, det)
                del Rb
            del R1

    # Phase 3: Varley-raster threshold-4/bin-1 anchor rows for 0730PF.
    if os.path.exists(CORE_CSV):
        with open(CORE_CSV) as f:
            core = list(csv.DictReader(f))
        for crow in core:
            if (crow["day"] == "20120730PF" and crow["condition"] == "awake"
                    and crow["kind"] == "primary"
                    and crow["group"] in GROUPS
                    and int(crow["seed"]) == SEED):
                tag = (f"20120730PF_awake_{crow['group']}_thr4.0_bin1_"
                       f"seed{SEED}_varley")
                apath = os.path.join(OUTDIR, f"{tag}.json")
                if os.path.exists(apath) and not args.force:
                    log(f"  SKIP anchor done {crow['group']}")
                    continue
                row = {k: crow.get(k) for k in CORE_COLS}
                row["kind"] = "reference_varley_raster"
                row["bin_ms"] = 1
                row["bin_rule"] = BIN_RULE
                row["binned_tail_bins_dropped"] = 0
                row["binned_tail_events_lost"] = 0
                # Recompute n_fit from the core CSV (already there).
                rows.append(row)
                with open(apath, "w") as f:
                    json.dump({"tag": tag, "ingested_from": CORE_CSV,
                               "row": row}, f, indent=1)
                with open(JSONL_PATH, "a") as f:
                    f.write(json.dumps(row) + "\n")
                with open(CSV_PATH, "w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=CSV_COLS)
                    w.writeheader()
                    for r in rows:
                        w.writerow({k: r.get(k) for k in CSV_COLS})
                log(f"  ANCHOR {crow['group']} varley thr4/bin1 "
                    f"tau={row.get('tau')} alpha={row.get('alpha')}")

    # Phase 4: verification -- thr4/bin1 ours rows vs core CSV.
    log("== VERIFICATION: thr4/bin1 ours_port rows vs core CSV")
    with open(CORE_CSV) as f:
        core = {(r["day"], r["condition"], r["group"]): r
                for r in csv.DictReader(f)
                if r["kind"] == "primary" and int(r["seed"]) == SEED}
    max_dt, max_da = 0.0, 0.0
    n_checked = 0
    for r in rows:
        if (r["kind"] == "threshold_bin_grid" and r["threshold"] == 4.0
                and r["bin_ms"] == 1 and r["raster_source"] == "ours_port"):
            key = (r["day"], "awake", r["group"])
            c = core.get(key)
            if c is None:
                log(f"  {key}: no core row (new row, e.g. 0730 FPN/FTN)")
                continue
            if r.get("tau") is None or not c.get("tau"):
                log(f"  {key}: not estimable in one source, skip")
                continue
            dt = abs(float(r["tau"]) - float(c["tau"]))
            da = abs(float(r["alpha"]) - float(c["alpha"]))
            max_dt, max_da = max(max_dt, dt), max(max_da, da)
            n_checked += 1
            log(f"  {key}: dtau={dt:.4f} dalpha={da:.4f}")
    log(f"  verification: {n_checked} rows compared, "
        f"max |dtau|={max_dt:.4f} max |dalpha|={max_da:.4f}")
    log(f"== ALL DONE in {time.time() - t0:.0f}s; "
        f"{len(rows)} rows in {CSV_PATH}")


if __name__ == "__main__":
    main()
