"""ICA-component-removal sensitivity test (hand-ICA hypothesis).

Question: does Varley's hand-done ICA step explain the Table 1 gap?
Varley ran ICA BY HAND in EEGLAB (runica, 128 comps, ~4 removed per
scan by eye as "brief bursts of high-frequency noise"). Which components
were removed is unpublished and unrecoverable. Our pipeline used ICA
OFF; the pilot's automated FastICA on/off test moved tau by only 0.06,
but it never varied WHICH components get removed. This test varies the
removal set under the code-faithful fit (scripts/ncc_matlab.py).

Method (per day, awake-open only, whole-brain 128; FPN/FTN also on
20120730PF, taken as rows from the same whole-brain raster):
  1. Load Session1 only, MNE filter 1-120 Hz + 50-250 Hz notches,
     per-channel z-score over the session (filter_session_mne, same as
     the reference run), cut awake-open (AwakeEyesOpened-Start/End).
  2. Fit FastICA(n_components=128, random_state=0, max_iter=500,
     tol=1e-4, whiten='unit-variance') on a random 100,000-point
     subsample of the FULL filtered Session1 (seed 0, same as the
     pilot's apply_ica in scripts/pipeline.py). Fitting on the session,
     not the segment, matches Varley (ICA on the scan, then cut) and
     the pilot. Transform the awake segment only.
  3. Rank the 128 components on the AWAKE-SEGMENT sources by three
     rules: (a) power above 100 Hz / power below 30 Hz (rfft over the
     full segment), (b) kurtosis (scipy, Fisher), (c) max 1-s
     peak-to-peak amplitude. Rankings are saved per day.
  4. Removal sets (rebuild raster + refit for each): baseline (remove
     0); top 4 by (a); top 4 by (b); top 4 by (c); top 2 by (a);
     top 8 by (a); five random sets of 4 (seeds 1-5, default_rng(seed)
     .choice(128, 4, replace=False)); union and intersection of the
     three top-4 sets (skipped if identical to an existing set or,
     for intersection, empty). Zero the removed source rows, inverse
     transform the segment, rebuild the whole-brain coherence raster
     (threshold 4 SD, R 0.75, 1-ms bins), fit with the code-faithful
     fit_row from run_core_codefaithful_beast (plparams size+duration,
     seed 12345, sizgivdur, shape collapse, brestimate).
  5. Baseline verification: the rebuilt remove-0 raster must match
     the cached threshold-4 raster event count (20120730PF 147,476;
     20120802PF 144,444) and the known ours-port tau (2.195 / 2.259).

Outputs (on Beast):
  outputs/ica_removal_sensitivity.csv (one row per day/group/set)
  outputs/ica_removal_sensitivity.jsonl (same rows, append-only)
  outputs/ica_removal_rankings_<day>.csv (128 components x 3 rules)
  ncc_matlab_runs/ica_removal/<day>_<group>_<set>_seed12345.json
  ncc_matlab_runs/ica_removal/rasters/<day>_<set>.npy
  ncc_matlab_runs/ica_removal/run.log
Resume: sets whose per-row JSON already exists are skipped unless
--force is passed.

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_ica_removal_beast.py > ncc_matlab_runs/ica_removal/run.log 2>&1 &
"""
import argparse
import csv
import io
import json
import os
import sys
import time
import warnings
import zipfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import ncc_matlab as nm  # noqa: F401  (imported for parity; fit via core)
import run_core_codefaithful_beast as core
from pipeline import filter_session_mne, coherence_raster
from scipy.io import loadmat
from scipy.stats import kurtosis

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "ncc_matlab_runs", "ica_removal")
RASTERDIR = os.path.join(OUTDIR, "rasters")
CACHE = os.path.join(BASE, "outputs", "cache")
ALT = os.path.join(BASE, "outputs", "alternative_sets")
CSV_PATH = os.path.join(BASE, "outputs", "ica_removal_sensitivity.csv")
JSONL_PATH = os.path.join(BASE, "outputs", "ica_removal_sensitivity.jsonl")
RANK_CSV = os.path.join(BASE, "outputs", "ica_removal_rankings_{day}.csv")

SEED = 12345
DAYS = ["20120730PF", "20120802PF"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip"}
VARLEY_TABLE1 = {("20120730PF", "awake"): (2.834, 3.679),
                 ("20120802PF", "awake"): (2.484, 4.783)}
# Baseline verification: cached thr4 whole-brain raster event counts
# (section 10.2) and known ours-port code-faithful tau (section 10.2).
BASELINE_EVENTS = {"20120730PF": 147476, "20120802PF": 144444}
BASELINE_TAU = {"20120730PF": 2.195, "20120802PF": 2.259}
SET_FILES = {"FPN-noPCC": "ALT-B_FPN-noPCC.csv",
             "FTN-noPCC": "ALT-B_FTN-noPCC.csv"}
# Groups per day: whole-brain is the question; FPN/FTN rows (from the
# same whole-brain raster) only on the primary day.
GROUPS_PER_DAY = {"20120730PF": ["whole128", "FPN-noPCC", "FTN-noPCC"],
                  "20120802PF": ["whole128"]}


def logline(path, msg):
    with open(path, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


def load_session1(zip_path):
    """Load Session1 only (X float32 (128,T), conditions dict)."""
    zf = zipfile.ZipFile(zip_path)
    sess = sorted({"/".join(n.split("/")[:-1]) for n in zf.namelist()
                   if n.endswith("Condition.mat")})
    sess1 = [s for s in sess if s.split("/")[-1] == "Session1"]
    assert len(sess1) == 1, f"Session1 not unique in {zip_path}: {sess}"
    sess = sess1[0]
    names = {n.split("/")[-1]: n for n in zf.namelist()
             if n.startswith(sess + "/")}
    cond = loadmat(io.BytesIO(zf.read(names["Condition.mat"])))
    labels = [str(x[0]) for x in cond["ConditionLabel"].flatten()]
    index = cond["ConditionIndex"].flatten().astype(int)
    conds = {lab: int(ix) for lab, ix in zip(labels, index)}
    chans = []
    for c in range(1, 129):
        m = loadmat(io.BytesIO(zf.read(names[f"ECoG_ch{c}.mat"])))
        chans.append(m[f"ECoGData_ch{c}"].flatten().astype(np.float64))
    X = np.vstack(chans).astype(np.float32)
    return X, conds


def load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in SET_FILES.items():
        chs = []
        with open(os.path.join(ALT, fn)) as f:
            r = csv.DictReader(f)
            for row in r:
                chs.append(int(row["channel"]) - 1)
        groups[name] = np.sort(np.array(chs, dtype=int))
    return groups


def rank_components(S):
    """Rank 128 sources on the segment. Returns dict of arrays + ranks."""
    n_ch, T = S.shape
    # (a) hi/lo power ratio: rfft over the full segment.
    spec = np.abs(np.fft.rfft(S, axis=1)) ** 2
    freqs = np.fft.rfftfreq(T, d=1.0 / 1000.0)
    lo = spec[:, freqs < 30].sum(axis=1)
    hi = spec[:, freqs > 100].sum(axis=1)
    ratio = hi / np.maximum(lo, 1e-30)
    # (b) kurtosis (Fisher, scipy default).
    kurt = kurtosis(S, axis=1)
    # (c) max 1-s peak-to-peak.
    nwin = T // 1000
    Sw = S[:, :nwin * 1000].reshape(n_ch, nwin, 1000)
    ptp = (Sw.max(axis=2) - Sw.min(axis=2)).max(axis=1)
    return {"ratio": ratio, "kurtosis": kurt, "ptp": ptp}


def topk(values, k):
    return sorted(np.argsort(values)[-k:].tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--days", nargs="+", default=DAYS)
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(RASTERDIR, exist_ok=True)
    clog = os.path.join(OUTDIR, "candidates.jsonl")
    runlog = os.path.join(OUTDIR, "run.log")
    log = lambda m: logline(runlog, m)  # noqa: E731
    t0 = time.time()
    log("== ICA removal sensitivity (hand-ICA hypothesis): "
        f"days {args.days} seed {SEED} force={args.force}")
    groups = load_groups()
    for name, chs in sorted(groups.items()):
        log(f"group {name}: N={len(chs)}")

    rows = []
    if os.path.exists(JSONL_PATH) and not args.force:
        with open(JSONL_PATH) as f:
            for line in f:
                if line.strip():
                    rows.append(json.loads(line))
        log(f"resumed {len(rows)} rows from {JSONL_PATH}")

    def row_path(day, group, setname):
        return os.path.join(OUTDIR, f"{day}_{group}_{setname}_seed{SEED}.json")

    def save_row(row, detail):
        with open(row_path(row["day"], row["group"],
                           row["ica_set"]), "w") as f:
            json.dump(detail, f, indent=1)
        rows.append(row)
        with open(JSONL_PATH, "a") as f:
            f.write(json.dumps(row) + "\n")
        with open(CSV_PATH, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CSV_COLS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in CSV_COLS})
        log(f"  SAVED {row['day']} {row['group']} {row['ica_set']} "
            f"n_removed={row['ica_n_removed']} tau={row.get('tau')} "
            f"alpha={row.get('alpha')}")

    for day in args.days:
        log(f"== day {day}")
        zpath = os.path.join(DATA, DAY_FILES[day])
        X, conds = load_session1(zpath)
        log(f"  Session1 loaded: X={X.shape} "
            f"labels={sorted(conds)}")
        Zfull = filter_session_mne(X, fs=1000, zscore=True)
        del X
        log(f"  MNE filtered full session: {Zfull.shape}")
        a = max(0, int(conds["AwakeEyesOpened-Start"]))
        b = min(Zfull.shape[1], int(conds["AwakeEyesOpened-End"]))
        Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
        log(f"  awake-open segment: {Zseg.shape} ({Zseg.shape[1]/1000:.1f}s)")
        # --- FastICA fit on the full filtered session (pilot settings).
        from sklearn.decomposition import FastICA
        from sklearn.exceptions import ConvergenceWarning
        rng = np.random.default_rng(0)
        Tfull = Zfull.shape[1]
        idx = rng.choice(Tfull, size=min(100000, Tfull),
                         replace=False) if Tfull > 100000 else np.arange(Tfull)
        ica = FastICA(n_components=128, random_state=0, max_iter=500,
                      tol=1e-4, whiten="unit-variance")
        t1 = time.time()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            ica.fit(Zfull[:, idx].T)
        converged = not any(issubclass(w.category, ConvergenceWarning)
                            for w in caught)
        log(f"  FastICA fitted on {len(idx)}-point subsample "
            f"(seed 0): converged={converged} ({time.time()-t1:.0f}s)")
        del Zfull
        Sseg = ica.transform(Zseg.T).T  # (128, Tseg) sources
        log(f"  segment sources: {Sseg.shape}")
        # --- Rankings on the awake-segment sources.
        rk = rank_components(Sseg)
        order_a = np.argsort(-rk["ratio"])
        order_b = np.argsort(-rk["kurtosis"])
        order_c = np.argsort(-rk["ptp"])
        rank_of = {}
        for key, order in (("a", order_a), ("b", order_b), ("c", order_c)):
            for pos, comp in enumerate(order):
                rank_of.setdefault(int(comp), {})[key] = pos + 1
        with open(RANK_CSV.format(day=day), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["component", "hi_lo_ratio", "rank_a",
                        "kurtosis", "rank_b", "ptp", "rank_c"])
            for c in range(128):
                w.writerow([c, float(rk["ratio"][c]), rank_of[c]["a"],
                            float(rk["kurtosis"][c]), rank_of[c]["b"],
                            float(rk["ptp"][c]), rank_of[c]["c"]])
        log(f"  rankings saved: {RANK_CSV.format(day=day)}")
        top4a, top4b, top4c = topk(rk["ratio"], 4), topk(rk["kurtosis"], 4), topk(rk["ptp"], 4)
        top2a, top8a = topk(rk["ratio"], 2), topk(rk["ratio"], 8)
        union = sorted(set(top4a) | set(top4b) | set(top4c))
        inter = sorted(set(top4a) & set(top4b) & set(top4c))
        log(f"  top4 (a) hi/lo: {top4a}")
        log(f"  top4 (b) kurtosis: {top4b}")
        log(f"  top4 (c) ptp: {top4c}")
        log(f"  top2 (a): {top2a}; top8 (a): {top8a}")
        log(f"  union top4s: {union}; intersection top4s: {inter}")
        sets = [("baseline_remove0", []),
                ("top4_hilo", top4a),
                ("top4_kurtosis", top4b),
                ("top4_ptp", top4c),
                ("top2_hilo", top2a),
                ("top8_hilo", top8a)]
        for s in range(1, 6):
            r = np.random.default_rng(s)
            sets.append((f"random4_seed{s}",
                         sorted(r.choice(128, size=4, replace=False).tolist())))
        seen = {tuple(v) for _, v in sets}
        if tuple(union) not in seen:
            sets.append(("union_top4s", union))
            seen.add(tuple(union))
        else:
            log("  union == an existing set, skipped as duplicate")
        if inter and tuple(inter) not in seen:
            sets.append(("intersection_top4s", inter))
        elif not inter:
            log("  intersection empty (= baseline), skipped")
        else:
            log("  intersection == an existing set, skipped as duplicate")
        for sname, removed in sets:
            log(f"  -- set {sname}: remove {removed}")
            pending = [g for g in GROUPS_PER_DAY[day]
                       if args.force or not os.path.exists(
                           row_path(day, g, sname))]
            if not pending:
                log(f"  SKIP set {sname}: all groups done")
                continue
            # Build (or reuse) the whole-brain raster once per set.
            rpath = os.path.join(RASTERDIR, f"{day}_{sname}.npy")
            if os.path.exists(rpath) and not args.force:
                R_full = np.load(rpath)
                log(f"  raster REUSE {sname}: shape={R_full.shape} "
                    f"events={int(R_full.sum())}")
            else:
                Sc = Sseg.copy()
                if removed:
                    Sc[np.asarray(removed), :] = 0.0
                Zc = ica.inverse_transform(Sc.T).T
                del Sc
                tb = time.time()
                R_full = coherence_raster(
                    np.ascontiguousarray(Zc, dtype=np.float64),
                    threshold=4.0, R=0.75)
                del Zc
                np.save(rpath, R_full)
                log(f"  raster BUILT {sname}: shape={R_full.shape} "
                    f"events={int(R_full.sum())} ({time.time()-tb:.0f}s)")
            if sname == "baseline_remove0":
                exp_ev = BASELINE_EVENTS[day]
                log(f"  BASELINE CHECK {day}: rebuilt events="
                    f"{int(R_full.sum())} cached={exp_ev} "
                    f"delta={int(R_full.sum()) - exp_ev}")
            for gname in GROUPS_PER_DAY[day]:
                if gname not in pending:
                    log(f"  SKIP done {day} {gname} {sname}")
                    continue
                row, det = core.fit_row(
                    day, "Session1", "awake", "ica_removal", gname,
                    groups[gname], R_full, "ours_port_ica_removed",
                    rpath, SEED, log, clog, do_full=True)
                row["ica"] = True
                row["ica_set"] = sname
                row["ica_removed"] = json.dumps(removed)
                row["ica_n_removed"] = len(removed)
                det["ica_set"] = sname
                det["ica_removed"] = removed
                det["ica_rankings"] = RANK_CSV.format(day=day)
                if sname == "baseline_remove0" and gname == "whole128":
                    log(f"  BASELINE CHECK {day}: tau={row.get('tau')} "
                        f"known={BASELINE_TAU[day]} "
                        f"delta={(row.get('tau') or float('nan')) - BASELINE_TAU[day]:.4f}")
                save_row(row, det)
            del R_full
        del Sseg, Zseg, ica
    log(f"== ALL DONE in {time.time() - t0:.0f}s; {len(rows)} rows in {CSV_PATH}")


CSV_COLS = [
    "day", "session", "condition", "kind", "group", "n_channels",
    "raster_source", "raster_path", "method", "filter", "ica",
    "ica_set", "ica_removed", "ica_n_removed",
    "threshold", "seed", "n_events", "n_bins",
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
    "varley_alpha",
]

if __name__ == "__main__":
    main()
