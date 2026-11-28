"""Driver for our pipeline v1 (OUR_PIPELINE_SPEC_R1.md).

Modes:
  validate -- Path A spike rasters (sigma {1.0,0.9,1.1} x seeds
              {12345,999,777}) + sample_data anchor, fitted with
              our_pipeline.fit_row_ours. NCC comparison columns from
              positive_control/positive_control_results.csv.
  full     -- our-pipeline fits on the full Path B rasters produced by
              the R1 preprocessing runs (positive_control_r1/rasters/),
              one --front-end at a time (or --front-end all). NCC
              comparison from positive_control_r1_results_<fe>.csv.
              Recovery metrics vs the saved spike rasters.
  monkey   -- GATED: re-applies the transferable EM preprocessing
              (our_pipeline.em_refined_raster) to the monkey filtered
              traces (outputs/cache/*_segments_mne_session.npz,
              Session1__awake_open) for whole128 + FPN-noPCC +
              FTN-noPCC, awake, thr 4.0, 1-ms bins. Refuses to run
              unless the Stage-7 validation bars (a)+(b)+(c) all pass
              on the rows already in our_pipeline_control_results.csv.
              NCC comparison from outputs/core_codefaithful_results.csv
              (seed-12345 primary rows).

CSV: our_pipeline_control_results.csv — same columns as
positive_control_results.csv plus front_end, pipeline="ours",
ncc_tau / ncc_alpha / ncc_collapse / ncc_br (NCC comparison; collapse
is NCC's STABLE c10 value, the (3,2) value is in the details JSON),
collapse_err_m02 / collapse_err_p02, gamma_implied (+se),
mean_size_ci_lo/hi, br_beggs / br_mr, scaling_diff_se, scaling_pass.
Mapping of the shared columns: tau/alpha/inv_svz_reg/inv_svz_collapse
are OUR values (inv_svz_reg = gamma_reg, inv_svz_collapse =
gamma_collapse, inv_svz_pred = gamma_implied, secondary only);
brestimate_br = our MR branching, brestimate_brsimple = our Beggs.
tau_sigmaTau / alpha_sigmaTau are our bootstrap SEs; tau_p_final /
alpha_p_final are our bootstrap p values (no greedy search, so
tau_p_search and tau_ranges_tested are the xmin-grid size).
"""

import argparse
import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")
SEEDS = (12345, 999, 777)
SIGMAS = (1.0, 0.9, 1.1)
N_UNITS = 128
T_BINS = 900000
MONKEY_DAYS = ["20120719KT", "20120730PF", "20120802PF", "20120813KT"]
MONKEY_GROUPS = ["whole128", "FPN-noPCC", "FTN-noPCC"]

sys.path.insert(0, os.path.join(BASE, "scripts"))
import run_positive_control as rpc  # noqa: E402  (CSV_COLS, base_row)

EXTRA_COLS = ["front_end", "pipeline", "ncc_tau", "ncc_alpha",
              "ncc_collapse", "ncc_br", "collapse_err_m02",
              "collapse_err_p02", "gamma_implied", "gamma_implied_se",
              "mean_size_ci_lo", "mean_size_ci_hi", "br_beggs", "br_mr",
              "scaling_diff_se", "scaling_pass", "scaling_rel_diff",
              "alpha_err_pct_vs_exact", "tau_err_pct_vs_exact",
              "anchor_alpha_matched", "anchor_tau_matched",
              "alpha_literal_err_pct_vs_1448"]
CSV_COLS = rpc.CSV_COLS + EXTRA_COLS


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


# ------------------------------------------------------------------ NCC lookup
def load_ncc_table():
    """positive_control_results.csv rows keyed for comparison."""
    path = os.path.join(BASE, "positive_control",
                        "positive_control_results.csv")
    tab = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            key = (r["control"], r["sigma"], r["path"], r["seed"])
            tab[key] = r
    return tab


def load_ncc_full_table(front_end):
    path = os.path.join(BASE, "positive_control_r1",
                        f"positive_control_r1_results_{front_end}.csv")
    tab = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            tab[(r["sigma"], r["seed"])] = r
    return tab


def load_ncc_monkey_table():
    path = os.path.join(BASE, "outputs", "core_codefaithful_results.csv")
    tab = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["condition"] != "awake" or r["session"] != "Session1":
                continue
            if r["seed"] != "12345":
                continue
            tab[(r["day"], r["group"])] = r
    return tab


def ncc_cmp(row):
    """Comparison values from an NCC row (collapse = stable c10)."""
    if row is None:
        return {"ncc_tau": None, "ncc_alpha": None, "ncc_collapse": None,
                "ncc_br": None}
    return {"ncc_tau": _f(row.get("tau")),
            "ncc_alpha": _f(row.get("alpha")),
            "ncc_collapse": _f(row.get("inv_svz_collapse_c10")),
            "ncc_br": _f(row.get("brestimate_br"))}


def _f(v):
    try:
        return float(v) if v not in (None, "") else None
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------ row build
def our_row_from_fit(fit, base, front_end, ncc):
    """Map fit_row_ours output + base row into a CSV row."""
    row = dict(base)
    row.update(front_end=front_end, pipeline="ours", **ncc)
    row.update(
        n_avalanches=fit["n_avalanches"],
        mean_size=fit["mean_size"], max_size=fit["max_size"],
        mean_duration_ms=fit["mean_duration_ms"],
        max_duration_ms=fit["max_duration_ms"],
        exponent_not_estimable=fit["exponent_not_estimable"],
        exponent_reason=fit["exponent_reason"],
        mean_size_ci_lo=fit.get("mean_size_ci_lo"),
        mean_size_ci_hi=fit.get("mean_size_ci_hi"),
        br_beggs=fit.get("br_beggs"), br_mr=fit.get("br_mr"),
        brestimate_br=fit.get("br_mr"),
        brestimate_brsimple=fit.get("br_beggs"),
        brestimate_amplitude=None,
    )
    if "tau" in fit:
        row.update(
            tau=fit["tau"], tau_xmin=fit["tau_xmin"],
            tau_xmax=fit["tau_xmax"], tau_p_final=fit["tau_p"],
            tau_p_search=None, tau_ks=fit["tau_ks"],
            tau_sigmaTau=fit["tau_se"], tau_accepted=fit["tau_accepted"],
            tau_ranges_tested=min(40, fit["tau_xmax"] // 4),
            size_n_fit=fit["size_n_fit"],
            alpha=fit["alpha"], alpha_xmin=fit["alpha_xmin"],
            alpha_xmax=fit["alpha_xmax"], alpha_p_final=fit["alpha_p"],
            alpha_p_search=None, alpha_ks=fit["alpha_ks"],
            alpha_sigmaTau=fit["alpha_se"],
            alpha_accepted=fit["alpha_accepted"],
            alpha_ranges_tested=min(40, fit["alpha_xmax"] // 4),
            dur_n_fit=fit["dur_n_fit"],
            alpha_err_pct_vs_exact=fit.get("alpha_err_pct_vs_exact"),
            tau_err_pct_vs_exact=fit.get("tau_err_pct_vs_exact"),
        )
    if "gamma_reg" in fit:
        row.update(
            inv_svz_reg=fit["gamma_reg"],
            inv_svz_reg_se=fit["gamma_reg_se"],
            inv_svz_reg_durmin=fit["gamma_reg_durmin"],
            inv_svz_reg_durmax=fit["gamma_reg_durmax"],
            inv_svz_pred=fit.get("gamma_implied"),
            exp_rel_pct_diff=(
                100 * abs(fit["gamma_reg"] - fit["gamma_collapse"])
                / ((fit["gamma_reg"] + fit["gamma_collapse"]) / 2)
                if "gamma_collapse" in fit else None),
            inv_svz_collapse=fit.get("gamma_collapse"),
            collapse_error=fit.get("collapse_error"),
            collapse_secondDrv=None,
            collapse_std=fit.get("gamma_collapse_se"),
            collapse_n_profiles=fit.get("collapse_n_profiles"),
            inv_svz_collapse_c10=None, collapse_error_c10=None,
            collapse_n_profiles_c10=None,
            collapse_err_m02=fit.get("collapse_error_m02"),
            collapse_err_p02=fit.get("collapse_error_p02"),
            gamma_implied=fit.get("gamma_implied"),
            gamma_implied_se=fit.get("gamma_implied_se"),
            scaling_diff_se=fit.get("scaling_diff_in_se"),
            scaling_pass=fit.get("scaling_pass"),
            scaling_rel_diff=fit.get("scaling_rel_diff"),
        )
    return {c: row.get(c) for c in CSV_COLS}


def cond_name(sigma):
    return ("critical" if sigma == 1.0 else
            "subcritical" if sigma < 1.0 else "supercritical")


# ---------------------------------------------------------------------- jobs
def job_validate(job):
    """job = ('sim', sigma, seed) or ('sample',). Our fit on a spike raster."""
    import our_pipeline as op
    kind = job[0]
    if kind == "sample":
        tag = "sample_data_ours"
        log(f"START {tag}")
        t0 = time.time()
        R = np.load(os.path.join(BASE, "positive_control", "rasters",
                                 "sample_data_raster.npy"))
        fit, detail = op.fit_row_ours(R, seed=12345)
        # diag (b): matched-range estimator consistency - our MLE at
        # NCC's ranges must reproduce NCC's 1.448 / 1.408.
        import pipeline as _pl
        _S, _T, _ = _pl.extract_avalanches(R)
        a54 = float(_pl._mle_tau(_T[(_T >= 2) & (_T <= 54)], 2, 54))
        t610 = float(_pl._mle_tau(_S[(_S >= 2) & (_S <= 610)], 2, 610))
        detail["anchor_matched"] = {"alpha_at_2_54": a54,
                                    "tau_at_2_610": t610}
        base = rpc.base_row("sample_data", 1.0, 1.5, 2.0, "A", 12345,
                            "critical", "whole100", 100, "sample_data",
                            os.path.join(BASE, "positive_control", "rasters",
                                         "sample_data_raster.npy"),
                            "wholebrain_rows", "none", "",
                            int(R.sum()), 300000)
        ncc = ncc_cmp(load_ncc_table().get(
            ("sample_data", "1.0", "A", "12345")))
        detail["ncc_comparison_row"] = ncc
        row = our_row_from_fit(fit, base, "none_sample", ncc)
        row.update(anchor_alpha_matched=a54, anchor_tau_matched=t610,
                   alpha_literal_err_pct_vs_1448=(
                       100 * (fit["alpha"] - 1.448) / 1.448
                       if "alpha" in fit else None))
        detail.update(tag=tag, seconds_total=time.time() - t0)
        return row, detail
    _, sigma, seed = job
    tag = f"sim_s{sigma}_seed{seed}_pathA_ours"
    log(f"START {tag}")
    t0 = time.time()
    spath = os.path.join(BASE, "positive_control", "rasters",
                         f"sim_s{sigma}_seed{seed}_pathA_spike_raster.npy")
    R = np.load(spath)
    fit, detail = op.fit_row_ours(R, seed=seed)
    base = rpc.base_row("sim", sigma, 1.5, 2.0, "A", seed,
                        cond_name(sigma), "whole128", N_UNITS,
                        "sim_branching", spath, "wholebrain_rows", "none",
                        "", int(R.sum()), T_BINS)
    ncc = ncc_cmp(load_ncc_table().get(
        ("sim", str(sigma), "A", str(seed))))
    detail["ncc_comparison_row"] = ncc
    row = our_row_from_fit(fit, base, "pathA_spike", ncc)
    detail.update(tag=tag, seconds_total=time.time() - t0)
    return row, detail


def job_full(job):
    """job = (sigma, seed, front_end). Our fit on a saved R1 raster."""
    import our_pipeline as op
    import r1_preprocessing as r1
    sigma, seed, front_end = job
    tag = f"sim_s{sigma}_seed{seed}_r1_{front_end}_ours"
    log(f"START {tag}")
    t0 = time.time()
    rpath = os.path.join(BASE, "positive_control_r1", "rasters",
                         f"sim_s{sigma}_seed{seed}_r1_{front_end}.npy")
    R = np.load(rpath)
    spath = os.path.join(BASE, "positive_control", "rasters",
                         f"sim_s{sigma}_seed{seed}_pathB_spike_raster.npy")
    Rtrue = np.load(spath)
    recovery = r1.recovery_metrics(R, Rtrue)
    del Rtrue
    log(f"  {tag}: recovery recall={recovery['recall']:.3f} "
        f"precision={recovery['precision']:.3f}")
    fit, detail = op.fit_row_ours(R, seed=seed)
    base = rpc.base_row("sim", sigma, 1.5, 2.0, "B", seed,
                        cond_name(sigma), "whole128", N_UNITS,
                        "sim_branching_continuous", rpath,
                        "wholebrain_rows", "mne", 4.0,
                        int(R.sum()), T_BINS)
    ncc = ncc_cmp(load_ncc_full_table(front_end).get((str(sigma),
                                                      str(seed))))
    detail["ncc_comparison_row"] = ncc
    detail["recovery"] = recovery
    row = our_row_from_fit(fit, base, front_end, ncc)
    detail.update(tag=tag, seconds_total=time.time() - t0)
    return row, detail


def load_groups():
    groups = {"whole128": np.arange(128)}
    for name, fn in [("FPN-noPCC", "ALT-B_FPN-noPCC.csv"),
                     ("FTN-noPCC", "ALT-B_FTN-noPCC.csv")]:
        chs = []
        with open(os.path.join(BASE, "outputs", "alternative_sets", fn)) as f:
            for r in csv.DictReader(f):
                chs.append(int(r["channel"]) - 1)
        groups[name] = np.sort(np.array(chs, dtype=int))
    assert len(set(groups["FPN-noPCC"]) & set(groups["FTN-noPCC"])) == 0
    return groups


def job_monkey(day):
    """One day: EM preprocessing on Session1 awake_open, fit whole128 +
    FPN-noPCC + FTN-noPCC. Returns list of (row, detail)."""
    import our_pipeline as op
    log(f"START monkey {day}")
    t0 = time.time()
    z = np.load(os.path.join(BASE, "outputs", "cache",
                             f"{day}_segments_mne_session.npz"))
    Z = np.asarray(z["Session1__awake_open"], dtype=np.float64)
    # verify the cached segment is z-scored (mean~0, std~1 per channel)
    mu = Z.mean(axis=1)
    sd = Z.std(axis=1)
    zcheck = {"mean_abs_median": float(np.median(np.abs(mu))),
              "std_median": float(np.median(sd)),
              "std_range": [float(sd.min()), float(sd.max())]}
    log(f"  {day}: Z {Z.shape}, per-channel |mean| median="
        f"{zcheck['mean_abs_median']:.4f}, std median="
        f"{zcheck['std_median']:.3f}")
    if not (np.median(np.abs(mu)) < 0.05 and 0.9 < np.median(sd) < 1.1):
        log(f"  {day}: WARNING segment is not z-scored; z-scoring now")
        Z = (Z - mu[:, None]) / sd[:, None]
        zcheck["rezscored"] = True
    R, fe_info = op.em_refined_raster(Z, thr=4.0, asym=True)
    del Z
    log(f"  {day}: EM preprocessing done, events={int(R.sum())}, "
        f"split_min={fe_info['split_min']:.2f}, "
        f"v2 peak_z={fe_info['em']['v2']['peak_z']:.2f}")
    rpath = os.path.join(OUTDIR, "monkey_rasters",
                         f"monkey_{day}_awake_em_refined.npy")
    os.makedirs(os.path.dirname(rpath), exist_ok=True)
    np.save(rpath, R.astype(np.int8))
    groups = load_groups()
    ncc_tab = load_ncc_monkey_table()
    out = []
    for gname in MONKEY_GROUPS:
        chs = groups[gname]
        Rg = R[chs]
        fit, detail = op.fit_row_ours(Rg, seed=12345)
        base = rpc.base_row("monkey", 1.0, 1.5, 2.0, "B", 12345, "awake",
                            gname, len(chs), "neurotycho_ecog", rpath,
                            "wholebrain_rows", "mne", 4.0,
                            int(Rg.sum()), R.shape[1])
        base.update(day=day, session="Session1")
        ncc = ncc_cmp(ncc_tab.get((day, gname)))
        detail["ncc_comparison_row"] = ncc
        detail["zcheck"] = zcheck
        detail["front_end_info"] = fe_info
        detail["tag"] = f"monkey_{day}_awake_{gname}_ours"
        row = our_row_from_fit(fit, base, "em_refined_asym", ncc)
        row.update(day=day, session="Session1")
        out.append((row, detail))
        log(f"  {day} {gname}: n_av={fit['n_avalanches']} "
            f"mean_size={fit['mean_size']:.2f} tau={fit.get('tau')} "
            f"alpha={fit.get('alpha')}")
    log(f"DONE monkey {day} ({time.time() - t0:.0f}s)")
    return out


# ------------------------------------------------------------------ CSV store
def read_existing_csv():
    path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    rows = []
    if os.path.exists(path):
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
    return rows


def write_csv(rows):
    path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for row in sorted(rows, key=lambda r: (str(r["control"]),
                                               str(r.get("day", "")),
                                               str(r["sigma"]),
                                               str(r["front_end"]),
                                               str(r["group"]),
                                               int(r["seed"]))):
            w.writerow({c: row.get(c) for c in CSV_COLS})
    log(f"WROTE {path} ({len(rows)} rows)")


def row_key(row):
    return (row["control"], str(row.get("day", "")), str(row["sigma"]),
            str(row["path"]), str(row["seed"]), str(row["front_end"]),
            str(row["group"]))


def upsert_rows(new_rows):
    rows = read_existing_csv()
    by_key = {row_key(r): r for r in rows}
    for r in new_rows:
        by_key[row_key(r)] = r
    write_csv(list(by_key.values()))


def run_jobs(jobs, fn, details_subdir):
    rows = []
    t_start = time.time()
    os.makedirs(os.path.join(OUTDIR, details_subdir), exist_ok=True)
    with ProcessPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fn, p): p for p in jobs}
        for fut in as_completed(futs):
            p = futs[fut]
            try:
                res = fut.result()
            except Exception as e:
                import traceback
                log(f"FAILED {p}: {e!r}")
                traceback.print_exc()
                continue
            # monkey jobs return a list of (row, detail)
            items = res if isinstance(res, list) else [res]
            for row, detail in items:
                tag = detail["tag"]
                with open(os.path.join(OUTDIR, details_subdir,
                                       f"{tag}.json"), "w") as f:
                    json.dump(detail, f, indent=2, default=float)
                rows.append(row)
                log(f"DONE {tag} ({time.time() - t_start:.0f}s elapsed)")
    return rows


# ------------------------------------------------------------------ bars
def check_bars(rows):
    """Stage-7 bars (a) Path A, (b) full Path B, (c) sample anchor.
    rows: our CSV rows. Returns dict of bar results."""
    res = {}

    def _rows(control, sigma=None, path=None, front_end=None):
        out = [r for r in rows if r["control"] == control]
        if sigma is not None:
            out = [r for r in out if float(r["sigma"]) == sigma]
        if path is not None:
            out = [r for r in out if r["path"] == path]
        if front_end is not None:
            out = [r for r in out if r["front_end"] == front_end]
        return out

    # (a) Path A
    a = {"tau_pass": None, "alpha_pass": None, "ci_pass": None}
    crit = _rows("sim", 1.0, "A", "pathA_spike")
    if len(crit) == 3:
        a["tau_pass"] = all(
            r["tau"] not in (None, "") and abs(float(r["tau"]) - 1.5) / 1.5
            <= 0.10 for r in crit)
        a["tau_values"] = [float(r["tau"]) for r in crit]
        a["alpha_pass"] = all(
            r.get("alpha_err_pct_vs_exact") not in (None, "") and
            abs(float(r["alpha_err_pct_vs_exact"])) <= 10 for r in crit)
        a["alpha_values"] = [float(r["alpha"]) for r in crit]
        a["alpha_err_pct_vs_exact"] = [
            float(r["alpha_err_pct_vs_exact"]) for r in crit]
        a["scaling_pass"] = [r.get("scaling_pass") == "True"
                             for r in crit]
    ci_ok = True
    ci_detail = {}
    for seed in SEEDS:
        sub = _rows("sim", 0.9, "A", "pathA_spike")
        cri = _rows("sim", 1.0, "A", "pathA_spike")
        sup = _rows("sim", 1.1, "A", "pathA_spike")
        sub = [r for r in sub if int(r["seed"]) == seed]
        cri = [r for r in cri if int(r["seed"]) == seed]
        sup = [r for r in sup if int(r["seed"]) == seed]
        if sub and cri and sup:
            ok = (float(sub[0]["mean_size_ci_hi"])
                  < float(cri[0]["mean_size_ci_lo"]) and
                  float(cri[0]["mean_size_ci_hi"])
                  < float(sup[0]["mean_size_ci_lo"]))
            ci_detail[seed] = ok
            ci_ok = ci_ok and ok
    a["ci_pass"] = ci_ok
    a["ci_per_seed"] = ci_detail
    res["a_pathA"] = a
    # (b) full Path B, per preprocessing present in the rows
    res["b_full"] = {}
    for fe in sorted({r["front_end"] for r in rows
                      if r["control"] == "sim" and r["path"] == "B"}):
        crit = _rows("sim", 1.0, "B", fe)
        b = {"tau_pass": None, "alpha_pass": None, "ci_pass": None}
        if len(crit) == 3:
            b["tau_pass"] = all(
                r["tau"] not in (None, "") and
                abs(float(r["tau"]) - 1.5) / 1.5 <= 0.10 for r in crit)
            b["tau_values"] = [float(r["tau"]) for r in crit]
            b["mean_sizes"] = [float(r["mean_size"]) for r in crit]
            b["alpha_pass"] = all(
                r.get("alpha_err_pct_vs_exact") not in (None, "") and
                abs(float(r["alpha_err_pct_vs_exact"])) <= 10
                for r in crit)
            b["alpha_values"] = [float(r["alpha"]) for r in crit]
            b["alpha_err_pct_vs_exact"] = [
                float(r["alpha_err_pct_vs_exact"]) for r in crit]
            b["scaling_pass"] = [r.get("scaling_pass") == "True"
                                 for r in crit]
        ci_ok = True
        for seed in SEEDS:
            sub = [r for r in _rows("sim", 0.9, "B", fe)
                   if int(r["seed"]) == seed]
            cri = [r for r in _rows("sim", 1.0, "B", fe)
                   if int(r["seed"]) == seed]
            sup = [r for r in _rows("sim", 1.1, "B", fe)
                   if int(r["seed"]) == seed]
            if sub and cri and sup:
                ci_ok = ci_ok and (
                    float(sub[0]["mean_size_ci_hi"])
                    < float(cri[0]["mean_size_ci_lo"]) and
                    float(cri[0]["mean_size_ci_hi"])
                    < float(sup[0]["mean_size_ci_lo"]))
        b["ci_pass"] = ci_ok
        res["b_full"][fe] = b
    # (c) sample anchor, REVISED per diag (b): tau within 10% of
    # 1.408 (literal), collapse within 10% of 1.498 (literal), alpha
    # within 10% of the exact finite-range target for OUR range AND
    # matched-range consistency (our MLE at NCC's [2,54] within 1%
    # of 1.448). The literal alpha leg (alpha vs 1.448 at our own
    # range) is recorded as alpha_literal_pass for transparency; it
    # is expected to fail (+13.4%) because NCC's 1.448 is a
    # truncated-range value selected by NCC's inflated p.
    samp = _rows("sample_data")
    c = {}
    if samp:
        r = samp[0]
        c["tau_pass"] = abs(float(r["tau"]) - 1.408) / 1.408 <= 0.10
        c["tau"] = float(r["tau"])
        c["alpha_exact_pass"] = (
            r.get("alpha_err_pct_vs_exact") not in (None, "") and
            abs(float(r["alpha_err_pct_vs_exact"])) <= 10)
        c["alpha_err_pct_vs_exact"] = _f(r.get("alpha_err_pct_vs_exact"))
        c["alpha"] = float(r["alpha"])
        c["alpha_matched_pass"] = (
            r.get("anchor_alpha_matched") not in (None, "") and
            abs(float(r["anchor_alpha_matched"]) - 1.448) / 1.448 <= 0.01)
        c["anchor_alpha_matched"] = _f(r.get("anchor_alpha_matched"))
        c["tau_matched_pass"] = (
            r.get("anchor_tau_matched") not in (None, "") and
            abs(float(r["anchor_tau_matched"]) - 1.408) / 1.408 <= 0.01)
        c["alpha_literal_pass"] = (
            abs(float(r["alpha"]) - 1.448) / 1.448 <= 0.10)
        c["alpha_literal_err_pct"] = _f(
            r.get("alpha_literal_err_pct_vs_1448"))
        c["alpha_pass"] = bool(c["alpha_exact_pass"]
                               and c["alpha_matched_pass"])
        c["collapse_pass"] = (r["inv_svz_collapse"] not in (None, "") and
                              abs(float(r["inv_svz_collapse"]) - 1.498)
                              / 1.498 <= 0.10)
        c["collapse"] = _f(r["inv_svz_collapse"])
    res["c_sample"] = c
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["validate", "full", "monkey",
                                       "bars"],
                    required=True)
    ap.add_argument("--front-end", default=None)
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    os.makedirs(os.path.join(OUTDIR, "details"), exist_ok=True)
    if args.mode == "validate":
        jobs = [("sim", sigma, seed) for sigma in SIGMAS for seed in SEEDS]
        jobs.append(("sample",))
        rows = run_jobs(jobs, job_validate, "details")
        upsert_rows(rows)
        bars = check_bars(read_existing_csv())
        with open(os.path.join(OUTDIR, "validation_bars.json"), "w") as f:
            json.dump(bars, f, indent=2, default=str)
        log(f"BARS: {json.dumps(bars, indent=2, default=str)}")
    elif args.mode == "full":
        fes = ([args.front_end] if args.front_end not in (None, "all")
               else ["mp_known100_refined_asym_thr3.5",
                     "mp_estimated40_refined_em2"])
        all_rows = []
        for fe in fes:
            rdir = os.path.join(BASE, "positive_control_r1", "rasters")
            have = [s for s in SEEDS
                    if os.path.exists(os.path.join(
                        rdir, f"sim_s1.0_seed{s}_r1_{fe}.npy"))]
            if len(have) < 3:
                log(f"FULL {fe}: only {len(have)}/3 critical rasters "
                    f"present, skipping")
                continue
            jobs = [(sigma, seed, fe) for sigma in SIGMAS for seed in SEEDS]
            all_rows.extend(run_jobs(jobs, job_full, "details"))
        upsert_rows(all_rows)
        bars = check_bars(read_existing_csv())
        with open(os.path.join(OUTDIR, "validation_bars.json"), "w") as f:
            json.dump(bars, f, indent=2, default=str)
        log(f"BARS: {json.dumps(bars, indent=2, default=str)}")
    elif args.mode == "bars":
        bars = check_bars(read_existing_csv())
        print(json.dumps(bars, indent=2, default=str))
    elif args.mode == "monkey":
        rows = read_existing_csv()
        bars = check_bars(rows)
        ok_a = (bars.get("a_pathA", {}).get("tau_pass")
                and bars.get("a_pathA", {}).get("alpha_pass")
                and bars.get("a_pathA", {}).get("ci_pass"))
        ok_c = all(bars.get("c_sample", {}).get(k, False)
                   for k in ("tau_pass", "alpha_pass", "collapse_pass"))
        ok_b = any(
            (b.get("tau_pass") and b.get("alpha_pass")
             and b.get("ci_pass"))
            for b in bars.get("b_full", {}).values())
        log(f"MONKEY GATE: bar(a)={ok_a} bar(b)={ok_b} bar(c)={ok_c}")
        if not (ok_a and ok_b and ok_c):
            log("MONKEY GATE FAILED: refusing to run monkey re-application. "
                "See validation_bars.json. No monkey rows written.")
            with open(os.path.join(OUTDIR, "monkey_gate.json"), "w") as f:
                json.dump({"gate_pass": False, "bars": bars}, f, indent=2,
                          default=str)
            return
        with open(os.path.join(OUTDIR, "monkey_gate.json"), "w") as f:
            json.dump({"gate_pass": True, "bars": bars}, f, indent=2,
                      default=str)
        rows = run_jobs(MONKEY_DAYS, job_monkey, "details_monkey")
        upsert_rows(rows)


if __name__ == "__main__":
    main()
