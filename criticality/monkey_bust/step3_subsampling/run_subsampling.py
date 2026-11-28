#!/usr/bin/env python3
"""Step 3 subsampling control (Monkey Criticality or Bust, Worker 3).

Regenerates the full-1014 branching rasters at sigma 0.9/1.0/1.1 x seeds
1/2/3 from the saved cascade summaries (SCORE_SUBSET_R1.md method:
adjacency real-1014, p and n_steps from details/*.json, seed, with
synth_common.branching_raster), verifies bit-exact against
cascades/*.npz, fits the FULL raster with our_pipeline.fit_row_ours
(seed=0), and fits 5 random 128-unit subsets (same 5 index sets for
every sigma x seed) the same way.

SEED NOTE: the task brief said seeds 12345/999/777. Those seeds do NOT
exist in branching_connectome_r1.csv / details / cascades for the
real-1014 run; the recorded seeds are 1, 2, 3 (12345/999/777 are the
Allen NCC seeds). This runner uses the recorded inputs 1/2/3 and the
report flags the brief error. Reproduction is checked against
branching_connectome_r1.csv per cell; a mismatch aborts that job.

Outputs: details_run/sub_<tag>.json per (sigma, seed) job, and
subsampling_control.csv (full rows + 5 random-subset rows per cell,
plus s-core-as-subset reference rows copied from
branching_connectome_r1_score_subset.csv, flagged source=reference).
Pool(4): Beast has 12 cores and two other workers run concurrently.
"""
import sys, os, json, csv, time, math
import numpy as np

sys.path.insert(0, "/home/reza/zfs-1tb/connectome-matrix/synthetic/branching")
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-matrix/synthetic")
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import synth_common as sc
import branching_run as br
import our_pipeline as op

BR = "/home/reza/zfs-1tb/connectome-matrix/synthetic/branching"
OUT = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step3_subsampling"
OUTDET = os.path.join(OUT, "details_run")
os.makedirs(OUTDET, exist_ok=True)

SIGMAS = [0.9, 1.0, 1.1]
SEEDS = [1, 2, 3]
SUBSET_SEEDS = [2001, 2002, 2003, 2004, 2005]
N_SUB = 128
N_NODES = 1014

OWN_COLS = ["n_avalanches", "mean_size", "mean_size_ci_lo", "mean_size_ci_hi",
            "max_size", "mean_duration_ms", "max_duration_ms", "n_events",
            "n_bins", "br_beggs", "br_mr", "tau", "tau_xmin", "tau_xmax",
            "tau_ks", "tau_p", "tau_se", "size_n_fit", "tau_accepted",
            "alpha", "alpha_xmin", "alpha_xmax", "alpha_ks", "alpha_p",
            "alpha_se", "dur_n_fit", "alpha_accepted", "alpha_exact",
            "alpha_err_pct_vs_exact", "tau_exact", "tau_err_pct_vs_exact",
            "gamma_reg", "gamma_reg_se", "gamma_reg_n_points",
            "gamma_reg_durmin", "gamma_reg_durmax", "gamma_collapse",
            "gamma_collapse_se", "collapse_error", "collapse_error_m02",
            "collapse_error_p02", "collapse_n_profiles", "gamma_implied",
            "gamma_implied_se", "scaling_diff", "scaling_combined_se",
            "scaling_rel_diff", "scaling_diff_in_se", "scaling_pass",
            "exponent_not_estimable", "exponent_reason"]
EXTRA_COLS = ["exp_rel_resid", "scaling_dist_mf", "scaling_pos_mf"]
CSV_COLS = (["mode", "subset_id", "n_nodes_subset", "graph", "sigma_target",
             "p", "seed", "n_nodes", "mean_degree", "harness_moff",
             "true_moff", "n_cascades", "mean_cascade_size", "sim_seconds"]
            + ["own_" + c for c in OWN_COLS] + EXTRA_COLS
            + ["regen_verified", "repro_vs_r1_maxdiff", "source", "error"])


def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return None
    return o


def subset_indices(sub_seed):
    rng = np.random.default_rng(sub_seed)
    return np.sort(rng.choice(N_NODES, N_SUB, replace=False))


def add_derived(row, own):
    gi, gr = own.get("gamma_implied"), own.get("gamma_reg")
    row["exp_rel_resid"] = (abs(gi - gr) / gr
                            if (gi is not None and gr) else "")
    tau, alpha = own.get("tau"), own.get("alpha")
    if tau is not None and alpha is not None:
        row["scaling_dist_mf"] = abs((alpha - 1) - 2.0 * (tau - 1)) / math.sqrt(5.0)
        row["scaling_pos_mf"] = ((tau - 1) + 2.0 * (alpha - 1)) / math.sqrt(5.0)
    else:
        row["scaling_dist_mf"] = ""
        row["scaling_pos_mf"] = ""


def r1_reference():
    """branching_connectome_r1.csv full-1014 rows, keyed (sigma, seed)."""
    ref = {}
    with open(os.path.join(BR, "branching_connectome_r1.csv")) as f:
        for r in csv.DictReader(f):
            if r.get("graph") == "real-1014":
                ref[(float(r["sigma_target"]), int(r["seed"]))] = r
    return ref


REF = r1_reference()


def one_job(job):
    sigma, seed = job
    tag = f"real-1014_r{sigma:.1f}_s{seed}"
    det_path = os.path.join(OUTDET, f"sub_{tag}.json")
    if os.path.exists(det_path):
        return {"tag": tag, "skipped": True}
    t0 = time.time()
    try:
        parent = json.load(open(os.path.join(BR, "details", tag + ".json")))
        p, n_steps = parent["p"], parent["n_steps"]
        adj = br.get_adj("real-1014")
        R, sizes, durs, moff = sc.branching_raster(adj, p, n_steps, seed=seed)
        saved = np.load(os.path.join(BR, "cascades", tag + ".npz"))
        verified = bool(np.array_equal(sizes, saved["sizes"])
                        and np.array_equal(durs, saved["durations"])
                        and float(moff) == float(saved["mean_offspring"][0]))
        if not verified:
            raise RuntimeError("regenerated raster does not match saved cascade npz")
        # full fit + reproduction check vs R1 CSV
        full_row, full_det = op.fit_row_ours(R, seed=0)
        ref = REF[(sigma, seed)]
        diffs = []
        for a, b in (("tau", ref.get("own_tau")), ("alpha", ref.get("own_alpha")),
                     ("mean_size", ref.get("own_mean_size")), ("br_mr", ref.get("own_br_mr")),
                     ("br_beggs", ref.get("own_br_beggs"))):
            if b not in ("", None) and full_row.get(a) is not None:
                diffs.append(abs(float(full_row[a]) - float(b)))
        maxdiff = max(diffs) if diffs else None
        if maxdiff is not None and maxdiff > 1e-9:
            raise RuntimeError(f"full fit does not reproduce R1 CSV (maxdiff={maxdiff})")
        fits = {"full": (full_row, full_det)}
        for ss in SUBSET_SEEDS:
            idx = subset_indices(ss)
            s_row, s_det = op.fit_row_ours(R[idx, :], seed=0)
            fits[f"rand128_s{ss}"] = (s_row, s_det)
        rec = {"tag": tag, "sigma_target": sigma, "seed": seed, "p": p,
               "n_steps": n_steps, "regen_verified": verified,
               "repro_vs_r1_maxdiff": maxdiff, "error": "",
               "sim_seconds": float(time.time() - t0),
               "parent": {k: parent.get(k) for k in
                          ("graph", "n_nodes", "mean_degree", "harness_moff",
                           "true_moff", "n_cascades", "mean_cascade_size")},
               "fits": {k: {"row": _jsonable(v[0]), "detail": _jsonable(v[1])}
                        for k, v in fits.items()}}
        with open(det_path, "w") as f:
            json.dump(rec, f, indent=1)
        return {"tag": tag, "skipped": False, "verified": verified,
                "repro_maxdiff": maxdiff,
                "full_tau": full_row.get("tau"),
                "full_mean": full_row.get("mean_size"),
                "seconds": round(float(time.time() - t0), 1)}
    except Exception as e:
        import traceback
        traceback.print_exc()
        with open(det_path, "w") as f:
            json.dump({"tag": tag, "sigma_target": sigma, "seed": seed,
                       "error": f"{type(e).__name__}: {e}"}, f, indent=1)
        return {"tag": tag, "skipped": False, "error": str(e)}


def collect():
    rows = []
    for fn in sorted(os.listdir(OUTDET)):
        if not (fn.startswith("sub_real-1014_r") and fn.endswith(".json")):
            continue
        with open(os.path.join(OUTDET, fn)) as f:
            d = json.load(f)
        if d.get("error"):
            rows.append({"mode": "", "subset_id": "", "graph": "real-1014",
                         "sigma_target": d.get("sigma_target"), "seed": d.get("seed"),
                         "error": d["error"], "source": "recomputed"})
            continue
        par = d["parent"]
        for sub_id, fd in d["fits"].items():
            own = fd["row"]
            if sub_id == "full":
                mode, nsub = "full", 1014
            else:
                mode, nsub = "subset", 128
            r = {"mode": mode, "subset_id": sub_id, "n_nodes_subset": nsub,
                 "graph": "real-1014", "sigma_target": d["sigma_target"],
                 "p": d["p"], "seed": d["seed"], "n_nodes": par["n_nodes"],
                 "mean_degree": par["mean_degree"],
                 "harness_moff": par["harness_moff"], "true_moff": par["true_moff"],
                 "n_cascades": par["n_cascades"],
                 "mean_cascade_size": par["mean_cascade_size"],
                 "sim_seconds": d["sim_seconds"]}
            for c in OWN_COLS:
                r["own_" + c] = own.get(c, "")
            add_derived(r, own)
            r["regen_verified"] = d["regen_verified"]
            r["repro_vs_r1_maxdiff"] = d["repro_vs_r1_maxdiff"]
            r["source"] = "recomputed"
            r["error"] = ""
            rows.append(r)
    # s-core-as-subset reference rows (NOT recomputed here; copied verbatim
    # from branching_connectome_r1_score_subset.csv, which used the same
    # regeneration method and the same fit).
    with open(os.path.join(BR, "branching_connectome_r1_score_subset.csv")) as f:
        for s in csv.DictReader(f):
            if float(s["sigma_target"]) not in SIGMAS:
                continue
            r = {"mode": "subset", "subset_id": "score152_ref",
                 "n_nodes_subset": 152, "graph": "real-1014",
                 "sigma_target": float(s["sigma_target"]),
                 "p": s["p"], "seed": int(s["seed"]), "n_nodes": s["n_nodes"],
                 "mean_degree": s["mean_degree"],
                 "harness_moff": s["harness_moff"], "true_moff": s["true_moff"],
                 "n_cascades": s["n_cascades"],
                 "mean_cascade_size": s["mean_cascade_size"],
                 "sim_seconds": ""}
            for c in OWN_COLS:
                r["own_" + c] = s.get("own_" + c, "")
            add_derived(r, {c: (float(s["own_" + c]) if s.get("own_" + c) not in ("", None)
                                else None) for c in ("gamma_implied", "gamma_reg", "tau", "alpha")})
            r["regen_verified"] = s.get("regen_verified", "")
            r["repro_vs_r1_maxdiff"] = ""
            r["source"] = ("reference: branching_connectome_r1_score_subset.csv "
                           "(not recomputed in this run)")
            r["error"] = s.get("error", "")
            rows.append(r)
    rows.sort(key=lambda r: (float(r["sigma_target"] or 0), int(r["seed"] or 0),
                             r["mode"] != "full", str(r["subset_id"])))
    with open(os.path.join(OUT, "subsampling_control.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in CSV_COLS})
    print(f"subsampling_control.csv rows: {len(rows)}", flush=True)
    return rows


def main():
    jobs = [(s, seed) for s in SIGMAS for seed in SEEDS]
    from multiprocessing import Pool
    with Pool(4) as pool:
        for res in pool.imap_unordered(one_job, jobs):
            print(res, flush=True)
    collect()
    print("SUBSAMPLING RUN DONE", flush=True)


if __name__ == "__main__":
    main()
