import json, csv, collections
D = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_methods/"
rows = list(csv.DictReader(open(D+"pathb_methods.csv")))
print(f"rows={len(rows)} methods={sorted({r['method'] for r in rows})}")
def f(r,k):
    v = r[k]
    return None if v in ("", None) else float(v)
# critical table per method x thr
print("\n=== CRITICAL sigma=1.0 (seed order 12345, 999, 777) ===")
for method in ["truth","threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd","matched_filter_mad_sd_DIAGNOSTIC"]:
    thrs = sorted({r["threshold_sd"] for r in rows if r["method"]==method and r["threshold_sd"]}, key=float) if method!="truth" else [None]
    for thr in thrs:
        crit = [r for r in rows if r["method"]==method and r["sigma"]=="1.0" and (thr is None or r["threshold_sd"]==thr)]
        crit.sort(key=lambda r: int(r["seed"]))
        tau = [f(r,"tau") for r in crit]; ae = [f(r,"alpha_err_pct_vs_exact") for r in crit]
        ms = [f(r,"mean_size") for r in crit]; rec = [f(r,"recall_2ms") for r in crit]; pre=[f(r,"precision_2ms") for r in crit]
        tms = [f(r,"true_mean_size_counts") for r in crit]
        print(f"{method}@{thr}: tau={[round(x,3) for x in tau]} alpha_err%={[round(x,1) for x in ae]} mean={[round(x,1) for x in ms]} true_counts={[round(x,1) for x in tms]} recall={[round(x,3) for x in rec]} prec={[round(x,3) for x in pre]}")
print("\n=== MEAN-SIZE CI SEPARATION per seed (sub < crit < super, 95% CI) ===")
for method in ["threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd","matched_filter_mad_sd_DIAGNOSTIC"]:
    for thr in ("4.0","3.0","2.5"):
        ok_all = True; detail=[]
        for seed in ("12345","999","777"):
            sub=[r for r in rows if r["method"]==method and r["threshold_sd"]==thr and r["sigma"]=="0.9" and r["seed"]==seed][0]
            cri=[r for r in rows if r["method"]==method and r["threshold_sd"]==thr and r["sigma"]=="1.0" and r["seed"]==seed][0]
            sup=[r for r in rows if r["method"]==method and r["threshold_sd"]==thr and r["sigma"]=="1.1" and r["seed"]==seed][0]
            ok = f(sub,"mean_size_ci_hi")<f(cri,"mean_size_ci_lo") and f(cri,"mean_size_ci_hi")<f(sup,"mean_size_ci_lo")
            ok_all &= ok
            detail.append(f"{seed}: {f(sub,'mean_size'):.1f}[{f(sub,'mean_size_ci_lo'):.1f},{f(sub,'mean_size_ci_hi'):.1f}] / {f(cri,'mean_size'):.1f}[{f(cri,'mean_size_ci_lo'):.1f},{f(cri,'mean_size_ci_hi'):.1f}] / {f(sup,'mean_size'):.1f}[{f(sup,'mean_size_ci_lo'):.1f},{f(sup,'mean_size_ci_hi'):.1f}] {'OK' if ok else 'FAIL'}")
        print(f"{method}@{thr}: CI-sep={'PASS' if ok_all else 'FAIL'}")
        for d in detail: print(f"    {d}")
print("\n=== VERDICT (from details JSON) ===")
v = json.load(open(D+"pathb_methods_details.json"))["verdict"]
for k, d in sorted(v.items()):
    print(f"{k}: gate={d['gate_pass']} tau={d['tau_pass']} alpha10={d['alpha_pass_10pct']} ci={d['ci_pass']} program={d['program_pass']} prog_alpha5={d['program_alpha_5pct']} prog_ms_counts={d['program_mean_size_vs_counts_20pct']} prog_ms_raster={d['program_mean_size_vs_raster_20pct']} scaling={d['scaling_pass_all_critical']}")
print("\n=== SCALING / COLLAPSE / BRANCHING at critical ===")
for method in ["truth","threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd","matched_filter_mad_sd_DIAGNOSTIC"]:
    for thr in (["4.0"] if method!="truth" else [None]):
        crit = [r for r in rows if r["method"]==method and r["sigma"]=="1.0" and (thr is None or r["threshold_sd"]==thr)]
        crit.sort(key=lambda r: int(r["seed"]))
        print(f"{method}@{thr}: scaling={[r['scaling_pass'] for r in crit]} collapse_err={[round(f(r,'collapse_error'),4) for r in crit]} gamma_reg={[round(f(r,'gamma_reg'),2) for r in crit]} gamma_col={[round(f(r,'gamma_collapse'),2) for r in crit]} br_sigma={[round(f(r,'br_sigma'),3) for r in crit]} br_mr={[round(f(r,'br_mr'),3) for r in crit]}")
print("\n=== TRUTH rows all sigmas ===")
for r in sorted([r for r in rows if r["method"]=="truth"], key=lambda r:(float(r["sigma"]),int(r["seed"]))):
    print(f"sigma={r['sigma']} seed={r['seed']}: tau={f(r,'tau'):.3f} (exact {f(r,'tau_exact'):.3f}, err {f(r,'tau_err_pct_vs_exact'):.1f}%) alpha={f(r,'alpha'):.3f} (exact {f(r,'alpha_exact'):.3f}, err {f(r,'alpha_err_pct_vs_exact'):.1f}%) mean={f(r,'mean_size'):.1f} br_sigma={f(r,'br_sigma'):.3f} br_mr={f(r,'br_mr'):.3f} scaling={r['scaling_pass']}")
print("\n=== RECALL/PRECISION all sigmas, thr 4.0 ===")
for method in ["threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd","matched_filter_mad_sd_DIAGNOSTIC"]:
    for sig in ("0.9","1.0","1.1"):
        rr=[r for r in rows if r["method"]==method and r["threshold_sd"]=="4.0" and r["sigma"]==sig]
        print(f"{method}@{sig}: recall={[round(f(r,'recall_2ms'),3) for r in rr]} prec={[round(f(r,'precision_2ms'),3) for r in rr]} mean={[round(f(r,'mean_size'),1) for r in rr]} true_counts={[round(f(r,'true_mean_size_counts'),1) for r in rr]} merge_loss={[round(f(r,'merge_loss_events'),3) for r in rr]}")
print("\n=== Z at true spikes / MF scales per cell ===")
for r in sorted([r for r in rows if r["method"]=="truth"], key=lambda r:(float(r["sigma"]),int(r["seed"]))):
    print(f"sigma={r['sigma']} seed={r['seed']}: Zmed={f(r,'z_at_true_median'):.2f} Zp10={f(r,'z_at_true_p10'):.2f} Zp90={f(r,'z_at_true_p90'):.2f} seg_merge_loss={f(r,'segment_merge_loss'):.3f}")
for r in sorted([r for r in rows if r["method"]=="matched_filter_empirical_sd" and r["threshold_sd"]=="4.0"], key=lambda r:(float(r["sigma"]),int(r["seed"]))):
    print(f"MF-emp sigma={r['sigma']} seed={r['seed']}: MF_SD_med={f(r,'mf_sd_median'):.1f} MF_noiseSD_med={f(r,'mf_noise_sd_median'):.1f} thr_value={f(r,'threshold_value_median'):.1f} MF_at_true_med={f(r,'mf_at_true_median'):.1f}")
