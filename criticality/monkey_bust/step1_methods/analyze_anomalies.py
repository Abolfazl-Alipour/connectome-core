import csv
D = "/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_methods/"
rows = list(csv.DictReader(open(D+"pathb_methods.csv")))
def f(r,k):
    v=r[k]; return None if v in ("",None) else float(v)
def get(method, thr, sig, seed):
    for r in rows:
        if r["method"]==method and r["sigma"]==str(sig) and r["seed"]==str(seed) and (thr is None or r["threshold_sd"]==str(thr)):
            return r
    return None
print("=== CRITICAL, explicit seed labels: tau / alpha / alpha_err% / mean / recall / prec / n_av / events / merge_loss / scaling ===")
for method in ["threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd","matched_filter_mad_sd_DIAGNOSTIC"]:
    for thr in ("4.0","3.0","2.5"):
        line=f"{method}@{thr}: "
        for seed in (12345,999,777):
            r=get(method,thr,1.0,seed)
            line+=f"[{seed} tau={f(r,'tau'):.3f} a={f(r,'alpha'):.3f} aerr={f(r,'alpha_err_pct_vs_exact'):+.1f}% ms={f(r,'mean_size'):.1f} rec={f(r,'recall_2ms'):.3f} pre={f(r,'precision_2ms'):.3f} nav={int(f(r,'n_avalanches'))} ev={int(f(r,'events'))} ml={f(r,'merge_loss_events'):.3f} scal={r['scaling_pass']}] "
        print(line)
print("\n=== MF-emp@2.5 seed 999 anomaly row ===")
r=get("matched_filter_empirical_sd","2.5",1.0,999)
for k in ("tau","tau_xmin","tau_xmax","tau_exact","tau_err_pct_vs_exact","alpha","alpha_xmin","alpha_xmax","alpha_exact","alpha_err_pct_vs_exact","gamma_reg","gamma_collapse","collapse_error","n_avalanches","mean_size","events","recall_2ms","precision_2ms"):
    print(f"  {k}={r[k]}")
print("=== same method/thr, other seeds for contrast ===")
for seed in (12345,777):
    r=get("matched_filter_empirical_sd","2.5",1.0,seed)
    print(f"  seed {seed}: alpha={r['alpha']} xmin={r['alpha_xmin']} xmax={r['alpha_xmax']} exact={r['alpha_exact']} err={r['alpha_err_pct_vs_exact']} gamma_reg={r['gamma_reg']} gamma_col={r['gamma_collapse']}")
print("\n=== peak_detection subcritical collapse: events / n_av / mean / recall / prec ===")
for thr in ("4.0","3.0","2.5"):
    for seed in (12345,999,777):
        r=get("peak_detection_find_peaks",thr,0.9,seed)
        print(f"  (b)@{thr} s{seed}: ev={int(f(r,'events'))} nav={int(f(r,'n_avalanches'))} ms={f(r,'mean_size'):.2f} rec={f(r,'recall_2ms'):.3f} pre={f(r,'precision_2ms'):.3f} tau={f(r,'tau')} aerr={f(r,'alpha_err_pct_vs_exact')}")
print("\n=== binarize subcritical: events / n_av / mean ===")
for thr in ("4.0","3.0","2.5"):
    for seed in (12345,):
        r=get("threshold_binarize_no_coherence",thr,0.9,seed)
        print(f"  (a)@{thr} s{seed}: ev={int(f(r,'events'))} nav={int(f(r,'n_avalanches'))} ms={f(r,'mean_size'):.2f} rec={f(r,'recall_2ms'):.3f} pre={f(r,'precision_2ms'):.3f} tau={f(r,'tau')} alpha={f(r,'alpha')} aerr={f(r,'alpha_err_pct_vs_exact')}")
print("\n=== binarize super + MF super, thr 4.0 ===")
for method in ("threshold_binarize_no_coherence","matched_filter_empirical_sd","peak_detection_find_peaks"):
    r=get(method,"4.0",1.1,12345)
    print(f"  {method}@4.0 s12345 super: ev={int(f(r,'events'))} nav={int(f(r,'n_avalanches'))} ms={f(r,'mean_size'):.1f} rec={f(r,'recall_2ms'):.3f} pre={f(r,'precision_2ms'):.3f} tau={f(r,'tau')} alpha={f(r,'alpha')} br_sig={f(r,'br_sigma'):.3f} br_mr={f(r,'br_mr'):.3f}")
print("\n=== MF scales by sigma (thr 4.0, seed 12345): MF SD emp / MAD / thr value / MF at true ===")
for sig in ("0.9","1.0","1.1"):
    r=get("matched_filter_empirical_sd","4.0",sig,12345)
    print(f"  sigma {sig}: MF_SD={f(r,'mf_sd_median'):.1f} MAD_SD={f(r,'mf_noise_sd_median'):.1f} thr={f(r,'threshold_value_median'):.1f} MF@true={f(r,'mf_at_true_median'):.1f} Zmed={f(r,'z_at_true_median'):.2f}")
print("\n=== gamma_reg / gamma_collapse / collapse_err at critical, thr 4.0 ===")
for method in ("threshold_binarize_no_coherence","peak_detection_find_peaks","matched_filter_empirical_sd"):
    for seed in (12345,999,777):
        r=get(method,"4.0",1.0,seed)
        print(f"  {method} s{seed}: greg={f(r,'gamma_reg'):.2f} gcol={f(r,'gamma_collapse'):.2f} cerr={f(r,'collapse_error'):.4f} scal={r['scaling_pass']}")
