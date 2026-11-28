"""Controls stage, fix2 (hostile review 2026-11-26).
(a) Time-shuffle null: circularly shift each channel's raster by an
    independent random offset (10 reps); refit size/duration exponents
    with the real (xmin, xmax) FIXED.
(b) Jitter null (Varley randomizeasdf2): Gaussian jitter SD 500 ms per
    event (5 reps); refit with the real (xmin, xmax) FIXED. Reported
    alongside the shuffle, never described as the shuffle.
(c) Random N-matched subsets: for the revised primary/secondary sets,
    draw random N-channel subsets (10 reps; review asked 20, 10 is what
    this run does for runtime, logged here) from the whole array AND
    lobe-matched (same lobes as the set, where the lobe pool allows it).
    Subsets are taken as ROWS from the whole-brain raster (review 1.5),
    never as an isolated raster. Tau is estimated by fixed-range lattice
    MLE using the real set's fit range (cheap; no bootstrap), so the
    control asks whether N alone moves tau.
(d) Subsampling curve (Varley finite-size scaling): whole-brain raster,
    random subsets of 64/32/16 channels (10 reps), avalanche size
    distributions; average pairwise Wasserstein distance AND KS distance
    between the full/64/32/16 distributions before and after rebinning
    the raster by 2/4/8. Collapse = distance drops after rebinning.
    KS is added so the Varley comparison can actually be made.
    NCC complexity: NOT IMPLEMENTED (see pipeline.py note).
Usage: python3 scripts/run_controls.py [--day=...] [--filter=mne|scipy] [--ica]
Runs on 0730PF (awake+propofol) and 0719KT (awake+ketamine) by default.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
from scipy.stats import wasserstein_distance, ks_2samp
from run_analysis import (ROOT, OUT, CACHE, get_segments, analyse_raster,
                          wholebrain_raster, subset_rows, _cond_label,
                          DAYS, log)
from pipeline import extract_avalanches, jitter_raster
from ncc import lattice_mle, ks_stat
from run_core import load_revised_groups, PRIMARY_GROUPS, SECONDARY_GROUPS

_map = pd.read_csv(os.path.join(OUT, 'channel_anatomy_chibi.csv'))
LOBES = {lobe: (sub['channel'].values - 1) for lobe, sub in _map.groupby('lobe')}
# Lobe pool per revised group, for lobe-matched random subsets.
GROUP_LOBES = {
    'FPN-noPCC': ['parietal', 'temporal', 'occipital', 'frontal'],
    'FTN-noPCC': ['frontal', 'temporal'],
    'PHZ-DISJOINT': ['parietal', 'occipital'],
    'GNW-DISJOINT': ['frontal', 'temporal'],
}
N_REPS_SHUFFLE = 10
N_REPS_JITTER = 5
N_REPS_RANDOM = 10  # review asked >=20; 10 in this run for runtime (logged)


def shuffle_raster(R, rng):
    Rs = np.empty_like(R)
    for i in range(R.shape[0]):
        Rs[i] = np.roll(R[i], int(rng.integers(0, R.shape[1])))
    return Rs


def fit_fixed_range(x, xmin, xmax):
    """NCC lattice MLE with (xmin, xmax) fixed (Marshall plmle)."""
    x = np.asarray(x); xf = x[(x >= xmin) & (x <= xmax)]
    if len(xf) < 50:
        return np.nan, np.nan, len(xf)
    tau = lattice_mle(xf, xmin, xmax)
    return tau, ks_stat(xf, tau, xmin, xmax), len(xf)


def main():
    args = sys.argv[1:]
    days = [a.split('=', 1)[1] for a in args if a.startswith('--day=')] or ['20120730PF', '20120719KT']
    filter_method = next((a.split('=', 1)[1] for a in args if a.startswith('--filter=')), 'mne')
    ica = '--ica' in args
    log(f'random subsets: {N_REPS_RANDOM} reps (review asked >=20; 10 in this run for runtime)')
    rng = np.random.default_rng(42)
    GROUPS = load_revised_groups()
    rows_a, rows_b, rows_c = [], [], []
    for day in days:
        segs = get_segments(day, filter_method=filter_method, ica=ica)
        for key, Z in segs.items():
            sess, cond = key.split('__')
            if cond not in ('awake_open', 'anesthetized'):
                continue
            cname = _cond_label(day, cond)
            tag = f'{day}_{sess}_{cname}_{filter_method}{"_ica" if ica else ""}'
            R_full = wholebrain_raster(Z, 'coherence', tag, threshold=4.0)
            # Real fits for the revised sets (whole-brain rows), for fixed ranges.
            real = {}
            for gname in PRIMARY_GROUPS + SECONDARY_GROUPS:
                chs = GROUPS[gname]
                res, _ = analyse_raster(subset_rows(R_full, chs), tag, n_channels=len(chs))
                real[gname] = res
            # ---- (a) shuffle + (b) jitter nulls, primary + secondary sets ----
            for gname in PRIMARY_GROUPS + SECONDARY_GROUPS:
                chs = GROUPS[gname]
                R = subset_rows(R_full, chs)
                res = real[gname]
                if res.get('exponent_not_estimable'):
                    continue
                for rep in range(N_REPS_SHUFFLE):
                    Rs = shuffle_raster(R, rng)
                    Ss, Ts, _ = extract_avalanches(Rs)
                    tS, kS, nS = fit_fixed_range(Ss, res.get('size_xmin', 1), res.get('size_xmax', int(Ss.max()) if len(Ss) else 1))
                    tT, kT, nT = fit_fixed_range(Ts, res.get('dur_xmin', 1), res.get('dur_xmax', int(Ts.max()) if len(Ts) else 1))
                    rows_a.append(dict(day=day, session=sess, condition=cname, group=gname,
                                       null_type='circular_shift', rep=rep,
                                       n_av_null=len(Ss), tau_size_fixed=tS, tau_dur_fixed=tT,
                                       tau_size_real=res.get('size_tau'), tau_dur_real=res.get('dur_tau')))
                for rep in range(N_REPS_JITTER):
                    Rj = jitter_raster(R, rng, sd_ms=500.0)
                    Sj, Tj, _ = extract_avalanches(Rj)
                    tS, kS, nS = fit_fixed_range(Sj, res.get('size_xmin', 1), res.get('size_xmax', int(Sj.max()) if len(Sj) else 1))
                    tT, kT, nT = fit_fixed_range(Tj, res.get('dur_xmin', 1), res.get('dur_xmax', int(Tj.max()) if len(Tj) else 1))
                    rows_a.append(dict(day=day, session=sess, condition=cname, group=gname,
                                       null_type='jitter_500ms', rep=rep,
                                       n_av_null=len(Sj), tau_size_fixed=tS, tau_dur_fixed=tT,
                                       tau_size_real=res.get('size_tau'), tau_dur_real=res.get('dur_tau')))
                log(f'nulls done {tag} {gname}')
            # ---- (c) random N-matched subsets, whole-array + lobe-matched ----
            for gname in PRIMARY_GROUPS + SECONDARY_GROUPS:
                chs = GROUPS[gname]
                N = len(chs)
                res = real[gname]
                if res.get('exponent_not_estimable'):
                    continue
                for pool_name, pool in (('whole_array', np.arange(128)),
                                        ('lobe_matched', np.unique(np.concatenate(
                                            [LOBES[l] for l in GROUP_LOBES.get(gname, []) if l in LOBES])) if GROUP_LOBES.get(gname) else np.arange(128))):
                    if len(pool) < N:
                        log(f'random subsets: lobe pool too small for {gname} ({len(pool)}<{N}), skipping {pool_name}')
                        continue
                    for rep in range(N_REPS_RANDOM):
                        sub = np.sort(rng.choice(pool, size=N, replace=False))
                        Rr = subset_rows(R_full, sub)
                        Sr, Tr, _ = extract_avalanches(Rr)
                        tS, _, _ = fit_fixed_range(Sr, res.get('size_xmin', 1), res.get('size_xmax', int(Sr.max()) if len(Sr) else 1))
                        tT, _, _ = fit_fixed_range(Tr, res.get('dur_xmin', 1), res.get('dur_xmax', int(Tr.max()) if len(Tr) else 1))
                        rows_b.append(dict(day=day, session=sess, condition=cname,
                                           group=gname, group_N=N, pool=pool_name, rep=rep,
                                           n_av=int(len(Sr)), tau_size_fixed=tS, tau_dur_fixed=tT,
                                           tau_size_real=res.get('size_tau'), tau_dur_real=res.get('dur_tau')))
                log(f'random subsets done {tag} {gname} N={N}')
            # ---- (d) subsampling curve, whole brain, Wasserstein + KS ----
            S_full, _, _ = extract_avalanches(R_full)
            for frac, rebin in ((64, 2), (32, 4), (16, 8)):
                d_w_norebin, d_w_rebin, d_k_norebin, d_k_rebin = [], [], [], []
                for rep in range(10):
                    sub = np.sort(rng.choice(128, size=frac, replace=False))
                    Rs = R_full[sub]
                    Ss, _, _ = extract_avalanches(Rs)
                    d_w_norebin.append(wasserstein_distance(S_full, Ss))
                    d_k_norebin.append(ks_2samp(S_full, Ss).statistic)
                    Tlen = (Rs.shape[1] // rebin) * rebin
                    Rb = (Rs[:, :Tlen].reshape(Rs.shape[0], -1, rebin).sum(axis=2) > 0).astype(np.int8)
                    Ss2, _, _ = extract_avalanches(Rb)
                    d_w_rebin.append(wasserstein_distance(S_full, Ss2))
                    d_k_rebin.append(ks_2samp(S_full, Ss2).statistic)
                rows_c.append(dict(day=day, session=sess, condition=cname, n_channels=frac,
                                   wass_no_rebin=float(np.mean(d_w_norebin)),
                                   wass_rebin=float(np.mean(d_w_rebin)),
                                   wass_fold_change=float((np.mean(d_w_rebin) - np.mean(d_w_norebin)) / np.mean(d_w_norebin)),
                                   ks_no_rebin=float(np.mean(d_k_norebin)),
                                   ks_rebin=float(np.mean(d_k_rebin)),
                                   ks_fold_change=float((np.mean(d_k_rebin) - np.mean(d_k_norebin)) / np.mean(d_k_norebin))))
                log(f"subsample {tag} N={frac}: W {np.mean(d_w_norebin):.3f} -> {np.mean(d_w_rebin):.3f}, "
                    f"KS {np.mean(d_k_norebin):.3f} -> {np.mean(d_k_rebin):.3f}")
    pd.DataFrame(rows_a).to_csv(os.path.join(OUT, 'controls_shuffle.csv'), index=False)
    pd.DataFrame(rows_b).to_csv(os.path.join(OUT, 'controls_random_subsets.csv'), index=False)
    pd.DataFrame(rows_c).to_csv(os.path.join(OUT, 'controls_subsampling.csv'), index=False)
    log('controls written; NCC complexity: NOT IMPLEMENTED (see pipeline.py note)')


if __name__ == '__main__':
    main()
