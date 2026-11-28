"""Driver for the NeuroTycho per-subnetwork avalanche analysis (fix2).

Revisions (hostile review 2026-11-26, pre-registered before the fix2 core
stage is read):
  * PRIMARY filter is MNE (filter_session_mne); scipy filter is a labelled
    sensitivity run only. ICA is an automated FastICA on/off sensitivity,
    never Varley's hand ICA. Primary run: MNE filter, ICA off.
  * Cuts: awake-open + anesthetized are primary (Varley). Awake-closed and
    recovery-open are CHECKS (within-awake stability, return of
    consciousness), not primary conditions.
  * Minimum-N rule (pre-registered): no tau/alpha/1-sigma-nu-z fit for any
    set with N < 16 channels, or < 500 avalanches, or < 100 fitted points.
    Below those floors the row carries descriptive stats + branching only,
    exponent columns are empty, exponent_not_estimable=True.
  * NCC complexity is NOT computed (see pipeline.py note); its absence is
    a stated limit, not a silent omission.
  * Whole-brain replication gate (Varley Table 1, excluding the duplicated
    719KT ketamine row): tau within 0.3, alpha within 0.5 per day/condition.
    check_gate.py enforces it after stage 3; run_beast.sh stops on FAIL.
Stages (run in order; each caches to outputs/cache so reruns are cheap):
  inventory : list zip contents, sessions, condition labels + durations.
  wholebrain: filter + cuts + coherence raster (whole 128) + max raster,
              fits, branching, shape collapse; compare vs Varley Table 1.
  subnets   : same, per lobe (5) and per 10-region (10), per day/condition.
  controls  : see run_controls.py.
  figures   : see make_figures.py.
Usage: python3 scripts/run_analysis.py <stage> [--day 20120730PF ...]
Days: 20120719KT, 20120730PF, 20120802PF, 20120813KT.
"""
import sys, os, json, time, zipfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
import numpy as np
import pandas as pd
from pipeline import (load_day_zip, cut_segment, filter_session_mne,
                      filter_session_scipy, zscore_rows, apply_ica,
                      coherence_raster, max_raster, extract_avalanches,
                      branching_estimates)
from ncc import (plparams, sizegivdurwls, avgshapes, avshapecollapse,
                 avshapecollapsestd)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(ROOT, 'outputs')
CACHE = os.path.join(OUT, 'cache')
os.makedirs(CACHE, exist_ok=True)

DAYS = {'20120719KT': '20120719KT_Chibi.zip', '20120730PF': '20120730PF_Chibi.zip',
        '20120802PF': '20120802PF_Chibi.zip', '20120813KT': '20120813KT_Chibi.zip'}
# Varley Table 1 (tau, xminS, xmaxS, alpha, xminD, xmaxD). The published
# 719KT ketamine row is an exact duplicate of its awake row and is OMITTED
# as a replication target (review 1.4 item 13).
VARLEY_TABLE1 = {
    ('20120813KT', 'awake'): (2.709, 16, 196, 4.422, 8, 30),
    ('20120813KT', 'ketamine'): (2.225, 6, 60, 3.007, 4, 17),
    ('20120802PF', 'awake'): (2.484, 13, 368, 4.783, 9, 41),
    ('20120802PF', 'propofol'): (2.295, 2, 40, 3.407, 3, 16),
    ('20120730PF', 'awake'): (2.834, 14, 316, 3.679, 7, 32),
    ('20120730PF', 'propofol'): (2.299, 2, 56, 2.446, 1, 8),
    ('20120719KT', 'awake'): (2.93, 22, 634, 4.029, 8, 67),
}
MIN_N_CHANNELS = 16
MIN_AVALANCHES = 500
MIN_FIT_POINTS = 100

# Primary conditions (Varley). Checks are separate and labelled as such.
PRIMARY_CONDMAP = {'awake_open': 'awake', 'anesthetized': None}  # drug filled per day
CHECK_CONDMAP = {'awake_closed': 'awake_closed', 'recovery_open': 'recovery'}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _filter_session(X, method, zscore_mode):
    """Filter one session. method 'mne' (primary) or 'scipy' (sensitivity).
    zscore_mode 'session' (Varley-faithful: z-score over the whole session,
    then cut) or 'segment' (filter without z-score; caller z-scores each
    cut segment). Returns filtered (possibly un-z-scored) array."""
    fn = filter_session_mne if method == 'mne' else filter_session_scipy
    return fn(X, zscore=(zscore_mode == 'session'))


def get_segments(day, filter_method='mne', ica=False, zscore_mode='session'):
    """Load + filter one day, return {sess__cond: Z (128,T)}.
    Conditions cut: awake_open, awake_closed, anesthetized (primary +
    awake-closed check), recovery_open (Session3 RecoveryEyesOpened,
    return-of-consciousness check), recovery_closed (Session2, kept in
    the cache but not used as a primary or check condition).
    Cache key includes filter/ICA/zscore choices so sensitivity runs do
    not silently reuse the primary cache."""
    tag = f"{filter_method}{'_ica' if ica else ''}_{zscore_mode}"
    cache = os.path.join(CACHE, f'{day}_segments_{tag}.npz')
    if os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        return {k: d[k] for k in d.files}
    zpath = os.path.join(DATA, DAYS[day])
    log(f'loading {zpath} [filter={filter_method} ica={ica} zscore={zscore_mode}]')
    days = load_day_zip(zpath)
    log(f'sessions: {list(days)}')
    segs = {}
    cuts = {
        'awake_open': ('AwakeEyesOpened-Start', 'AwakeEyesOpened-End'),
        'awake_closed': ('AwakeEyesClosed-Start', 'AwakeEyesClosed-End'),
        'anesthetized': ('Anesthetized-Start', 'Anesthetized-End'),
        'recovery_open': ('RecoveryEyesOpened-Start', 'RecoveryEyesOpened-End'),
        'recovery_closed': ('RecoveryEyesClosed-Start', 'RecoveryEyesClosed-End'),
    }
    for sess, dd in days.items():
        conds = dd['conditions']
        log(f'{sess}: T={dd["T"]} ({dd["T"]/1000:.0f}s) labels={dd["labels"]}')
        Z = _filter_session(dd['X'], filter_method, zscore_mode)
        if ica:
            try:
                Z, info = apply_ica(Z, seed=0)
                log(f'  ICA {sess}: rejected {info["rejected"]} (n={info["n_rejected"]}, converged={info["converged"]})')
            except Exception as e:
                log(f'  ICA FAILED {sess}: {type(e).__name__}: {e} -- falling back to no-ICA for this session')
        for name, (a, b) in cuts.items():
            if a in conds and b in conds and conds[b] > conds[a]:
                # Clamp indices to [0, T]: ConditionIndex can be negative
                # (20120802PF Session3 RecoveryEyesOpened-Start = -100),
                # and a negative start index would silently slice from the
                # end of the array and produce an empty segment.
                a_idx = max(0, int(conds[a])); b_idx = min(Z.shape[1], int(conds[b]))
                if b_idx <= a_idx:
                    log(f'  SKIP {sess}__{name}: clamped segment empty ({conds[a]}:{conds[b]})')
                    continue
                seg = Z[:, a_idx:b_idx]
                if zscore_mode == 'segment':
                    seg = zscore_rows(seg)
                key = f'{sess}__{name}'
                segs[key] = np.ascontiguousarray(seg, dtype=np.float32)
                log(f'  {key}: {segs[key].shape[1]/1000:.1f}s')
    np.savez_compressed(cache, **segs)
    return segs


def analyse_raster(R, tag, n_channels=None):
    """Full avalanche analysis of one binary raster, NCC Toolbox method.
    Minimum-N rule (pre-registered, fix2): if n_channels < 16, or
    n_avalanches < 500, or the fitted point count < 100, the exponent
    columns are left empty and exponent_not_estimable=True with a reason.
    Descriptive stats and branching sigma are always reported."""
    S, T, prof = extract_avalanches(R)
    out = {'tag': tag, 'n_avalanches': int(len(S)),
           'event_rate_per_ms': float(R.sum() / R.shape[1]) if R.shape[1] else float('nan'),
           'mean_size': float(S.mean()) if len(S) else np.nan,
           'max_size': int(S.max()) if len(S) else 0,
           'mean_duration_ms': float(T.mean()) if len(T) else np.nan,
           'max_duration_ms': int(T.max()) if len(T) else 0,
           'exponent_not_estimable': False, 'exponent_reason': ''}
    if n_channels is not None and n_channels < MIN_N_CHANNELS:
        out['exponent_not_estimable'] = True
        out['exponent_reason'] = f'N={n_channels}<{MIN_N_CHANNELS}'
    elif len(S) < MIN_AVALANCHES:
        out['exponent_not_estimable'] = True
        out['exponent_reason'] = f'n_avalanches={len(S)}<{MIN_AVALANCHES}'
    if not out['exponent_not_estimable'] and len(S) >= MIN_AVALANCHES:
        fs = plparams(S, seed=1)
        out.update(size_tau=fs['alpha'], size_xmin=fs['xmin'], size_xmax=fs['xmax'],
                   size_ks=fs['ks'], size_p=fs['p'], size_n_fit=fs['n_fit'],
                   size_accepted=fs['accepted'], size_ranges_tested=fs['ranges_tested'])
        fd = plparams(T, seed=2)
        out.update(dur_tau=fd['alpha'], dur_xmin=fd['xmin'], dur_xmax=fd['xmax'],
                   dur_ks=fd['ks'], dur_p=fd['p'], dur_n_fit=fd['n_fit'],
                   dur_accepted=fd['accepted'], dur_ranges_tested=fd['ranges_tested'])
        if fs['n_fit'] < MIN_FIT_POINTS or fd['n_fit'] < MIN_FIT_POINTS:
            for k in ('size_tau', 'size_xmin', 'size_xmax', 'size_ks', 'size_p',
                      'size_accepted', 'dur_tau', 'dur_xmin', 'dur_xmax',
                      'dur_ks', 'dur_p', 'dur_accepted'):
                out.pop(k, None)
            out['exponent_not_estimable'] = True
            out['exponent_reason'] = f'n_fit size={fs["n_fit"]} dur={fd["n_fit"]}<{MIN_FIT_POINTS}'
            out['size_n_fit'] = fs['n_fit']; out['dur_n_fit'] = fd['n_fit']
        else:
            slope, se, npts, Tv, Sm = sizegivdurwls(S, T, fd['xmin'], fd['xmax'])
            out['inv_sigma_nu_z_reg'] = slope
            out['inv_sigma_nu_z_reg_se'] = se
            out['inv_sigma_nu_z_reg_npts'] = npts
            if np.isfinite(fs['alpha']) and np.isfinite(fd['alpha']):
                pred = (fd['alpha'] - 1) / (fs['alpha'] - 1)
                out['inv_sigma_nu_z_pred'] = float(pred)
                out['exp_rel_pct_diff'] = float(100 * abs(slope - pred) / ((slope + pred) / 2)) if np.isfinite(slope) else np.nan
            avg = avgshapes(prof, T)
            g, err, curv, *_ = avshapecollapse(avg)
            out['inv_sigma_nu_z_collapse'] = g
            out['collapse_error'] = err
            out['collapse_curvature'] = curv
            if np.isfinite(g):
                sd, _ = avshapecollapsestd(prof, T, n_trials=10, seed=3)
                out['inv_sigma_nu_z_collapse_se'] = sd
    sb, smr, nbin = branching_estimates(R)
    out['sigma_branch_beggs'] = sb; out['sigma_branch_MR'] = smr
    return out, (S, T, prof)


def raster_for(Z, channels, rtype='coherence', tag='', threshold=4.0):
    """Compute (and cache) a raster on the given channels. Cache key
    includes raster type and threshold. NOTE: this is the ISOLATED-subset
    raster; the primary core method must NOT call it per subset (review
    1.5). It is kept for the whole-brain raster (channels=all 128) and
    for the labelled isolated sensitivity run only."""
    fn = os.path.join(CACHE, f'raster_{tag}_{rtype}_thr{threshold}.npy')
    if os.path.exists(fn):
        return np.load(fn)
    t0 = time.time()
    if rtype == 'coherence':
        R = coherence_raster(Z, channels=channels, threshold=threshold)
    else:
        R = max_raster(Z, channels=channels, threshold=threshold)
    np.save(fn, R)
    log(f'raster {tag} {rtype} thr={threshold}: {R.shape} events={int(R.sum())} in {time.time()-t0:.0f}s')
    return R


def wholebrain_raster(Z, rtype='coherence', tag='', threshold=4.0):
    """ONE whole-brain raster per day/condition (128 channels). All subset
    analyses extract rows from this raster (review 1.5)."""
    return raster_for(Z, np.arange(128), rtype=rtype, tag=tag + '_whole128',
                      threshold=threshold)


def subset_rows(R_full, chs):
    """Extract subset rows from a whole-brain raster. chs are 0-based."""
    return np.ascontiguousarray(R_full[np.asarray(chs), :])


def _cond_label(day, cond):
    drug = 'propofol' if 'PF' in day else 'ketamine'
    if cond == 'anesthetized':
        return drug
    if cond == 'awake_open':
        return 'awake'
    return CHECK_CONDMAP.get(cond, cond)


def main():
    stage = sys.argv[1]
    days = [a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--day=')] or list(DAYS)
    filter_method = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--filter=')), 'mne')
    ica = '--ica' in sys.argv[2:]
    zscore_mode = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--zscore=')), 'session')
    out_name = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--out=')), 'wholebrain_results.csv')
    if stage == 'inventory':
        rows = []
        for day in days:
            zpath = os.path.join(DATA, DAYS[day])
            if not os.path.exists(zpath):
                print(day, 'MISSING', zpath); continue
            print(day, os.path.getsize(zpath) / 1e9, 'GB')
            zf = zipfile.ZipFile(zpath)
            for n in sorted(zf.namelist()):
                print('   ', n, zf.getinfo(n).file_size)
            dd = load_day_zip(zpath)
            for sess, d in dd.items():
                rows.append(dict(day=day, session=sess, T_samples=d['T'],
                                 duration_s=d['T'] / 1000, labels='|'.join(d['labels']),
                                 conditions=json.dumps(d['conditions'])))
        pd.DataFrame(rows).to_csv(os.path.join(OUT, 'dataset_inventory.csv'), index=False)
        print(pd.DataFrame(rows).to_string(index=False))
    elif stage == 'wholebrain':
        rows = []
        for day in days:
            segs = get_segments(day, filter_method=filter_method, ica=ica, zscore_mode=zscore_mode)
            for key, Z in segs.items():
                sess, cond = key.split('__')
                if cond not in ('awake_open', 'anesthetized', 'awake_closed', 'recovery_open'):
                    continue
                label = _cond_label(day, cond)
                kind = 'primary' if cond in ('awake_open', 'anesthetized') else 'check'
                # Raster cache tag carries filter/ICA/zscore so sensitivity
                # runs never silently reuse the primary raster.
                tag = f'{day}_{sess}_{label}_{filter_method}{"_ica" if ica else ""}{"_segment" if zscore_mode == "segment" else ""}'
                for rtype in (('coherence', 'max') if kind == 'primary' else ('coherence',)):
                    R = wholebrain_raster(Z, rtype, tag)
                    res, _ = analyse_raster(R, tag + '_' + rtype, n_channels=128)
                    res.update(day=day, session=sess, condition=label, kind=kind,
                               raster=rtype, n_channels=128, group='whole128',
                               filter=filter_method, ica=bool(ica))
                    v = VARLEY_TABLE1.get((day, label))
                    if v and rtype == 'coherence' and kind == 'primary':
                        res.update(varley_tau=v[0], varley_alpha=v[3])
                    rows.append(res)
                    log(f"{tag} {rtype} [{kind}]: n_av={res['n_avalanches']} tau={res.get('size_tau', float('nan')):.3f} "
                        f"alpha={res.get('dur_tau', float('nan')):.3f} sigma_beggs={res['sigma_branch_beggs']:.3f}")
        pd.DataFrame(rows).to_csv(os.path.join(OUT, out_name), index=False)
        log(f'wrote {out_name} ({len(rows)} rows)')
        log('NCC complexity: NOT IMPLEMENTED (see pipeline.py note); absence is a stated limit, not a silent omission.')
    elif stage in ('subnets', 'controls', 'figures'):
        print(f'stage {stage} not yet run - use run_subnets.py / run_controls.py')
    else:
        print('unknown stage', stage)


if __name__ == '__main__':
    main()
