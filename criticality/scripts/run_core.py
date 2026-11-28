"""Per-CORE-NETWORK stage, fix2 (hostile review 2026-11-26, pre-registered
before the fix2 core stage is read).

PRIMARY contrasts (exactly two):
  1. Garin: FPN-noPCC (34) vs FTN-noPCC (34), disjoint, both n=34.
  2. Posterior-vs-frontal framing, SECONDARY (not an independent
     replication of 1; shares 24/34 and 25/34 channels with the Garin
     sets): PHZ-DISJOINT (38) vs GNW-DISJOINT (35).
Descriptive only (no tau/alpha/1-sigma-nu-z, N < 16): POST-WALL-8 (8),
VIS-CONTROL-11 (11), V1-only (5). Sensitivity variant: FTN-noPCC-noHV (26).
Reference: whole128 (from the whole-brain stage, not refit here).

METHOD (review 1.5): ONE whole-brain coherence raster per day/condition,
then subset rows extracted (R[chs, :]). The isolated-subset raster is
kept only as a labelled sensitivity run (--isolated) for the two primary
contrasts; if it disagrees with the whole-brain-row result, the
whole-brain-row result stands and the isolated result is discarded.
max_raster is run for the primary contrasts (coherence vs max side by
side). Threshold sweep (3 / 3.5 / 4 / 4.25, R=0.75) is run for the two
primary contrasts on 20120730PF + 20120719KT only (runtime), written to
core_threshold_sweep.csv. Awake-closed and recovery-open are CHECKS,
reported separately, for the primary contrasts only.

Old eight sets (DMN-ANT, DMN-POST, DMN-PEa, DMN-ALL, FPN-Garin,
FTN-Garin, SAL-PROXY, CT-PROXY) are DELETED from the default run. They
are available behind --exploratory only, flagged exploratory, using the
same whole-brain-row method (never the isolated method as primary).

Sensitivity runs are separate output files, never overwriting the
primary: --ica writes core_results_ica_on.csv; --filter scipy writes
core_results_scipy.csv; --zscore segment writes
core_results_zseg.csv. Default (no flags) is the primary: MNE filter,
ICA off, z-score per session, core_results.csv.

Usage: python3 scripts/run_core.py [--day=...] [--only=FPN-noPCC,FTN-noPCC]
       [--filter=mne|scipy] [--ica] [--zscore=session|segment]
       [--isolated] [--exploratory] [--out=core_results.csv]
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
from run_analysis import (ROOT, OUT, get_segments, analyse_raster,
                          wholebrain_raster, subset_rows, _cond_label,
                          DAYS, log)
from pipeline import coherence_raster, max_raster

ALT = os.path.join(OUT, 'alternative_sets')
SET_FILES = {
    'FPN-noPCC': 'ALT-B_FPN-noPCC.csv',
    'FTN-noPCC': 'ALT-B_FTN-noPCC.csv',
    'FTN-noPCC-noHV': 'ALT-B_FTN-noPCC-noHV.csv',
    'PHZ-DISJOINT': 'ALT-C_PHZ-DISJOINT.csv',
    'GNW-DISJOINT': 'ALT-C_GNW-DISJOINT.csv',
    'POST-WALL-8': 'ALT-A_POST-WALL-8.csv',
    'VIS-CONTROL-11': 'VIS-CONTROL-11.csv',
    'V1-only': 'VIS-V1-only.csv',
}
PRIMARY_GROUPS = ['FPN-noPCC', 'FTN-noPCC']
SECONDARY_GROUPS = ['PHZ-DISJOINT', 'GNW-DISJOINT', 'FTN-noPCC-noHV']
DESCRIPTIVE_GROUPS = ['POST-WALL-8', 'VIS-CONTROL-11', 'V1-only']
ALL_GROUPS = PRIMARY_GROUPS + SECONDARY_GROUPS + DESCRIPTIVE_GROUPS
OLD_NAMES = ['DMN-ANT', 'DMN-POST', 'DMN-PEa', 'DMN-ALL',
             'FPN-Garin', 'FTN-Garin', 'SAL-PROXY', 'CT-PROXY']
SWEEP_DAYS = ['20120730PF', '20120719KT']
SWEEP_THRESHOLDS = [3.0, 3.5, 4.0, 4.25]


def load_revised_groups():
    groups = {}
    for name, fn in SET_FILES.items():
        chs = pd.read_csv(os.path.join(ALT, fn))['channel'].values
        assert len(chs) == len(set(chs)), f'duplicate channels in {name}'
        assert chs.min() >= 1 and chs.max() <= 128, f'channel out of range in {name}'
        groups[name] = np.sort(chs - 1)
    return groups


def load_old_groups():
    cmap = pd.read_csv(os.path.join(OUT, 'channel_anatomy_core_chibi.csv'))
    groups = {}
    for name in OLD_NAMES:
        chs = cmap[cmap['core_sets'].str.contains(name, regex=False, na=False)]['channel'].values
        groups[f'OLD-{name}'] = np.sort(chs - 1)
    return groups


def _fit_row(R_sub, tag, day, sess, label, kind, gname, chs, raster, method,
             filter_method, ica, threshold):
    res, _ = analyse_raster(R_sub, tag, n_channels=len(chs))
    res.update(day=day, session=sess, condition=label, kind=kind, group=gname,
               n_channels=len(chs), raster=raster, method=method,
               filter=filter_method, ica=bool(ica), threshold=float(threshold))
    return res


def main():
    args = sys.argv[1:]
    days = [a.split('=', 1)[1] for a in args if a.startswith('--day=')] or list(DAYS)
    only = [a.split('=', 1)[1] for a in args if a.startswith('--only=')]
    only = [o for o in only[0].split(',')] if only else []
    filter_method = next((a.split('=', 1)[1] for a in args if a.startswith('--filter=')), 'mne')
    ica = '--ica' in args
    zscore_mode = next((a.split('=', 1)[1] for a in args if a.startswith('--zscore=')), 'session')
    isolated = '--isolated' in args
    exploratory = '--exploratory' in args
    out_name = next((a.split('=', 1)[1] for a in args if a.startswith('--out=')), 'core_results.csv')

    GROUPS = load_revised_groups()
    if exploratory:
        GROUPS.update(load_old_groups())
    for name, chs in GROUPS.items():
        log(f'group {name}: N={len(chs)}')
    # Overlap sanity: primary pair and secondary pair must be disjoint.
    assert len(set(GROUPS['FPN-noPCC']) & set(GROUPS['FTN-noPCC'])) == 0, 'FPN/FTN overlap!'
    assert len(set(GROUPS['PHZ-DISJOINT']) & set(GROUPS['GNW-DISJOINT'])) == 0, 'PHZ/GNW overlap!'

    rows, sweep_rows, iso_rows = [], [], []
    for day in days:
        segs = get_segments(day, filter_method=filter_method, ica=ica, zscore_mode=zscore_mode)
        drug = 'propofol' if 'PF' in day else 'ketamine'
        for key, Z in segs.items():
            sess, cond = key.split('__')
            if cond not in ('awake_open', 'anesthetized', 'awake_closed', 'recovery_open'):
                continue
            label = _cond_label(day, cond)
            kind = 'primary' if cond in ('awake_open', 'anesthetized') else 'check'
            # Raster cache tag carries filter/ICA/zscore so sensitivity
            # runs never silently reuse the primary raster.
            tag = f'{day}_{sess}_{label}_{filter_method}{"_ica" if ica else ""}{"_segment" if zscore_mode == "segment" else ""}'
            # Whole-brain rasters once per day/condition (coherence + max).
            R_coh = wholebrain_raster(Z, 'coherence', tag, threshold=4.0)
            R_max = wholebrain_raster(Z, 'max', tag, threshold=4.0) if kind == 'primary' else None
            # Which groups get a full fit in this condition?
            if kind == 'primary':
                fit_groups = ALL_GROUPS
            else:
                fit_groups = PRIMARY_GROUPS  # checks: primary contrasts only
            for gname in fit_groups:
                if only and gname not in only:
                    continue
                chs = GROUPS[gname]
                R_sub = subset_rows(R_coh, chs)
                res = _fit_row(R_sub, tag, day, sess, label, kind, gname, chs,
                               'coherence', 'wholebrain_rows', filter_method, ica, 4.0)
                rows.append(res)
                log(f"{tag} {gname} coherence: Nch={len(chs)} n_av={res['n_avalanches']} "
                    f"tau={res.get('size_tau', float('nan')):.3f} "
                    f"alpha={res.get('dur_tau', float('nan')):.3f} "
                    f"not_estimable={res['exponent_not_estimable']}")
                if kind == 'primary' and gname in PRIMARY_GROUPS and R_max is not None:
                    R_sub_max = subset_rows(R_max, chs)
                    res_m = _fit_row(R_sub_max, tag, day, sess, label, kind, gname, chs,
                                     'max', 'wholebrain_rows', filter_method, ica, 4.0)
                    rows.append(res_m)
                    log(f"{tag} {gname} max: n_av={res_m['n_avalanches']} "
                        f"tau={res_m.get('size_tau', float('nan')):.3f}")
            # Threshold sweep: primary run only (sensitivity runs skip it),
            # primary contrasts, sweep days only, primary conditions.
            if kind == 'primary' and day in SWEEP_DAYS and out_name == 'core_results.csv':
                for thr in SWEEP_THRESHOLDS:
                    if thr == 4.0:
                        continue  # already in rows
                    R_thr = wholebrain_raster(Z, 'coherence', tag, threshold=thr)
                    for gname in PRIMARY_GROUPS:
                        if only and gname not in only:
                            continue
                        chs = GROUPS[gname]
                        res = _fit_row(subset_rows(R_thr, chs), tag, day, sess, label,
                                       'sweep', gname, chs, 'coherence',
                                       'wholebrain_rows', filter_method, ica, thr)
                        sweep_rows.append(res)
                        log(f"SWEEP {tag} {gname} thr={thr}: tau={res.get('size_tau', float('nan')):.3f}")
            # Isolated-subset sensitivity: primary contrasts only, labelled.
            if isolated and kind == 'primary':
                for gname in PRIMARY_GROUPS:
                    if only and gname not in only:
                        continue
                    chs = GROUPS[gname]
                    R_iso = coherence_raster(Z, channels=chs, threshold=4.0)
                    res = _fit_row(R_iso, tag, day, sess, label, kind, gname, chs,
                                   'coherence', 'isolated_SUBSET_SENSITIVITY_ONLY',
                                   filter_method, ica, 4.0)
                    iso_rows.append(res)
                    log(f"ISOLATED {tag} {gname}: tau={res.get('size_tau', float('nan')):.3f} "
                        f"(sensitivity only; discarded if it disagrees with wholebrain_rows)")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, out_name), index=False)
    log(f"wrote {out_name} ({len(rows)} rows)")
    # Sweep / isolated files are suffixed by the run name so sensitivity
    # runs never overwrite the primary sweep file.
    stem = out_name.replace('core_results', '').replace('.csv', '').lstrip('_')
    sweep_name = 'core_threshold_sweep.csv' if not stem else f'core_threshold_sweep_{stem}.csv'
    iso_name = 'core_isolated_sensitivity.csv' if not stem else f'core_isolated_sensitivity_{stem}.csv'
    if sweep_rows:
        pd.DataFrame(sweep_rows).to_csv(os.path.join(OUT, sweep_name), index=False)
        log(f"wrote {sweep_name} ({len(sweep_rows)} rows)")
    if iso_rows:
        pd.DataFrame(iso_rows).to_csv(os.path.join(OUT, iso_name), index=False)
        log(f"wrote {iso_name} ({len(iso_rows)} rows)")


if __name__ == '__main__':
    main()
