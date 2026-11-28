"""Per-subnetwork stage (secondary), fix2: for each day/condition, take
subset rows from ONE whole-brain coherence raster per day/condition
(review 1.5; the old isolated-subset raster is not used here), fit
exponents with the NCC method, and compare across subnetworks and states.
Lobes (5) and 10-regions (10) plus outside-10 anatomical groups.
Minimum-N rule applies (analyse_raster): N < 16, or < 500 avalanches,
or < 100 fitted points -> descriptive only, exponent_not_estimable.
Usage: python3 scripts/run_subnets.py [--day=...] [--regions-only]
       [--filter=mne|scipy] [--ica]
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
from run_analysis import (ROOT, OUT, get_segments, analyse_raster,
                          wholebrain_raster, subset_rows, _cond_label,
                          DAYS, log)

GROUPS = {}
_map = pd.read_csv(os.path.join(OUT, 'channel_anatomy_chibi.csv'))
for lobe, sub in _map.groupby('lobe'):
    GROUPS[f'lobe:{lobe}'] = (sub['channel'].values - 1)
for reg, sub in _map.groupby('region10'):
    if reg != 'outside-10':
        GROUPS[f'region:{reg}'] = (sub['channel'].values - 1)
for name, chs in {'SPL': [13, 19, 20, 21, 22, 30, 31, 32, 33, 41, 42, 43, 44],
                  'medial_frontal': list(range(52, 65)),
                  'medial_parietal': list(range(123, 129))}.items():
    GROUPS[f'outside:{name}'] = np.array(chs) - 1


def main():
    args = sys.argv[1:]
    days = [a.split('=', 1)[1] for a in args if a.startswith('--day=')] or list(DAYS)
    only = [a.split('=', 1)[1] for a in args if a.startswith('--only=')]
    filter_method = next((a.split('=', 1)[1] for a in args if a.startswith('--filter=')), 'mne')
    ica = '--ica' in args
    rows = []
    for day in days:
        segs = get_segments(day, filter_method=filter_method, ica=ica)
        for key, Z in segs.items():
            sess, cond = key.split('__')
            if cond not in ('awake_open', 'anesthetized'):
                continue
            label = _cond_label(day, cond)
            tag = f'{day}_{sess}_{label}_{filter_method}{"_ica" if ica else ""}'
            R_full = wholebrain_raster(Z, 'coherence', tag, threshold=4.0)
            for gname, chs in GROUPS.items():
                if only and not any(gname.startswith(o) for o in only):
                    continue
                res, _ = analyse_raster(subset_rows(R_full, chs), tag, n_channels=len(chs))
                res.update(day=day, session=sess, condition=label, group=gname,
                           n_channels=len(chs), raster='coherence',
                           method='wholebrain_rows', filter=filter_method, ica=bool(ica))
                rows.append(res)
                log(f"{tag}: {gname} Nch={len(chs)} n_av={res['n_avalanches']} "
                    f"tau={res.get('size_tau', float('nan')):.3f} alpha={res.get('dur_tau', float('nan')):.3f} "
                    f"not_estimable={res['exponent_not_estimable']} sigB={res['sigma_branch_beggs']:.3f}")
        pd.DataFrame(rows).to_csv(os.path.join(OUT, 'subnet_results.csv'), index=False)
    log(f"wrote subnet_results.csv ({len(rows)} rows)")


if __name__ == '__main__':
    main()
