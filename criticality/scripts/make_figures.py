"""Build figures from cached rasters + result CSVs (fix2).
  * ccdf_size/duration per revised core set, awake vs drug, for the
    propofol day (20120730PF) and the ketamine day (20120719KT). Read the
    whole-brain raster from outputs/cache and extract subset rows.
  * exponents_core.png: tau and alpha per revised core set per condition,
    from outputs/core_results.csv (+ whole-brain reference), mean across
    days with range bars (n=2 days per drug; the day, not the avalanche,
    is the unit). FAILS LOUDLY (raises) if a primary set's exponent is
    missing, instead of silently dropping the row.
Usage: python3 scripts/make_figures.py
"""
import os, glob, sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pipeline import extract_avalanches

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'outputs')
CACHE = os.path.join(OUT, 'cache')
FIG = os.path.join(ROOT, 'figures')
ALT = os.path.join(OUT, 'alternative_sets')

CORE_ORDER = ['FPN-noPCC', 'FTN-noPCC', 'PHZ-DISJOINT', 'GNW-DISJOINT',
              'FTN-noPCC-noHV', 'POST-WALL-8', 'VIS-CONTROL-11', 'whole128']
PRIMARY = ['FPN-noPCC', 'FTN-noPCC']
SET_FILES = {
    'FPN-noPCC': 'ALT-B_FPN-noPCC.csv', 'FTN-noPCC': 'ALT-B_FTN-noPCC.csv',
    'FTN-noPCC-noHV': 'ALT-B_FTN-noPCC-noHV.csv',
    'PHZ-DISJOINT': 'ALT-C_PHZ-DISJOINT.csv', 'GNW-DISJOINT': 'ALT-C_GNW-DISJOINT.csv',
    'POST-WALL-8': 'ALT-A_POST-WALL-8.csv', 'VIS-CONTROL-11': 'VIS-CONTROL-11.csv',
}


def _ccdf(x):
    xs = np.sort(np.asarray(x, dtype=float))
    return xs, 1.0 - np.arange(1, len(xs) + 1) / len(xs)


def _load_group_rows(gname):
    if gname == 'whole128':
        return np.arange(128)
    chs = pd.read_csv(os.path.join(ALT, SET_FILES[gname]))['channel'].values
    return np.sort(chs - 1)


def ccdf_figures():
    for day, drug in (('20120730PF', 'propofol'), ('20120719KT', 'ketamine')):
        for kind, idx in (('size', 0), ('duration', 1)):
            fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharex=True, sharey=True)
            axes = axes.ravel()
            for ax, gname in zip(axes, CORE_ORDER):
                got = False
                for cond, ls, col in (('awake', '-', '#1f77b4'), (drug, '--', '#d62728')):
                    # Primary raster only: MNE filter, ICA off (tag ..._mne_whole128_...).
                    pat = os.path.join(CACHE, f'raster_{day}_*_{cond}_mne_whole128_coherence_thr4.0.npy')
                    files = sorted(glob.glob(pat))
                    if not files:
                        continue
                    R = np.load(files[0])
                    Rsub = R[_load_group_rows(gname), :]
                    S, T, _ = extract_avalanches(Rsub)
                    vals = S if kind == 'size' else T
                    if len(vals) < 50:
                        continue
                    xs, cc = _ccdf(vals)
                    ax.loglog(xs, cc, ls, color=col, lw=1.2,
                              label=f'{cond} (n={len(vals)})')
                    got = True
                ax.set_title(f'{gname}', fontsize=10)
                ax.grid(True, alpha=0.3)
                if got:
                    ax.legend(fontsize=7)
            for ax in axes:
                ax.set_xlabel('size S' if kind == 'size' else 'duration T (ms)')
                ax.set_ylabel('CCDF')
            fig.suptitle(f'{day} ({drug}): avalanche {kind} CCDF per core set '
                         f'(whole-brain raster rows)', fontsize=12)
            fig.tight_layout(rect=[0, 0, 1, 0.95])
            fig.savefig(os.path.join(FIG, f'ccdf_{kind}_{day}.png'), dpi=130)
            plt.close(fig)
            print(f'wrote ccdf_{kind}_{day}.png')


def exponent_figure():
    p = os.path.join(OUT, 'core_results.csv')
    if not os.path.exists(p):
        raise RuntimeError('core_results.csv missing; cannot build exponent figure')
    df = pd.read_csv(p)
    if df.empty:
        raise RuntimeError('core_results.csv has 0 rows; cannot build exponent figure')
    df = df[(df['raster'] == 'coherence') & (df['method'] == 'wholebrain_rows')
            & (df['kind'] == 'primary')]
    # Fail loudly if a primary set's exponent is missing.
    for g in PRIMARY:
        sub = df[df['group'] == g]
        if sub.empty or sub['size_tau'].dropna().empty:
            raise RuntimeError(f'primary set {g} has no fitted size_tau in core_results.csv; '
                               'refusing to plot a figure that silently drops it')
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=False)
    for ax, col, title in ((axes[0], 'size_tau', 'size exponent tau'),
                           (axes[1], 'dur_tau', 'duration exponent alpha')):
        for cond, marker, color in (('awake', 'o', '#1f77b4'),
                                    ('propofol', 's', '#d62728'),
                                    ('ketamine', '^', '#2ca02c')):
            sub = df[df['condition'] == cond]
            if sub.empty:
                continue
            xs, ys, lo, hi = [], [], [], []
            for i, g in enumerate(CORE_ORDER):
                v = sub[sub['group'] == g][col].dropna().values
                if len(v) == 0:
                    continue  # descriptive-only sets have no exponent; their absence is labelled in the report, not hidden here
                xs.append(i)
                ys.append(float(np.mean(v)))
                lo.append(float(np.min(v)))
                hi.append(float(np.max(v)))
            if not xs:
                continue
            xs = np.array(xs); ys = np.array(ys)
            lo = np.array(lo); hi = np.array(hi)
            ax.errorbar(xs, ys, yerr=[ys - lo, hi - ys], fmt=marker, color=color,
                        capsize=3, label=f'{cond} (mean, range over days, n=2 days/drug)')
        ax.set_xticks(range(len(CORE_ORDER)))
        ax.set_xticklabels(CORE_ORDER, rotation=30, ha='right', fontsize=9)
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle('Core-network exponents by state (NCC plparams fit, whole-brain raster rows)',
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(FIG, 'exponents_core.png'), dpi=130)
    plt.close(fig)
    print('wrote exponents_core.png')


if __name__ == '__main__':
    ccdf_figures()
    exponent_figure()
