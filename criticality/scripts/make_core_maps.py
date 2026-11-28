"""Map NeuroTycho Chibi channels 1-128 to the CORE consciousness networks
(Reza correction, Nov 25 18:07 PT). Primary sets are the core of the
connectome and linked to loss of consciousness; visual alone is NOT a
primary set. Lobe is kept as a secondary label only.

Sources (all read 2026-11-26):
  * Mantini et al., J Neurosci 2011;31(36):12954-12962, "Default Mode of
    Brain Function in Monkeys": monkey DMN areas 9/46d, 24/32, 8b, TPOC,
    23, 31, v23, PGm, S2i, PEa. Hubs 9/46d and 31. Two subsystems:
    (24/32, 8b, TPOC) and (23, v23, PGm).
  * Garin et al., Cell Rep 2022;39:110669, "An evolutionary gap in primate
    default mode network organization": in awake macaques the human DMN
    homologue areas split across TWO networks. FPN = PCC + parietal 7a /
    caudal IPL + 7m + superior temporal (MST, MT) + V4 + dlPFC area 8 +
    F2. FTN = mPFC (9, 32, 13, 10) + dlPFC + ACC + PCC + hippocampus +
    inferior temporal + rostrotemporal. mPFC-PCC correlation is lower than
    dlPFC-PCC in macaques (0.60 vs 0.72), opposite to humans (0.75 vs
    0.58). There is no single monkey DMN.
  * Vincent et al., Nature 2007;447:83-86: monkey default system exists
    under anaesthesia.
  * Fernandez-Espejo et al., Ann Neurol 2012;72:335-343: in 19 VS, 27 MCS,
    6 EMCS patients, PCC/precuneus-thalamus pathway integrity tracks
    awareness (lowest in VS, highest in EMCS).
  * Adams et al. 2000 (post-mortem): 80-100% of permanent vegetative
    state cases show widespread thalamic damage.

Channel assignment uses the project's own sulcus-based Chibi map
(outputs/channel_anatomy_chibi.csv, derived, not published). Medial-wall
assignments are the least certain part of the map: the 24/32 vs medial
9/10 boundary and the mid- vs posterior-cingulate boundary are
approximate, so channels 52, 53, 60, 61, 62 are left unassigned to a
core set (transition zone) rather than forced in.

Sets:
  DMN-ANT  Mantini anterior subsystem + hub 9/46d (21 ch)
  DMN-POST Mantini posterior subsystem + hub 31 (8 ch)
  DMN-PEa  Mantini DMN, no subsystem: PEa (3 ch)
  DMN-ALL  DMN-ANT + DMN-POST + DMN-PEa (32 ch)
  FPN-Garin   Garin macaque FPN (42 ch)
  FTN-Garin   Garin macaque FTN (42 ch)
  SAL-PROXY   dorsal anterior cingulate only (7 ch). Anterior insula has
              ZERO channels: the insula lies inside the lateral sulcus
              and the surface ECoG array does not record it. Salience
              network is NOT testable as a network in this dataset.
  CT-PROXY    PCC/precuneus cortical part only (8 ch = DMN-POST).
              Thalamus has ZERO channels: subcortical, not recorded by
              surface ECoG. Posterior medial corticothalamic system is
              NOT testable as a system in this dataset; only its cortical
              half is.

Overlap is real and reported, not hidden: PCC sits in both Garin's FPN
and Mantini's DMN-POST; area 8/8b sits in both DMN-ANT and FPN; the
DLPFC/mPFC channels sit in both DMN-ANT and FTN. The testable question
is therefore the Mantini split (DMN-ANT vs DMN-POST) and the Garin
split (FPN vs FTN), not a single human-DMN exponent in monkey.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'outputs')
FIG = os.path.join(ROOT, 'figures')

CORE = {
    # Mantini anterior: 9/46d (dorsal principal sulcus) + 24/32 + mPFC
    # (medial anterior) + 8b (arcuate-adjacent) + TPOC (posterior STG).
    'DMN-ANT': [14, 25, 35, 36, 37, 48, 49, 50,
                56, 57, 58, 59, 63, 64,
                15, 26, 38, 51,
                100, 101, 102],
    # Mantini posterior: 23 (posterior cingulate body) + PGm/31 (precuneus).
    'DMN-POST': [54, 55, 123, 124, 125, 126, 127, 128],
    # Mantini DMN, no subsystem: PEa (superior parietal, medial IPS bank).
    'DMN-PEa': [41, 42, 43],
    # Garin FPN: FEF/8 + F2/PMd + IPS + SPL/7a + MT/MST + V4 + PCC.
    'FPN-Garin': [15, 16, 26, 27, 28, 39, 51, 105, 106, 107,
                  2, 3, 4, 10, 11, 12, 109, 110, 111,
                  19, 20, 21, 41, 42, 43, 44,
                  100, 101, 102, 103,
                  90, 112, 113, 114,
                  54, 55, 123, 124, 125, 126, 127, 128],
    # Garin FTN: mPFC medial + DLPFC + ACC + PCC + AT + inferior temporal
    # (HV) + ventral PFC.
    'FTN-Garin': [56, 57, 58, 59, 60, 63, 64,
                  14, 25, 35, 36, 37, 48, 49, 50,
                  54, 55, 123, 124, 125, 126, 127, 128,
                  65, 66, 67, 68, 69, 70, 80, 81, 82,
                  71, 72, 73, 74, 75, 76, 77, 78,
                  5, 24],
    # Salience proxy: dorsal anterior cingulate only. Insula: 0 channels.
    'SAL-PROXY': [56, 57, 58, 59, 60, 63, 64],
    # Corticothalamic proxy: PCC/precuneus cortical part only (= DMN-POST).
    # Thalamus: 0 channels.
    'CT-PROXY': [54, 55, 123, 124, 125, 126, 127, 128],
}
CORE['DMN-ALL'] = sorted(set(CORE['DMN-ANT']) | set(CORE['DMN-POST']) | set(CORE['DMN-PEa']))

CORE_NOTES = {
    'DMN-ANT': 'Mantini anterior subsystem (24/32, 8b, TPOC) + hub 9/46d',
    'DMN-POST': 'Mantini posterior subsystem (23, v23, PGm) + hub 31',
    'DMN-PEa': 'Mantini DMN area PEa, assigned to no subsystem',
    'DMN-ALL': 'Union of DMN-ANT + DMN-POST + DMN-PEa',
    'FPN-Garin': 'Garin macaque FPN (PCC + 7a + 7m + MST/MT + V4 + area 8 + F2)',
    'FTN-Garin': 'Garin macaque FTN (mPFC + dlPFC + ACC + PCC + temporal)',
    'SAL-PROXY': 'dACC only; anterior insula has 0 channels (not recorded)',
    'CT-PROXY': 'PCC/precuneus cortical part only; thalamus has 0 channels',
}

# Medial transition zone: left unassigned (boundary approximate).
TRANSITION = [52, 53, 61, 62]


def main():
    base = pd.read_csv(os.path.join(OUT, 'channel_anatomy_chibi.csv'))
    member = {c: [] for c in range(1, 129)}
    for name, chs in CORE.items():
        for c in chs:
            member[c].append(name)
    rows = []
    for _, r in base.iterrows():
        c = int(r['channel'])
        sets = member[c]
        primary = ''
        if 'DMN-ANT' in sets:
            primary = 'DMN-ANT'
        elif 'DMN-POST' in sets:
            primary = 'DMN-POST'
        elif 'DMN-PEa' in sets:
            primary = 'DMN-PEa'
        elif 'FPN-Garin' in sets:
            primary = 'FPN-Garin'
        elif 'FTN-Garin' in sets:
            primary = 'FTN-Garin'
        amb = bool(r['ambiguous'])
        notes = []
        if c in TRANSITION:
            notes.append('medial transition zone (mid-cingulate / marginal ramus), unassigned')
        if c in (15, 26, 38, 51):
            notes.append('area 8b: in both DMN-ANT and FPN-Garin')
        if c in (100, 101, 102):
            notes.append('TPOC/MT border: in both DMN-ANT and FPN-Garin')
        if c in (54, 55, 123, 124, 125, 126, 127, 128):
            notes.append('PCC/precuneus: in DMN-POST, FPN-Garin, FTN-Garin, CT-PROXY')
        if c in (56, 57, 58, 59, 63, 64):
            notes.append('24/32 + medial PFC: boundary approximate on this map')
        rows.append(dict(channel=c, X_chibi=r['X_chibi'], Y_chibi=r['Y_chibi'],
                         lobe=r['lobe'], region10=r['region10'],
                         core_sets=';'.join(sets) if sets else '',
                         core_primary=primary,
                         core_ambiguous=amb or len(sets) > 1,
                         core_notes=' | '.join(notes)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, 'channel_anatomy_core_chibi.csv'), index=False)

    print('=== CORE SET COUNTS (of 128 channels) ===')
    for name in ['DMN-ANT', 'DMN-POST', 'DMN-PEa', 'DMN-ALL',
                 'FPN-Garin', 'FTN-Garin', 'SAL-PROXY', 'CT-PROXY']:
        chs = sorted(CORE[name])
        print(f'{name:10s} n={len(chs):3d}  {chs}')
    print(f'TRANSITION (unassigned medial): n={len(TRANSITION)}  {TRANSITION}')
    print('Channels in no core set:', sorted(set(range(1, 129)) - set().union(*[set(v) for v in CORE.values()])))
    print()
    print('=== OVERLAPS ===')
    names = list(CORE)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ov = sorted(set(CORE[a]) & set(CORE[b]))
            if ov:
                print(f'{a} x {b}: n={len(ov)} {ov}')
    print()
    print('=== MISSING NODES (not recorded by surface ECoG) ===')
    print('anterior insula (salience): 0 channels')
    print('thalamus / central thalamus / intralaminar nuclei: 0 channels')
    print('hippocampus / medial temporal (DMN): 0 channels')
    print('S2i (Mantini DMN, lateral sulcus): 0 channels')

    # Figure: core sets on the 2D map.
    colors = {'DMN-ANT': '#d62728', 'DMN-POST': '#1f77b4', 'DMN-PEa': '#7f7f7f',
              'FPN-Garin': '#2ca02c', 'FTN-Garin': '#ff7f0e',
              'SAL-PROXY': '#9467bd', 'CT-PROXY': '#17becf'}
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.set_aspect('equal')
    ax.invert_yaxis()
    plotted = set()
    for name in ['DMN-ANT', 'DMN-POST', 'DMN-PEa', 'FPN-Garin', 'FTN-Garin']:
        sub = out[out['core_sets'].str.contains(name, regex=False)]
        ax.scatter(sub['X_chibi'], sub['Y_chibi'], s=90, label=f'{name} (n={len(CORE[name])})',
                   color=colors[name], edgecolors='k', linewidths=0.5, alpha=0.9, zorder=3)
        plotted |= set(sub['channel'])
    rest = out[~out['channel'].isin(plotted)]
    ax.scatter(rest['X_chibi'], rest['Y_chibi'], s=30, color='#cccccc',
               label='not in a core set', zorder=2)
    for _, r in out.iterrows():
        ax.annotate(str(int(r['channel'])), (r['X_chibi'], r['Y_chibi']),
                    fontsize=5, ha='center', va='center', zorder=4)
    ax.set_title('NeuroTycho Chibi: core consciousness networks (derived map)\n'
                 'DMN-ANT vs DMN-POST = Mantini split; FPN vs FTN = Garin split')
    ax.legend(fontsize=8, loc='lower right')
    ax.set_xlabel('X (2D map, anterior left)')
    ax.set_ylabel('Y (2D map)')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'map_core_chibi.png'), dpi=150)
    print()
    print('wrote outputs/channel_anatomy_core_chibi.csv')
    print('wrote figures/map_core_chibi.png')


if __name__ == '__main__':
    main()
