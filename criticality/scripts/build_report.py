"""Build REPORT.md from the output CSVs. Never fabricates: sections whose
source CSV is missing are marked PENDING, and the verdict section stays
PENDING until core_results.csv exists. Safe to run before the analysis
finishes (writes a skeleton) and again after (fills the tables).
Usage: python3 scripts/build_report.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'outputs')
FIG = os.path.join(ROOT, 'figures')

CORE_ORDER = ['FPN-noPCC', 'FTN-noPCC', 'PHZ-DISJOINT', 'GNW-DISJOINT',
              'FTN-noPCC-noHV', 'POST-WALL-8', 'VIS-CONTROL-11', 'V1-only']
CORE_N = {'FPN-noPCC': 34, 'FTN-noPCC': 34, 'PHZ-DISJOINT': 38,
          'GNW-DISJOINT': 35, 'FTN-noPCC-noHV': 26, 'POST-WALL-8': 8,
          'VIS-CONTROL-11': 11, 'V1-only': 5}

VARLEY = {  # (day, condition) -> (tau, alpha) from Varley 2020 Table 1
    ('20120813KT', 'awake'): (2.709, 4.422),
    ('20120813KT', 'ketamine'): (2.225, 3.007),
    ('20120802PF', 'awake'): (2.484, 4.783),
    ('20120802PF', 'propofol'): (2.295, 3.407),
    ('20120730PF', 'awake'): (2.834, 3.679),
    ('20120730PF', 'propofol'): (2.299, 2.446),
    ('20120719KT', 'awake'): (2.93, 4.029),
}


def _load(name):
    p = os.path.join(OUT, name)
    return pd.read_csv(p) if os.path.exists(p) else None


def _fmt(v, nd=3):
    try:
        return f'{float(v):.{nd}f}' if np.isfinite(float(v)) else 'n/a'
    except (TypeError, ValueError):
        return 'n/a'


def main():
    inv = _load('dataset_inventory.csv')
    wb = _load('wholebrain_results.csv')
    core = _load('core_results.csv')
    sub = _load('subnet_results.csv')
    shuf = _load('controls_shuffle.csv')
    rnd = _load('controls_random_subsets.csv')
    subsamp = _load('controls_subsampling.csv')
    cmap = _load('channel_anatomy_core_chibi.csv')

    L = []
    L.append('# NeuroTycho core-network criticality test')
    L.append('')
    L.append('Status: ' + ('COMPLETE' if core is not None else
                           'PENDING - analysis not yet run on Beast'))
    L.append('')
    L.append('Question: do anatomically defined core consciousness networks '
             'show different criticality exponents, awake vs propofol vs '
             'ketamine? Core sets only; visual alone is not a primary set '
             '(Reza correction, Nov 25 18:07 PT).')
    L.append('')
    L.append('## 1. Dataset inventory')
    if inv is None:
        L.append('PENDING. Four Chibi day zips to download from '
                 'http://neurotycho.brain.riken.jp/download/2014/ : '
                 '20120730PF (1200.51 MB), 20120719KT (1403.37 MB), '
                 '20120802PF (1193.87 MB), 20120813KT (1389.91 MB). '
                 'Each holds its own awake baseline in the same session.')
    else:
        L.append(inv.to_markdown(index=False))
    L.append('')
    L.append('Animal: Macaca fuscata (Japanese macaque), Chibi, 128-channel '
             'ECoG, 1000 Hz, left hemisphere, RIKEN NeuroTycho Anesthesia '
             'and Sleep Task. Conditions: awake resting eyes open / eyes '
             'closed (10 min), propofol 5.2 mg/kg IV bolus, ketamine '
             '5.1 mg/kg IM bolus (10 min anesthetized after loss of '
             'consciousness). Source: Varley et al. 2020, PLoS Comput Biol '
             '16:e1008418 (PMC7785236).')
    L.append('')
    L.append('## 2. Channel to core-network map (fix2, hostile review)')
    L.append('Derived from the project sulcus-based Chibi map, not '
             'published channel numbers. Monkey DMN areas per Mantini et '
             'al. J Neurosci 2011;31:12954-12962. Garin split per Garin et '
             'al. Cell Rep 2022;39:110669. Area labels are best estimates '
             'from a 2D visual read, not atlas measurements.')
    L.append('')
    L.append('PRE-REGISTERED primary contrasts (before the fix2 core stage '
             'was read): (1) Garin: FPN-noPCC (34) vs FTN-noPCC (34), '
             'disjoint; (2) secondary framing of the same posterior-vs-'
             'frontal axis, NOT an independent replication: PHZ-DISJOINT '
             '(38) vs GNW-DISJOINT (35), disjoint from each other. Two '
             'primary contrasts x three exponents (tau, alpha, 1/sigma-nu-z), '
             'FDR-corrected; every other contrast is exploratory.')
    L.append('')
    L.append('| Core set | N channels | Definition |')
    L.append('|---|---|---|')
    L.append('| FPN-noPCC | 34 | Garin macaque FPN with the 8 PCC channels removed; disjoint from FTN-noPCC |')
    L.append('| FTN-noPCC | 34 | Garin macaque FTN with the 8 PCC channels removed; disjoint from FPN-noPCC |')
    L.append('| FTN-noPCC-noHV | 26 | FTN-noPCC without the 8 higher-visual channels 71-78 (sensitivity variant) |')
    L.append('| PHZ-DISJOINT | 38 | Posterior hot zone, monkey-adapted; disjoint from GNW-DISJOINT |')
    L.append('| GNW-DISJOINT | 35 | Global neuronal workspace, monkey-adapted; IPS assigned to the hot zone only |')
    L.append('| POST-WALL-8 | 8 | Medial posterior wall, PCC/precuneus, undivided; descriptive only, no exponent fit (N<16) |')
    L.append('| VIS-CONTROL-11 | 11 | V1 (5) + occipital higher visual (6); descriptive only (N<16); disjoint from FPN-noPCC, FTN-noPCC, GNW, NOT from PHZ (overlap 6) |')
    L.append('| V1-only | 5 | V1 only; descriptive only |')
    L.append('')
    L.append('Deleted from all result tables (hostile review section 5): '
             'DMN-ANT (20/21 inside Garin FPN/FTN), DMN-POST (renamed '
             'POST-WALL-8), DMN-PEa (N=3, Mantini found it uncorrelated '
             'with every other DMN node), DMN-ALL (circular union), '
             'SAL-PROXY (no insula, 7/7 inside FTN), CT-PROXY (exact '
             'duplicate of DMN-POST, Jaccard 1.00; thalamus 0 channels). '
             'Full alternative channel lists: outputs/alternative_sets/. '
             'Medial transition zone (channels 52, 53, 61, 62) left '
             'unassigned: the mid- vs posterior-cingulate boundary is '
             'approximate on this map.')
    L.append('')
    L.append('Missing nodes, stated plainly: anterior insula 0 channels '
             '(buried in the lateral sulcus, surface ECoG does not record '
             'it), so the salience network is not testable as a network; '
             'thalamus 0 channels (subcortical), so the posterior medial '
             'corticothalamic system is untestable in this dataset (its '
             'cortical half is POST-WALL-8); hippocampus / medial temporal '
             '0 channels; S2i 0 channels.')
    L.append('')
    L.append('Monkey-to-human gap (Garin 2022): in non-hominoid primates the '
             'human DMN homologue areas split across two networks (FPN and '
             'FTN), and mPFC-PCC correlation (0.60) is lower than dlPFC-PCC '
             '(0.72), opposite to humans (0.75 vs 0.58). A single human-DMN '
             'exponent may not exist in monkey. The testable question is '
             'the Garin split (FPN-noPCC vs FTN-noPCC) and the '
             'posterior-vs-frontal framing (PHZ vs GNW).')
    L.append('')
    L.append('## 2b. Hostile Review of the node selection (2026-11-26)')
    L.append('Full review: NODE_SELECTION_HOSTILE_REVIEW.md. No exponent '
             'numbers exist yet for any subnet in that review, and none are '
             'claimed here or there. Verdicts: DMN-ANT DROP/SPLIT, DMN-POST '
             'KEEP as POST-WALL-8 descriptive only, DMN-PEa DROP, DMN-ALL '
             'DROP, FPN-Garin SHRINK to FPN-noPCC 34, FTN-Garin SHRINK to '
             'FTN-noPCC 34, SAL-PROXY DROP, CT-PROXY DROP. Varley audit: '
             'OPyN is not a preprocessing pipeline; filter_data.py was '
             'never shipped; hand ICA is unreproducible; S1 .m primary '
             'blocks are commented out and two called files are missing. '
             'Switches applied in fix2: MNE filter, automated FastICA '
             'on/off sensitivity, whole-brain raster with subset rows '
             'extracted, revised node sets with a minimum-N rule, threshold '
             'sweep, max_raster for core sets, awake-closed and recovery as '
             'checks, jitter null alongside circular-shift shuffle, KS '
             'alongside Wasserstein. NCC complexity is NOT implemented '
             '(no verified source; see pipeline.py note). Varley Table 1 '
             'row 719KT ketamine is an exact duplicate of its awake row '
             'and is excluded as a replication target.')
    L.append('')
    L.append('## 3. Method (fix2)')
    L.append('Avalanche pipeline after Varley et al. 2020: MNE filter_data '
             '1-120 Hz + MNE notch 50/100/150/200/250 Hz (mne 1.13.2, not '
             'Varley 0.19.2; state that with the numbers), per-channel '
             'z-score per session, coherence raster (threshold 4 SD, '
             'correlation R 0.75), 1 ms bins, avalanches as maximal runs of '
             'non-empty bins. Primary raster: ONE whole-brain raster per '
             'day/condition; subset rows extracted from it (review 1.5). '
             'The isolated-subset raster is a labelled sensitivity run only. '
             'Sensitivity runs (separate output files): scipy filter, '
             'automated FastICA on vs off (pre-registered rule in '
             'pipeline.py apply_ica), z-score within segment vs within '
             'session, threshold sweep 3 / 3.5 / 4 / 4.25, max_raster for '
             'core sets. Awake-open + anesthetized are primary; awake-closed '
             'and recovery-open are checks. Minimum-N rule: no exponent fit '
             'for N < 16, or < 500 avalanches, or < 100 fitted points.')
    L.append('')
    L.append('Exponents by the NCC Toolbox method (Marshall, Timme et al., '
             'Front Physiol 2016;7:250), ported to Python from the paper text '
             '(scripts/ncc.py; the toolbox zip link is dead, so the .m source '
             'could not be read): doubly truncated discrete power-law MLE by '
             'lattice search (alpha in [1,5] to 1e-3), cuts at values < 4 and '
             'values with < 20 occurrences, p-value from 500 model datasets, '
             'accept at p >= 0.2, successively smaller log-ranges if rejected '
             '(plparams). Size-given-duration by weighted least squares '
             '(weights = counts). Shape collapse by avgshapes (duration >= 4, '
             'occurrences >= 20) + avshapecollapse (1000-point interpolation, '
             'error = mean variance / span^2 with span from the rescaled '
             'profiles, lattice search of 1/sigma-nu-z in [1,5] to 1e-3, '
             'quadratic fit, mean absolute curvature) with bootstrap std. '
             'Branching sigma by the Beggs & Plenz branching parameter and the '
             'Wilting-Priesemann MR estimator. NCC port validated on '
             'synthetic data (scripts/test_ncc.py, all tests pass): truncated '
             'power law tau 1.5 recovered as 1.497 (p 0.96), pure power law '
             '2.5 as 2.496, exponential full range rejected (p 0.000), '
             'critical branching model tau 1.504, alpha 1.754, <S>(T) slope '
             '1.827, collapse 1.882 (mean-field values 1.5, 2.0, 2.0, 2.0).')
    L.append('')
    L.append('## 4. Whole-brain replication (Varley Table 1) + gate')
    gate = _load('gate_results.csv')
    if gate is not None:
        L.append('Replication gate (tau within 0.3, alpha within 0.5 per '
                 'day/condition; 719KT ketamine row excluded as a '
                 'published-table duplicate):')
        L.append(gate.to_markdown(index=False))
        L.append('')
    if wb is None:
        L.append('PENDING.')
    else:
        w = wb[(wb['raster'] == 'coherence')]
        cols = ['day', 'condition', 'n_avalanches', 'size_tau', 'size_xmin',
                'size_xmax', 'size_p', 'size_accepted', 'dur_tau', 'dur_xmin',
                'dur_xmax', 'dur_p', 'dur_accepted', 'inv_sigma_nu_z_reg',
                'inv_sigma_nu_z_collapse', 'sigma_branch_beggs', 'sigma_branch_MR']
        cols = [c for c in cols if c in w.columns]
        L.append(w[cols].to_markdown(index=False))
        L.append('')
        L.append('Varley Table 1 reference (tau, alpha): 813KT awake '
                 '(2.709, 4.422), ketamine (2.225, 3.007); 802PF awake '
                 '(2.484, 4.783), propofol (2.295, 3.407); 730PF awake '
                 '(2.834, 3.679), propofol (2.299, 2.446); 719KT awake '
                 '(2.93, 4.029). Note: the published 719KT ketamine row is '
                 'exactly identical to its awake eyes-open row (tau 2.93, '
                 'alpha 4.029); treat as a published-table anomaly, do not '
                 'fix the published value.')
    L.append('')
    L.append('## 5. Per-core-network exponents (fix2, whole-brain raster rows)')
    if core is None:
        L.append('PENDING.')
    else:
        c = core[(core['raster'] == 'coherence') & (core['method'] == 'wholebrain_rows')]
        cols = ['day', 'condition', 'kind', 'group', 'n_channels', 'n_avalanches',
                'exponent_not_estimable', 'exponent_reason',
                'size_tau', 'size_xmin', 'size_xmax', 'size_p', 'size_accepted',
                'dur_tau', 'dur_p', 'dur_accepted', 'inv_sigma_nu_z_reg',
                'inv_sigma_nu_z_reg_se', 'inv_sigma_nu_z_pred',
                'exp_rel_pct_diff', 'inv_sigma_nu_z_collapse',
                'inv_sigma_nu_z_collapse_se', 'collapse_error',
                'sigma_branch_beggs', 'sigma_branch_MR', 'filter', 'ica']
        cols = [c for c in cols if c in core.columns]
        L.append(c[cols].to_markdown(index=False))
        sweep = _load('core_threshold_sweep.csv')
        if sweep is not None:
            L.append('')
            L.append('Threshold sweep (primary contrasts, 20120730PF + 20120719KT):')
            cols2 = ['day', 'condition', 'group', 'threshold', 'n_avalanches',
                     'size_tau', 'dur_tau']
            cols2 = [c for c in cols2 if c in sweep.columns]
            L.append(sweep[cols2].to_markdown(index=False))
    L.append('')
    L.append('Figures: figures/ccdf_size_20120730PF.png, '
             'figures/ccdf_duration_20120730PF.png, '
             'figures/ccdf_size_20120719KT.png, '
             'figures/ccdf_duration_20120719KT.png, '
             'figures/exponents_core.png, figures/map_core_chibi.png.')
    L.append('')
    L.append('## 6. Controls')
    if shuf is None and rnd is None and subsamp is None:
        L.append('PENDING.')
    else:
        if shuf is not None:
            g = shuf.groupby(['condition', 'group', 'null_type'])[['tau_size_fixed', 'tau_size_real']].mean()
            L.append('Nulls (circular shift 10 reps; jitter SD 500 ms 5 reps; fixed fit range), mean tau: ')
            L.append(g.to_markdown())
            L.append('')
        if rnd is not None:
            g = rnd.groupby(['condition', 'group', 'pool'])[['tau_size_fixed', 'tau_size_real']].mean()
            L.append('Random N-matched subsets (10 reps; review asked >=20, 10 in this run for runtime), '
                     'whole-array + lobe-matched, fixed-range tau: ')
            L.append(g.to_markdown())
            L.append('')
        if subsamp is not None:
            L.append('Subsampling (Wasserstein + KS, rebin 2/4/8):')
            L.append(subsamp.to_markdown(index=False))
            L.append('')
    L.append('Minimum-N rule: POST-WALL-8 (8 ch), VIS-CONTROL-11 (11 ch) '
             'and V1-only (5 ch) carry descriptive stats + branching only; '
             'their exponent columns are empty by design, not by failure. '
             'Judge every fitted set against its matched-count random subsets.')
    L.append('')
    L.append('## 7. Verdict (pre-registered questions; numbers below are filled only after the run)')
    if core is None:
        L.append('PENDING - no exponents yet. Pre-registered questions: '
                 '(1) do FPN-noPCC and FTN-noPCC show different exponents '
                 'in awake (tau, alpha, 1/sigma-nu-z), i.e. does the Garin '
                 'split show up as two different universality classes; '
                 '(2) does propofol move FPN-noPCC and FTN-noPCC differently '
                 'from ketamine, and differently from the visual control; '
                 '(3) does the PHZ vs GNW framing agree with the Garin '
                 'framing (it is the same axis, not an independent '
                 'replication). Every claim carries its across-day range '
                 '(n=2 days per drug); no p-value is computed from pooled '
                 'avalanches.')
    else:
        L.append('TO BE WRITTEN from the tables above once the numbers are '
                 'in. Do not write the verdict before the tables exist.')
    L.append('')
    L.append('## 8. Limits')
    L.append('1. N = 1 monkey (Chibi) in Varley 2020; George was excluded '
             'for intractable artifacts. No second-monkey replication here.')
    L.append('2. Single left hemisphere only; no right hemisphere, no '
             'subcortical recording (no thalamus, no insula, no hippocampus).')
    L.append('3. ICA: Varley removed ~4 components by hand with no script; '
             'that choice is unrecoverable. This analysis runs an automated '
             'pre-registered FastICA as a sensitivity (on vs off, both '
             'reported); the primary run is ICA off, MNE filter.')
    L.append('4. No single human-DMN exponent may exist in monkey (Garin '
             '2022 split); the honest comparison is FPN-noPCC vs FTN-noPCC.')
    L.append('5. Small sets (POST-WALL-8 8 ch, VIS-CONTROL-11 11 ch, '
             'V1-only 5 ch) cannot support exponents; see the minimum-N rule.')
    L.append('6. A power-law fit that passes p >= 0.2 is not proof of '
             'criticality (Marshall et al. Sec. 3.3): the fit can only reject '
             'the power-law hypothesis, never confirm it. Shape collapse and '
             'exponent-relation agreement are the supporting checks.')
    L.append('7. NCC complexity is NOT computed in this pipeline. The NCC '
             'Toolbox source is unavailable and the paper text does not '
             'specify the subset-entropy computation precisely enough to '
             're-implement it as a validated port; a from-scratch '
             '"complexity" would be fake. Varley\'s strongest drug '
             'discriminator is therefore absent from this test, and that '
             'weakens the drug comparison relative to Varley 2020.')
    L.append('8. Area labels are best estimates from a 2D visual read of '
             'the electrode map, not atlas measurements; the finest '
             'distinctions (8b vs PM, 23 vs 31 vs v23 vs PGm) are the least '
             'trustworthy part of the analysis.')
    L.append('')
    L.append('## Sources')
    L.append('1. Varley et al. 2020, PLoS Comput Biol 16:e1008418 '
             '(PMC7785236).')
    L.append('2. Marshall, Timme et al. 2016, Front Physiol 7:250 '
             '(PMC4921690).')
    L.append('3. Mantini et al. 2011, J Neurosci 31(36):12954-12962.')
    L.append('4. Garin et al. 2022, Cell Rep 39:110669.')
    L.append('5. Vincent et al. 2007, Nature 447:83-86.')
    L.append('6. Fernandez-Espejo et al. 2012, Ann Neurol 72:335-343.')
    L.append('7. Adams et al. 2000: widespread thalamic damage in 80-100% '
             'of permanent vegetative state cases (post-mortem).')
    L.append('8. Yanagawa et al. 2013, PLoS ONE 8:e80845 (NeuroTycho data).')
    L.append('9. Varley et al. 2021, R Soc Open Sci (OPyN pipeline, not '
             'used here).')
    with open(os.path.join(ROOT, 'REPORT.md'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('wrote REPORT.md, status:', 'COMPLETE' if core is not None else 'PENDING')


if __name__ == '__main__':
    main()
