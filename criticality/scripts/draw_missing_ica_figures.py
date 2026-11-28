"""Draw per-component figures for rule-flagged components that fall OUTSIDE
the Phase A candidate union (top-12 hi/lo + top-8 kurtosis + top-8 ptp),
so every frozen decision has a visual check behind it.

BEST_PRACTICES_ICA.md section 4.4: if a rule fires outside the candidate
set, generate its figure first and check it before freezing.

Method is the Phase A code path exactly (run_ica_bestpractice_phaseA.py):
same MNE filter, same FastICA fit (n_components=128, random_state=0,
100,000-point subsample seed 0), same score_features, same 60-s worst-burst
window and the SAME shared y range per scan computed from the candidate set
(shared_ymax over candidates). The regenerated contact sheet for each
affected scan appends the extra components after the candidates, with
"EXTRA" in the panel titles, so the sheet stays a complete record.

Usage (on Beast, from the connectome-neurotycho dir):
    python3 scripts/draw_missing_ica_figures.py
"""
import json
import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from pipeline import load_day_zip, filter_session_mne
from run_ica_bestpractice_phaseA import (BASE, DATA, FIGDIR, OUTDIR,
                                         DAYS, DAY_FILES, CUTS, TOP_A, TOP_B,
                                         TOP_C, score_features, ranks_desc)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from make_ica_inspection_pack import draw_panels, component_title, shared_ymax

# (day, session, condition, [extra components], [rule that flagged them])
MISSING = [
    ("20120730PF", "Session1", "awake_open", [116], ["R5"]),
    ("20120730PF", "Session2", "anesthetized", [56], ["R7"]),
    ("20120802PF", "Session1", "awake_closed", [13, 35, 91], ["R7", "R7", "R7"]),
    ("20120802PF", "Session2", "anesthetized", [54], ["R7"]),
    ("20120719KT", "Session1", "awake_open", [98], ["R7"]),
    ("20120719KT", "Session2", "anesthetized", [44, 118, 122], ["R7", "R7", "R7"]),
    ("20120813KT", "Session2", "anesthetized", [0, 61, 78, 121],
     ["R7", "R7", "R5", "R7"]),
]

LOG = os.path.join(FIGDIR, "missing_figures.log")


def log(msg):
    print(msg, flush=True)
    with open(LOG, "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def main():
    t0 = time.time()
    xy_npz = np.load(os.path.join(OUTDIR, "chibi_xy.npz"))
    xy = (xy_npz["X"], xy_npz["Y"])
    summary = json.load(open(os.path.join(
        OUTDIR, "ica_bestpractice_phaseA_summary.json")))
    # group by (day, session) so each ICA fit runs once
    by_session = {}
    for day, sess, cond, comps, rules in MISSING:
        by_session.setdefault((day, sess), []).append((cond, comps, rules))
    for (day, sess), jobs in sorted(by_session.items()):
        zpath = os.path.join(DATA, DAY_FILES[day])
        days = load_day_zip(zpath)
        dd = days[sess]
        log(f"== {day} {sess}: T={dd['T']}")
        Zfull = filter_session_mne(dd["X"], fs=1000, zscore=True)
        from sklearn.decomposition import FastICA
        from sklearn.exceptions import ConvergenceWarning
        rng = np.random.default_rng(0)
        Tfull = Zfull.shape[1]
        idx = rng.choice(Tfull, size=min(100000, Tfull),
                         replace=False) if Tfull > 100000 else np.arange(Tfull)
        ica = FastICA(n_components=128, random_state=0, max_iter=500,
                      tol=1e-4, whiten="unit-variance")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            ica.fit(Zfull[:, idx].T)
        converged = not any(issubclass(w.category, ConvergenceWarning)
                            for w in caught)
        log(f"   FastICA converged={converged}")
        for cond, comps, rules in jobs:
            tag = f"{day}_{sess}_{cond}"
            la, lb = CUTS[sess][cond]
            conds = dd["conditions"]
            a = max(0, int(conds[la])); b = min(Zfull.shape[1], int(conds[lb]))
            Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
            Sseg = ica.transform(Zseg.T).T
            rk = score_features(Sseg, ica.mixing_)
            rk["rank_a"] = ranks_desc(rk["ratio"])
            rk["rank_b"] = ranks_desc(rk["kurtosis"])
            rk["rank_c"] = ranks_desc(rk["ptp"])
            rk["rank_d"] = ranks_desc(rk["var_exp"])
            rk["mixing"] = ica.mixing_
            cand = summary[tag]["candidates"]
            # sanity: recomputed candidate union must match Phase A
            cand2 = sorted(set(np.argsort(-rk["ratio"])[:TOP_A].tolist()) |
                           set(np.argsort(-rk["kurtosis"])[:TOP_B].tolist()) |
                           set(np.argsort(-rk["ptp"])[:TOP_C].tolist()))
            assert cand2 == [int(c) for c in cand], \
                f"candidate mismatch {tag}: {cand2} vs {cand}"
            ylim = shared_ymax(Sseg, cand, rk)
            log(f"   {tag}: shared y [-{ylim:.2f}, +{ylim:.2f}] "
                f"(Phase A logged value must match; see run.log)")
            day_figdir = os.path.join(FIGDIR, tag)
            for comp, rule in zip(comps, rules):
                assert comp not in cand
                fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
                draw_panels(axes[0], axes[1], axes[2], Sseg[comp], 1000,
                            day, comp, rk, xy, title_fs=11, tick_fs=9,
                            ylim=ylim)
                fig.suptitle(component_title(day, comp, rk) +
                             f"  |  EXTRA: rule-flagged ({rule}), "
                             f"outside candidate union", fontsize=13,
                             fontweight="bold")
                fig.tight_layout(rect=[0, 0, 1, 0.90])
                p = os.path.join(day_figdir, f"component_{comp:03d}.png")
                fig.savefig(p, dpi=150)
                plt.close(fig)
                log(f"   extra figure saved: {p} (rule {rule})")
            # regenerate the contact sheet with extras appended
            all_comps = [int(c) for c in cand] + comps
            n = len(all_comps)
            ncols = 3
            nrows = (n + ncols - 1) // ncols
            fig, axes = plt.subplots(nrows, ncols * 3,
                                     figsize=(3.1 * ncols * 3, 3.6 * nrows))
            axes = np.asarray(axes).reshape(nrows, ncols * 3)
            for k, comp in enumerate(all_comps):
                r, cc = divmod(k, ncols)
                ax_tc, ax_psd, ax_topo = (axes[r, cc * 3], axes[r, cc * 3 + 1],
                                          axes[r, cc * 3 + 2])
                draw_panels(ax_tc, ax_psd, ax_topo, Sseg[comp], 1000,
                            day, comp, rk, xy, title_fs=8, tick_fs=6,
                            ylim=ylim)
                extra = ""
                if comp in comps:
                    extra = f" -- EXTRA {rules[comps.index(comp)]}"
                ax_tc.set_title(f"Comp {comp} (a) time course{extra}",
                                fontsize=8, fontweight="bold")
                ax_psd.set_title(f"Comp {comp} (b) spectrum",
                                 fontsize=8, fontweight="bold")
                ax_topo.set_title(f"Comp {comp} (c) topo",
                                  fontsize=8, fontweight="bold")
            for k in range(n, nrows * ncols):
                r, cc = divmod(k, ncols)
                for j in range(3):
                    axes[r, cc * 3 + j].axis("off")
            fig.suptitle(f"{day} {sess} {cond}  ICA candidate contact sheet  |  "
                         f"union of top {TOP_A} hi/lo, top {TOP_B} kurtosis, "
                         f"top {TOP_C} ptp ({len(cand)} components) + "
                         f"{len(comps)} rule-flagged EXTRA {comps}  |  "
                         f"PICK BY ARTIFACT LOOK ONLY - no tau is shown anywhere",
                         fontsize=13, fontweight="bold")
            fig.tight_layout(rect=[0, 0, 1, 0.96])
            sheet = os.path.join(FIGDIR, f"{tag}_contact_sheet.png")
            fig.savefig(sheet, dpi=130)
            plt.close(fig)
            log(f"   contact sheet regenerated with extras: {sheet}")
            del Sseg, Zseg
        del Zfull, ica, days
    log(f"== ALL DONE in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
