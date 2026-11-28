"""Phase A of the ICA best-practice track: feature scoring + inspection
figures for EVERY scan (4 days x 5 conditions), blind to tau.

For each day (20120730PF, 20120802PF, 20120719KT, 20120813KT):
  1. Load all 3 sessions from the day zip (pipeline.load_day_zip; full
     folder path as session key, never the top folder).
  2. Per session: MNE filter 1-120 Hz + 50-250 Hz notches (FIR,
     zero-phase), per-channel z-score over the session.
  3. Per session: FastICA(n_components=128, random_state=0, max_iter=500,
     tol=1e-4, whiten='unit-variance') on a random 100,000-point
     subsample (seed 0) of the full filtered session. Save the fitted
     mixing / unmixing matrices (small npz). Transform each condition
     segment in that session only.
  4. Per scan (session x condition): score all 128 components on the
     segment sources with the feature set documented in
     BEST_PRACTICES_ICA.md (hi/lo ratio, kurtosis, peak-to-peak,
     variance explained, spectral slope 7-75 Hz, low-frequency share,
     HF share, line-noise peak ratio, lag-1 autocorrelation, focality,
     burstiness). Save outputs/ica_bestpractice_features_<day>_<sess>_<cond>.csv.
  5. Per scan: candidate set = union of top 12 by hi/lo ratio, top 8 by
     kurtosis, top 8 by max 1-s peak-to-peak (same rule as the blind
     awake pack). One 3-panel figure per candidate (60-s time course
     centred on worst burst, y-axis shared across all candidates of
     that scan: one symmetric range from the global max absolute
     amplitude across candidates, figure-spec revision 2026-11-26;
     0-250 Hz log spectrum with 100 Hz line; topography on the
     128-channel Chibi layout, top-3 channels labelled) plus a
     contact sheet, into figures/ica_bestpractice/<day>_<cond>/.

BLINDING: this script computes NO tau, NO alpha, NO raster, NO avalanche
quantity of any kind. Only component features and figures.

Conditions cut (same labels as run_analysis.get_segments):
  Session1: awake_open, awake_closed
  Session2: anesthetized, recovery_closed
  Session3: recovery_open
Empty segments (clamped length 0, e.g. 20120802PF Session3 recovery_open)
are recorded as empty in the summary and skipped, not fitted.

Validation: for the 4 awake-open scans the hi/lo ratio, kurtosis and
peak-to-peak columns must reproduce outputs/ica_removal_rankings_<day>.csv
(max abs diff printed per day); the pack used the identical code path.

Outputs (on Beast, BASE):
  outputs/ica_bestpractice_features_<day>_<sess>_<cond>.csv (128 rows)
  outputs/ica_bestpractice_phaseA_summary.json
  ncc_matlab_runs/ica_bestpractice/ica_<day>_<sess>.npz (mixing/unmixing)
  figures/ica_bestpractice/<day>_<cond>/component_<nnn>.png
  figures/ica_bestpractice/<day>_<cond>_contact_sheet.png
  figures/ica_bestpractice/run.log

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/run_ica_bestpractice_phaseA.py > figures/ica_bestpractice/run.log 2>&1 &
"""
import csv
import io
import json
import os
import sys
import time
import warnings
import zipfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from pipeline import load_day_zip, filter_session_mne
from scipy.io import loadmat
from scipy.stats import kurtosis
from scipy.signal import welch

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
FIGDIR = os.path.join(BASE, "figures", "ica_bestpractice")
OUTDIR = os.path.join(BASE, "outputs")
ICADIR = os.path.join(BASE, "ncc_matlab_runs", "ica_bestpractice")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip",
             "20120719KT": "20120719KT_Chibi.zip",
             "20120813KT": "20120813KT_Chibi.zip"}
# session -> {condition: (start_label, end_label)}
CUTS = {
    "Session1": {"awake_open": ("AwakeEyesOpened-Start", "AwakeEyesOpened-End"),
                 "awake_closed": ("AwakeEyesClosed-Start", "AwakeEyesClosed-End")},
    "Session2": {"anesthetized": ("Anesthetized-Start", "Anesthetized-End"),
                 "recovery_closed": ("RecoveryEyesClosed-Start", "RecoveryEyesClosed-End")},
    "Session3": {"recovery_open": ("RecoveryEyesOpened-Start", "RecoveryEyesOpened-End")},
}
TOP_A, TOP_B, TOP_C = 12, 8, 8

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from make_ica_inspection_pack import draw_panels, component_title, shared_ymax

LOG = None


def log(msg):
    print(msg, flush=True)
    if LOG is not None:
        with open(LOG, "a") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def ranks_desc(values):
    order = np.argsort(-np.asarray(values))
    r = np.empty(len(values), dtype=int)
    r[order] = np.arange(1, len(values) + 1)
    return r


def score_features(S, mixing):
    """All best-practice features for 128 sources S (128, T), fs=1000.
    Returns dict of arrays (see BEST_PRACTICES_ICA.md for definitions)."""
    n_ch, T = S.shape
    fs = 1000.0
    # rfft spectrum over the full segment (same as the pack rankings).
    spec = np.abs(np.fft.rfft(S, axis=1)) ** 2
    freqs = np.fft.rfftfreq(T, d=1.0 / fs)
    lo = spec[:, freqs < 30].sum(axis=1)
    hi = spec[:, freqs > 100].sum(axis=1)
    ratio = hi / np.maximum(lo, 1e-30)
    total_pow = spec[:, (freqs >= 1) & (freqs <= 120)].sum(axis=1)
    # 1-4 Hz share (DC bin EXCLUDED: a segment-mean offset makes the
    # 0 Hz bin dominate the sum; see BEST_PRACTICES_ICA.md section 2.6).
    low_share = spec[:, (freqs >= 1) & (freqs < 4)].sum(axis=1) / np.maximum(total_pow, 1e-30)
    hf_share = spec[:, freqs > 100].sum(axis=1) / np.maximum(total_pow, 1e-30)
    band30_120 = spec[:, (freqs >= 30) & (freqs <= 120)].sum(axis=1) / np.maximum(total_pow, 1e-30)
    kurt = kurtosis(S, axis=1)
    nwin = T // 1000
    Sw = S[:, :nwin * 1000].reshape(n_ch, nwin, 1000)
    ptp_win_vals = Sw.max(axis=2) - Sw.min(axis=2)
    ptp = ptp_win_vals.max(axis=1)
    ptp_win = ptp_win_vals.argmax(axis=1)
    ptp_med = np.median(ptp_win_vals, axis=1)
    burstiness = ptp / np.maximum(ptp_med, 1e-30)
    colnorm2 = (np.asarray(mixing, dtype=np.float64) ** 2).sum(axis=0)
    var_exp = colnorm2 / colnorm2.sum()
    # focality: top-1 mixing-weight share (L1 and squared).
    W = np.abs(np.asarray(mixing, dtype=np.float64))
    top1_l1 = W.max(axis=0) / W.sum(axis=0)
    top1_l2 = (W.max(axis=0) ** 2) / (W ** 2).sum(axis=0)
    n_above_half = (W > 0.5 * W.max(axis=0, keepdims=True)).sum(axis=0)
    # lag-1 autocorrelation of the source (SASICA: brain is strongly
    # autocorrelated; muscle / white noise is not).
    s0 = S - S.mean(axis=1, keepdims=True)
    ac1 = (s0[:, :-1] * s0[:, 1:]).sum(axis=1) / np.maximum((s0 ** 2).sum(axis=1), 1e-30)
    # spectral slope 7-75 Hz (MNE muscle rule): log-log linear fit of the
    # Welch PSD. Also line-noise peak ratio at 50 Hz (notch residual).
    slope = np.full(n_ch, np.nan)
    line_ratio = np.full(n_ch, np.nan)
    for i in range(n_ch):
        f, Pxx = welch(S[i], fs=fs, nperseg=4096)
        m = (f >= 7) & (f <= 75)
        x = np.log10(f[m]); y = np.log10(np.maximum(Pxx[m], 1e-30))
        slope[i] = np.polyfit(x, y, 1)[0]
        i50 = np.argmin(np.abs(f - 50))
        neigh = np.concatenate([Pxx[max(0, i50 - 6):i50 - 2],
                                Pxx[i50 + 3:i50 + 7]])
        line_ratio[i] = Pxx[i50] / np.median(neigh) if len(neigh) else np.nan
    return {"ratio": ratio, "kurtosis": kurt, "ptp": ptp,
            "ptp_win": ptp_win, "ptp_med": ptp_med,
            "burstiness": burstiness, "var_exp": var_exp,
            "low_share": low_share, "hf_share": hf_share,
            "band30_120_share": band30_120, "top1_l1": top1_l1,
            "top1_l2": top1_l2, "n_above_half_max": n_above_half,
            "ac1": ac1, "slope_7_75": slope, "line50_ratio": line_ratio}


FEAT_COLS = ["component", "hi_lo_ratio", "rank_a", "kurtosis", "rank_b",
             "ptp", "rank_c", "ptp_median_1s", "burstiness",
             "variance_explained", "rank_d", "low_freq_share_lt4hz",
             "hf_share_gt100hz", "band30_120_share", "top1_l1_share",
             "top1_l2_share", "n_above_half_max", "autocorr_lag1",
             "spectral_slope_7_75hz", "line50_peak_ratio"]


def main():
    global LOG
    os.makedirs(FIGDIR, exist_ok=True)
    os.makedirs(ICADIR, exist_ok=True)
    LOG = os.path.join(FIGDIR, "run.log")
    xy_npz = np.load(os.path.join(OUTDIR, "chibi_xy.npz"))
    xy = (xy_npz["X"], xy_npz["Y"])
    assert len(xy[0]) == 128 and len(xy[1]) == 128
    t0 = time.time()
    log(f"== ICA best-practice Phase A (BLIND: no tau/alpha/raster) days {DAYS}")
    summary = {}
    for day in DAYS:
        zpath = os.path.join(DATA, DAY_FILES[day])
        log(f"== day {day}")
        days = load_day_zip(zpath)
        log(f"  sessions: {sorted(days)}")
        for sess in sorted(days):
            dd = days[sess]
            log(f"  -- {sess}: T={dd['T']} labels={dd['labels']}")
            Zfull = filter_session_mne(dd["X"], fs=1000, zscore=True)
            log(f"     MNE filtered: {Zfull.shape}")
            from sklearn.decomposition import FastICA
            from sklearn.exceptions import ConvergenceWarning
            rng = np.random.default_rng(0)
            Tfull = Zfull.shape[1]
            idx = rng.choice(Tfull, size=min(100000, Tfull),
                             replace=False) if Tfull > 100000 else np.arange(Tfull)
            ica = FastICA(n_components=128, random_state=0, max_iter=500,
                          tol=1e-4, whiten="unit-variance")
            t1 = time.time()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", ConvergenceWarning)
                ica.fit(Zfull[:, idx].T)
            converged = not any(issubclass(w.category, ConvergenceWarning)
                                for w in caught)
            log(f"     FastICA fitted on {len(idx)} points (seed 0): "
                f"converged={converged} ({time.time() - t1:.0f}s)")
            np.savez(os.path.join(ICADIR, f"ica_{day}_{sess}.npz"),
                     mixing_=ica.mixing_, components_=ica.components_,
                     converged=np.array(converged))
            for cond, (la, lb) in CUTS.get(sess, {}).items():
                conds = dd["conditions"]
                if la not in conds or lb not in conds:
                    log(f"     SKIP {cond}: labels missing")
                    summary[f"{day}_{sess}_{cond}"] = {"status": "labels_missing"}
                    continue
                a = max(0, int(conds[la])); b = min(Zfull.shape[1], int(conds[lb]))
                if b <= a:
                    log(f"     SKIP {cond}: clamped segment empty ({conds[la]}:{conds[lb]})")
                    summary[f"{day}_{sess}_{cond}"] = {"status": "empty_segment",
                                                       "raw_start": int(conds[la]),
                                                       "raw_end": int(conds[lb])}
                    continue
                Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
                Sseg = ica.transform(Zseg.T).T
                log(f"     {cond}: segment {Zseg.shape} ({Zseg.shape[1]/1000:.1f}s) sources {Sseg.shape}")
                rk = score_features(Sseg, ica.mixing_)
                rk["rank_a"] = ranks_desc(rk["ratio"])
                rk["rank_b"] = ranks_desc(rk["kurtosis"])
                rk["rank_c"] = ranks_desc(rk["ptp"])
                rk["rank_d"] = ranks_desc(rk["var_exp"])
                rk["mixing"] = ica.mixing_
                tag = f"{day}_{sess}_{cond}"
                csv_path = os.path.join(OUTDIR, f"ica_bestpractice_features_{tag}.csv")
                with open(csv_path, "w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(FEAT_COLS)
                    for c in range(128):
                        w.writerow([c, float(rk["ratio"][c]), int(rk["rank_a"][c]),
                                    float(rk["kurtosis"][c]), int(rk["rank_b"][c]),
                                    float(rk["ptp"][c]), int(rk["rank_c"][c]),
                                    float(rk["ptp_med"][c]), float(rk["burstiness"][c]),
                                    float(rk["var_exp"][c]), int(rk["rank_d"][c]),
                                    float(rk["low_share"][c]), float(rk["hf_share"][c]),
                                    float(rk["band30_120_share"][c]),
                                    float(rk["top1_l1"][c]), float(rk["top1_l2"][c]),
                                    int(rk["n_above_half_max"][c]),
                                    float(rk["ac1"][c]), float(rk["slope_7_75"][c]),
                                    float(rk["line50_ratio"][c])])
                log(f"     features saved: {csv_path}")
                # Validation vs the awake pack rankings (awake-open only).
                if cond == "awake_open":
                    ref = os.path.join(OUTDIR, f"ica_removal_rankings_{day}.csv")
                    if os.path.exists(ref):
                        with open(ref) as f:
                            refrows = {int(r["component"]): r for r in csv.DictReader(f)}
                        d_ratio = max(abs(float(rk["ratio"][c]) - float(refrows[c]["hi_lo_ratio"])) for c in range(128))
                        d_kurt = max(abs(float(rk["kurtosis"][c]) - float(refrows[c]["kurtosis"])) for c in range(128))
                        d_ptp = max(abs(float(rk["ptp"][c]) - float(refrows[c]["ptp"])) for c in range(128))
                        log(f"     VALIDATION vs pack rankings {day}: max|d ratio|={d_ratio:.2e} "
                            f"kurt={d_kurt:.2e} ptp={d_ptp:.2e}")
                cand = sorted(set(np.argsort(-rk["ratio"])[:TOP_A].tolist()) |
                              set(np.argsort(-rk["kurtosis"])[:TOP_B].tolist()) |
                              set(np.argsort(-rk["ptp"])[:TOP_C].tolist()))
                log(f"     candidates ({len(cand)}): {cand}")
                day_figdir = os.path.join(FIGDIR, tag)
                os.makedirs(day_figdir, exist_ok=True)
                ylim = shared_ymax(Sseg, cand, rk)
                log(f"     shared y range for {tag}: [-{ylim:.2f}, +{ylim:.2f}] "
                    f"(global max |ampl| across {len(cand)} candidates, 60-s windows)")
                for comp in cand:
                    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
                    draw_panels(axes[0], axes[1], axes[2], Sseg[comp], 1000,
                                day, comp, rk, xy, title_fs=11, tick_fs=9,
                                ylim=ylim)
                    fig.suptitle(component_title(day, comp, rk), fontsize=13,
                                 fontweight="bold")
                    fig.tight_layout(rect=[0, 0, 1, 0.90])
                    p = os.path.join(day_figdir, f"component_{comp:03d}.png")
                    fig.savefig(p, dpi=150)
                    plt.close(fig)
                log(f"     {len(cand)} per-component figures saved in {day_figdir}")
                n = len(cand)
                ncols = 3
                nrows = (n + ncols - 1) // ncols
                fig, axes = plt.subplots(nrows, ncols * 3,
                                         figsize=(3.1 * ncols * 3, 3.6 * nrows))
                axes = np.asarray(axes).reshape(nrows, ncols * 3)
                for k, comp in enumerate(cand):
                    r, cc = divmod(k, ncols)
                    ax_tc, ax_psd, ax_topo = (axes[r, cc * 3], axes[r, cc * 3 + 1],
                                              axes[r, cc * 3 + 2])
                    draw_panels(ax_tc, ax_psd, ax_topo, Sseg[comp], 1000,
                                day, comp, rk, xy, title_fs=8, tick_fs=6,
                                ylim=ylim)
                    ax_tc.set_title(f"Comp {comp} (a) time course", fontsize=8, fontweight="bold")
                    ax_psd.set_title(f"Comp {comp} (b) spectrum", fontsize=8, fontweight="bold")
                    ax_topo.set_title(f"Comp {comp} (c) topo", fontsize=8, fontweight="bold")
                for k in range(n, nrows * ncols):
                    r, cc = divmod(k, ncols)
                    for j in range(3):
                        axes[r, cc * 3 + j].axis("off")
                fig.suptitle(f"{day} {sess} {cond}  ICA candidate contact sheet  |  "
                             f"union of top {TOP_A} hi/lo, top {TOP_B} kurtosis, "
                             f"top {TOP_C} ptp ({n} components)  |  "
                             f"PICK BY ARTIFACT LOOK ONLY - no tau is shown anywhere",
                             fontsize=13, fontweight="bold")
                fig.tight_layout(rect=[0, 0, 1, 0.96])
                sheet = os.path.join(FIGDIR, f"{tag}_contact_sheet.png")
                fig.savefig(sheet, dpi=130)
                plt.close(fig)
                log(f"     contact sheet saved: {sheet}")
                summary[tag] = {"status": "done", "n_candidates": len(cand),
                                "candidates": [int(c) for c in cand],
                                "segment_s": float(Zseg.shape[1] / 1000.0),
                                "ica_converged": bool(converged)}
                del Sseg, Zseg
            del Zfull, ica
        del days
    with open(os.path.join(OUTDIR, "ica_bestpractice_phaseA_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    log(f"== ALL DONE in {time.time() - t0:.0f}s")
    log("SUMMARY " + json.dumps(summary))


if __name__ == "__main__":
    main()
