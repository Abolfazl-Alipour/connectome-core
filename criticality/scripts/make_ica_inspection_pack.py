"""Build the BLIND visual ICA inspection pack for the NeuroTycho awake scans.

For each of the 4 awake days (20120730PF, 20120802PF, 20120719KT, 20120813KT):
  1. Load Session1 only, MNE filter 1-120 Hz + 50-250 Hz notches (FIR,
     zero-phase), per-channel z-score (filter_session_mne, same as the
     reference run; ICA is OFF for the filter step itself).
  2. Cut the awake-eyes-open segment.
  3. Fit FastICA(n_components=128, random_state=0, max_iter=500,
     tol=1e-4, whiten='unit-variance') on a random 100,000-point
     subsample (seed 0) of the FULL filtered Session1, transform the
     awake segment only. Same settings as scripts/run_ica_removal_beast.py,
     so the component numbering reproduces the existing rankings exactly.
  4. Rank all 128 components on the awake-segment sources by:
     (a) hi/lo power ratio (power >100 Hz / power <30 Hz, rfft over the
     full segment), (b) kurtosis, (c) max 1-s peak-to-peak amplitude,
     (d) variance explained (||mixing column||^2 share; sources are
     unit-variance, so this is the exact share of reconstructed variance).
     Save outputs/ica_removal_rankings_<day>.csv (same columns as the two
     existing files, plus variance_explained and rank_d).
  5. Candidate set per day: union of top 12 by (a), top 8 by (b),
     top 8 by (c). One 3-panel figure per candidate:
     (a) 60-s time course centred on the worst 1-s burst, y-axis
     shared across all candidates of the day (one symmetric range
     from the global max absolute amplitude across candidates,
     figure-spec revision 2026-11-26);
     (b) Welch power spectrum 0-250 Hz (log scale) with the 100 Hz line,
     (c) topography: mixing weights on the 128-channel Chibi layout
     (outputs/chibi_xy.npz), top-3 channels labelled.
     Plus one contact sheet per day (grid of the same mini-panels,
     same shared y-axis).
  6. One raw-data figure per day (Varley Fig 2 style): 5 s of all 128
     channels of the RAW (unfiltered, un-normalized) awake segment.

BLINDING: this script computes NO tau, NO alpha, NO raster, NO avalanche
quantity of any kind. The figures show artifact features only (time
course, spectrum, topography, ranks). Component picks made from this
pack cannot be cherry-picked to hit a target tau.

Outputs (on Beast, BASE):
  outputs/ica_removal_rankings_<day>.csv   (4 days, 128 rows each)
  outputs/ica_candidates_<day>.json       (candidate list + ranks + rule)
  figures/ica/<day>/component_<nnn>.png   (one per candidate)
  figures/ica/<day>_contact_sheet.png    (one per day)
  figures/ica/<day>_raw_5s_128ch.png     (one per day)
  figures/ica/run.log

Usage (on Beast, from the connectome-neurotycho dir):
  nohup python3 scripts/make_ica_inspection_pack.py > figures/ica/run.log 2>&1 &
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
from pipeline import filter_session_mne
from scipy.io import loadmat
from scipy.stats import kurtosis

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
FIGDIR = os.path.join(BASE, "figures", "ica")
OUTDIR = os.path.join(BASE, "outputs")
RANK_CSV = os.path.join(OUTDIR, "ica_removal_rankings_{day}.csv")
CAND_JSON = os.path.join(OUTDIR, "ica_candidates_{day}.json")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip",
             "20120719KT": "20120719KT_Chibi.zip",
             "20120813KT": "20120813KT_Chibi.zip"}
TOP_A, TOP_B, TOP_C = 12, 8, 8

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

LOG = None


def log(msg):
    print(msg, flush=True)
    if LOG is not None:
        with open(LOG, "a") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def load_session1(zip_path):
    """Load Session1 only: raw X float64 (128,T), conditions dict."""
    zf = zipfile.ZipFile(zip_path)
    sess = sorted({"/".join(n.split("/")[:-1]) for n in zf.namelist()
                   if n.endswith("Condition.mat")})
    sess1 = [s for s in sess if s.split("/")[-1] == "Session1"]
    assert len(sess1) == 1, f"Session1 not unique in {zip_path}: {sess}"
    sess = sess1[0]
    names = {n.split("/")[-1]: n for n in zf.namelist()
             if n.startswith(sess + "/")}
    cond = loadmat(io.BytesIO(zf.read(names["Condition.mat"])))
    labels = [str(x[0]) for x in cond["ConditionLabel"].flatten()]
    index = cond["ConditionIndex"].flatten().astype(int)
    conds = {lab: int(ix) for lab, ix in zip(labels, index)}
    chans = []
    for c in range(1, 129):
        m = loadmat(io.BytesIO(zf.read(names[f"ECoG_ch{c}.mat"])))
        chans.append(m[f"ECoGData_ch{c}"].flatten().astype(np.float64))
    X = np.vstack(chans)
    return X, conds


def rank_components(S, mixing):
    """Rank 128 sources on the segment. Returns dict of arrays."""
    n_ch, T = S.shape
    spec = np.abs(np.fft.rfft(S, axis=1)) ** 2
    freqs = np.fft.rfftfreq(T, d=1.0 / 1000.0)
    lo = spec[:, freqs < 30].sum(axis=1)
    hi = spec[:, freqs > 100].sum(axis=1)
    ratio = hi / np.maximum(lo, 1e-30)
    kurt = kurtosis(S, axis=1)
    nwin = T // 1000
    Sw = S[:, :nwin * 1000].reshape(n_ch, nwin, 1000)
    ptp = (Sw.max(axis=2) - Sw.min(axis=2)).max(axis=1)
    ptp_win = (Sw.max(axis=2) - Sw.min(axis=2)).argmax(axis=1)
    # variance explained: sources are unit-variance, so the share of
    # reconstructed variance from component i is ||A[:,i]||^2 / sum_j ||A[:,j]||^2.
    colnorm2 = (np.asarray(mixing, dtype=np.float64) ** 2).sum(axis=0)
    var_exp = colnorm2 / colnorm2.sum()
    return {"ratio": ratio, "kurtosis": kurt, "ptp": ptp,
            "ptp_win": ptp_win, "var_exp": var_exp}


def ranks_desc(values):
    """1-based rank, 1 = largest."""
    order = np.argsort(-np.asarray(values))
    r = np.empty(len(values), dtype=int)
    r[order] = np.arange(1, len(values) + 1)
    return r


def worst_window(s, ptp_win):
    """Start sample of the 60-s window centred on the worst 1-s window
    (figure-spec revision 2026-11-26, Reza: 10 s is too short to judge
    a component by eye)."""
    T = len(s)
    centre = int(ptp_win) * 1000 + 500
    start = int(np.clip(centre - 30000, 0, max(T - 60000, 0)))
    return start


def shared_ymax(Sseg, cand, rk):
    """One shared symmetric y range per day (figure-spec revision
    2026-11-26, Reza): global max absolute amplitude across all
    candidate components, over each candidate's plotted 60-s window.
    Every component PNG and the contact sheet for that day use
    [-ymax, +ymax], so amplitudes are comparable by eye. Consequence:
    a single huge spike component sets the scale and small-amplitude
    components look flat in the time course; their spectrum and
    topography still carry their classification."""
    m = 0.0
    for comp in cand:
        start = worst_window(Sseg[comp], rk["ptp_win"][comp])
        seg = Sseg[comp][start:start + 60000]
        if len(seg):
            m = max(m, float(np.max(np.abs(seg))))
    return m if m > 0 else 1.0


def draw_panels(ax_tc, ax_psd, ax_topo, s, fs, day, comp, rk, xy,
                title_fs, tick_fs, ylim=None):
    """Draw the three inspection panels into the given axes."""
    from scipy.signal import welch
    # (a) 60-s time course centred on the worst burst.
    start = worst_window(s, rk["ptp_win"][comp])
    seg = s[start:start + 60000]
    t = np.arange(len(seg)) / fs
    ax_tc.plot(t, seg, color="#1f77b4", lw=0.7)
    ax_tc.set_xlim(0, 60)
    if ylim is not None:
        ax_tc.set_ylim(-ylim, ylim)
    ax_tc.set_xlabel("time (s)", fontsize=tick_fs)
    ax_tc.set_ylabel("source ampl.\n(z-scored units)", fontsize=tick_fs)
    ax_tc.set_title("(a) 60-s time course (worst burst centred)",
                    fontsize=title_fs)
    ax_tc.tick_params(labelsize=tick_fs)
    # (b) power spectrum 0-250 Hz, log scale, 100 Hz line.
    f, Pxx = welch(s, fs=fs, nperseg=4096)
    m = f <= 250
    ax_psd.semilogy(f[m], Pxx[m], color="#d62728", lw=0.9)
    ax_psd.axvline(100, color="k", ls="--", lw=1.0)
    ax_psd.text(102, np.nanmax(Pxx[m]) * 0.7, "100 Hz", fontsize=tick_fs)
    ax_psd.set_xlim(0, 250)
    ax_psd.set_xlabel("frequency (Hz)", fontsize=tick_fs)
    ax_psd.set_ylabel("PSD (log scale)", fontsize=tick_fs)
    ax_psd.set_title("(b) power spectrum 0-250 Hz", fontsize=title_fs)
    ax_psd.tick_params(labelsize=tick_fs)
    # (c) topography: mixing weights on the Chibi layout.
    w = np.asarray(rk["mixing"][:, comp], dtype=np.float64)
    vmax = np.max(np.abs(w))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    sc = ax_topo.scatter(xy[0], xy[1], c=w, cmap="RdBu_r", norm=norm,
                         s=28, edgecolors="k", linewidths=0.3)
    top3 = np.argsort(-np.abs(w))[:3]
    for ch in top3:
        ax_topo.annotate(f"{ch + 1}", (xy[0][ch], xy[1][ch]),
                         fontsize=tick_fs, fontweight="bold",
                         ha="center", va="center",
                         bbox=dict(boxstyle="round,pad=0.15", fc="white",
                                   ec="none", alpha=0.8))
    ax_topo.set_xlabel("grid X", fontsize=tick_fs)
    ax_topo.set_ylabel("grid Y", fontsize=tick_fs)
    ax_topo.set_title("(c) topography: mixing weights (top-3 ch labelled)",
                      fontsize=title_fs)
    ax_topo.tick_params(labelsize=tick_fs)
    ax_topo.set_aspect("equal", adjustable="datalim")
    plt.colorbar(sc, ax=ax_topo, shrink=0.85,
                 label="mixing weight").ax.tick_params(labelsize=tick_fs)


def component_title(day, comp, rk):
    return (f"{day}  ICA component {comp}  |  hi/lo rank "
            f"{rk['rank_a'][comp]} (ratio {rk['ratio'][comp]:.4f})  |  "
            f"kurtosis rank {rk['rank_b'][comp]} "
            f"(k={rk['kurtosis'][comp]:.1f})  |  ptp rank "
            f"{rk['rank_c'][comp]} (ptp {rk['ptp'][comp]:.1f})  |  "
            f"var explained {100 * rk['var_exp'][comp]:.2f}%")


def main():
    global LOG
    os.makedirs(FIGDIR, exist_ok=True)
    LOG = os.path.join(FIGDIR, "run.log")
    xy_npz = np.load(os.path.join(OUTDIR, "chibi_xy.npz"))
    xy = (xy_npz["X"], xy_npz["Y"])
    assert len(xy[0]) == 128 and len(xy[1]) == 128
    t0 = time.time()
    log(f"== ICA inspection pack (BLIND: no tau/alpha/raster anywhere) "
        f"days {DAYS}")
    summary = {}
    for day in DAYS:
        log(f"== day {day}")
        zpath = os.path.join(DATA, DAY_FILES[day])
        Xraw, conds = load_session1(zpath)
        log(f"  Session1 loaded: X={Xraw.shape} "
            f"labels={sorted(conds)}")
        a = max(0, int(conds["AwakeEyesOpened-Start"]))
        b = min(Xraw.shape[1], int(conds["AwakeEyesOpened-End"]))
        Xseg_raw = np.ascontiguousarray(Xraw[:, a:b])
        log(f"  awake-open segment: {Xseg_raw.shape} "
            f"({Xseg_raw.shape[1] / 1000:.1f} s)")
        # --- raw-data figure: 5 s, all 128 channels, unfiltered, un-normalized.
        fig, ax = plt.subplots(figsize=(16, 12))
        seg5 = Xseg_raw[:, :5000].astype(np.float64)
        spacing = 5.0 * float(np.median(np.std(seg5, axis=1)))
        tt = np.arange(5000) / 1000.0
        for i in range(128):
            ax.plot(tt, seg5[i] + i * spacing, color="k", lw=0.4)
        ax.set_xlim(0, 5)
        ax.set_ylim(-spacing, 128 * spacing)
        ax.set_yticks([i * spacing for i in range(0, 128, 16)])
        ax.set_yticklabels([f"ch {i + 1}" for i in range(0, 128, 16)],
                           fontsize=9)
        ax.set_xlabel("time (s from awake-eyes-open start)", fontsize=11)
        ax.set_ylabel("channel (offsets for display only; amplitudes "
                      "un-normalized, raw microvolts)", fontsize=11)
        ax.set_title(f"{day}  raw ECoG, first 5 s of awake-eyes-open, "
                     f"all 128 channels, unfiltered, un-normalized",
                     fontsize=13)
        ax.tick_params(labelsize=9)
        raw_path = os.path.join(FIGDIR, f"{day}_raw_5s_128ch.png")
        fig.tight_layout()
        fig.savefig(raw_path, dpi=150)
        plt.close(fig)
        log(f"  raw figure saved: {raw_path}")
        # --- MNE filter (ICA off for this step), then FastICA.
        Zfull = filter_session_mne(Xraw, fs=1000, zscore=True)
        del Xraw
        log(f"  MNE filtered full session: {Zfull.shape}")
        Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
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
        log(f"  FastICA fitted on {len(idx)}-point subsample (seed 0): "
            f"converged={converged} ({time.time() - t1:.0f}s)")
        del Zfull
        Sseg = ica.transform(Zseg.T).T
        del Zseg
        log(f"  segment sources: {Sseg.shape}")
        # --- rankings.
        rk = rank_components(Sseg, ica.mixing_)
        rk["rank_a"] = ranks_desc(rk["ratio"])
        rk["rank_b"] = ranks_desc(rk["kurtosis"])
        rk["rank_c"] = ranks_desc(rk["ptp"])
        rk["rank_d"] = ranks_desc(rk["var_exp"])
        rk["mixing"] = ica.mixing_
        with open(RANK_CSV.format(day=day), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["component", "hi_lo_ratio", "rank_a",
                        "kurtosis", "rank_b", "ptp", "rank_c",
                        "variance_explained", "rank_d"])
            for c in range(128):
                w.writerow([c, float(rk["ratio"][c]), int(rk["rank_a"][c]),
                            float(rk["kurtosis"][c]), int(rk["rank_b"][c]),
                            float(rk["ptp"][c]), int(rk["rank_c"][c]),
                            float(rk["var_exp"][c]), int(rk["rank_d"][c])])
        log(f"  rankings saved: {RANK_CSV.format(day=day)}")
        # --- candidate set: union top12 (a), top8 (b), top8 (c).
        cand = sorted(set(np.argsort(-rk["ratio"])[:TOP_A].tolist()) |
                      set(np.argsort(-rk["kurtosis"])[:TOP_B].tolist()) |
                      set(np.argsort(-rk["ptp"])[:TOP_C].tolist()))
        log(f"  candidates ({len(cand)}): {cand}")
        with open(CAND_JSON.format(day=day), "w") as f:
            json.dump({"day": day,
                       "rule": f"union of top {TOP_A} by hi/lo ratio, "
                               f"top {TOP_B} by kurtosis, top {TOP_C} by "
                               f"max 1-s peak-to-peak",
                       "candidates": [int(c) for c in cand],
                       "ranks": {str(int(c)): {
                           "rank_a": int(rk["rank_a"][c]),
                           "rank_b": int(rk["rank_b"][c]),
                           "rank_c": int(rk["rank_c"][c]),
                           "rank_d": int(rk["rank_d"][c]),
                           "hi_lo_ratio": float(rk["ratio"][c]),
                           "kurtosis": float(rk["kurtosis"][c]),
                           "ptp": float(rk["ptp"][c]),
                           "variance_explained": float(rk["var_exp"][c])}
                           for c in cand}},
                      f, indent=1)
        # --- per-component figures (shared y-axis for the day).
        day_figdir = os.path.join(FIGDIR, day)
        os.makedirs(day_figdir, exist_ok=True)
        ylim = shared_ymax(Sseg, cand, rk)
        log(f"  shared y range for {day}: [-{ylim:.2f}, +{ylim:.2f}] "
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
        log(f"  {len(cand)} per-component figures saved in {day_figdir}")
        # --- contact sheet: grid of the same three mini-panels.
        n = len(cand)
        ncols = 3
        nrows = (n + ncols - 1) // ncols
        # Each mini-panel ~3.1 in wide, ~3.6 in tall; 3 panels per candidate.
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
            ax_tc.set_title(f"Comp {comp} (a) time course",
                            fontsize=8, fontweight="bold")
            ax_psd.set_title(f"Comp {comp} (b) spectrum", fontsize=8,
                             fontweight="bold")
            ax_topo.set_title(f"Comp {comp} (c) topo", fontsize=8,
                              fontweight="bold")
        for k in range(n, nrows * ncols):
            r, cc = divmod(k, ncols)
            for j in range(3):
                axes[r, cc * 3 + j].axis("off")
        fig.suptitle(f"{day}  ICA candidate contact sheet  |  "
                     f"union of top {TOP_A} hi/lo, top {TOP_B} kurtosis, "
                     f"top {TOP_C} ptp ({n} components)  |  "
                     f"PICK BY ARTIFACT LOOK ONLY - no tau is shown "
                     f"anywhere in this pack", fontsize=13,
                     fontweight="bold")
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        sheet = os.path.join(FIGDIR, f"{day}_contact_sheet.png")
        fig.savefig(sheet, dpi=130)
        plt.close(fig)
        log(f"  contact sheet saved: {sheet}")
        summary[day] = {"n_candidates": len(cand), "candidates": cand}
        del Sseg, ica
    log(f"== ALL DONE in {time.time() - t0:.0f}s")
    log("SUMMARY " + json.dumps(summary))


if __name__ == "__main__":
    main()
