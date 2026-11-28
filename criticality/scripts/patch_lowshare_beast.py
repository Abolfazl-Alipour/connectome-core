"""Patch the low_freq_share_lt4hz column of the Phase A feature CSVs.

The first Phase A version computed low share as power(freqs < 4 Hz) /
power(1-120 Hz), INCLUDING the 0 Hz (DC) bin. FastICA sources can
carry a small segment-mean offset, and the DC bin then dominates the
sum, returning shares above 1 (impossible for a power share).
Correct definition (BEST_PRACTICES_ICA.md section 2.6): power
1-4 Hz / power 1-120 Hz, DC excluded.

This script recomputes ONLY that column: same load + MNE filter +
FastICA fit per session as Phase A (deterministic, same seeds), then
rfft on the segment sources. All other columns are untouched. The
Phase A script itself is fixed to the same formula for any rerun.

Usage (on Beast): python3 scripts/patch_lowshare_beast.py
Outputs: rewrites outputs/ica_bestpractice_features_<tag>.csv in place
(low_freq_share_lt4hz column only); logs old/new top-5 per scan to
outputs/ica_bestpractice_lowshare_patch.log.
"""
import csv
import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from pipeline import load_day_zip, filter_session_mne

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
DATA = os.path.join(BASE, "data")
OUTDIR = os.path.join(BASE, "outputs")

DAYS = ["20120730PF", "20120802PF", "20120719KT", "20120813KT"]
DAY_FILES = {"20120730PF": "20120730PF_Chibi.zip",
             "20120802PF": "20120802PF_Chibi.zip",
             "20120719KT": "20120719KT_Chibi.zip",
             "20120813KT": "20120813KT_Chibi.zip"}
CUTS = {
    "Session1": {"awake_open": ("AwakeEyesOpened-Start", "AwakeEyesOpened-End"),
                 "awake_closed": ("AwakeEyesClosed-Start", "AwakeEyesClosed-End")},
    "Session2": {"anesthetized": ("Anesthetized-Start", "Anesthetized-End"),
                 "recovery_closed": ("RecoveryEyesClosed-Start", "RecoveryEyesClosed-End")},
    "Session3": {"recovery_open": ("RecoveryEyesOpened-Start", "RecoveryEyesOpened-End")},
}


def log(msg):
    print(msg, flush=True)
    with open(os.path.join(OUTDIR, "ica_bestpractice_lowshare_patch.log"), "a") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def low_share_1_4(S):
    n_ch, T = S.shape
    spec = np.abs(np.fft.rfft(S, axis=1)) ** 2
    freqs = np.fft.rfftfreq(T, d=1.0 / 1000.0)
    total = spec[:, (freqs >= 1) & (freqs <= 120)].sum(axis=1)
    low = spec[:, (freqs >= 1) & (freqs < 4)].sum(axis=1)
    return low / np.maximum(total, 1e-30)


def main():
    t0 = time.time()
    log("== low-share patch (DC excluded, 1-4 Hz)")
    for day in DAYS:
        days = load_day_zip(os.path.join(DATA, DAY_FILES[day]))
        for sess in sorted(days):
            dd = days[sess]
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
            for cond, (la, lb) in CUTS.get(sess, {}).items():
                conds = dd["conditions"]
                if la not in conds or lb not in conds:
                    continue
                a = max(0, int(conds[la])); b = min(Zfull.shape[1], int(conds[lb]))
                if b <= a:
                    continue
                tag = f"{day}_{sess}_{cond}"
                path = os.path.join(OUTDIR, f"ica_bestpractice_features_{tag}.csv")
                with open(path) as f:
                    rows = list(csv.DictReader(f))
                    fields = rows[0].keys() if rows else []
                old = np.array([float(r["low_freq_share_lt4hz"]) for r in rows])
                Zseg = np.ascontiguousarray(Zfull[:, a:b], dtype=np.float64)
                Sseg = ica.transform(Zseg.T).T
                new = low_share_1_4(Sseg)
                assert len(new) == 128 and np.all((new >= 0) & (new <= 1)), tag
                for r, v in zip(rows, new):
                    r["low_freq_share_lt4hz"] = f"{float(v):.6f}"
                with open(path, "w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=list(fields))
                    w.writeheader()
                    w.writerows(rows)
                old_top = sorted(range(128), key=lambda i: -old[i])[:5]
                new_top = sorted(range(128), key=lambda i: -new[i])[:5]
                log(f"{tag}: low_share range old [{old.min():.2f},{old.max():.2f}] "
                    f"new [{new.min():.3f},{new.max():.3f}] median new {np.median(new):.3f}; "
                    f"old top5 {old_top} new top5 {new_top}")
                del Sseg, Zseg
            del Zfull, ica
        del days
    log(f"== PATCH DONE in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
