#!/usr/bin/env python3
"""b_collapse.py -- NCC shape collapse for Method B (excess profiles) + figure.
Method B was non-degenerate by the >90%-1-sweep rule on both networks, so the
task's "same fits" clause applies: report the Marshall (NCC) collapse for B
the same way as for A. Run on Beast in the avalanche dir.
"""
import json
import sys

import numpy as np

sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import ncc  # noqa: E402


def run(prefix, label):
    d = np.load(prefix + "_shapes.npz", allow_pickle=True)
    profs_raw = [np.asarray(p, dtype=float) for p in d["B_profiles"]]
    with open(prefix + "_meta.json") as fh:
        meta = json.load(fh)
    b = float(meta["baseline_b"])
    profs = [p - b for p in profs_raw]
    with open(prefix + "_cascades.csv") as fh:
        import csv
        rows = [r for r in csv.DictReader(fh) if r["method"] == "B"]
    durs = np.array([int(r["duration"]) for r in rows])
    avg = ncc.avgshapes(profs, durs)
    g, err, curv, u, mean_curve, _, _ = ncc.avshapecollapse(avg)
    print(f"{label}: NCC g={g} err={err} curvature={curv} "
          f"n_durations={len(avg)} durations={sorted(avg)}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5.5))
    if g is not None and np.isfinite(g) and len(avg) >= 3:
        for t in sorted(avg):
            prof = avg[t]
            x = np.arange(t) / max(t - 1, 1)
            ip = np.interp(u, x, prof) / (t ** (g - 1.0))
            ax.plot(u, ip, lw=1, label=f"T={t}")
        ax.set_xlabel("t/T")
        ax.set_ylabel("excess shape / T^(g-1)")
        ax.set_title(f"{label} -- Method B shape collapse, NCC g={g:.3f} err={err:.4f}")
        ax.legend(fontsize=7, ncol=2)
    else:
        ax.set_title(f"{label} -- Method B shape collapse: not estimable")
    fig.tight_layout()
    fig.savefig(prefix + "_methodB_collapse.png", dpi=130)
    plt.close(fig)
    print("wrote", prefix + "_methodB_collapse.png")


if __name__ == "__main__":
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    run(os.path.join(here, "lattice32"), "lattice32")
    run(os.path.join(here, "score-152"), "score-152")
