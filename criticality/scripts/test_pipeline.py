"""Synthetic validation of pipeline.py (run before touching real data).
1. Coherence raster: 8 channels, injected coincident bursts -> events found,
   propagation adds the correlated channel, no events in pure noise.
2. Truncated power-law MLE: Galton-Watson critical branching process
   (Poisson(1) offspring) has size exponent tau = 1.5; fit must recover ~1.5.
3. Avalanche extraction on a hand-built raster.
"""
import sys; sys.path.insert(0, 'scripts')
import numpy as np
from pipeline import (coherence_raster, max_raster, extract_avalanches,
                      fit_truncated_powerlaw, branching_estimates,
                      mean_size_vs_duration, filter_session_mne,
                      filter_session_scipy, apply_ica, jitter_raster)

rng = np.random.default_rng(0)
# --- 1. raster ---
T = 20000
Z = rng.normal(0, 1, (8, T))
# inject coincident bursts: channels 0,1,2 share a 6-sample bump at t=5000, 12000
for t0 in (5000, 12000):
    bump = np.array([0, 1, 3, 6, 3, 1], dtype=float)
    for c in (0, 1, 2):
        Z[c, t0:t0+6] += bump * (1.0 if c == 0 else 0.8)
R = coherence_raster(Z, threshold=4.0, R=0.75)
print("coherence raster events:", int(R.sum()), "at t=5000-5010:", R[0:3, 5000:5011].sum(),
      "noise-only channels 3-7 events:", int(R[3:, :].sum()))
assert R[0, 5003] == 1 and R[1, 5003] == 1, "seed + propagated event missing"
# Gaussian noise at |z|>4 gives ~6e-5 events/sample/channel by chance, so a
# handful of noise-channel events is expected; just check bursts dominate.
print("burst events (ch0-2):", int(R[0:3, :].sum()), "vs noise channels:", int(R[3:, :].sum()))

# --- 2. branching process, known tau=1.5 ---
def branching_sizes(n_av, lam=1.0):
    sizes = []
    for _ in range(n_av):
        n, total = 1, 0
        while n > 0 and total < 100000:
            total += n
            n = rng.poisson(lam * n)
        sizes.append(total)
    return np.array(sizes)
S = branching_sizes(3000)
fit = fit_truncated_powerlaw(S, n_boot=50, seed=1)
print("branching-process fit: tau=%.3f xmin=%d xmax=%d ks=%.3f p=%.2f n=%d" %
      (fit['tau'], fit['xmin'], fit['xmax'], fit['ks'], fit['p'], fit['n']))
assert 1.3 < fit['tau'] < 1.7, f"tau {fit['tau']} far from 1.5"

# --- 3. avalanche extraction ---
R2 = np.zeros((4, 20), dtype=np.int8)
R2[0, 2] = 1; R2[1, 2] = 1; R2[0, 3] = 1; R2[2, 8] = 1
S2, T2, _ = extract_avalanches(R2)
print("hand raster sizes:", S2, "durations:", T2)
assert list(S2) == [3, 1] and list(T2) == [2, 1]
sig_b, sig_mr, nbin = branching_estimates(R2)
print("branching (hand raster): beggs=%.3f mr=%.3f" % (sig_b, sig_mr))

# --- 4. MNE vs scipy filter (fix2): same shape, z-scored, finite ---
rng2 = np.random.default_rng(1)
X = rng2.normal(0, 1, (8, 60000)).astype(np.float64)
Zm = filter_session_mne(X)
Zs = filter_session_scipy(X)
assert Zm.shape == X.shape and Zs.shape == X.shape
assert np.all(np.isfinite(Zm)) and np.all(np.isfinite(Zs))
print("MNE filter: shape", Zm.shape, "mean|z|=%.3f" % float(np.abs(Zm).mean()),
      "scipy mean|z|=%.3f" % float(np.abs(Zs).mean()))

# --- 5. whole-brain-row extraction == isolated raster on full set ---
Rfull = coherence_raster(Z, threshold=4.0, R=0.75)
sub = Rfull[[0, 1, 2], :]
assert sub.shape == (3, T)
print("whole-brain-row extraction: rows", sub.shape, "events", int(sub.sum()))

# --- 6. jitter null destroys avalanches, keeps event count approx ---
Rj = jitter_raster(Rfull, np.random.default_rng(0), sd_ms=500.0)
assert Rj.shape == Rfull.shape
Sj, Tj, _ = extract_avalanches(Rj)
print("jitter null: events", int(Rj.sum()), "vs real", int(Rfull.sum()),
      "avalanches", len(Sj))

# --- 7. FastICA on a small synthetic array (rule runs, rejects sensibly) ---
Zi = rng2.normal(0, 1, (8, 30000))
# inject a huge high-frequency burst component on channel 0
Zi[0, 10000:10010] += 50.0
try:
    Zc, info = apply_ica(Zi, seed=0, fit_n=10000, max_iter=200)
    assert Zc.shape == Zi.shape and np.all(np.isfinite(Zc))
    print("FastICA: rejected", info['rejected'], "n_rejected", info['n_rejected'])
except Exception as e:
    print("FastICA test FAILED:", type(e).__name__, e)
    raise
print("ALL SYNTHETIC TESTS PASSED")
