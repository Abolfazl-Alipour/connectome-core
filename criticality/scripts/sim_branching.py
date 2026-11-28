"""Branching-process simulator for the positive control (REPORT.md s14).

Mean-field driven Galton-Watson branching process, matched in size to the
monkey runs: 128 units, 900 s at 1-ms bins. Each avalanche is a
Galton-Watson tree of event COUNTS per time step (n_{t+1} ~ Poisson(sigma *
n_t)); every event is then assigned to a uniformly random unit at its time
step, and the (unit, time) pairs are binarised into a spike raster. The
size/duration distributions are therefore exactly the branching-process
ones; the unit labelling is random.

Known values: sigma = 1 (critical) -> size exponent tau = 1.5,
duration exponent alpha = 2.0, branching ratio 1, 1/sigma-nu-z = 2.0
((alpha-1)/(tau-1)). sigma = 0.9 subcritical (mean size 1/(1-0.9) = 10,
exponential tail, no power law); sigma = 1.1 supercritical (runaway
avalanches, pile-up at the size cap).

Caps (documented, not hidden): an avalanche stops at 2000 events or 1000
steps. The monkey data max avalanche size is 964 events, so the 2000 cap
sits above every fitted range in the monkey runs; cap hits are counted and
reported. Without a cap, a critical run's mean size is dominated by rare
huge avalanches and the event rate cannot be matched to the monkey data.

Drive: spontaneous seeds arrive as a Poisson process at rate lam per ms.
lam is calibrated once on sigma = 1.0 so the TOTAL event rate is ~0.15
events/ms (monkey awake-open rate: 140983 events / 896630 bins = 0.157).
The SAME lam is used for sigma = 0.9 and 1.1 (matched drive; only sigma
differs), so sub/supercritical event rates differ by construction.

Path B synthesis (continuous ECoG-like traces from the spike raster):
white Gaussian noise (SD 1) plus one Gaussian pulse per spike
(sigma_t = 4 ms, amplitude 6.0, truncated at +-12 ms). The pulse width
is chosen so its spectrum sits mostly below the 120 Hz low-pass of the
MNE filter (a 1.5-ms pulse would lose half its peak to the filter);
after filtering + z-scoring the pulse peak is ~5-8 SD, above the
threshold-4 raster step, while filtered noise crossings stay at the
Gaussian 6.3e-5/sample rate, as in real data. All choices are recorded
in the run JSON; nothing about the pulse is tuned to the exponents.
"""

import numpy as np


def gen_avalanche_counts(rng, sigma, max_steps=1000, max_events=2000):
    """One Galton-Watson avalanche. Returns (counts_per_step, capped)."""
    counts = []
    n = 1
    total = 0
    steps = 0
    capped = False
    while n > 0:
        if steps >= max_steps or total >= max_events:
            capped = True
            break
        counts.append(int(n))
        total += int(n)
        steps += 1
        n = int(rng.poisson(sigma * n))
    return counts, capped


def mean_avalanche_size(rng, sigma, n_avalanches=2000, max_steps=1000,
                        max_events=2000):
    """Mean size of the Galton-Watson avalanche (counts, pre-raster)."""
    sizes = []
    for _ in range(n_avalanches):
        counts, _ = gen_avalanche_counts(rng, sigma, max_steps, max_events)
        sizes.append(sum(counts))
    return float(np.mean(sizes)), sizes


def simulate_branching(sigma, n_units=128, T=900000, lam=0.0033, seed=12345,
                       max_steps=1000, max_events=2000, min_gap_ms=0):
    """Driven branching process. Returns (raster int8 (n_units, T), info).

    min_gap_ms: if > 0, seed times are placed by a renewal process with a
    hard refractory gap (no two seeds closer than min_gap_ms), so
    avalanches cannot merge. Default 0 = Poisson seeds (realistic driven
    process; avalanches CAN merge, as in real data).

    info: n_seeds, n_avalanches, cap_hits, raw_spike_count (pre-binarise),
    raster_event_count, event_rate_per_ms, mean_size_counts (pre-raster),
    lam, sigma, caps.
    """
    rng = np.random.default_rng(seed)
    if min_gap_ms and min_gap_ms > 0:
        # Renewal placement: gaps ~ min_gap + Exponential(1/lam).
        times = []
        t = int(rng.integers(0, min_gap_ms))
        while t < T:
            times.append(t)
            t += int(min_gap_ms + rng.exponential(1.0 / lam))
        seed_times = np.array(times, dtype=np.int64)
        n_seeds = len(seed_times)
    else:
        n_seeds = int(rng.poisson(lam * T))
        seed_times = np.sort(rng.integers(0, T, size=n_seeds))
    times_list = []
    units_list = []
    cap_hits = 0
    sizes_counts = []
    for t0 in seed_times:
        counts, capped = gen_avalanche_counts(rng, sigma, max_steps,
                                              max_events)
        if capped:
            cap_hits += 1
        sizes_counts.append(sum(counts))
        for k, c in enumerate(counts):
            t = int(t0) + k
            if t >= T:
                break
            times_list.append(np.full(c, t, dtype=np.int64))
            units_list.append(rng.integers(0, n_units, size=c))
    if times_list:
        times = np.concatenate(times_list)
        units = np.concatenate(units_list)
    else:
        times = np.zeros(0, dtype=np.int64)
        units = np.zeros(0, dtype=np.int64)
    raw_spike_count = int(len(times))
    raster = np.zeros((n_units, T), dtype=np.int8)
    if raw_spike_count:
        raster[units, times] = 1
    raster_events = int(raster.sum())
    info = {
        "sigma": float(sigma), "n_units": int(n_units), "T": int(T),
        "lam_per_ms": float(lam), "seed": int(seed),
        "max_steps": int(max_steps), "max_events": int(max_events),
        "n_seeds": int(n_seeds), "n_avalanches": int(len(seed_times)),
        "cap_hits": int(cap_hits),
        "cap_hit_fraction": (float(cap_hits) / len(seed_times)
                             if len(seed_times) else 0.0),
        "raw_spike_count": raw_spike_count,
        "raster_event_count": raster_events,
        "event_rate_per_ms": raster_events / T,
        "mean_size_counts": (float(np.mean(sizes_counts))
                             if sizes_counts else 0.0),
        "max_size_counts": (int(np.max(sizes_counts))
                            if sizes_counts else 0),
    }
    return raster, info


def synthesize_continuous(spike_times, spike_units, n_units=128, T=900000,
                          pulse_sigma_ms=4.0, pulse_amp=6.0,
                          pulse_half_ms=12, noise_sd=1.0, seed=12345):
    """White noise + Gaussian pulse per spike. Returns float32 (n_units, T).

    spike_times / spike_units: int arrays of equal length.
    """
    from scipy.signal import fftconvolve
    rng = np.random.default_rng(seed)
    X = rng.normal(0.0, noise_sd, size=(n_units, T)).astype(np.float32)
    t = np.arange(-pulse_half_ms, pulse_half_ms + 1, dtype=np.float32)
    kern = (pulse_amp * np.exp(-0.5 * (t / pulse_sigma_ms) ** 2)
            ).astype(np.float32)
    S = np.zeros((n_units, T), dtype=np.float32)
    if len(spike_times):
        S[spike_units, spike_times] = 1.0
    P = fftconvolve(S, kern[np.newaxis, :], mode="same", axes=1)
    X += P.astype(np.float32)
    del S, P
    return X


def raster_to_spike_lists(raster):
    """Dense binary raster -> (times, units) int arrays."""
    units, times = np.nonzero(raster)
    order = np.argsort(times, kind="stable")
    return times[order].astype(np.int64), units[order].astype(np.int64)
