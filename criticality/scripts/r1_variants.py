# SUPERSEDED — Nov 27, 2026, direction change from Reza (Nov 26, 22:15 PT).
# Matched pursuit was our choice, not his, and is retired. DO NOT RUN.
# Kept for the record only. Replacement: Varley recipe (threshold 4 SD,
# binarize, R 0.75 coherence step) for field data; direct spike raster
# for spike data. Fits stay in our_pipeline.py (Stages 2-6).
"""R1 step 2b: refined matched pursuit (e-refined) + lower-threshold MP.

Greedy matching pursuit fails on close pairs: for two pulses ~5 ms apart
the matched-filter output peaks BETWEEN them, the greedy pick lands at the
midpoint with a summed amplitude, and the over-subtraction hides both true
positions (toy test in r1_ceiling.py: pair at 3500/3505 -> one event at
3502). The refinement fixes positions, not just amplitudes:
  1. backfitting sweeps: joint least-squares refit of all amplitudes
     given positions (coordinate descent), dropping events below thr;
  2. split moves: a high-amplitude event (a >= split_min) is tried as two
     events at t+-delta (delta 2..5 ms), amplitudes refit by 2x2 least
     squares; accepted only if the local residual energy falls by >10%
     and both amplitudes clear thr;
  3. move pass: each event tries t+-1, t+-2 ms with refit amplitude,
     accepted on >2% energy fall;
  4. greedy re-pick on the residual, then a final backfit + drop.
A split must never fire on a true single pulse: the single-template fit
is exact for it, so any split raises the residual energy and is rejected.

Variants run here (same shared trace, seed 12345, critical):
  mp_known100_thr3.0, mp_known100_thr3.5 (plain MP, lower threshold),
  mp_known100_refined (thr 4.0), mp_known100_refined_thr3.5,
  mp_estimated40_refined (thr 4.0, transferable kernel).
Outputs: positive_control_r1/screen_rasters/<name>.npy,
variants_recovery.json (merged into screen_recovery.json), variants.log.
"""

import json
import os
import sys
import time

import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
OUT = os.path.join(BASE, "positive_control_r1")

import ncc_matlab as nm
import r1_preprocessing as r1


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


# ------------------------------------------------------------ per-channel ops
def _place(arr, s, t, a, sign=+1):
    """Add sign*a*s centred at t into arr (in place, edge-clipped)."""
    half = len(s) // 2
    lo = max(0, t - half)
    hi = min(len(arr), t + half + 1)
    s_lo = lo - (t - half)
    s_hi = s_lo + (hi - lo)
    arr[lo:hi] += sign * a * s[s_lo:s_hi]


def _model_resid(x, s, events):
    resid = np.array(x, dtype=np.float64, copy=True)
    for t, a in events:
        _place(resid, s, t, a, sign=-1)
    return resid


def _backfit(x, s, events, resid, thr, sweeps=2):
    """Coordinate-descent amplitude refit; drops events below thr.
    events: list of [t, a] (mutable). resid updated in place."""
    s2 = float(np.sum(s ** 2))
    half = len(s) // 2
    keep = []
    for _ in range(sweeps):
        drop = []
        for idx, (t, a) in enumerate(events):
            lo = max(0, t - half)
            hi = min(len(x), t + half + 1)
            s_lo = lo - (t - half)
            s_hi = s_lo + (hi - lo)
            seg = s[s_lo:s_hi]
            y = resid[lo:hi] + a * seg
            a_new = float(np.dot(y, seg) / np.dot(seg, seg))
            if a_new != a:
                resid[lo:hi] += (a - a_new) * seg
                events[idx][1] = a_new
        # drop sub-threshold events (add their template back to resid)
        kept = []
        for t, a in events:
            if a >= thr:
                kept.append([t, a])
            else:
                _place(resid, s, t, a, sign=+1)
        events[:] = kept
        if not events:
            break
    return events


def _b_local(resid, s, t_old, a_old, t_new):
    """<resid + a_old*s(t_old), s(t_new)> / ||s||^2, computed on the
    support of s(t_new) only (no full-length temporaries)."""
    half = len(s) // 2
    lo = max(0, t_new - half)
    hi = min(len(resid), t_new + half + 1)
    s_lo = lo - (t_new - half)
    seg = s[s_lo:s_lo + (hi - lo)]
    y = resid[lo:hi].copy()
    olo = max(lo, t_old - half)
    ohi = min(hi, t_old + half + 1)
    if ohi > olo:
        y[olo - lo:ohi - lo] += a_old * s[olo - (t_old - half):
                                          ohi - (t_old - half)]
    return float(np.dot(y, seg) / np.dot(seg, seg))


def _split_pass(x, s, events, resid, thr, split_min, ac, win=30, asym=False):
    """Try splitting each high-amplitude event into two at t+-delta.
    ac: normalised autocorrelation of s (index lag + L - 1).
    asym=False: symmetric splits t+-delta, delta in 2..5.
    asym=True: all (t-d1, t+d2) with d1, d2 in 1..5 (odd-separation pairs
    need asymmetric splits: a pair 5 ms apart about a midpoint has
    offsets -2/+3, which no symmetric split can hit). The event being
    split is excluded from the neighbour-collision check."""
    L = len(s)
    changed = 0
    times = np.array([t for t, _ in events])
    i = 0
    while i < len(events):
        t, a = events[i]
        if a < split_min:
            i += 1
            continue
        others = times[times != t]
        wlo, whi = max(0, t - win), min(len(x), t + win + 1)
        y_win = resid[wlo:whi].copy()
        _place(y_win, s, t - wlo, a, sign=+1)  # local explained signal
        # energy before, over the window: ||y - a*s_t||^2 = ||resid||^2
        e_before = float(np.dot(resid[wlo:whi], resid[wlo:whi]))
        best = None
        if asym:
            pairs = [(d1, d2) for d1 in (1, 2, 3, 4, 5)
                     for d2 in (1, 2, 3, 4, 5)]
        else:
            pairs = [(d, d) for d in (2, 3, 4, 5)]
        for d1, d2 in pairs:
            t1, t2 = t - d1, t + d2
            if t1 < 0 or t2 >= len(x):
                continue
            if len(others) and (np.min(np.abs(others - t1)) < 2 or
                                np.min(np.abs(others - t2)) < 2):
                continue
            b1 = _b_local(resid, s, t, a, t1)
            b2 = _b_local(resid, s, t, a, t2)
            g = ac[(d1 + d2) + (L - 1)]
            det = 1.0 - g * g
            if abs(det) < 1e-6:
                continue
            a1 = (b1 - g * b2) / det
            a2 = (b2 - g * b1) / det
            if a1 < thr or a2 < thr:
                continue
            # local residual energy after the split:
            # ||y_win - a1*s1 - a2*s2||^2
            r_win = y_win.copy()
            _place(r_win, s, t1 - wlo, a1, sign=-1)
            _place(r_win, s, t2 - wlo, a2, sign=-1)
            e_after = float(np.dot(r_win, r_win))
            if best is None or e_after < best[0]:
                best = (e_after, t1, t2, a1, a2)
        if best is not None and best[0] < 0.90 * e_before:
            _, t1, t2, a1, a2 = best
            # update global resid: remove old, add new
            _place(resid, s, t, a, sign=+1)
            _place(resid, s, t1, a1, sign=-1)
            _place(resid, s, t2, a2, sign=-1)
            events[i:i + 1] = [[t1, a1], [t2, a2]]
            times = np.array([tt for tt, _ in events])
            changed += 1
            i += 2  # skip past the two new events this pass
        else:
            i += 1
    return changed


def _move_pass(x, s, events, resid, thr, win=30):
    """Try shifting each event by +-1, +-2 ms (refit amplitude)."""
    changed = 0
    times = np.array([t for t, _ in events])
    for idx in range(len(events)):
        t, a = events[idx]
        wlo = max(0, t - win - 2)
        whi = min(len(x), t + win + 3)
        e_before = float(np.dot(resid[wlo:whi], resid[wlo:whi]))
        best = None
        for off in (-2, -1, 1, 2):
            t2 = t + off
            if t2 < 0 or t2 >= len(x):
                continue
            others = np.delete(times, idx)
            if len(others) and np.min(np.abs(others - t2)) < 2:
                continue
            a2 = _b_local(resid, s, t, a, t2)
            if a2 < thr:
                continue
            r_win = resid[wlo:whi].copy()
            _place(r_win, s, t - wlo, a, sign=+1)
            _place(r_win, s, t2 - wlo, a2, sign=-1)
            e_after = float(np.dot(r_win, r_win))
            if best is None or e_after < best[0]:
                best = (e_after, t2, a2)
        if best is not None and best[0] < 0.98 * e_before:
            _, t2, a2 = best
            _place(resid, s, t, a, sign=+1)
            _place(resid, s, t2, a2, sign=-1)
            events[idx] = [t2, a2]
            times[idx] = t2
            changed += 1
    events.sort(key=lambda e: e[0])
    return changed


def refine_channel(x, s, thr, events, split_min=9.0, asym=False):
    """Full refinement for one channel. events: sorted [(t, a)]."""
    L = len(s)
    ac = np.correlate(s, s, mode="full") / float(np.sum(s ** 2))
    ev = [[int(t), float(a)] for t, a in events]
    resid = _model_resid(x, s, ev)
    _backfit(x, s, ev, resid, thr, sweeps=2)
    for _ in range(2):
        n = _split_pass(x, s, ev, resid, thr, split_min, ac, asym=asym)
        _backfit(x, s, ev, resid, thr, sweeps=1)
        if n == 0:
            break
    _move_pass(x, s, ev, resid, thr)
    _backfit(x, s, ev, resid, thr, sweeps=1)
    # greedy re-pick on the residual (padded, then map back)
    half = L // 2
    rp = np.concatenate([np.zeros(half), resid, np.zeros(half)])
    new_ev, _ = r1._greedy_events(rp, s, thr)
    times = set(t for t, _ in ev)
    for p, a in new_ev:
        t = p - half
        if 0 <= t < len(x) and t not in times:
            ev.append([t, a])
            times.add(t)
    ev.sort(key=lambda e: e[0])
    resid = _model_resid(x, s, ev)
    _backfit(x, s, ev, resid, thr, sweeps=1)
    return ev


def mp_refined_raster(Z, s, thr=4.0, split_min=9.0, asym=False):
    """MP + backfit/split/move/re-pick. Returns (raster, events)."""
    n, T = Z.shape
    out = np.zeros((n, T), dtype=np.int8)
    all_ev = []
    for ch in range(n):
        _, ev0 = r1.mp_events_per_channel(Z[ch:ch + 1], s, thr)
        ev = refine_channel(Z[ch].astype(np.float64), s, thr, ev0[0],
                            split_min=split_min, asym=asym)
        for t, _a in ev:
            out[ch, t] = 1
        all_ev.append(ev)
    return out, all_ev


# ------------------------------------------------------------------- driver
def mean_size(R):
    asdf2 = nm.rastertoasdf2(R, 1, "Sim", "Spikes", "variants")
    av = nm.avprops(asdf2)
    sizes = np.asarray(av["size"])
    return {"n_avalanches": int(len(sizes)),
            "mean_size": float(np.mean(sizes)) if len(sizes) else None}


def record(name, R, Rtrue, out):
    rec = r1.recovery_metrics(R, Rtrue)
    rec.update(mean_size(R))
    out[name] = rec
    log(f"{name}: n_det={rec['n_det']} recall={rec['recall']:.3f} "
        f"precision={rec['precision']:.3f} mean_size={rec['mean_size']:.2f}")
    np.save(os.path.join(OUT, "screen_rasters", f"{name}.npy"),
            R.astype(np.int8))
    return rec


def main():
    t0 = time.time()
    Z = np.load(os.path.join(OUT, "Z_s1.0_seed12345.npy")).astype(np.float64)
    Rtrue = np.load(os.path.join(
        BASE, "positive_control", "rasters",
        "sim_s1.0_seed12345_pathB_spike_raster.npy"))
    kn = np.load(os.path.join(OUT, "kernel_known.npz"))
    s_known = kn["shape"]
    ke = np.load(os.path.join(OUT, "kernel_estimated.npz"))
    s_est = ke["shape"]
    out = {}

    # ---- toy test: single must NOT split; 5 ms pair MUST split ----
    toy = np.zeros((1, 5000))
    toy[0, 2500 - 100:2500 + 101] += 13.0 * s_known
    toy[0, 3500 - 100:3500 + 101] += 13.0 * s_known
    toy[0, 3505 - 100:3505 + 101] += 13.0 * s_known
    _, ev0 = r1.mp_events_per_channel(toy, s_known, 4.0)
    ev = refine_channel(toy[0], s_known, 4.0, ev0[0], split_min=9.0)
    log(f"TOY refine: greedy={ev0[0]} refined={[(t, round(a, 2)) for t, a in ev]} "
        f"(expect single 2500 kept, pair split to ~3500/3505)")
    out["toy_refined"] = {"greedy": ev0[0],
                          "refined": [(int(t), float(a)) for t, a in ev]}

    # ---- refactor check: plain MP thr 4.0 must reproduce the screen ----
    t1 = time.time()
    Rchk, _a, _n = r1.matched_pursuit_raster(Z, s_known, thr=4.0)
    rec_chk = r1.recovery_metrics(Rchk, Rtrue)
    log(f"MP-REPRODUCE thr4.0: recall={rec_chk['recall']:.3f} "
        f"precision={rec_chk['precision']:.3f} "
        f"(screen: 0.467 / 0.891; took {time.time()-t1:.1f}s)")
    out["mp_reproduce_thr4.0"] = rec_chk
    del Rchk

    # ---- plain MP at lower thresholds ----
    for thr in (3.0, 3.5):
        t1 = time.time()
        R, _a, _n = r1.matched_pursuit_raster(Z, s_known, thr=thr)
        record(f"mp_known100_thr{thr}", R, Rtrue, out)
        log(f"  thr {thr} took {time.time()-t1:.1f}s")

    # ---- refined MP, known kernel, thr 4.0 and 3.5 ----
    for thr in (4.0, 3.5):
        t1 = time.time()
        R, _ev = mp_refined_raster(Z, s_known, thr=thr, split_min=9.0)
        record(f"mp_known100_refined_thr{thr}" if thr != 4.0
               else "mp_known100_refined", R, Rtrue, out)
        log(f"  refined thr {thr} took {time.time()-t1:.1f}s")

    # ---- refined MP, estimated kernel (transferable), thr 4.0 ----
    t1 = time.time()
    R, _ev = mp_refined_raster(Z, s_est, thr=4.0, split_min=9.0)
    record("mp_estimated40_refined", R, Rtrue, out)
    log(f"  refined estimated took {time.time()-t1:.1f}s")

    with open(os.path.join(OUT, "variants_recovery.json"), "w") as f:
        json.dump(out, f, indent=2)
    # merge into the screen table
    sp = os.path.join(OUT, "screen_recovery.json")
    if os.path.exists(sp):
        merged = json.load(open(sp))
        merged.update(out)
        json.dump(merged, open(sp, "w"), indent=2)
    log(f"DONE ({time.time() - t0:.0f}s total)")


if __name__ == "__main__":
    main()
