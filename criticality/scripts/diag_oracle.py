"""Oracle bound for mean-size recovery (step 3 of the R1 resume task).

Question: can ANY preprocessing reach the Path A critical mean size
60-69 on the ECoG forward model? A deconvolution preprocessing cannot
split two same-unit pulses whose templates correlate > 0.99, i.e.
separations below ~1-2 ms at this SNR (ceiling.json: FWHM 9.0 ms,
unimodal threshold 7.64 ms; 29% of critical spikes have a same-unit
neighbour within 1 ms). Oracle: take the TRUE spike raster and merge
same-unit spikes closer than W ms (greedy, keep first), then
recompute mean avalanche size. That is the largest mean size any
preprocessing can reach if it resolves everything except sub-W pairs.
W = 1 ms is the generous oracle (only exactly-unresolvable pairs
merged); W = 2 ms matches the +-2 ms recovery tolerance.
Also reports the kept-spike fraction (oracle recall ceiling).
"""
import os, sys, json
import numpy as np

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
sys.path.insert(0, os.path.join(BASE, "scripts"))
import pipeline


def merge_raster(R, W):
    """Greedy same-unit merge: keep a spike only if >= W ms after the
    last kept spike on that unit. Returns merged raster (int8)."""
    Rm = np.zeros_like(R, dtype=np.int8)
    for ch in range(R.shape[0]):
        tt = np.flatnonzero(R[ch] > 0)
        if len(tt) == 0:
            continue
        keep = [tt[0]]
        for t in tt[1:]:
            if t - keep[-1] >= W:
                keep.append(t)
        Rm[ch, np.array(keep, dtype=int)] = 1
    return Rm


def main():
    rp = os.path.join(BASE, "positive_control", "rasters")
    out = {}
    for sigma in (1.0, 0.9, 1.1):
        for seed in (12345, 999, 777):
            R = np.load(os.path.join(
                rp, f"sim_s{sigma}_seed{seed}_pathA_spike_raster.npy"))
            S, _, _ = pipeline.extract_avalanches(R)
            row = {"n_true": int(R.sum()),
                   "mean_size_true": float(np.mean(S))}
            print(f"s={sigma} seed={seed}: n_true={int(R.sum())} "
                  f"mean_size={np.mean(S):.2f}", flush=True)
            for W in (1, 2, 3):
                Rm = merge_raster(R, W)
                Sm, _, _ = pipeline.extract_avalanches(Rm)
                kept = float(Rm.sum()) / float(R.sum())
                row[f"oracle_W{W}"] = {
                    "kept_frac": kept,
                    "n_events": int(Rm.sum()),
                    "mean_size": float(np.mean(Sm)),
                    "n_av": int(len(Sm))}
                print(f"  oracle W={W}ms: kept={kept:.3f} "
                      f"mean_size={np.mean(Sm):.2f} n_av={len(Sm)}",
                      flush=True)
            out[f"s{sigma}_seed{seed}"] = row
    with open(os.path.join(BASE, "our_pipeline_control",
                           "oracle_bound.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote our_pipeline_control/oracle_bound.json", flush=True)


if __name__ == "__main__":
    main()
