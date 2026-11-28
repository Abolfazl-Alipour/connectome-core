import sys, os, json, time
import numpy as np
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-matrix/synthetic/branching")
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-matrix/synthetic")
sys.path.insert(0, "/home/reza/zfs-1tb/connectome-neurotycho/scripts")
import synth_common as sc
import branching_run as br
import our_pipeline as op

HERE = "/home/reza/zfs-1tb/connectome-matrix/synthetic/branching"
parent = json.load(open(os.path.join(HERE, "details", "real-1014_r1.0_s1.json")))
p, n_steps = parent["p"], parent["n_steps"]
print("p=", p, "n_steps=", n_steps, flush=True)
t0 = time.time()
adj = br.get_adj("real-1014")
print("adj loaded %.1fs" % (time.time()-t0), flush=True)
t0 = time.time()
R, sizes, durs, moff = sc.branching_raster(adj, p, n_steps, seed=1)
print("regen %.1fs shape=%s n_events=%d" % (time.time()-t0, R.shape, int(R.sum())), flush=True)
saved = np.load(os.path.join(HERE, "cascades", "real-1014_r1.0_s1.npz"))
print("verified sizes:", bool(np.array_equal(sizes, saved["sizes"])),
      "durs:", bool(np.array_equal(durs, saved["durations"])),
      "moff:", float(moff) == float(saved["mean_offspring"][0]), flush=True)
t0 = time.time()
row, det = op.fit_row_ours(R, seed=0)
print("full fit %.1fs tau=%s alpha=%s mean=%.1f mr=%.3f n_av=%d" % (
    time.time()-t0, row.get("tau"), row.get("alpha"), row.get("mean_size"),
    row.get("br_mr"), row.get("n_avalanches")), flush=True)
idx = np.sort(np.random.default_rng(2001).choice(1014, 128, replace=False))
t0 = time.time()
row2, det2 = op.fit_row_ours(R[idx, :], seed=0)
print("subset128 fit %.1fs tau=%s alpha=%s mean=%.1f mr=%.3f n_av=%d" % (
    time.time()-t0, row2.get("tau"), row2.get("alpha"), row2.get("mean_size"),
    row2.get("br_mr"), row2.get("n_avalanches")), flush=True)
print("PROBE DONE", flush=True)
