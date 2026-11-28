"""Validation tests for scripts/ncc_matlab.py (faithful port of the NCC
Toolbox V1 .m source). Run: python3 scripts/test_ncc_matlab.py
Prints PASS/FAIL per test plus the measured numbers. Exit code 0 only
if every test passes."""
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
import numpy as np

import ncc_matlab as nm

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)


def gen_trunc(n, tau, xmin, xmax, rng):
    ks = np.arange(xmin, xmax + 1, dtype=float)
    pmf = ks ** (-tau)
    pmf /= pmf.sum()
    return ks[np.searchsorted(np.cumsum(pmf), rng.random(n))].astype(int)


def main():
    t_start = time.time()

    # 1. rldecode (Acklam example from rldecode.m)
    check("rldecode", np.array_equal(
        nm.rldecode([2, 3, 1, 2, 4], [6, 4, 5, 8, 7]),
        [6, 6, 4, 4, 4, 5, 8, 8, 7, 7, 7, 7]),
        "Acklam example")

    # 2. raster round trip (1-based spike times preserved)
    r = np.zeros((3, 8), dtype=int)
    r[0, 0] = 1; r[1, 0] = 1; r[2, 1] = 1; r[0, 4] = 1; r[1, 4] = 1
    a = nm.rastertoasdf2(r, 1, "Ecog", "Spikes", "Open")
    r2, bs = nm.asdf2toraster(a)
    check("raster round-trip", np.array_equal(r, r2) and bs == 1,
          f"binSize={bs}")

    # 3. rebin: ceil mapping, nbins update, non-multiple errors
    rb = nm.rebin(a, 2)
    check("rebin", [x.tolist() for x in rb["raster"]] == [[1, 3], [1, 3], [1]]
          and rb["nbins"] == 4, f"nbins={rb['nbins']}")
    try:
        nm.rebin(rb, 3)  # binsize 2 -> 3 is not an integer multiple
        check("rebin non-multiple raises", False, "no error")
    except ValueError:
        check("rebin non-multiple raises", True, "")

    # 4. avprops on the toy raster (hand-computed)
    av = nm.avprops(a, ratio=True)
    check("avprops sizes/durs/shapes",
          av["size"].tolist() == [3, 2] and av["duration"].tolist() == [2, 1]
          and [s.tolist() for s in av["shape"]] == [[2, 1], [2]],
          f"sizes={av['size'].tolist()} durs={av['duration'].tolist()}")
    check("avprops branchingRatio",
          abs(av["branchingRatio"][0] - 0.25) < 1e-12
          and av["branchingRatio"][1] == 0.0,
          f"br={av['branchingRatio'].tolist()} (.m: sum(shape[1:]/shape[:-1])/duration)")

    # 5. jitter null: counts preserved, sorted, in range, mostly moved
    rng = np.random.default_rng(0)
    big = nm.rastertoasdf2((rng.random((5, 500)) < 0.05).astype(int),
                           1, "Ecog", "Spikes", "Open")
    jit = nm.randomizeasdf2(big, "jitter", stdtime=500, seed=1)
    counts_ok = all(len(x) == len(y) for x, y in
                    zip(big["raster"], jit["raster"]))
    sorted_ok = all(np.all(np.diff(y) > 0) for y in jit["raster"] if len(y))
    range_ok = all(np.all((y >= 1) & (y <= 500)) for y in jit["raster"])
    moved = np.mean([np.mean(np.asarray(x) != np.asarray(y))
                     for x, y in zip(big["raster"], jit["raster"])])
    check("jitter preserves counts/sorted/range",
          counts_ok and sorted_ok and range_ok and moved > 0.5,
          f"moved fraction={moved:.2f}")

    # 6. mymnrnd: counts sum to n, proportions near p
    c = nm.mymnrnd(100000, np.array([0.5, 0.3, 0.2]), seed=0)
    check("mymnrnd", c.sum() == 100000 and np.all(
        np.abs(c / 100000 - [0.5, 0.3, 0.2]) < 0.01),
        f"counts={c.tolist()}")

    # 7. plmle on exact doubly-truncated samples, known range
    rng = np.random.default_rng(0)
    x15 = gen_trunc(100000, 1.5, 4, 60, rng)
    x28 = gen_trunc(100000, 2.8, 4, 60, rng)
    t15 = nm.plmle(x15, xmin=4, xmax=60)[0]
    t28 = nm.plmle(x28, xmin=4, xmax=60)[0]
    check("plmle tau=1.5 known range", abs(t15 - 1.5) < 0.02, f"tau={t15:.3f}")
    check("plmle tau=2.8 known range", abs(t28 - 2.8) < 0.02, f"tau={t28:.3f}")

    # 8. plparams greedy search recovers the truncated law
    r15 = nm.plparams(x15, seed=2)
    check("plparams tau=1.5",
          abs(r15["tau"] - 1.5) < 0.05 and r15["xmin"] == 4
          and 50 <= r15["xmax"] <= 60 and r15["accepted"],
          f"tau={r15['tau']:.3f} [{r15['xmin']},{r15['xmax']}] "
          f"p={r15['p']:.3f} tested={r15['ranges_tested']}")
    r28 = nm.plparams(x28, seed=3)
    check("plparams tau=2.8",
          abs(r28["tau"] - 2.8) < 0.05 and r28["xmin"] == 4
          and r28["xmax"] == 60 and r28["accepted"],
          f"tau={r28['tau']:.3f} [{r28['xmin']},{r28['xmax']}] "
          f"p={r28['p']:.3f} tested={r28['ranges_tested']}")

    # 9. demotruncdist.m cases: pldist slopes recovered by plmle
    t_nt = nm.plmle(nm.pldist(10 ** 4, slope=1.25))[0]
    check("pldist non-truncated slope 1.25", abs(t_nt - 1.25) < 0.05,
          f"tau={t_nt:.3f}")
    x_dt = nm.pldist(10 ** 5, slope=2.0, dist_type="double truncated",
                     xmin=10, xmax=60)
    t_dt = nm.plmle(x_dt, xmin=10, xmax=60)[0]
    check("pldist double-truncated slope 2.0", abs(t_dt - 2.0) < 0.05,
          f"tau={t_dt:.3f}")

    # 10. gendata powerlaw (INT) + plmle
    g = nm.gendata(20000, ("powerlaw", 1.5), seed=4)
    t_g = nm.plmle(g, xmin=1, xmax=100)[0]
    check("gendata powerlaw tau=1.5", abs(t_g - 1.5) < 0.1, f"tau={t_g:.3f}")

    # 11. sizegivdurwls on exact <S>(T) = 3 * T^1.5
    Ts, Ss = [], []
    for T in range(4, 13):
        Ts += [T] * 30
        Ss += [round(3 * T ** 1.5)] * 30
    slope, se, lc = nm.sizegivdurwls(np.array(Ss, float), np.array(Ts))
    check("sizegivdurwls slope 1.5", abs(slope - 1.5) < 0.02,
          f"slope={slope:.4f} se={se:.4f}")

    # 12. avgshapes + avshapecollapse on synthetic profiles with g=1.5
    profs, durs = [], []
    for T in range(4, 21):
        u = np.linspace(0, 1, T)
        profs.append((T ** 0.5) * 4 * u * (1 - u))
        durs.append(T)
    avg, ad = nm.avgshapes(profs, durs)
    col = nm.avshapecollapse(avg)
    check("avshapecollapse recovers g=1.5",
          abs(col["sigmaNuZInv"] - 1.5) < 0.05,
          f"g={col['sigmaNuZInv']:.3f} err={col['best_error']:.2e} "
          f"2ndDrv={col['secondDrv']:.3f}")

    # 13. avshapecollapsestd finite on the synthetic profiles
    sd, vals = nm.avshapecollapsestd(avg, n_trials=10, seed=5)
    check("avshapecollapsestd finite", np.isfinite(sd),
          f"std={sd:.4f} vals={[round(v, 3) for v in vals[:5]]}")

    # 14. cbmodel at criticality (p=0.25, 2D lattice, 4 neighbours)
    t0 = time.time()
    cb = nm.cbmodel(0.25, method="seed", n_nodes=100, t=20000, seed=6)
    av_cb = nm.avprops(cb)
    r_cb = nm.plparams(av_cb["size"], n_samples=200, seed=7)
    check("cbmodel critical tau in [1.2, 1.9]",
          1.2 <= r_cb["tau"] <= 1.9 and r_cb["xmin"] >= 1,
          f"tau={r_cb['tau']:.3f} [{r_cb['xmin']},{r_cb['xmax']}] "
          f"p={r_cb['p']:.3f} n_avs={len(av_cb['size'])} "
          f"({time.time() - t0:.0f}s)")
    br, sv, brs, amp = nm.brestimate(cb)
    check("cbmodel brestimate near 1", 0.7 <= br <= 1.3,
          f"br={br:.3f} brsimple={brs:.3f} amp={amp:.3f}")

    # 15. sample_data.mat, demoempdata.m sequence
    base = os.path.join(os.path.dirname(__file__), "..", "ncc_matlab_source",
                        "NCCToolboxV1", "sample_data.mat")
    sd = nm.load_sample_data(base)
    n_ev = sum(len(x) for x in sd["raster"])
    av_sd = nm.avprops(sd, ratio=True, fingerprint=True)
    check("sample_data avprops", len(av_sd["size"]) > 1000,
          f"n_avs={len(av_sd['size'])} events={n_ev} "
          f"mean_size={np.mean(av_sd['size']):.2f}")
    sz = nm.avpropvals(av_sd["size"], "size", seed=8)
    check("sample_data size fit finite",
          np.isfinite(sz["tau"]) and 1.0 < sz["tau"] < 2.5,
          f"tau={sz['tau']:.3f} [{sz['xmin']},{sz['xmax']}] "
          f"p={sz['p']:.3f} sigma={sz['sigmaTau']:.4f} "
          f"tested={sz['ranges_tested']}")
    uniq, cnt = np.unique(av_sd["size"], return_counts=True)
    allowed = uniq[(cnt >= 20) & (uniq >= 4)]
    lim = av_sd["size"][np.isin(av_sd["size"], allowed)]
    sz_lim = nm.avpropvals(lim, "size", seed=9)
    check("sample_data size fit (demoempdata 4/20 LimSize)",
          np.isfinite(sz_lim["tau"]),
          f"tau={sz_lim['tau']:.3f} [{sz_lim['xmin']},{sz_lim['xmax']}] "
          f"p={sz_lim['p']:.3f}")
    dr = nm.avpropvals(av_sd["duration"], "duration", seed=10)
    check("sample_data duration fit finite",
          np.isfinite(dr["tau"]) and 1.0 < dr["tau"] < 4.0,
          f"alpha={dr['tau']:.3f} [{dr['xmin']},{dr['xmax']}] "
          f"p={dr['p']:.3f} tested={dr['ranges_tested']}")
    sgd = nm.avpropvals((av_sd["size"], av_sd["duration"]), "sizgivdur",
                        durmin=dr["xmin"], durmax=dr["xmax"])
    check("sample_data size-given-duration finite",
          np.isfinite(sgd["tau"]),
          f"1/svz={sgd['tau']:.3f} +- {sgd['sigmaTau']:.3f} "
          f"[{sgd['durmin']},{sgd['durmax']}]")
    profs_sd, durs_sd = nm.avgshapes(av_sd["shape"], av_sd["duration"],
                                     "cutoffs", 4, 20)
    col_sd = nm.avshapecollapse(profs_sd)
    check("sample_data shape collapse finite",
          np.isfinite(col_sd["sigmaNuZInv"]) and 0 <= col_sd["sigmaNuZInv"] <= 4,
          f"1/svz={col_sd['sigmaNuZInv']:.3f} err={col_sd['best_error']:.2e} "
          f"2ndDrv={col_sd['secondDrv']:.3f} n_profiles={len(profs_sd)}")
    sd_std, _ = nm.avshapecollapsestd(profs_sd, n_trials=10, seed=11)
    check("sample_data collapse std finite", np.isfinite(sd_std),
          f"std={sd_std:.4f} (10 trials)")
    br_sd, _, brs_sd, _ = nm.brestimate(sd)
    check("sample_data brestimate finite", np.isfinite(br_sd),
          f"br={br_sd:.3f} brsimple={brs_sd:.3f}")

    n_pass = sum(1 for _, ok in RESULTS if ok)
    print(f"\n{n_pass}/{len(RESULTS)} tests passed "
          f"({time.time() - t_start:.0f}s total)")
    return 0 if n_pass == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
