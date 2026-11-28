"""Synthetic validation of the NCC port (scripts/ncc.py), mirroring the
model tests in Marshall et al. 2016 Sec. 2.3 / Fig. 3:
  1. Doubly truncated discrete power law (tau=1.5, xmin=10, xmax=75,
     N=100000): plparams must recover tau near 1.5 over a range near
     (10, 75) with p >= 0.2 (accepted).
  2. Pure power law (tau=2.5, N=10000): accepted, tau near 2.5.
  3. Exponential (lambda=0.125, N=100000): the full range must be
     REJECTED (p < 0.2); a short tail segment may be accepted (the paper
     shows the same behaviour, Fig. 3G-I) - the test asserts rejection
     of the full range, not rejection of every segment.
  4. Branching model, Poisson(1) offspring, 10000 avalanches: mean-field
     values are tau = 1.5, alpha = 2.0, <S>(T) slope = 1/sigma-nu-z = 2.0
     (profile height grows linearly with T, so size grows as T^2), and
     shape collapse 1/sigma-nu-z = 2.0; the exponent relation
     (alpha-1)/(tau-1) must agree with the <S>(T) slope.
  5. lattice_mle on fixed range recovers a known exponent.
Run: python3 scripts/test_ncc.py   (exit 0 = all pass)
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from ncc import (plparams, lattice_mle, ks_stat, sizegivdurwls,
                 avgshapes, avshapecollapse)

FAIL = []


def check(name, cond, detail=''):
    print(('PASS' if cond else 'FAIL'), name, detail)
    if not cond:
        FAIL.append(name)


def draw_tpl(rng, n, tau, xmin, xmax):
    ks = np.arange(xmin, xmax + 1, dtype=np.float64)
    pmf = ks ** (-tau); pmf /= pmf.sum()
    cdf = np.cumsum(pmf)
    return ks[np.searchsorted(cdf, rng.random(n))].astype(np.int64)


def main():
    rng = np.random.default_rng(7)
    # 1. Doubly truncated power law, Marshall's own model parameters.
    x = draw_tpl(rng, 100000, 1.5, 10, 75)
    r = plparams(x, seed=11)
    check('tpl tau~1.5', abs(r['alpha'] - 1.5) < 0.08,
          f"alpha={r['alpha']:.3f} xmin={r['xmin']} xmax={r['xmax']} p={r['p']:.2f}")
    check('tpl accepted', bool(r['accepted']), f"p={r['p']:.2f}")
    check('tpl range near truth', r['xmin'] <= 12 and r['xmax'] >= 65,
          f"xmin={r['xmin']} xmax={r['xmax']}")
    # 2. Pure power law (N=100000: the [4, xmax] cut range is wide enough
    # that the MLE standard error is ~0.03; at N=10000 the range is
    # [4, ~11] and the SE is ~0.11, so a single draw can miss by 0.2).
    x = draw_tpl(rng, 100000, 2.5, 1, 100000)
    r = plparams(x, seed=12)
    check('pure-pl tau~2.5', abs(r['alpha'] - 2.5) < 0.12, f"alpha={r['alpha']:.3f} p={r['p']:.2f}")
    check('pure-pl accepted', bool(r['accepted']), f"p={r['p']:.2f}")
    # 3. Exponential: full range must be rejected.
    x = rng.geometric(p=1 - np.exp(-0.125), size=100000).astype(np.int64)
    from ncc import apply_cuts, pvcalc
    xf, xmin0, xmax0 = apply_cuts(x)
    a = lattice_mle(xf, xmin0, xmax0)
    p, ks, _, _ = pvcalc(xf, a, xmin0, xmax0, seed=13)
    check('exp full-range rejected', p < 0.2, f"p={p:.3f} alpha={a:.3f}")
    # 4. Branching model, critical (mean-field: tau=1.5, alpha=2, 1/svz=2).
    n_av = 10000
    sizes, durs, profs = [], [], []
    for _ in range(n_av):
        cur = 1; S = 0; prof = []
        while cur > 0 and len(prof) < 500:
            prof.append(cur); S += cur
            cur = int(rng.poisson(cur * 1.0))
        sizes.append(S); durs.append(len(prof)); profs.append(np.array(prof, dtype=float))
    S = np.array(sizes); T = np.array(durs)
    fs = plparams(S, seed=14)
    check('branch tau~1.5', abs(fs['alpha'] - 1.5) < 0.15,
          f"tau={fs['alpha']:.3f} xmin={fs['xmin']} xmax={fs['xmax']} p={fs['p']:.2f}")
    fd = plparams(T, seed=15)
    check('branch alpha~2.0', abs(fd['alpha'] - 2.0) < 0.25,
          f"alpha={fd['alpha']:.3f} xmin={fd['xmin']} xmax={fd['xmax']} p={fd['p']:.2f}")
    slope, se, npts, _, _ = sizegivdurwls(S, T, fd['xmin'], fd['xmax'])
    check('branch <S>(T) slope~2.0', abs(slope - 2.0) < 0.3, f"slope={slope:.3f} se={se:.3f}")
    avg = avgshapes(profs, T)
    g, err, curv, *_ = avshapecollapse(avg)
    check('branch collapse 1/svz~2.0', abs(g - 2.0) < 0.35, f"g={g:.3f} err={err:.4f}")
    pred = (fd['alpha'] - 1) / (fs['alpha'] - 1) if np.isfinite(fs['alpha']) and np.isfinite(fd['alpha']) else np.nan
    check('branch exponent relation', abs(pred - slope) / slope < 0.20,
          f"pred={pred:.3f} slope={slope:.3f}")
    # 5. lattice MLE on a fixed range.
    x = draw_tpl(rng, 20000, 2.0, 5, 200)
    a = lattice_mle(x, 5, 200)
    check('lattice_mle tau~2.0', abs(a - 2.0) < 0.06, f"a={a:.3f}")
    print()
    if FAIL:
        print('FAILURES:', FAIL)
        sys.exit(1)
    print('ALL NCC TESTS PASSED')


if __name__ == '__main__':
    main()
