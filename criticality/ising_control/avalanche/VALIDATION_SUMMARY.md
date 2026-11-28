# Avalanche validation: one-page summary

Date: 2026-11-28. Seed 20261128. 1000 cascades per network at Tc.
Lattice32 Tc = 580.673823 (N = 1024). Score-152 Tc = 124.34511 (N = 152).

## Verdict: NO-GO for the full 17-network battery

Do not launch the battery with Method A or Method B as avalanche
probes of criticality. No method passes all three legs (clean
power laws, scaling relation under 10 percent, clean shape collapse)
on either network.

## Headline numbers

1. Method A as specified (T=0 flip when it does not raise the
   energy): score-152 is degenerate, 935 of 1000 relaxations never
   froze in 10000 sweeps, so their sizes (mean 27360) and durations
   (mean 9352) are cap artifacts. Lattice32 froze (0 capped) but
   its sizes (mean 3569, max 37934) and durations (mean 73.3, max
   600) are inflated by zero-field spins flipping for free. Cause:
   both couplings are uniform, so a spin with evenly split neighbours
   has exactly zero local field and can flip forever.
2. Method A strict (T=0 flip only on strict energy decrease):
   freezes on both networks (0 capped), but sizes sit in a narrow
   bump at about half the system (lattice32 mean 495.3, range 442
   to 553; score-152 mean 97.7, range 65 to 129), durations span
   only 3 to 10 sweeps, both power laws are rejected (p = 0.0),
   the relation residual is 2748 percent (lattice32) and 395
   percent (score-152), and the shapes do not collapse by eye.
   A T=0 quench from Tc reorganizes half the system every time,
   so there are no small avalanches to form a power law.
3. Method B (finite-temperature excess over baseline): not
   degenerate by the 90 percent rule (28.9 percent end in 1 sweep
   on lattice32, 52.7 percent on score-152), but tau is rejected
   on both networks (p = 0.0), the relation residual is about 1410
   percent (lattice32) and 162 percent (score-152), and the
   collapse is rough with a shape forced by its own definition.
   It measures excursions of the thermal flip rate, not avalanches.
4. Method C (geometric clusters, 200 snapshots): lattice32 tau =
   1.757 +- 0.012 (p = 0.0), 0.298 below Fisher 187/91 = 2.055;
   score-152 tau = 1.595 +- 0.023 (p = 0.0). Note the correct
   geometric-cluster value for the 2D Ising model is 379/187 =
   2.027, not 187/91 (the percolation value); the measured values
   miss both. A giant cluster fills most of the system in 99 to
   100 percent of snapshots, which breaks the single power law.

## What can go forward

1. Method C may run on all 17 networks as a descriptive cluster
   survey (cheap, well defined, reproducible), but not as a
   criticality validation.
2. A follow-up worth a design review: finite-size scaling of
   Method C on larger lattices (64 by 64, 128 by 128), with
   Coniglio-Klein clusters beside geometric clusters, to test
   whether tau moves toward 2.027 as L grows.
3. A driven-avalanche method (slow external drive, the standard
   avalanche setting) would be a new design, not a rerun, and
   needs coordinator approval first.

## Files

ising_control/avalanche/ on Beast, mirrored to
~/workspace/connectome-neurotycho/ising_control/avalanche/ on the VM:
ising_avalanche.c, run_avalanche.py, verify_numbers.py,
b_collapse.py, AVALANCHE_METHOD_VALIDATION.md, this summary,
per-network cascades/clusters/shapes/meta/fits files for both T=0
rules, and methodA/methodC/methodB-collapse figures. All headline
numbers were recomputed from the CSVs by verify_numbers.py.
