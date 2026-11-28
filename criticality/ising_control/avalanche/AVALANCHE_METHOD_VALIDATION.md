# Ising avalanche method validation: lattice32 and score-152

Date: 2026-11-28. Networks run at their susceptibility-peak critical
temperature Tc (a temperature is critical when small changes in it change
the system from ordered to disordered): lattice32 Tc = 580.673823,
score-152 Tc = 124.34511. Seed 20261128. Cascades per network: 1000.
Decorrelation sweeps between cascades: 200.

## 1. Verdict: NO-GO for the full 17-network battery

Method A as specified is not valid to run on all 17 networks. Do not
launch the full battery with Method A or Method B as avalanche probes
of criticality. This verdict rests on two separate findings, and either
one alone is enough to stop the launch.

1. Method A as specified (accept a T=0 flip when it does not raise the
   energy) is degenerate on score-152: 935 of 1000 relaxations never
   froze within the 10000-sweep cap, so their sizes and durations are
   cap artifacts, not measurements.
2. Method A with the strict rule (accept a T=0 flip only when it
   strictly lowers the energy) freezes on both networks, but it does
   not produce scale-free avalanches on either network: sizes sit in a
   narrow bump at about half the system size, durations span only
   4 to 10 sweeps, both power-law fits are rejected with p = 0.0, and
   the shape collapse fails by eye on both networks.

Method B is not degenerate by the letter of the 90 percent rule, but it
fails the power-law leg and the scaling-relation leg on both networks.
Method C runs cleanly and reproduces across independent runs, but its
exponent does not match the Fisher value on the lattice (Section 5).
Section 7 states what can still go forward.

## 2. Methods

### 2.1 Model and common settings

An Ising model is a set of binary spins, each +1 or -1, on a graph.
The energy is H = -sum over connected pairs of C_ij s_i s_j, where C is
the coupling between spins i and j. The control run normalizes C by its
mean weight over all node pairs, zeros included, and Tc is measured on
that normalized scale. This driver reuses the control CSR files and the
same Tc values, so the model matches the control run exactly.

Two facts about the couplings matter for everything below. Both CSR
files hold a single nonzero value: lattice32 uses 255.75 on every edge,
score-152 uses 11.476 on every edge. Both networks are therefore
unweighted graphs (a binary adjacency scaled by one constant), not
weighted connectomes. A spin whose neighbours are split evenly between
+1 and -1 then has local field exactly zero, so flipping it costs
exactly zero energy. Such zero-field spins are common on both networks.

A sweep is one pass of single-spin flip attempts. Two sweep types are
used, and the report keeps them apart. A finite-temperature sweep is N
random attempts, each picking a spin at random, exactly as in the
reference engine metropolis_core.c. A T=0 sweep is a random-order
permutation sweep: each spin is attempted exactly once per sweep, in a
freshly shuffled order. A T=0 sweep with zero flips therefore proves no
spin can flip (the system is frozen), which a random-attempt sweep
cannot prove. Burn-in flips follow the control rule: 500000 for N up
to 250, 5000000 for N above 250. Equilibration, decorrelation, and the
baseline all use Metropolis updates at T = Tc.

### 2.2 Method A: T=0 relaxation cascade (primary)

Start from an equilibrium configuration at Tc. Force-flip one random
spin and count it as flip 1. Then run T=0 dynamics sweep by sweep: a
flip is accepted when it does not increase H, that is when
DeltaE0 = -2 s_i (C s)_i <= 0, where (C s)_i is the local field at spin
i. The run stops at the first sweep with zero flips (frozen). That
confirming zero-flip sweep is not counted. Size is the total number of
flip events, counting repeat flips of the same spin, including the
forced flip. Distinct spins is the count of spins that flipped at least
once, including the forced spin. Duration is the number of sweeps with
at least one flip, plus 1 for the forced-flip sweep, so duration equals
the length of the shape array. Shape is flips per sweep, with
shape[0] = 1 (the forced flip). The cap is 10000 sweeps; capped = 1
when the cap is hit without freezing.

Strict variant (diagnostic only, labelled --t0-strict): accept a flip
only when DeltaE0 < 0, that is only on a strict energy decrease. This
is the standard zero-temperature dynamics. Every accepted flip then
strictly lowers H, so freezing is guaranteed. The variant exists
because the as-specified rule turned out to be degenerate (Section 4.1).
It is reported next to the as-specified result, not in place of it.

### 2.3 Method B: finite-temperature excess cascade (diagnostic only)

First measure the baseline: 200 equilibrium sweeps at Tc, record flips
per sweep, and take b as the mean and sigma_b as the standard
deviation. Lattice32 gives b = 201.46, sigma_b = 29.15 flips per sweep
(19.7 percent of the 1024 attempts). Score-152 gives b = 63.53,
sigma_b = 10.32 (41.8 percent of the 152 attempts). For each cascade,
force-flip one random spin, then run Metropolis dynamics at Tc sweep
by sweep and record flips per sweep f_t. The cascade ends at the first
sweep with f_t <= b, and that terminating sweep counts in the duration
and the shape. Size is the excess sum of (f_t - b) over the cascade,
which can be fractional or negative; raw size is the plain sum of f_t
(thermal flips only, the forced trigger flip excluded). Duration is
the number of sweeps in the cascade. Shape is (f_t - b) per sweep.
The cap is 10000 sweeps. A single forced flip is a tiny perturbation
against thermal flipping at Tc, so this method was expected to be
degenerate, and the report tests that expectation in Section 4.3.

### 2.4 Method C: geometric clusters (cross-check)

Take 200 equilibrium snapshots at Tc, spaced by 200 decorrelation
sweeps. In each snapshot, find the connected components of + spins and
of - spins separately, using the graph adjacency. Every cluster size is
one row, including isolated spins of size 1. A cluster here is a
geometric cluster (a connected set of equal spins), not a
Coniglio-Klein cluster (a geometric cluster with a random fraction of
its bonds removed, which is the object that encodes thermal
correlations). The distinction matters in Section 5.

### 2.5 Terms used in the fits

1. Tau is the exponent of the size distribution: the fraction of
   avalanches with size above S falls as S raised to -(tau - 1).
2. Alpha is the same exponent for the duration distribution.
3. Gamma_reg is the slope of log mean size against log duration
   (counts-weighted regression, durations of at least 3 with at
   least 10 avalanches).
4. Gamma_collapse is the exponent that best aligns the mean avalanche
   shapes of different durations when each shape is rescaled in
   height by T raised to (1 - gamma).
5. Gamma_implied is (alpha - 1) / (tau - 1). For a true critical
   avalanche process, gamma_reg, gamma_collapse, and gamma_implied
   agree. The relation residual is |gamma_reg - gamma_implied| /
   gamma_reg, and the pass bar is under 10 percent.
6. The power-law test is the Clauset full-refit bootstrap: each
   synthetic sample re-searches xmin and refits tau, and p is the
   fraction of synthetic samples with a Kolmogorov-Smirnov distance
   (KS, the largest gap between the data and fitted cumulative
   curves) at least as large as the real data. A fit is accepted
   when p >= 0.2.
7. The Marshall collapse (NCC) rescales each mean shape by
   T raised to (g - 1), where g = 1 / (sigma nu z) is the collapse
   exponent, and reports the g that minimizes the spread across
   durations, plus an error. The visual verdict comes from looking
   at the rescaled curves, not from the error number alone.
8. The branching parameter sigma (Beggs & Plenz 2003) is not
   estimated here. It describes a driven branching process, and
   these are equilibrium Ising cascades, so a branching ratio has
   no meaning for Methods A to C.

## 3. Run settings and reproducibility checks

1. Driver: ising_avalanche.c, compiled with gcc -O3. Runner:
   run_avalanche.py. Both live in ising_control/avalanche/.
2. Seed 20261128, 1000 cascades per network, 200 decorrelation
   sweeps, 200 baseline sweeps, 200 cluster snapshots.
3. Burn-in: lattice32 5000000 flips, score-152 500000 flips.
4. Drift check: mean |M| (absolute magnetization) at cascade starts,
   first half of the run against second half. Lattice32 as specified:
   A 0.582 then 0.602, B 0.452 then 0.465. Score-152 as specified:
   A 0.575 then 0.579, B 0.571 then 0.567. Strict runs agree within
   0.02. No drift is visible, so 200 decorrelation sweeps show no sign
   of failure by this check (established by the numbers above).
5. Independent recomputation: verify_numbers.py recomputes every
   headline number straight from the CSVs. All values in this report
   match that recomputation. The runner also asserts, for every
   cascade, that the shape sums to the recorded size and that the
   shape length equals the recorded duration; all four runs pass.
6. Repeatability: Method C tau from two independent runs (different
   random streams) is 1.757 then 1.761 on lattice32, and 1.595 then
   1.609 on score-152. Method B one-sweep fractions are 0.289 then
   0.315 on lattice32, and 0.527 then 0.510 on score-152. The numbers
   are stable, so the failures below are properties of the methods,
   not noise.

## 4. Results

A dagger (+) marks a fit value that sits on the optimizer grid edge
and is not a measurement. The most common case is tau = 1.05003368,
which appears to 16 digits on unrelated data sets: it is the fitter's
boundary value when the distribution is not a power law at all, with
xmin pinned at the edge of its 1 to 40 search grid and KS large. Any
gamma_implied built from such a tau is also not a measurement. The
report quotes those numbers only because the task asks for them, and
flags them wherever they appear.

### 4.1 Method A as specified (DeltaE0 <= 0)

| Quantity | lattice32 | score-152 |
|---|---:|---:|
| Capped cascades | 0 of 1000 (0 percent) | 935 of 1000 (93.5 percent) |
| Mean size [95 percent CI] | 3568.6 [3454.5, 3701.5] | 27360.4 [26387.9, 28312.3] |
| Size range (min to max) | 1803 to 37934 | 104 to 82525 |
| Mean duration | 73.30 | 9351.57 |
| Duration range | 13 to 600 | 5 to 10001 |
| Mean distinct spins | 918.1 of 1024 | 100.1 of 152 |
| Fraction with size 1 | 0 | 0 |
| Tau (xmin, xmax, KS, p) | 1.05+ (40, 37934, 0.605, 0.0) | 1.05+ (40, 82525, 0.697, 0.0) |
| Alpha (xmin, xmax, KS, p) | 2.515 (40, 600, 0.173, 0.0) | 1.05+ (5, 10001, 0.935, 0.0) |
| Gamma_reg (SE, points) | 0.565 (0.021, 37, T 37 to 80) | not estimable |
| Gamma_collapse (error, SE) | 0.5+ (0.0132, 0.0) | not estimable |
| Gamma_implied | 30.28+ | 1.0+ |
| Relation residual | 5261 percent+ | not defined |
| NCC g (error, durations) | 1.0+ (0.000099, 7) | not estimable (1 duration) |
| Visual collapse verdict | overlap without scaling | no collapse possible |

Score-152 is degenerate, and the split is clean. The 65 cascades
that froze have sizes 104 to 210 (mean 150.7) and durations 5 to 19,
like the strict-rule avalanches in Section 4.2. The 935 capped ones
have sizes 10100 to 82525 (mean 29251.9) and duration 10001, which is
the cap. Their size is just the cap times a steady flip rate of about
3 flips per sweep. No fit on such data means anything, and the report
does not quote the score-152 as-specified fits as results.

The mechanism is identified, not guessed (established by the data
pattern plus the coupling fact in Section 2.1). Both networks have
uniform couplings, so zero-field spins are common. Under the <= 0
rule a zero-field spin flips for free, and a small set of such spins
can flip back and forth forever without ever lowering the energy.
Once a relaxation falls into that set, the flip rate settles at a
steady few flips per sweep and the run never freezes. On score-152
that happens in 93.5 percent of cascades. On lattice32 it happens
rarely enough that all 1000 froze, but it still distorts every
cascade: the mean size is 3568.6 against 495.3 under the strict rule,
the mean duration is 73.30 against 5.07, and one cascade wandered
for 600 sweeps to size 37934. The as-specified rule is therefore
degenerate on score-152 and biased on lattice32.

The lattice32 power laws both fail: tau is a boundary artifact with
p = 0.0, and alpha = 2.515 has xmin pinned at the grid edge 40 with
p = 0.0. The size distribution (lattice32_methodA.png) is a narrow
bump around 2000 to 5000 with a sharp cutoff and a sparse tail, not a
straight line on log-log axes. The shape collapse looks like overlap
at first glance, but the NCC exponent sits at the grid edge g = 1.0,
which means no rescaling at all. The profiles overlap only because
they all share the same shape: a huge first sweep (about 650 flips,
over half the lattice at once) followed by a long flat tail of
zero-field wandering. True avalanche scaling needs the profile height
to grow with duration and to need the rescaling; here the height does
not grow with duration, so the overlap is evidence against scaling,
not for it. Verdict, lattice32 as specified: power-law leg NO,
relation leg NO, collapse leg NO (overlap without scaling).

### 4.2 Method A, strict variant (DeltaE0 < 0)

| Quantity | lattice32 | score-152 |
|---|---:|---:|
| Capped cascades | 0 of 1000 | 0 of 1000 |
| Mean size [95 percent CI] | 495.3 [494.2, 496.5] | 97.7 [97.2, 98.3] |
| Size range (min to max) | 442 to 553 | 65 to 129 |
| Size std | 17.5 | 9.8 |
| Mean duration | 5.07 | 5.24 |
| Duration range | 3 to 10 | 3 to 10 |
| Duration counts | T=4: 304, 5: 425, 6: 184, 7: 65 | T=4: 219, 5: 432, 6: 241, 7: 72 |
| Mean distinct spins | 472.4 of 1024 | 82.1 of 152 |
| Fraction with size 1 | 0 | 0 |
| Tau (xmin, xmax, KS, p) | 1.05+ (40, 553, 0.924, 0.0) | 1.05+ (32, 129, 0.634, 0.0) |
| Alpha (xmin, xmax, KS, p) | 1.05+ (2, 10, 0.441, 0.0) | 1.05+ (2, 10, 0.435, 0.0) |
| Gamma_reg (SE, points) | 0.035 (0.006, 5, T 4 to 8) | 0.202 (0.025, 5, T 4 to 8) |
| Gamma_collapse (error, SE) | 0.5+ (0.115, 0.012) | 0.5+ (0.069, 0.0) |
| Gamma_implied | 1.0+ | 1.0+ |
| Relation residual | 2748 percent+ | 395 percent+ |
| NCC g (error, durations) | 1.462 (0.0245, 4) | 1.0+ (0.0210, 4) |
| Visual collapse verdict | no collapse | no collapse |

The strict rule fixes the freezing: 0 capped on both networks. But
it does not produce scale-free avalanches. Sizes sit in a narrow bump
spanning a factor of 1.25 on lattice32 (442 to 553) and a factor of
2.0 on score-152 (65 to 129). The 95 percent CI on the lattice32
mean size is 494.2 to 496.5, a width of 2.3 on a mean of 495.3.
Durations take only 7 distinct values, concentrated at 4 to 6. Both
power-law fits are boundary artifacts with p = 0.0 on both networks.
Gamma_reg is 0.035 on lattice32 and 0.202 on score-152: size barely
grows with duration, over 5 points only. Gamma_collapse sits at the
grid edge 0.5 on both networks, with the error at gamma - 0.2 equal
to the minimum error, which is the signature of a minimum outside
the grid, not an interior minimum. The NCC numbers look small
(errors 0.021 to 0.025), but the plots show the rescaled profiles
fanning out: peaks at different t/T (0.15 to 0.33) with different
heights. With only 4 durations of 4 to 7 points each, the test has
almost no resolving power, and what it shows is separation, not
overlap. Verdict, both networks, strict rule: power-law leg NO,
relation leg NO, collapse leg NO.

The physical reason is simple (judgment from the numbers, not a
separate measurement). A T=0 quench from a Tc configuration
reorganizes about half the spins every time, because a Tc
configuration is far from any state in which no single flip lowers
the energy. Every cascade flips about half the system, so there is
no separation of scales and no small avalanches to form a power law.
Method A measures a global quench, not a cascade.

### 4.3 Method B (finite-temperature excess)

| Quantity | lattice32 | score-152 |
|---|---:|---:|
| Fraction ending in 1 sweep | 0.289 | 0.527 |
| Degenerate (> 90 percent)? | No | No |
| Excess size mean | 948.8 | 8.44 |
| Excess size range | -83.5 to 17139.6 | -31.5 to 441.3 |
| Raw size mean (max) | 5144.4 (78182) | 168.2 (2610) |
| Max duration | 303 | 35 |
| Tau on raw sizes (xmin, xmax, KS, p) | 1.05+ (40, 78182, 0.185, 0.0) | 1.806 (37, 2610, 0.155, 0.0) |
| Alpha (xmin, xmax, KS, p) | 1.812 (21, 303, 0.056, 0.0) | 3.290 (6, 35, 0.029, 0.866) |
| Gamma_reg (SE, points) | 1.074 (0.005, 17, T 3 to 24) | 1.085 (0.006, 7, T 3 to 9) |
| Gamma_collapse (error, SE) | 1.52 (0.055, 0.042) | 1.60 (0.038, 0.072) |
| Gamma_implied | 16.24+ | 2.84 |
| Relation residual | about 1410 percent+ | 162 percent |
| NCC g (error, durations) | 1.533 (0.0044, 6) | 1.562 (0.0015, 3) |
| Visual collapse verdict | rough overlap | rough overlap, 3 durations only |

Method B is not degenerate by the stated 90 percent rule: 28.9
percent of lattice32 cascades and 52.7 percent of score-152 cascades
end after 1 sweep. But the verdict is still negative. The tau fit on
raw sizes is rejected on both networks (p = 0.0; lattice32 tau is a
boundary artifact). The alpha fit is rejected on lattice32 (p = 0.0)
and accepted on score-152 (p = 0.866), but that acceptance covers
only the tail: 99 of 1000 cascades with duration at least 6. The
relation residual is 162 percent on score-152 and about 1410
percent on lattice32, far above the 10 percent bar. Gamma_reg
(1.07 to 1.09) and gamma_collapse (1.52 to 1.60) disagree by about
0.5 on both networks, which is itself evidence against scaling: the
two estimates should agree for a real scaling process.

The collapse figures show rough overlap, but the shape is forced by
the construction. The excess profile is a plateau that drops below
zero at the last sweep, because the cascade ends by definition at
the first sweep at or below baseline. Every profile therefore has
the same plateau-plus-terminal-dip shape, and the small NCC errors
(0.0044 and 0.0015) measure that shared construction, not avalanche
scaling. Verdict, both networks: power-law leg NO, relation leg NO,
collapse leg NO (rough overlap of a constructed shape).

What Method B measures is excursions of the thermal flip rate above
its own mean. At Tc the flip rate has long autocorrelations, so an
excursion can last 303 sweeps on lattice32 and accumulate 78182 raw
flips. That is baseline noise with memory, not an avalanche.

### 4.4 Method C (geometric clusters)

| Quantity | lattice32 | score-152 |
|---|---:|---:|
| Clusters (200 snapshots) | 6931 | 2516 |
| Mean cluster size | 29.5 | 12.1 |
| Max cluster size | 958 of 1024 | 134 of 152 |
| Fraction of size 1 | 0.556 | 0.454 |
| Tau (SE, xmin, xmax, KS, p) | 1.757 (0.012, 1, 958, 0.047, 0.0) | 1.595 (0.023, 1, 134, 0.071, 0.0) |
| Fisher 187/91 = 2.055: difference | -0.298 (24 SE) | -0.460 (20 SE) |
| Geometric value 379/187 = 2.027: difference | -0.270 | -0.432 |
| Minority-sign clusters only: tau (SE, p) | 1.875 (0.015, 0.008) | 2.782 (0.156, 0.002) |
| Giant cluster per snapshot (mean, min, max) | 825, 470, 958 | 119.5, 86, 134 |
| Snapshots with a giant cluster | 99 percent | 100 percent |

Lattice32 does not match the Fisher value. The headline fit is
tau = 1.757 +- 0.012 with p = 0.0, so a single power law is rejected,
and it sits 0.298 below 187/91, about 24 standard errors. The plot
(lattice32_methodC.png) shows why: small clusters follow a slope
near the Fisher line up to size about 30, then the curve flattens
into a shoulder (the giant-cluster regime) and ends in a cliff at
system size. A single power law cannot fit a distribution with a
giant-cluster shoulder. Restricting to minority-sign clusters gives
1.875 +- 0.015 with p = 0.008, still rejected and still below the
Fisher value; excluding clusters of at least 512 gives 1.892 +- 0.014
with p = 0.0. The giant cluster holds a mean of 825 of 1024 spins
and appears in 99 percent of snapshots, because a 32 by 32 system at
its finite-size Tc is magnetized in nearly every snapshot.

Two corrections to the expected value belong in the record. First,
187/91 = 2.055 is the Fisher exponent for ordinary percolation.
For geometric clusters of the 2D Ising model at Tc, the established
value is tau = 379/187 = 2.027, from the fractal dimension
187/96 by tau = 1 + 2 / (187/96) (conformal-invariance prediction,
supported by numerics; see arXiv:1910.12584 and the cluster-size
heterogeneity literature). The difference between 2.055 and 2.027 is
small, and the measured values miss both by many standard errors, so
the correction does not change the verdict. Second, the literature
also warns that finite-size effects are strong for geometric
clusters, and that the thermal and percolative transitions separate
on finite lattices. A 32 by 32 lattice is small for this test.

Score-152 gives tau = 1.595 +- 0.023 with p = 0.0, 0.460 below
187/91. That is expected: score-152 is a dense brain graph with
mean degree 13.2, not a 2D lattice, so the 2D Fisher value has no
claim on it. Its minority-only fit is 2.782 +- 0.156 with p = 0.002,
above the Fisher value, which shows the subset fit is unstable and
does not rescue the comparison. Verdict, Method C: the measurement
works and reproduces, but the Fisher match fails on lattice32 and
does not apply to score-152.

## 5. Scorecard: three legs per network per method

Leg 1 is clean power-law exponents (tau and alpha both accepted at
p >= 0.2). Leg 2 is the scaling relation under 10 percent. Leg 3 is
a clean shape collapse by eye. A method passes only when all three
legs pass.

| Network, method | Leg 1 | Leg 2 | Leg 3 | Pass? |
|---|---|---|---|---|
| lattice32, A as specified | NO (p = 0.0, 0.0) | NO (5261 percent+) | NO (overlap without scaling) | NO |
| score-152, A as specified | NO (degenerate, p = 0.0) | NO (not estimable) | NO (not estimable) | NO |
| lattice32, A strict | NO (p = 0.0, 0.0) | NO (2748 percent+) | NO (no collapse) | NO |
| score-152, A strict | NO (p = 0.0, 0.0) | NO (395 percent+) | NO (no collapse) | NO |
| lattice32, B | NO (p = 0.0, 0.0) | NO (about 1410 percent) | NO (rough, constructed shape) | NO |
| score-152, B | NO (tau p = 0.0) | NO (162 percent) | NO (rough, 3 durations) | NO |
| lattice32, C | NO (p = 0.0; tau 1.757 vs 2.055) | not applicable | not applicable | NO |
| score-152, C | NO (p = 0.0; tau 1.595 vs 2.055) | not applicable | not applicable | NO |

No method passes on either network. The only accepted power-law fit
in the whole battery is the score-152 Method B duration tail
(alpha = 3.290, p = 0.866, 99 cascades), and it stands alone: tau
fails on the same data, so it does not save the leg.

## 6. Recommendation

1. Do not launch the full 17-network battery with Method A as
   specified. It is degenerate on score-152 (93.5 percent capped)
   and biased on lattice32. The task's own stop rule applies.
2. Do not launch it with the strict rule either. The strict rule
   freezes, but the avalanches it produces are not scale-free on
   either network, so 15 more networks would return 15 more
   negative results of a kind already established on two
   structurally different networks (a regular lattice and a dense
   brain graph). The failure is in the method, not in the networks.
3. Do not launch Method B as an avalanche probe. It measures
   excursions of the thermal flip rate above its mean, and it fails
   the power-law and relation legs on both networks.
4. Method C may run on all 17 networks as a descriptive cluster
   survey: it is cheap, well defined, and reproducible. But do not
   present it as a criticality validation. Its headline claim
   already fails on the one lattice tested, and the Fisher value
   does not apply to the brain graphs.
5. If the goal stays avalanche criticality, the next step is a new
   design, not a rerun. Two directions are worth a design review,
   and neither is approved by this validation. First, a
   finite-size scaling study of Method C on larger lattices
   (64 by 64, 128 by 128), with Coniglio-Klein clusters beside
   geometric clusters, to test whether tau moves toward 379/187
   = 2.027 as L grows. Second, a driven-avalanche method (slow
   external drive at fixed temperature, the standard setting in
   which avalanches are defined), which is a different experiment
   from the T=0 quench used here. Both need the coordinator's
   go-ahead before any work starts.
6. The driver and runner are ready for reuse unchanged. The strict
   rule is a command-line flag (--t0-strict) with the as-specified
   rule as default, and the runner takes --network and --Tc and
   produces all outputs. If a future design reuses the harness,
   the validation in this report still stands for Methods A and B.

## 7. Files

All files live in ising_control/avalanche/ on Beast, mirrored to
~/workspace/connectome-neurotycho/ising_control/avalanche/ on the VM
with md5s verified identical (see the delivery message for the list).

1. ising_avalanche.c: the C driver (gcc -O3). run_avalanche.py: the
   runner, fits, and figures. verify_numbers.py: independent
   recomputation from the CSVs. b_collapse.py: NCC collapse for
   Method B.
2. Per-network data (as-specified rule): lattice32_cascades.csv,
   lattice32_clusters.csv, lattice32_shapes.txt,
   lattice32_shapes.npz, lattice32_meta.json, lattice32_fits.json.
   Same six files for score-152.
3. Per-network data (strict rule, same layout, -strict-t0 suffix):
   lattice32-strict-t0_* and score-152-strict-t0_*.
4. Figures: <network>_methodA.png and <network>_methodC.png for
   both networks and both T=0 rules, plus
   <network>_methodB_collapse.png for both networks.
5. AVALANCHE_METHOD_VALIDATION.md (this report) and
   VALIDATION_SUMMARY.md (one-page summary).

## 8. Appendix: fit artefacts to watch for

1. Tau = 1.05003368 is never a measurement in this report. It is
   the fitter's boundary value, returned identically on unrelated
   data sets whenever the distribution is not a power law. Check
   xmin (pinned at 40, the grid edge) and KS (0.6 to 0.9) before
   quoting any tau near 1.05.
2. Gamma_collapse = 0.5 and NCC g = 1.0 are grid lower edges, not
   interior minima. When the error at gamma - 0.2 equals the minimum
   error, or the bootstrap standard error is 0.0, the minimum sits
   outside the grid and the exponent is not identified.
3. A small NCC error does not by itself mean a collapse. The
   lattice32 as-specified A collapse has error 0.000099 with g = 1.0,
   yet the profiles overlap only because they share one fixed shape.
   Always look at the plot.
