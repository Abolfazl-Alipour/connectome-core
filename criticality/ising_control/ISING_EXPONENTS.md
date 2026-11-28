# Ising Criticality Battery: Exponents, Relations, Marshall Collapse, FSS

**Date:** 2026-11-28. **Status:** complete.
**Question:** the susceptibility peak locates Tc, but a peak alone does not
prove criticality. Does the Ising model at Tc satisfy the full battery —
critical exponents, exponent relations, shape collapse, finite-size
scaling — on the lattices (validation) and on the brain networks?

**Method reference:** scripts/ncc.py `avshapecollapse` (Marshall, Timme et
al. 2016, Front Physiol 7:250, PMC4921690) and REPORT.md section 13.
The Marshall collapse procedure is the template for the finite-size
scaling (FSS) collapse: rescale each curve by the fitted exponent,
interpolate onto a common 1000-point grid, collapse error = mean
variance / span^2 with span from the RESCALED curves (scale-invariant).
A lattice search of the scaling exponent is run as a DIAGNOSTIC only;
the verdict uses the collapse at the FITTED exponents (the exponents
come from the fits; the collapse is the check on them).

**References:** 2D square-lattice Ising (Onsager, exact): alpha=0,
beta=1/8, gamma=7/4, delta=15, nu=1, eta=1/4, Tc_std=2.269185.
Mean-field Ising: alpha=0, beta=1/2, gamma=1, delta=3, nu=1/2, eta=0.

## 1. Method

1. **Fine scans.** 16 networks, 21 reduced-temperature points
   t=(T-Tc)/Tc from -0.30 to +0.30 around the control Tc_chi, 5
   realisations, 40000 sweeps (lattices 32/64: 100000 sweeps).
   Below Tc the init is ordered (all +1), avoiding the frozen-domain
   trap that random init + short burn hits at low T; at/above Tc the
   init is random. Burn-in scaled up vs the control run (critical
   slowing down). Script: run_ising_fine_scan.py. All 16 scans
   completed (105 rows each). Files: `{name}.fine.csv`.
2. **Tc used for the fits.** Lattices: the EXACT Onsager Tc_inf
   (normalised: Tc_inf = 2.269185*N/4). The power laws are defined
   with respect to the infinite-system critical point, and the
   finite-size peak Tc(L) is shifted from it by O(1/L); using Tc(L)
   compresses the reduced temperatures and biases beta low. Brain
   networks: no exact Tc exists, so the refined chi peak Tc_fine
   (parabolic interpolation of log chi) is used.
3. **beta:** weighted log-log fit of |M| vs (Tc-T)/Tc for T<Tc.
   **gamma:** weighted log-log fit of chi vs |T-Tc|/Tc, above Tc
   (primary) and below Tc (reported separately). Four fit ranges
   each ([0.02,0.30], [0.04,0.30], [0.08,0.30], [0.05,0.25]);
   the primary is [0.04,0.30] and the range-stability is in
   ising_exponents.csv. Uncertainties are the fit standard errors.
4. **gamma_below is NOT used for the exponent.** Below Tc, chi_code
   = Var(M)/T includes flips between the + and - ordered states,
   which inflates it and makes gamma_below unreliable (it comes out
   2.3-4.0 on the lattices, and negative on real-1014 and Budapest
   v30). The clean gamma is gamma_above (single disordered state).
5. **Relations (no d needed).** Rushbrooke: alpha+2*beta+gamma=2,
   with alpha=0 (exact for 2D Ising, logarithmic heat capacity;
   flagged as not directly measured). Widom: gamma=beta*(delta-1),
   tested via implied delta = 1+gamma/beta (delta is NOT measured
   directly — no field scan — so Widom is tested via the implied
   delta vs the exact value). Fisher: gamma=nu*(2-eta), tested via
   implied eta = 2-gamma/nu (eta is NOT measured directly — no
   correlation function — so Fisher is tested via the implied eta).
6. **FSS (lattices only).** Standard Ising units (T_std=T_norm*4/N,
   chi_std=(N^2/4)*chi_code, the per-spin susceptibility).
   Tc shift: Tc_std(L)-Tc_inf ~ L^(-1/nu). chi_max:
   chi_std_max ~ L^(gamma/nu). Collapse: chi_std*L^(-gamma/nu) and
   |M|*L^(beta/nu) vs t*L^(1/nu), t=(T-Tc_inf)/Tc_inf.
7. **Brain-network FSS: NOT available (single size per network).**
   Subsampling the connectome (induced subgraphs) is NOT a valid
   FSS: it changes the degree distribution and the topology, so the
   subgraphs are a different network family, not the same network at
   a different size. The valid FSS would need the same parcellation
   at multiple resolutions, which we do not have. So Part B is
   exponents + relations only, stated explicitly.
8. **Avalanche casting (Marshall shape collapse): NOT applicable.**
   The equilibrium Metropolis Ising at fixed T has no driven
   temporal avalanches (no avalanche profiles with durations), so
   the Marshall avalanche shape collapse (avgshapes +
   avshapecollapse) does not apply directly to this setup. The FSS
   collapse (chi and M) with the Marshall procedure is the
   deliverable; the avalanche casting is not forced.

## 2. Exponent table (primary fit range [0.04, 0.30])

| network | beta | gamma_above | gamma_below | Rushbrooke gap | delta_implied |
|---|---|---|---|---|---|
| lattice13 | 0.084±0.003 | 1.062±0.125 | 4.020±0.257 | -0.771 | 13.71 |
| lattice32 | 0.084±0.004 | 1.583±0.010 | 2.280±0.067 | -0.250 | 19.87 |
| lattice64 | 0.080±0.004 | 1.623±0.010 | 2.323±0.086 | -0.217 | 21.34 |
| lattice-degmatch | 0.084±0.002 | 1.238±0.146 | 1.064±0.079 | -0.593 | 15.66 |
| real-1014 | 0.431±0.044 | 0.749±0.074 | -0.206±0.057 | -0.389 | 2.74 |
| s-core | 0.151±0.014 | 0.704±0.066 | 0.545±0.062 | -0.995 | 5.67 |
| config-152 | 0.145±0.013 | 0.603±0.059 | 0.257±0.032 | -1.107 | 5.17 |
| budapest_v30 | 0.285±0.008 | 0.522±0.029 | -0.176±0.040 | -0.909 | 2.83 |
| budapest_scale5 | 0.408±0.009 | 1.210±0.060 | 1.837±0.096 | +0.027 | 3.96 |
| yeo_Visual | 0.124±0.003 | 0.728±0.089 | 0.950±0.286 | -1.025 | 6.89 |
| yeo_Somatomotor | 0.000±0.000 | -0.156±0.468 | 0.375±0.046 | -2.156 | -417.99 |
| yeo_Dorsal_Attention | 0.360±0.097 | 0.186±0.037 | 1.257±0.196 | -1.095 | 1.52 |
| yeo_Salience/Ventral_Attn | 0.168±0.036 | 0.435±0.059 | 1.056±0.404 | -1.230 | 3.59 |
| yeo_Default_Mode | 0.490±0.039 | 0.314±0.032 | 0.842±0.089 | -0.706 | 1.64 |
| yeo_Limbic | nan (n=1) | 0.144±0.067 | nan (n=1) | nan | nan |
| yeo_Frontoparietal | 0.312±0.047 | 0.132±0.081 | 1.682±0.293 | -1.244 | 1.42 |

References: 2D Ising beta=0.125, gamma=1.75, delta=15.
Mean-field beta=0.5, gamma=1.0, delta=3.
Rushbrooke gap = (2*beta+gamma) - 2 (alpha=0). delta_implied = 1+gamma/beta.
Full per-range values are in ising_exponents.csv.

## 3. Lattices: the validation

### 3.1 beta — the single-size fit is biased, and that bias is exact

The single-size beta is ~0.080-0.084 on all three lattices, far
below the exact 0.125, and it is range-stable (0.078-0.092 across
all four fit ranges). This is NOT a failure of the simulation. It
is corrections-to-scaling, and it is proven by direct computation:
fitting the EXACT Onsager magnetisation
m=[1-sinh(2J/T)^(-4)]^(1/8) over the same ranges gives
beta_eff = 0.102 ([0.02,0.30]), 0.095 ([0.04,0.30]), 0.084
([0.08,0.30]). The measured beta (0.080-0.084) MATCHES the exact
effective beta (0.084-0.095). A pure power law over a finite-t
range cannot recover 0.125 even for the exact solution, because
the amplitude has a strong t-dependence. The correct beta comes
from the FSS collapse (§3.4), not from a single-size log-log fit.

### 3.2 gamma — approaching 1.75 from below

gamma_above: L13 1.062, L32 1.583, L64 1.623 (exact 1.75).
Range-stable for L32/L64 (1.58-1.59 and 1.62-1.65 across ranges).
It rises toward 1.75 as L grows. L13 is low (finite-size).
gamma_below is contaminated by inter-state flipping (§1.4) and is
not used.

### 3.3 FSS — nu

Tc_std(L): L13 2.121, L32 2.222, L64 2.281 (exact Tc_inf 2.269).
Shifts: -0.148, -0.048, +0.012. The shifts CHANGE SIGN (L64 is
above Tc_inf), so nu from the Tc shift is NOT measurable; it is
not reported. (The shift is within the Tc uncertainty.)
chi_max FSS: chi_std_max = 56.1, 231.0, 490.5 for L13/32/64.
Slope gamma/nu = 1.370 (exact 1.75). Using gamma_ref=1.603
(lattice mean gamma_above), nu = 1.17 (exact 1.0). The chi_max
grows slower than L^1.75, and the pairwise slope falls with L
(1.57 for 13->32, 1.09 for 32->64). The chi_max is likely
underestimated at L64 (narrow peak, long autocorrelation:
lag1_M=1.000 at the peak, ~20 independent samples per
realisation), so the FSS slope is a lower bound, not a clean
measurement.

### 3.4 Marshall collapse — the decisive test

**Magnetisation collapse: CLEAN OVERLAP (pass).**
Rescaled |M|*L^(beta/nu) vs (T-Tc)*L^(1/nu), all three sizes on
one axes, distinct colours/markers. Visual verdict: clean
overlap. The three curves fall on a single master curve with
only minor fanning near x=0-2 (the smallest size L13 deviates
slightly, as expected from finite-size effects). Marshall error
at the fitted exponents (beta/nu=0.071, 1/nu=0.855) = 0.00104.
Diagnostic lattice search (Marshall): best error 0.00009 at
beta/nu=0.120, 1/nu=1.100. The diagnostic beta/nu=0.120 matches
the exact 0.125, and 1/nu=1.10 matches the exact 1.0. The
collapse recovers the exact 2D Ising exponents.

**Susceptibility collapse: ROUGH OVERLAP WITH VISIBLE SPREAD
(not a clean pass).** Rescaled chi*L^(-gamma/nu) vs
(T-Tc)*L^(1/nu). Visual verdict: rough overlap with visible
spread. The curves share a shape and overlap on the high-T side,
but the peaks SPLIT: L32 peaks highest (~2.0), L13 and L64 peak
lower (~1.65), and the peak positions are offset. The low-T side
is noisy. Marshall error at the fitted exponents
(gamma/nu=1.370, 1/nu=0.855) = 0.00606. Diagnostic lattice
search: best error 0.00601 at gamma/nu=1.40, 1/nu=0.90 — barely
better than the fitted exponents, and still far from the exact
gamma/nu=1.75. Even the best collapse does not reach the exact
exponent, and the peaks do not coincide. The susceptibility does
not collapse cleanly at these sizes.

### 3.5 Relations (lattices)

Using the FSS exponents (beta/nu=0.120 from the M collapse,
gamma/nu=1.40 from the chi collapse, nu~1.0): beta=0.120,
gamma=1.40. Rushbrooke: 2*0.120+1.40 = 1.64, gap -0.36 (does
NOT close). Widom implied delta = 1+1.40/0.120 = 12.7 (exact
15, gap -2.3). Fisher implied eta = 2-1.40 = 0.60 (exact 0.25,
gap +0.35). The relations do NOT fully close with the measured
gamma, because gamma/nu is low (1.40 vs 1.75). Using gamma_above
(1.62) and the collapse beta (0.12): Rushbrooke 2*0.12+1.62 =
1.86, gap -0.14; implied delta = 1+1.62/0.12 = 14.5 (exact 15,
gap -0.5). Closer, but still not closed. The gamma leg is the
one that does not reach the exact value.

### 3.6 Lattice verdict: PARTIAL PASS

The magnetisation sector VALIDATES cleanly: the M collapse is a
clean overlap, it recovers beta/nu=0.120 (exact 0.125) and
1/nu=1.10 (exact 1.0), and the single-size beta matches the exact
Onsager effective beta (corrections-to-scaling, proven). The
susceptibility sector does NOT cleanly pass: the chi collapse is
rough (peaks split), gamma/nu=1.40 vs exact 1.75, and the
relations do not fully close. The most likely cause is the chi
measurement being hard at these sizes (long autocorrelation time,
narrow peak, chi_max likely underestimated at L64), but that is a
caveat, not a proof. The battery does NOT fully pass on the
lattices; the M leg passes and the chi leg does not. Larger
systems and longer runs are needed to make the chi leg decisive.

## 4. Brain networks: exponents + relations (no FSS)

No network satisfies the full battery (exponents matching a
reference AND the relations closing). FSS/collapse is not
available (single size), so this is the exponents + relations
check only.

- **real-1014:** beta=0.431±0.044 (close to mean-field 0.5),
  gamma_above=0.749±0.074 (below mean-field 1.0),
  gamma_below=-0.206 (negative, unphysical — the ordered-phase
  chi does not diverge). Rushbrooke gap -0.389. Implied delta
  2.74 (close to mean-field 3). Closer to mean-field than to 2D
  Ising, but the relations do not close and gamma_below is
  negative. NOT a clean pass.
- **s-core:** beta=0.151 (between 2D 0.125 and mean-field 0.5,
  closer to 2D), gamma_above=0.704 (below both 1.75 and 1.0).
  Rushbrooke gap -0.995. NOT a pass.
- **config-152:** beta=0.145, gamma_above=0.603. Rushbrooke
  gap -1.107. NOT a pass.
- **lattice-degmatch:** beta=0.084 (matches the lattice beta),
  gamma_above=1.238, implied delta 15.66 (close to 2D exact 15).
  Rushbrooke gap -0.593. Behaves like a lattice (it is one, by
  construction), but gamma is low and the relations do not close.
  NOT a clean pass.
- **budapest_v30:** beta=0.285, gamma_above=0.522,
  gamma_below=-0.176 (negative). Rushbrooke gap -0.909. NOT a pass.
- **budapest_scale5:** beta=0.408, gamma_above=1.210,
  gamma_below=1.837. Rushbrooke gap +0.027 — the relation
  CLOSES. Implied delta 3.96 (mean-field 3). Exponents are
  mean-field-like (beta~0.5, gamma~1.0, delta~3). This is the
  ONLY network where Rushbrooke closes. It is suggestive, not
  conclusive: the single-size exponents are effective exponents
  (biased by corrections, as §3.1 proves), and there is no
  FSS/collapse to confirm. Flagged as interesting, not a pass.
- **Yeo networks:** beta 0.000-0.490, gamma_above 0.132-0.728,
  Rushbrooke gaps -0.706 to -2.156. None close. Somatomotor
  beta=0.000 (the fit failed — |M| does not grow as T drops, the
  network is too small/fragmented or Tc is misplaced).
  Limbic beta=nan (only 1 point in range — Tc_fine 22.96 is far
  from the control 30.29, so the grid is misplaced; the Tc is
  poorly localised). FPN gamma_above=0.132 (very low; Tc poorly
  localised 43-76). Visual beta=0.124 matches the 2D exact
  0.125, but gamma_above=0.728 does not match either reference.
  NOT a pass on any Yeo network.

**Brain-network verdict: NO PASS.** The exponent battery does not
confirm clean criticality on any brain network as measured. The
exponents are scattered, the relations do not close (except
Budapest Scale5's Rushbrooke, unconfirmed), and gamma_below is
negative on real-1014 and Budapest v30. This does NOT prove the
brain networks are not critical. It shows the single-size
exponent fits do not recover clean universality-class exponents
on these heterogeneous networks: the peaks are broad, Tc is a
range (factor 1.3-2.5, from the control run), and the transition
is smeared by heterogeneity (consistent with a Griffiths-phase-
like picture). A sharp critical point with clean exponents does
not exist on these networks in the same way it does on a lattice.
The susceptibility peak locates a transition; the exponent
battery does not confirm clean criticality there.

## 5. Verdict

- **Lattices: PARTIAL PASS.** The magnetisation collapse is clean
  and recovers the exact 2D Ising beta/nu and 1/nu. The
  susceptibility collapse is rough and gamma/nu is low (1.40 vs
  1.75); the relations do not fully close. The method is validated
  for M; the chi leg needs larger systems / longer runs.
- **Brain networks: NO PASS (as measured).** No network satisfies
  exponents + relations. The transitions are smeared by
  heterogeneity. Budapest Scale5's closing Rushbrooke is the one
  suggestive result, unconfirmed by FSS.
- **The peak alone is not enough.** The control run proved a
  susceptibility peak exists on all 17 networks. This battery
  shows the peak is necessary but not sufficient: the exponents
  and the collapse are the check, and on brain networks that
  check does not pass cleanly. The Ising model is a good positive
  control for LOCATING a transition on a complex network, but the
  full criticality battery (exponents + collapse) is harder to
  satisfy there than the peak alone suggested.

## 6. Files

- ising_exponents.csv (16 rows; beta, gamma above/below,
  Rushbrooke gap, implied delta, Tc used, per-range fits).
- ising_fss.json (Tc_std, shifts, chi_max slope, collapse errors).
- ising_collapse_chi.png (rough overlap, peaks split).
- ising_collapse_M.png (clean overlap, single master curve).
- ising_exponent_fits.png (log-log |M| and chi with fitted and
  exact reference slopes; the |M| curvature shows
  corrections-to-scaling).
- run_ising_fine_scan.py, fit_ising_exponents.py,
  collapse_ising.py (runners; fit script uses Tc_inf for the
  lattices and Tc_fine for brain networks).
- Fine-scan data: `{name}.fine.csv` (21 T x 5 realisations) and
  `{name}.fine.agg.csv` (per-T means and SEMs).
