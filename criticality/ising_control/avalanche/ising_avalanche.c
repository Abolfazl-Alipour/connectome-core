/* ising_avalanche.c -- avalanche driver for the Ising control battery.
 *
 * Model (MUST match the control run, metropolis_core.c / metropolis_connectome.py):
 *   Binary spins s_i in {-1,+1}; Hamiltonian H = -sum_{i<j} C_ij s_i s_j with
 *   C the NORMALIZED coupling (CSR file holds the normalized connectome Cn).
 *   Metropolis acceptance DeltaE/T with DeltaE = -2*s_i*(wC*s)_i, wC = (1/T)*C.
 *   Tc is on this normalized scale and is passed in with --T.
 *
 * Sweep conventions (stated explicitly; the two conventions differ by design):
 *   - Finite-T sweeps (burn-in, decorrelation, baseline, Method B) follow
 *     metropolis_core.c: one sweep = N single-spin flip attempts, each
 *     attempt picking a spin uniformly at random.
 *   - Method A (T=0) sweeps are random-order permutation sweeps: each spin is
 *     attempted exactly once per sweep, in a freshly shuffled order. A sweep
 *     with zero flips therefore proves NO spin can flip (frozen), which a
 *     random-attempt sweep cannot prove.
 *
 * Method A (primary dynamical cascade, T=0 relaxation):
 *   From an equilibrium configuration at Tc, force-flip ONE random spin
 *   (counted as flip 1, shape[0] = 1). Then run T=0 Metropolis dynamics:
 *   accept a flip iff it does NOT increase H, i.e. iff
 *   DeltaE0 = -2*s_i*(C*s)_i <= 0 (computed with the normalized C; the sign
 *   of DeltaE0 is scale-invariant). Sweeps continue until a sweep has zero
 *   flips (frozen); that confirming zero-flip sweep is NOT counted in the
 *   duration or the shape. size = total flip EVENTS during the relaxation
 *   (counting repeat flips of the same spin), including the forced flip.
 *   distinct_spins = number of distinct spins that flipped at least once
 *   (including the forced spin). duration = number of sweeps with >= 1 flip
 *   + 1 for the forced-flip sweep = length of the shape array. shape =
 *   flips per sweep, shape[0] = 1 (forced flip). Capped at 10000 sweeps;
 *   capped=1 if the cap was hit (relaxation not frozen).
 *   DIAGNOSTIC VARIANT (--t0-strict): accept iff DeltaE0 < 0 (strict
 *   energy decrease). With the <= 0 rule a spin whose local field is
 *   EXACTLY zero flips for free, and on graphs with uniform couplings
 *   (both networks here: every nonzero coupling is one constant, so a
 *   spin with equal numbers of + and - neighbours has field exactly 0)
 *   such zero-field spins can flip forever and the relaxation never
 *   freezes. The strict rule is the standard zero-temperature dynamics:
 *   every accepted flip strictly lowers H, so freezing is guaranteed.
 *   The strict variant is a labelled diagnostic, NOT a silent change:
 *   the as-specified rule is the primary result and is reported as
 *   degenerate where it fails to freeze.
 *
 * Method B (finite-T excess cascade, diagnostic only):
 *   Baseline b = mean flips per sweep over 200 equilibrium sweeps at Tc
 *   (sigma_b = std, ddof=1). For each cascade, force-flip one random spin
 *   and run Metropolis AT Tc sweep by sweep (random-attempt sweeps),
 *   recording flips per sweep f_t. The cascade ends at the FIRST sweep
 *   with f_t <= b; that terminating sweep IS included in the duration and
 *   the shape. size = sum of (f_t - b) over the cascade (excess flips, can
 *   be fractional or negative); raw_size = sum of f_t (thermal flips only,
 *   the forced trigger flip excluded). duration = number of sweeps in the
 *   cascade. shape = (f_t - b) per sweep. Capped at 10000 sweeps.
 *   A single forced flip is a negligible perturbation against thermal
 *   flipping at Tc, so this method is EXPECTED to be degenerate (cascade
 *   ends after 1 sweep on most trials); that outcome is reported, not hidden.
 *
 * Method C (geometric clusters, always computed):
 *   200 equilibrium snapshots at Tc, spaced by decorr-sweeps of Metropolis
 *   at Tc. For each snapshot, the connected components of + spins and of
 *   - spins separately (adjacency from the CSR) are recorded; every cluster
 *   size is one row, including isolated spins (size 1).
 *
 * Between cascades, decorr-sweeps of Metropolis at Tc are run to
 * decorrelate (default 200). Per iteration the order is: Method A from the
 * current equilibrium config, decorr, Method B from the re-equilibrated
 * config, decorr. NOTE: Method A quenches the config to a T=0 local
 * minimum, so the post-A decorr sweeps must re-equilibrate it; 200 sweeps
 * is the specified value and the per-cascade start |M| is recorded in the
 * cascades CSV so drift can be checked.
 *
 * RNG: xoshiro256** seeded by SplitMix64 (same as metropolis_core.c).
 * CSR format: int32 N, int64 nnz, int32 indptr[N+1], int32 indices[nnz],
 *   float64 data[nnz] (see write_csr_bin in metropolis_connectome.py).
 *
 * Outputs (prefix = --out-prefix):
 *   <prefix>_cascades.csv : method,size,distinct_spins,duration,capped,raw_size,start_absM
 *   <prefix>_clusters.csv : snapshot,sign,size
 *   <prefix>_shapes.txt   : one line per cascade: "A idx f0 f1 ..." / "B idx f1 f2 ..."
 *                           (A: flips per sweep, f0=1 forced flip; B: RAW f_t per sweep)
 *   <prefix>_meta.json    : run parameters, baseline, cap counts, timing
 *
 * Compile: gcc -O3 -march=native -o ising_avalanche ising_avalanche.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAX_SWEEPS 10000
#define N_BASELINE_SWEEPS 200
#define N_SNAPSHOTS 200

/* ---- RNG: xoshiro256** + SplitMix64 (identical to metropolis_core.c) ---- */
static uint64_t s0, s1, s2, s3;
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed ? seed : 0x123456789abcdefULL;
    s0 = splitmix64(&x); s1 = splitmix64(&x);
    s2 = splitmix64(&x); s3 = splitmix64(&x);
}
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(void) {
    uint64_t r = rotl(s1 * 5, 7) * 9;
    uint64_t t = s1 << 17;
    s2 ^= s0; s3 ^= s1; s1 ^= s2; s0 ^= s3;
    s2 ^= t; s3 = rotl(s3, 45);
    return r;
}
static inline double rng_uniform(void) { /* [0,1) 53-bit */
    return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

/* ---- CSR + spins ---- */
static int N;
static int64_t nnz;
static int32_t *indptr, *indices;
static double *cdata;
static int8_t *spin;

static inline double local_field(int i) {
    double h = 0.0;
    for (int32_t p = indptr[i]; p < indptr[i + 1]; p++)
        h += cdata[p] * (double)spin[indices[p]];
    return h;
}

/* One Metropolis attempt at inverse temperature G. Returns 1 if flipped. */
static int metro_attempt(double G) {
    int i = (int)(rng_uniform() * N);
    double dE = -2.0 * (double)spin[i] * (G * local_field(i));
    if (dE >= 0.0 || rng_uniform() < exp(dE)) {
        spin[i] = -spin[i];
        return 1;
    }
    return 0;
}

/* One finite-T sweep = N random attempts. Returns flips; if mark != NULL,
 * marks every spin flipped at least once and counts distinct spins. */
static long metro_sweep(double G, unsigned char *mark, long *ndistinct) {
    long flips = 0;
    for (int k = 0; k < N; k++) {
        /* metro_attempt picks its own random spin; to mark distinct spins
         * we must know WHICH spin flipped, so inline the attempt here. */
        int i = (int)(rng_uniform() * N);
        double dE = -2.0 * (double)spin[i] * (G * local_field(i));
        if (dE >= 0.0 || rng_uniform() < exp(dE)) {
            spin[i] = -spin[i];
            flips++;
            if (mark && !mark[i]) { mark[i] = 1; (*ndistinct)++; }
        }
    }
    return flips;
}

/* One T=0 permutation sweep: each spin attempted exactly once in freshly
 * shuffled order; accept iff the flip does not increase H
 * (DeltaE0 = -2*s_i*(C*s)_i <= 0), or iff it strictly decreases H when
 * t0_strict is set (DeltaE0 < 0). Returns flips. */
static int t0_strict = 0;
static long t0_sweep(unsigned char *mark, long *ndistinct, int *perm) {
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(rng_uniform() * (i + 1));
        int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
    }
    long flips = 0;
    for (int k = 0; k < N; k++) {
        int i = perm[k];
        double dE0 = -2.0 * (double)spin[i] * local_field(i);
        if (t0_strict ? (dE0 < 0.0) : (dE0 <= 0.0)) {
            spin[i] = -spin[i];
            flips++;
            if (mark && !mark[i]) { mark[i] = 1; (*ndistinct)++; }
        }
    }
    return flips;
}

static double mean_absM(void) {
    long s = 0;
    for (int i = 0; i < N; i++) s += spin[i];
    return fabs((double)s) / (double)N;
}

int main(int argc, char **argv) {
    const char *csr_path = NULL, *out_prefix = NULL;
    double T = 0.0;
    uint64_t seed = 20261128ULL;
    long burn = -1; /* -1: rule N<=250 -> 500000, N>250 -> 5000000 */
    long n_cascades = 1000;
    long decorr_sweeps = 200;
    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "--csr") && a + 1 < argc) csr_path = argv[++a];
        else if (!strcmp(argv[a], "--T") && a + 1 < argc) T = atof(argv[++a]);
        else if (!strcmp(argv[a], "--seed") && a + 1 < argc) seed = strtoull(argv[++a], NULL, 10);
        else if (!strcmp(argv[a], "--burn") && a + 1 < argc) burn = atol(argv[++a]);
        else if (!strcmp(argv[a], "--n-cascades") && a + 1 < argc) n_cascades = atol(argv[++a]);
        else if (!strcmp(argv[a], "--decorr-sweeps") && a + 1 < argc) decorr_sweeps = atol(argv[++a]);
        else if (!strcmp(argv[a], "--out-prefix") && a + 1 < argc) out_prefix = argv[++a];
        else if (!strcmp(argv[a], "--t0-strict")) t0_strict = 1;
        else { fprintf(stderr, "unknown arg %s\n", argv[a]); return 2; }
    }
    if (!csr_path || !out_prefix || T <= 0.0) {
        fprintf(stderr, "need --csr --T --out-prefix\n");
        return 2;
    }
    time_t t_start = time(NULL);

    /* --- load CSR --- */
    FILE *f = fopen(csr_path, "rb");
    if (!f) { perror("csr"); return 1; }
    int32_t N32;
    if (fread(&N32, sizeof(int32_t), 1, f) != 1) return 1;
    if (fread(&nnz, sizeof(int64_t), 1, f) != 1) return 1;
    N = (int)N32;
    indptr = malloc(sizeof(int32_t) * (N + 1));
    indices = malloc(sizeof(int32_t) * (size_t)nnz);
    cdata = malloc(sizeof(double) * (size_t)nnz);
    if (fread(indptr, sizeof(int32_t), N + 1, f) != (size_t)(N + 1)) return 1;
    if (fread(indices, sizeof(int32_t), (size_t)nnz, f) != (size_t)nnz) return 1;
    if (fread(cdata, sizeof(double), (size_t)nnz, f) != (size_t)nnz) return 1;
    fclose(f);
    if (burn < 0) burn = (N <= 250) ? 500000L : 5000000L;
    double G = 1.0 / T;

    spin = malloc(sizeof(int8_t) * (size_t)N);
    unsigned char *mark = calloc((size_t)N, 1);
    int *perm = malloc(sizeof(int) * (size_t)N);
    for (int i = 0; i < N; i++) perm[i] = i;
    long *shape = malloc(sizeof(long) * (MAX_SWEEPS + 2));

    char path[1024];
    snprintf(path, sizeof path, "%s_cascades.csv", out_prefix);
    FILE *fcas = fopen(path, "w");
    if (!fcas) { perror("cascades"); return 1; }
    fprintf(fcas, "method,size,distinct_spins,duration,capped,raw_size,start_absM\n");
    snprintf(path, sizeof path, "%s_clusters.csv", out_prefix);
    FILE *fclu = fopen(path, "w");
    if (!fclu) { perror("clusters"); return 1; }
    fprintf(fclu, "snapshot,sign,size\n");
    snprintf(path, sizeof path, "%s_shapes.txt", out_prefix);
    FILE *fsh = fopen(path, "w");
    if (!fsh) { perror("shapes"); return 1; }

    rng_seed(seed);
    for (int i = 0; i < N; i++)
        spin[i] = (rng_uniform() < 0.5) ? -1 : 1;

    /* --- burn-in (single-spin flip attempts, control-run rule) --- */
    fprintf(stderr, "[avalanche] N=%d nnz=%lld T=%.6g burn=%ld seed=%llu t0_rule=%s\n",
            N, (long long)nnz, T, burn, (unsigned long long)seed,
            t0_strict ? "dE0<0 (strict)" : "dE0<=0 (as specified)");
    for (long b = 0; b < burn; b++) metro_attempt(G);
    fprintf(stderr, "[avalanche] burn-in done, |M|=%.4f\n", mean_absM());

    /* --- Method B baseline: 200 equilibrium sweeps at Tc --- */
    double *base_flips = malloc(sizeof(double) * N_BASELINE_SWEEPS);
    double bsum = 0.0;
    for (int s = 0; s < N_BASELINE_SWEEPS; s++) {
        long fl = metro_sweep(G, NULL, NULL);
        base_flips[s] = (double)fl;
        bsum += (double)fl;
    }
    double bmean = bsum / N_BASELINE_SWEEPS;
    double bvar = 0.0;
    for (int s = 0; s < N_BASELINE_SWEEPS; s++) {
        double d = base_flips[s] - bmean;
        bvar += d * d;
    }
    double bsd = sqrt(bvar / (N_BASELINE_SWEEPS - 1));
    fprintf(stderr, "[avalanche] baseline: b=%.3f flips/sweep sigma_b=%.3f (n=%d sweeps)\n",
            bmean, bsd, N_BASELINE_SWEEPS);

    /* --- cascade loop: A, decorr, B, decorr --- */
    long n_cap_A = 0, n_cap_B = 0, n_B_1sweep = 0;
    long *shapeB = malloc(sizeof(long) * (MAX_SWEEPS + 2));
    for (long c = 0; c < n_cascades; c++) {
        /* ---- Method A ---- */
        double start_absM = mean_absM();
        memset(mark, 0, (size_t)N);
        long ndistinct = 0;
        int r = (int)(rng_uniform() * N);
        spin[r] = -spin[r];            /* forced flip: flip 1 */
        mark[r] = 1; ndistinct = 1;
        long sizeA = 1;
        shape[0] = 1;
        int durA = 1;                  /* shape[0] = forced-flip sweep */
        int cappedA = 0;
        for (int sw = 0; sw < MAX_SWEEPS; sw++) {
            long fl = t0_sweep(mark, &ndistinct, perm);
            if (fl == 0) break;        /* frozen; confirming sweep not counted */
            shape[durA] = fl;
            sizeA += fl;
            durA++;
            if (sw == MAX_SWEEPS - 1) cappedA = 1;
        }
        if (cappedA) n_cap_A++;
        fprintf(fcas, "A,%ld,%ld,%d,%d,%ld,%.6g\n",
                sizeA, ndistinct, durA, cappedA, sizeA, start_absM);
        fprintf(fsh, "A %ld", c);
        for (int k = 0; k < durA; k++) fprintf(fsh, " %ld", shape[k]);
        fprintf(fsh, "\n");

        /* decorr */
        for (long s = 0; s < decorr_sweeps; s++) metro_sweep(G, NULL, NULL);

        /* ---- Method B ---- */
        start_absM = mean_absM();
        memset(mark, 0, (size_t)N);
        ndistinct = 0;
        r = (int)(rng_uniform() * N);
        spin[r] = -spin[r];            /* forced flip (trigger; not counted in f_t) */
        mark[r] = 1; ndistinct = 1;
        long rawB = 0;
        int durB = 0;
        int cappedB = 0;
        for (int sw = 0; sw < MAX_SWEEPS; sw++) {
            long fl = metro_sweep(G, mark, &ndistinct);
            shapeB[durB] = fl;
            rawB += fl;
            durB++;
            if ((double)fl <= bmean) break;   /* back at or below baseline */
            if (sw == MAX_SWEEPS - 1) cappedB = 1;
        }
        if (cappedB) n_cap_B++;
        if (durB == 1) n_B_1sweep++;
        double sizeB = (double)rawB - bmean * (double)durB; /* excess flips */
        fprintf(fcas, "B,%.6g,%ld,%d,%d,%ld,%.6g\n",
                sizeB, ndistinct, durB, cappedB, rawB, start_absM);
        fprintf(fsh, "B %ld", c);
        for (int k = 0; k < durB; k++) fprintf(fsh, " %ld", shapeB[k]);
        fprintf(fsh, "\n");

        /* decorr */
        for (long s = 0; s < decorr_sweeps; s++) metro_sweep(G, NULL, NULL);

        if ((c + 1) % 100 == 0) {
            fprintf(stderr, "[avalanche] %ld/%ld cascades done\n", c + 1, n_cascades);
            fflush(fcas); fflush(fsh);
        }
    }
    fprintf(stderr, "[avalanche] cascades done: capped A=%ld B=%ld, B ending in 1 sweep=%ld/%ld\n",
            n_cap_A, n_cap_B, n_B_1sweep, n_cascades);

    /* --- Method C: 200 snapshots spaced by decorr-sweeps --- */
    unsigned char *visited = calloc((size_t)N, 1);
    int *queue = malloc(sizeof(int) * (size_t)N);
    long n_clusters = 0;
    for (int snap = 0; snap < N_SNAPSHOTS; snap++) {
        for (long s = 0; s < decorr_sweeps; s++) metro_sweep(G, NULL, NULL);
        memset(visited, 0, (size_t)N);
        for (int i = 0; i < N; i++) {
            if (visited[i]) continue;
            int8_t sign = spin[i];
            int qh = 0, qt = 0;
            queue[qt++] = i;
            visited[i] = 1;
            long csize = 0;
            while (qh < qt) {
                int u = queue[qh++];
                csize++;
                for (int32_t p = indptr[u]; p < indptr[u + 1]; p++) {
                    int v = indices[p];
                    if (!visited[v] && spin[v] == sign) {
                        visited[v] = 1;
                        queue[qt++] = v;
                    }
                }
            }
            fprintf(fclu, "%d,%d,%ld\n", snap, (int)sign, csize);
            n_clusters++;
        }
        if ((snap + 1) % 50 == 0)
            fprintf(stderr, "[avalanche] %d/%d snapshots done\n", snap + 1, N_SNAPSHOTS);
    }
    fprintf(stderr, "[avalanche] clusters done: %ld clusters in %d snapshots\n",
            n_clusters, N_SNAPSHOTS);
    fclose(fcas); fclose(fclu); fclose(fsh);

    /* --- meta --- */
    snprintf(path, sizeof path, "%s_meta.json", out_prefix);
    FILE *fm = fopen(path, "w");
    if (fm) {
        fprintf(fm, "{\n");
        fprintf(fm, "  \"N\": %d,\n  \"nnz\": %lld,\n", N, (long long)nnz);
        fprintf(fm, "  \"T\": %.10g,\n  \"seed\": %llu,\n", T, (unsigned long long)seed);
        fprintf(fm, "  \"burn_flips\": %ld,\n  \"n_cascades\": %ld,\n", burn, n_cascades);
        fprintf(fm, "  \"decorr_sweeps\": %ld,\n", decorr_sweeps);
        fprintf(fm, "  \"baseline_sweeps\": %d,\n  \"baseline_b\": %.6g,\n  \"baseline_sigma_b\": %.6g,\n",
                N_BASELINE_SWEEPS, bmean, bsd);
        fprintf(fm, "  \"n_capped_A\": %ld,\n  \"n_capped_B\": %ld,\n", n_cap_A, n_cap_B);
        fprintf(fm, "  \"n_B_1sweep\": %ld,\n  \"frac_B_1sweep\": %.6g,\n",
                n_B_1sweep, (double)n_B_1sweep / (double)n_cascades);
        fprintf(fm, "  \"n_snapshots\": %d,\n  \"n_clusters\": %ld,\n", N_SNAPSHOTS, n_clusters);
        fprintf(fm, "  \"t0_rule\": \"%s\",\n", t0_strict ? "dE0<0 (strict)" : "dE0<=0 (as specified)");
        fprintf(fm, "  \"max_sweeps_per_cascade\": %d,\n", MAX_SWEEPS);
        fprintf(fm, "  \"elapsed_s\": %ld\n}\n", (long)(time(NULL) - t_start));
        fclose(fm);
    }
    fprintf(stderr, "[avalanche] done in %ld s\n", (long)(time(NULL) - t_start));
    return 0;
}
