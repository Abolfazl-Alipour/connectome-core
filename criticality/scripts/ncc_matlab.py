"""Faithful line-by-line Python port of the NCC Toolbox V1 MATLAB source.

Source: NCCToolboxV1 (CritAnalysisSoftwarePackage2016-04-25, zip dated
2016-06-14), Marshall, Timme et al., Front. Physiol. 2016;7:250
(PMC4921690). Local copy:
~/workspace/connectome-neurotycho/ncc_matlab_source/NCCToolboxV1/
(30 files, byte-identical to the Europe PMC supplementaryFiles bundle for
PMC4921690). This module was written by reading the .m files, NOT from the
paper text. scripts/ncc.py is the earlier paper-text port; it is left
untouched and is used here only as a comparison target.

================================================================
TRANSLATION LOG (per function: .m file, function line range, rules)
================================================================

Global rules
  1. MATLAB 1-based indices become 0-based; ``find(raster(i,:))`` becomes
     ``np.flatnonzero(row) + 1`` so asdf2 spike times stay 1-based, exactly
     as the .m stores them. Every other function then works in that
     1-based time frame (avprops gaps, rebin ceil, randomize bounds).
  2. MATLAB structs become dicts. FIELD-NAME INCONSISTENCY IN THE .m
     SOURCE (real bug, preserved and papered over): rastertoasdf2 writes
     camelCase ``binSize``/``nBins``/``nChannels``/``expSys``/``dataType``/
     ``dataID``, but randomizeasdf2, asdf2toraster and brestimate read
     lowercase ``binsize``/``nbins``/``nchannels`` (and sample_data.mat
     stores lowercase). In MATLAB, randomizeasdf2 on a rastertoasdf2
     output errors. Here every asdf2 dict carries BOTH spellings and all
     readers accept either, and the fact is logged, not silently fixed.
  3. RNG: MATLAB rand/randn/randi/randperm/binornd/poissrnd/normrnd use
     MATLAB's Mersenne Twister stream. numpy cannot reproduce that stream.
     All stochastic functions take ``rng`` (np.random.Generator) or
     ``seed``; results are statistically equivalent, never bit-identical
     to a MATLAB run. Seeds are explicit in every call so runs repeat.
  4. ``histc(x, edges)``: values outside [edges[0], edges[-1]] are not
     counted; the last bin includes x == edges[-1]. Replicated with a
     mask + bincount (integer data) or searchsorted. ``hist`` (demoempdata
     only) is plain bincount on unique values.
  5. MATLAB ``var`` defaults to the sample variance (N-1 denominator);
     numpy needs ddof=1. MATLAB ``std`` likewise ddof=1.
  6. MATLAB ``lscov(X, y, w)`` (sizegivdurwls) is weighted least squares
     with weights w and standard errors sqrt(diag(inv(X' W X)) * s2),
     s2 = sum(w * resid^2) / (m - rank). Implemented directly; the
     paper-text port did the same algebra, so this one agrees.
  7. ``nchoosek(v, 2)`` rows are lexicographic combinations; itertools
     .combinations gives the same order. ``sort(rank, 'descend')`` ties
     are broken by original (lexicographic) order via a stable sort.
  8. MATLAB colon ``a:s:b`` includes b only if reachable within floating
     error; np.arange(a, b + 1e-9, s) reproduces the grids used here.
  9. No plotting is ported (plplottool, all 'plot'/'save' branches).
     Plotting changes no number; every 'plot' flag is accepted and
     ignored, and PlotData/figure outputs are None.

Per function
  * rastertoasdf2 -- rastertoasdf2.m L89-136. Straight port. Optional
    varargs ('experimenter','visvers','comment','x','y','hippind',
    'custom',label,value) stored as extra dict keys.
  * randomizeasdf2 -- randomizeasdf2.m L96-324. All five methods ported.
    jitter (the Varley null): stdevbinsize = stdtime/binsize; per
    channel, spikes visited in randperm order; candidate =
    round(orig + stdevbinsize*randn); revert to the ORIGINAL time if
    < 1, > nbins, or the channel would lose a distinct time
    (length(unique) < nSpikes); sort at the end. Collision test uses a
    set (same outcome as the .m unique() test, O(1) instead of O(n)).
    wrap/Poisson/swap/swap2 ported as written, including swap's repair
    loop and swap2's per-bin reassignment.
  * asdf2toraster -- asdf2toraster.m L55-67. zeros((nchannels, nbins)),
    1 at each stored (1-based) time.
  * rebin -- rebin.m L63-78. Integer-multiple assert with the .m
    resolution formula; new times unique(ceil(old * rebinFactor));
    nbins = ceil(nbins * rebinFactor).
  * avprops -- avprops.m L79-183. Events pooled across channels, sorted
    by time; avalanche boundaries where diff(times) != 0 and != 1 (a
    gap of >1 empty bin splits); shape = histc(times, unique(times))
    (counts per active bin); duration = # distinct times; size = #
    events. 'ratio': sum(shape[1:]/shape[:-1]) / duration (note: the
    denominator is duration, not duration-1, and a 1-bin avalanche
    scores 0). 'fingerprint': cell per size, 2 x s x count arrays.
    NOTE: Varley's avalanches_awake.m calls avprops(open, 'duration',
    'shape', 'size'); none of those are valid avprops flags, so the .m
    ignores all three and returns size/duration/shape only.
  * avpropvals -- avpropvals.m L120-258. Defaults nSamples=500,
    pCrit=0.2, likelihood=1e-3. 'size'/'duration' call plparams with
    those defaults. 'sizgivdur' calls sizegivdurwls with durMin =
    min(durations), durMax = max(durations) unless overridden, and
    returns p = pCrit = [] (None here).
  * plmle -- plmle.m L81-183. Lattice search, NOT a closed form: 3
    refinement rounds (precision 1e-3 -> nIterations=3), first grid
    [1,5] step 0.1, later grids centred on the previous best +- one old
    grid step at step/10 (edge grids clamp to the neighbour: if best
    was the first grid point, grid is [g0, g1]; if last, [gN-1, gN]).
    Integer log-likelihood per sample: -log(sum_{k=xmin}^{xmax} k^-tau)
    - tau * mean(log z). Continuous form is the Deluca-Corral formula
    in the .m, with the tau==1 special case. Data-type test:
    integer iff max|x - round(x)| <= 3*eps.
  * plparams -- plparams.m L99-189. THE GREEDY SUPPORT SEARCH. Support
    = all nchoosek(unique(x), 2) pairs MINUS adjacent-unique pairs
    (L136-139 deletes, for each unique value v, the first pair starting
    at v, i.e. (v, next unique)). Rank = (log(xmax/xmin) /
    log(max xmax/xmin))^2, tried in DESCENDING rank order = largest
    log-range first. Each candidate: plmle, then pvcalc with
    threshold=pCrit=0.2 and likelihood=1e-3 (early-stopped); stop at
    the FIRST candidate with p >= 0.2. Then a FINAL full pvcalc with
    threshold=1 (500 samples, refits each sample, sigmaTau =
    std of refit taus). If no candidate ever accepts, xmin/xmax/tau
    are those of the LAST tried pair (smallest log-range). This is
    nothing like scripts/ncc.py's candidate scheme (full cut range,
    then <=25 hand-built smaller ranges, largest log-range first):
    the .m tries EVERY non-adjacent pair in log-range order, starts
    at (min(x), max(x)) with NO 4/20 cuts, and has no candidate cap.
  * pvcalc -- pvcalc.m L113-293. Integer KS uses SURVIVAL functions:
    cdfX = 1 - cumsum(pdfX), cdfFit = 1 - cumsum(pdfFit), KS =
    max|cdfX - cdfFit| (equals the CDF difference, but the last bin
    contributes 0 on both sides). Synthetic samples: mymnrnd counts
    over [xmin, xmax] via rldecode. CRITICAL: the sample KS is computed
    against the ORIGINAL fit (cdfFit), NOT a refit tau; plmle on the
    sample runs ONLY when pCrit == 1, and only to fill sampleTau for
    sigmaTau. Early stop is TWO rules: (a) stop when nSuccesses ==
    nSamples*pCrit; (b) each sample, thisLikelihood =
    1 - binocdf(crit - nSucc - 1, nSamples - iSample, pCrit); stop
    when thisLikelihood <= likelihood (1e-3). p is ALWAYS
    sum(successCounts)/nSamples (denominator 500 even when stopped
    early), so an early stop at 100 successes reports exactly p=0.2.
    sigmaTau = std(sampleTau) ONLY if all 500 samples ran, else NaN
    (and 0.0, not NaN, if a full run had pCrit != 1, since sampleTau
    stays zeros -- replicated).
  * mymnrnd -- mymnrnd.m L60-145. Sequential conditional draws on
    probabilities sorted ASCENDING. coeff = [-1.060102688009665,
    -0.781485955904560]; threshold = 2^coeff[1] *
    nTemp^(coeff[0]/log2(10)). While nTemp >= 1000: if the LARGEST
    remaining p/renorm lies in [threshold, 1-threshold], draw it by a
    rounded NORMAL; else draw the SMALLEST by POISSON. Once
    nTemp < 1000, draw the smallest by BINOMIAL. Last remaining bin
    gets the leftover nTemp. Counts are reordered to the input order.
    The normal/Poisson branches are approximations; the binomial
    branch is exact multinomial. No clipping is applied (as in .m).
  * rldecode -- rldecode.m L1-28 (Acklam). Only runs with len > 0 are
    kept; np.repeat is the same mapping.
  * pldist -- pldist.m L78-173. pdf = round(nStart *
    (infimum:supremum)^-slope), exponential head/tail with
    lambda=0.025 for truncated variants; x = rldecode(pdf, range).
    Default supremum = 10^(ceil(log10(nStart)) + 1).
  * gendata -- gendata.m L96-238. INT: pdf over infimum:supremum,
    normalised, counts = mymnrnd(N, pdf), x built in ascending-value
    order. CONT powerlaw: inverse-CDF with a = 1-xmin^(1-tau),
    b = 1-xmax^(1-tau), u scaled into [a, b], x = exp(log(1-u) /
    (1-tau)). CONT lognormal/truncated_powerlaw/exp_powerlaw raise
    in the .m and raise here. NOTE: the .m truncated_powerlaw INT
    branch indexes pdf by VALUE (pdf(xi)); that is only correct for
    infimum == 1 (the default); the port indexes by value-infimum,
    identical for infimum == 1.
  * sizegivdurwls -- sizegivdurwls.m L69-180. durMin/durMax args are
    CLAMPS, not replacements: durmin -> max(min(durations), value),
    durmax -> min(max(durations), value). NO occurrence or minimum-
    duration filter: every unique duration in [durMin, durMax] enters,
    weighted by its avalanche count (durHist). Regression is lscov on
    [log10(T), 1] vs log10(<S>(T)) with weights durHist. The .m line
    ``sizeGivDur = sizeGivDur(isfinite(sizeGivDur))`` drops NaN means
    WITHOUT dropping the matching durations (a latent misalignment;
    never triggers because every unique duration has >= 1 avalanche,
    so all means are finite). Replicated verbatim.
  * avgshapes -- avgshapes.m L95-190. All six selectors ported
    ('limits','order','linspace','logspace','durations','cutoffs').
    'cutoffs', lower, thresh: durations >= lower AND count >= thresh.
    Mean profile per sampled duration = mean of the stacked shapes.
  * avshapecollapse -- avshapecollapse.m L99-245. Lattice bounds [0,4]
    (NOT [1,5]), precision 1e-3 -> 3 rounds, grid step 10^-i, refine
    to [best - 10^(1-i), best + 10^(1-i)] WITHOUT clamping to [0,4].
    Rescaling is profile * T^(1-g) (same as / T^(g-1)). Interpolation
    is interp1(linspace(0,1,len), profile, linspace(0,1,1000)).
    ERROR = mean(var(profiles, ddof=1, axis=0)) / (max-min of the
    RESCALED profiles at that g)^2. The denominator IS the rescaled
    span (scripts/ncc.py guessed this correctly, but its lattice
    [1,5] and its var ddof=0 differ). Second derivative = 2 * the
    quadratic coefficient of polyfit(mean collapsed curve, 2) -- a
    plain second derivative, NOT the mean absolute curvature
    (Eq. 16) that scripts/ncc.py computes.
  * avshapecollapsestd -- avshapecollapsestd.m L77-136. NOT a
    bootstrap: subsample WITHOUT replacement, sampleSize =
    round(nShapes/2), nTrials = min(nchoosek(nShapes, sampleSize),
    100); each trial randperm + sort, collapse, std(ddof=1) of the
    trial exponents. sampleSize == 1 enumerates indices 1..nTrials.
    scripts/ncc.py instead resamples WITH replacement (20 trials).
  * brestimate -- brestimate.m L68-131. Wilting-Priesemann MR
    estimator as written: Act = total activity per bin; brsimple =
    polyfit slope of Act[t+1] on Act[t]; slopevals[k] = polyfit
    slope at delay k = 1..100 (both sides filtered to Act[t] in
    actrange, default 0:nchannels, i.e. no filtering); exponential
    fit slope(k) = b * m^k by lsqcurvefit from x0=[1,1]; br = m
    (the base), amplitude b is the second coefficient. Ported with
    scipy least_squares, same x0. NOTE: br is the fitted base, not
    the lag-1 slope (brsimple).
  * cbmodel -- cbmodel.m L81-294. Critical branching model on a
    toroidal square lattice (nNodes rounded up to a square);
    ProbConv[k] = 1-(1-p)^k for k active neighbours; 'seed' method
    with power-law delay dp ~ (1:1000)^-delaydecay; 'spont' method
    with spontaneous probability spontp. Subsample branch ported.
    NOTE: the .m sets asdf2.nchannels = nNodes even when subsampled
    (raster has nSub rows); replicated, flagged.
  * complexity -- complexity.m L77-208. NOT PORTED. It computes
    integrated information (IIT), which is not one of the reported
    avalanche-fit quantities; Varley's avalanches_awake.m calls it
    only inside the commented-out block, and the replication verdict
    does not use it. Skipped deliberately.
  * bethelattice -- bethelattice.m L87-209. NOT PORTED (Bethe-lattice
    model, not used by the Varley sequence or the validation).
  * plplottool -- plplottool.m L144-460. NOT PORTED (plotting only).
  * demoempdata -- demoempdata.m L65-117 (script). The validation
    sequence in section 2(c) follows it: avprops 'ratio'
    'fingerprint'; avpropvals size (full, then 4/20-cut);
    avpropvals duration; avpropvals sizgivdur with durmin=xminDR,
    durmax=xmaxDR; avgshapes 'cutoffs',4,20; avshapecollapse;
    avshapecollapsestd.

Differences from scripts/ncc.py (paper-text port) -- summary
  1. plparams: .m tries every non-adjacent unique pair in descending
     log-range order from (min, max), no 4/20 cuts, no candidate cap;
     ncc.py tries the cut range then <=25 hand-built ranges.
  2. pvcalc: .m sample KS uses the ORIGINAL tau (no per-sample refit);
     ncc.py refits every synthetic sample and compares KS at the
     refit tau. .m p denominator is always nSamples; ncc.py divides
     by samples actually run. .m early stop is the binomial
     likelihood rule above; ncc.py's version is the same rule in
     spirit but its p and KS differ, so accept/reject can differ.
  3. plmle: same formula, but the .m refinement grid is centred on
     the previous best +- one OLD step (not +- new step around best
     clamped to [1,5]); numerically near-identical on the same range.
  4. sizegivdurwls: .m has NO >=20-occurrence and NO >=4-duration
     filter; ncc.py filters both. .m durmin/durmax are clamps.
  5. avshapecollapse: .m lattice [0,4], unclamped refinement, var
     ddof=1, second derivative 2*a2; ncc.py lattice [1,5] clamped,
     var ddof=0, mean absolute curvature.
  6. avshapecollapsestd: .m subsamples without replacement, half the
     shapes, up to 100 trials; ncc.py bootstraps with replacement,
     20 trials.
  7. brestimate: in the .m toolbox (Wilting-Priesemann MR); ncc.py
     borrowed Beggs/MR from pipeline.py and noted the .m function
     was not in the paper text.
  8. No 4/20 cuts exist anywhere in the .m toolbox: the cuts in
     ncc.py come from the paper text (Sec. 3.2) and from demoempdata's
     SECOND size call (LimSize), not from avpropvals/plparams.
"""
import itertools
import math

import numpy as np
from scipy import stats as _stats
from scipy.optimize import least_squares as _least_squares

__all__ = [
    "rastertoasdf2", "randomizeasdf2", "asdf2toraster", "rebin",
    "avprops", "avpropvals", "plmle", "plparams", "pvcalc", "mymnrnd",
    "rldecode", "pldist", "gendata", "sizegivdurwls", "avgshapes",
    "avshapecollapse", "avshapecollapsestd", "brestimate", "cbmodel",
    "asdf2_from_mat", "load_sample_data",
]

_EPS = float(np.finfo(float).eps)
_DEFAULT_SEED = 0


# ------------------------------------------------------------------ helpers
def _rng(seed=None, rng=None):
    if rng is not None:
        return rng
    return np.random.default_rng(_DEFAULT_SEED if seed is None else seed)


def _get(asdf2, *names, default=None):
    for n in names:
        if n in asdf2:
            return asdf2[n]
    return default


def _binsize(asdf2):
    return _get(asdf2, "binsize", "binSize")


def _nbins(asdf2):
    return _get(asdf2, "nbins", "nBins")


def _nchannels(asdf2):
    return _get(asdf2, "nchannels", "nChannels")


def _copy_asdf2(asdf2):
    out = dict(asdf2)
    out["raster"] = [np.array(r, dtype=np.int64) for r in asdf2["raster"]]
    return out


def _histc_int(x, edges):
    """MATLAB histc for integer data: counts of x in [e_i, e_{i+1}),
    last bin includes x == edges[-1]; values outside are not counted."""
    x = np.asarray(x)
    lo, hi = edges[0], edges[-1]
    m = (x >= lo) & (x <= hi)
    idx = np.searchsorted(edges, x[m], side="right") - 1
    idx = np.clip(idx, 0, len(edges) - 1)
    return np.bincount(idx, minlength=len(edges)).astype(float)


# ------------------------------------------------------------- rastertoasdf2
def rastertoasdf2(raster, bin_size, exp_sys, data_type, data_id, **kwargs):
    """rastertoasdf2.m L89-136. raster rows = channels, cols = time bins."""
    raster = np.asarray(raster)
    n_neurons = raster.shape[0]
    out = {
        "raster": [np.flatnonzero(raster[i, :]).astype(np.int64) + 1
                   for i in range(n_neurons)],
        "binsize": bin_size, "binSize": bin_size,
        "nbins": int(raster.shape[1]), "nBins": int(raster.shape[1]),
        "nchannels": int(n_neurons), "nChannels": int(n_neurons),
        "expsys": exp_sys, "expSys": exp_sys,
        "datatype": data_type, "dataType": data_type,
        "dataID": data_id, "dataid": data_id,
    }
    for k, v in kwargs.items():
        out[k] = v
    return out


def asdf2_from_mat(mat_struct):
    """Build an asdf2 dict from a scipy.io.loadmat struct (sample_data)."""
    def _scalar(name):
        v = mat_struct[name]
        return v.item() if hasattr(v, "item") else v
    raster_cells = mat_struct["raster"].ravel()
    raster = [np.asarray(c).ravel().astype(np.int64) for c in raster_cells]
    return {
        "raster": raster,
        "binsize": int(_scalar("binsize")), "binSize": int(_scalar("binsize")),
        "nbins": int(_scalar("nbins")), "nBins": int(_scalar("nbins")),
        "nchannels": int(_scalar("nchannels")),
        "nChannels": int(_scalar("nchannels")),
        "expsys": str(mat_struct["expsys"].item()),
        "expSys": str(mat_struct["expsys"].item()),
        "datatype": str(mat_struct["datatype"].item()),
        "dataType": str(mat_struct["datatype"].item()),
        "dataID": str(mat_struct["dataID"].item()),
        "dataid": str(mat_struct["dataID"].item()),
    }


def load_sample_data(path):
    """Load NCCToolboxV1/sample_data.mat via scipy.io.loadmat."""
    from scipy.io import loadmat
    d = loadmat(path)
    return asdf2_from_mat(d["asdf2"][0, 0])


# ------------------------------------------------------------ randomizeasdf2
def randomizeasdf2(asdf2, method, stdtime=10, stdbin=None, seed=None, rng=None):
    """randomizeasdf2.m L96-324. Methods: wrap, jitter, Poisson, swap,
    swap2. Varley used jitter with stdtime=500."""
    rng = _rng(seed, rng)
    out = _copy_asdf2(asdf2)
    nbins = _nbins(asdf2)
    nchannels = _nchannels(asdf2)
    binsize = _binsize(asdf2)

    if method == "wrap":
        for ch in range(nchannels):
            cut = int(rng.integers(1, nbins + 1))  # MATLAB randi(nbins)
            t = asdf2["raster"][ch]
            out["raster"][ch] = np.concatenate(
                [t[t > cut] - cut, t[t <= cut] + (nbins - cut)])
        out["randinfo"] = "Wrapped Spike Trains"
    elif method == "jitter":
        stdev_bins = (stdbin if stdbin is not None else stdtime / binsize)
        for ch in range(nchannels):
            orig = np.asarray(asdf2["raster"][ch], dtype=np.int64)
            n_spikes = len(orig)
            if n_spikes == 0:
                continue
            arr = orig.copy()
            present = set(arr.tolist())
            for pos in rng.permutation(n_spikes):
                cand = int(round(orig[pos] + stdev_bins * rng.standard_normal()))
                if cand < 1 or cand > nbins:
                    continue  # revert: keep original (arr[pos] untouched)
                if cand != arr[pos] and cand in present:
                    continue  # jittered into another spike: revert
                present.discard(int(arr[pos]))
                present.add(cand)
                arr[pos] = cand
            out["raster"][ch] = np.sort(arr)
        out["randinfo"] = ["Jittered Spike Trains", stdtime if stdbin is None else stdbin]
    elif method == "Poisson":
        for ch in range(nchannels):
            n_spikes = len(asdf2["raster"][ch])
            new = np.unique(rng.integers(1, nbins + 1, size=n_spikes))
            while len(new) < n_spikes:
                extra = np.unique(rng.integers(
                    1, nbins + 1, size=n_spikes - len(new)))
                new = np.unique(np.concatenate([new, extra]))
            out["raster"][ch] = np.sort(new)
        out["randinfo"] = "Poisson Randomized Spike Train"
    elif method == "swap":
        n_spikes = sum(len(r) for r in asdf2["raster"])
        if n_spikes < 2:
            raise ValueError("Raster must have more than 1 spike to perform swapping.")
        spike_list = np.zeros((n_spikes, 2), dtype=np.int64)
        i = 0
        for ch in range(nchannels):
            r = asdf2["raster"][ch]
            spike_list[i:i + len(r), 0] = ch + 1
            spike_list[i:i + len(r), 1] = r
            i += len(r)
        spike_list[:, 0] = spike_list[rng.permutation(n_spikes), 0]

        def _bad_swap(sl):
            order = np.lexsort((sl[:, 1], sl[:, 0]))
            s = sl[order]
            d = np.diff(s, axis=0)
            bad = np.where((d[:, 0] == 0) & (d[:, 1] == 0))[0]
            return (int(bad[0]) if len(bad) else None), s

        bad, _ = _bad_swap(spike_list)
        while bad is not None:
            i_spike = bad
            repaired = False
            for j in rng.permutation(n_spikes):
                times_of_j = spike_list[spike_list[:, 0] == spike_list[j, 0], 1]
                times_of_i = spike_list[spike_list[:, 0] == spike_list[i_spike, 0], 1]
                if (spike_list[i_spike, 1] not in times_of_j
                        and spike_list[j, 1] not in times_of_i):
                    tmp = spike_list[i_spike, 1]
                    spike_list[i_spike, 1] = spike_list[j, 1]
                    spike_list[j, 1] = tmp
                    repaired = True
                    break
            if not repaired:
                raise RuntimeError("Could not repair a instance of spikes swapped together.")
            bad, _ = _bad_swap(spike_list)
        for ch in range(nchannels):
            out["raster"][ch] = np.unique(
                spike_list[spike_list[:, 0] == ch + 1, 1])
        out["randinfo"] = "Spike Swapped Spike Train"
    elif method == "swap2":
        net_act = np.zeros(nbins, dtype=np.int64)
        for ch in range(nchannels):
            t = np.asarray(asdf2["raster"][ch], dtype=np.int64) - 1
            net_act[t] += 1
        act_bins = np.flatnonzero(net_act > 0) + 1
        neuron_ids = []
        spike_counts = np.zeros(nchannels, dtype=np.int64)
        for b in act_bins:
            if net_act[b - 1] == 1:
                neur = np.array([int(rng.integers(1, nchannels + 1))])
            else:
                neur = rng.permutation(nchannels)[:net_act[b - 1]] + 1
            neuron_ids.append(neur)
            for nn in neur:
                spike_counts[nn - 1] += 1
        for ch in range(nchannels):
            out["raster"][ch] = np.zeros(spike_counts[ch], dtype=np.int64)
        fill = np.ones(nchannels, dtype=np.int64)
        for b, neur in zip(act_bins, neuron_ids):
            for nn in neur:
                out["raster"][nn - 1][fill[nn - 1] - 1] = b
                fill[nn - 1] += 1
        out["randinfo"] = "Spike Swapped Spike Train (FR not preserved)"
    else:
        raise ValueError("Incorrect spike randomization method selected.")
    return out


# ------------------------------------------------------------- asdf2toraster
def asdf2toraster(asdf2):
    """asdf2toraster.m L55-67. Returns (raster, binSize)."""
    raster = np.zeros((_nchannels(asdf2), _nbins(asdf2)), dtype=float)
    for i, times in enumerate(asdf2["raster"]):
        raster[i, np.asarray(times, dtype=np.int64) - 1] = 1
    return raster, _binsize(asdf2)


# --------------------------------------------------------------------- rebin
def rebin(asdf2, bin_size):
    """rebin.m L63-78."""
    ratio = bin_size / _binsize(asdf2)
    resolution = (10 ** (math.ceil(math.log10(round(ratio))) + 1)) * _EPS
    if abs(round(ratio) - ratio) >= resolution:
        raise ValueError("binSize must be an integer multiple of asdf2.binsize.")
    out = _copy_asdf2(asdf2)
    rebin_factor = 1.0 / round(ratio)
    for i in range(_nchannels(asdf2)):
        out["raster"][i] = np.unique(
            np.ceil(np.asarray(asdf2["raster"][i], dtype=float) * rebin_factor)
            .astype(np.int64))
    out["binsize"] = bin_size
    out["binSize"] = bin_size
    out["nbins"] = int(math.ceil(_nbins(asdf2) * rebin_factor))
    out["nBins"] = out["nbins"]
    return out


# ------------------------------------------------------------------- avprops
def avprops(asdf2, ratio=False, fingerprint=False):
    """avprops.m L79-183. Returns dict with duration, size, shape lists
    (and branchingRatio / fingerPrint when requested)."""
    all_times, all_sites = [], []
    for i, times in enumerate(asdf2["raster"]):
        t = np.asarray(times, dtype=np.int64)
        all_times.append(t)
        all_sites.append(np.full(len(t), i + 1, dtype=np.int64))
    if not all_times or sum(len(t) for t in all_times) == 0:
        raise ValueError("Empty raster; no avalanches detected.")
    all_times = np.concatenate(all_times)
    all_sites = np.concatenate(all_sites)
    order = np.argsort(all_times, kind="stable")
    all_times = all_times[order]
    all_sites = all_sites[order]
    diff_times = np.diff(all_times)
    diff_times = np.where(diff_times == 1, 0, diff_times)
    av_boundaries = np.flatnonzero(diff_times)
    av_boundaries = np.append(av_boundaries, len(all_times) - 1)
    n_avs = len(av_boundaries)

    out = {"duration": np.zeros(n_avs, dtype=np.int64),
           "size": np.zeros(n_avs, dtype=np.int64),
           "shape": [None] * n_avs}
    if fingerprint:
        if len(av_boundaries) == 1:
            max_av_size = int(av_boundaries[0]) + 1
        else:
            first_len = int(av_boundaries[0]) + 1
            other_len = int(np.max(np.diff(av_boundaries))) if len(av_boundaries) > 1 else 0
            max_av_size = max(first_len, other_len)
        out["fingerPrint"] = [None] * max_av_size
    if ratio:
        out["branchingRatio"] = np.zeros(n_avs, dtype=float)

    sorted_events = np.vstack([all_times, all_sites])
    av_start = 0
    for i_av in range(n_avs):
        av_end = int(av_boundaries[i_av])  # inclusive, 0-based
        seg_times = sorted_events[0, av_start:av_end + 1]
        uniq, counts = np.unique(seg_times, return_counts=True)
        out["shape"][i_av] = counts.astype(np.int64)
        out["duration"][i_av] = len(uniq)
        out["size"][i_av] = len(seg_times)
        if fingerprint:
            s = int(out["size"][i_av])
            block = sorted_events[:, av_start:av_end + 1]
            if out["fingerPrint"][s - 1] is None:
                out["fingerPrint"][s - 1] = block[:, :, None]
            else:
                out["fingerPrint"][s - 1] = np.concatenate(
                    [out["fingerPrint"][s - 1], block[:, :, None]], axis=2)
        if ratio:
            shape = out["shape"][i_av].astype(float)
            if len(shape) > 1:
                out["branchingRatio"][i_av] = float(
                    np.sum(shape[1:] / shape[:-1]) / out["duration"][i_av])
            else:
                out["branchingRatio"][i_av] = 0.0
        av_start = av_end + 1
    return out


# --------------------------------------------------------------------- plmle
def plmle(x, xmin=None, xmax=None, tau_range=(1.0, 5.0), precision=1e-3):
    """plmle.m L81-183. Lattice MLE for a doubly truncated power law.
    Returns (tau, xmin, xmax, L_last_grid)."""
    x = np.asarray(x, dtype=float)
    if xmin is None:
        xmin = float(np.min(x))
    if xmax is None:
        xmax = float(np.max(x))
    if math.log10(precision) != round(math.log10(precision)):
        raise ValueError("The precision must be a power of ten.")
    x = x.reshape(-1)
    if np.count_nonzero(np.abs(x - np.round(x)) > 3 * _EPS) > 0:
        data_type = "CONT"
    else:
        data_type = "INTS"
        x = np.round(x)
    z = x[(x >= xmin) & (x <= xmax)]
    n_z = len(z)
    all_z = np.arange(xmin, xmax + 1, dtype=float)
    n_all_z = len(all_z)
    r = xmin / xmax
    n_iterations = int(-math.log10(precision))
    taus = None
    tau_idx = None
    L = None
    for i_iter in range(1, n_iterations + 1):
        spacing = 10.0 ** (-i_iter)
        if i_iter == 1:
            taus = np.arange(tau_range[0], tau_range[1] + 1e-9, spacing)
        else:
            if tau_idx == 0:
                taus = np.arange(taus[0], taus[1] + 1e-9, spacing)
            elif tau_idx == len(taus) - 1:
                taus = np.arange(taus[-2], taus[-1] + 1e-9, spacing)
            else:
                taus = np.arange(taus[tau_idx - 1], taus[tau_idx + 1] + 1e-9,
                                 spacing)
        n_taus = len(taus)
        if data_type == "INTS":
            # L = -log(sum(allZ^-tau)) - (tau/nZ) * sum(log z)
            log_z_sum = float(np.sum(np.log(z))) if n_z else 0.0
            Z = np.sum(all_z[None, :] ** (-taus[:, None]), axis=1)
            L = -np.log(Z) - (taus / n_z) * log_z_sum
        else:
            log_z_sum = float(np.sum(np.log(z))) if n_z else 0.0
            with np.errstate(divide="ignore", invalid="ignore"):
                L = (np.log((taus - 1) / (1 - r ** (taus - 1)))
                     - taus * (1.0 / n_z) * log_z_sum
                     - (1 - taus) * math.log(xmin))
            eq1 = (taus == 1)
            if np.any(eq1):
                L[eq1] = -math.log(math.log(1 / r)) - (1.0 / n_z) * log_z_sum
        tau_idx = int(np.argmax(L))
    return float(taus[tau_idx]), xmin, xmax, L


# ------------------------------------------------------------------ rldecode
def rldecode(lengths, values):
    """rldecode.m L1-28 (Acklam run-length decode)."""
    lengths = np.asarray(lengths)
    values = np.asarray(values)
    keep = lengths > 0
    return np.repeat(values[keep], lengths[keep].astype(np.int64))


# ------------------------------------------------------------------- mymnrnd
_COEFF = (-1.060102688009665, -0.781485955904560)


def mymnrnd(n, p, seed=None, rng=None):
    """mymnrnd.m L60-145. Sequential conditional multinomial draw with
    Poisson/normal approximations for large nTemp. Returns int counts
    in the input order of p."""
    rng = _rng(seed, rng)
    p = np.asarray(p, dtype=float)
    k = len(p)
    order = np.argsort(p, kind="stable")
    sorted_p = p[order]
    unsort_idx = np.argsort(order, kind="stable")
    y = np.zeros(k, dtype=np.int64)
    i_sm = 0
    i_bg = k - 1
    n_temp = int(n)
    renorm = 1.0
    binomial = rng.binomial
    poisson = rng.poisson
    normal = rng.standard_normal
    for _ in range(k - 1):
        if n_temp >= 1000:
            threshold = (2.0 ** _COEFF[1]) * (n_temp ** (_COEFF[0] / math.log2(10)))
            p_bg = sorted_p[i_bg] / renorm
            if threshold <= p_bg <= (1.0 - threshold):
                mu = n_temp * p_bg
                sd = math.sqrt(n_temp * p_bg * (1.0 - p_bg))
                y[i_bg] = int(round(mu + sd * normal()))
                n_temp -= int(y[i_bg])
                renorm -= sorted_p[i_bg]
                i_bg -= 1
            else:
                y[i_sm] = int(poisson(n_temp * sorted_p[i_sm] / renorm))
                n_temp -= int(y[i_sm])
                renorm -= sorted_p[i_sm]
                i_sm += 1
        else:
            y[i_sm] = int(binomial(n_temp, sorted_p[i_sm] / renorm))
            n_temp -= int(y[i_sm])
            renorm -= sorted_p[i_sm]
            i_sm += 1
    y[i_sm] = n_temp
    return y[unsort_idx]


# -------------------------------------------------------------------- pvcalc
def pvcalc(x, tau, xmin=None, xmax=None, n_samples=500, p_crit=1.0,
           likelihood=1e-3, seed=None, rng=None):
    """pvcalc.m L113-293. Returns (p, ks_empirical, sigma_tau, details).
    details: ks_samples (filled prefix), n_done, n_successes, early_stop,
    stop_reason ('success_threshold' | 'likelihood' | 'completed')."""
    rng = _rng(seed, rng)
    x = np.asarray(x, dtype=float).reshape(-1)
    if xmin is None:
        xmin = float(np.min(x))
    if xmax is None:
        xmax = float(np.max(x))
    xmin = float(xmin)
    xmax = float(xmax)
    is_int = len(np.setdiff1d(x, np.floor(x))) == 0
    ks_samples = np.zeros(n_samples, dtype=float)
    sample_tau = np.zeros(n_samples, dtype=float)

    if is_int:
        edges = np.arange(xmin, xmax + 1, dtype=float)
        pdf_x = _histc_int(x, edges)
        n_support = float(np.sum(pdf_x))
        pdf_x = pdf_x / n_support
        pdf_fit = edges ** (-tau)
        pdf_fit = pdf_fit / np.sum(pdf_fit)
        cdf_x = 1.0 - np.cumsum(pdf_x)
        cdf_fit = 1.0 - np.cumsum(pdf_fit)
    else:
        xx = x[(x >= xmin) & (x <= xmax)]
        sorted_x = np.sort(xx)
        cdf_x = (np.arange(1, len(xx) + 1, dtype=float)) / len(xx)
        cdf_fit = ((1 - sorted_x ** (1 - tau)) - (1 - xmin ** (1 - tau))) / \
            ((1 - xmax ** (1 - tau)) - (1 - xmin ** (1 - tau)))
    empirical_ks = float(np.max(np.abs(cdf_x - cdf_fit)))

    success_counts = np.zeros(n_samples, dtype=np.int64)
    n_successes = 0
    this_likelihood = 1.0
    binomial_flag = True
    critical_threshold = n_samples * p_crit
    i_sample = 1  # 1-based, as in the .m
    stop_reason = "completed"
    while i_sample <= n_samples and this_likelihood > likelihood and binomial_flag:
        if is_int:
            x_sample_no = mymnrnd(int(n_support), pdf_fit, rng=rng)
            if p_crit == 1:
                x_sample = rldecode(x_sample_no, edges)
                pdf_sample = _histc_int(x_sample, edges) / n_support
                this_tau = plmle(x_sample, xmin=xmin, xmax=xmax)[0]
                sample_tau[i_sample - 1] = this_tau
            else:
                # Search phase (no refit): histc(rldecode(counts)) is
                # exactly counts, so skip the O(n_support) expand+count.
                # Same integers, same division -> bit-identical pdf_sample
                # and KS; the RNG stream is untouched (mymnrnd is the only
                # consumer). Added Nov 26 for the Allen arm: with
                # n_support ~ 1e6 the expand+count cost ~30 ms/sample x
                # ~200 samples x ~200 candidates dominated the fit.
                pdf_sample = x_sample_no / n_support
            cdf_sample = 1.0 - np.cumsum(pdf_sample)
            cdf_fit_s = cdf_fit
        else:
            x_sample = gendata(len(xx), ("powerlaw", tau), data_type="CONT",
                               xmin=xmin, xmax=xmax, rng=rng)
            if p_crit == 1:
                this_tau = plmle(x_sample, xmin=xmin, xmax=xmax)[0]
                sample_tau[i_sample - 1] = this_tau
            sorted_sample = np.sort(x_sample)
            cdf_sample = (np.arange(1, len(xx) + 1, dtype=float)) / len(xx)
            cdf_fit_s = ((1 - sorted_sample ** (1 - tau)) - (1 - xmin ** (1 - tau))) / \
                ((1 - xmax ** (1 - tau)) - (1 - xmin ** (1 - tau)))
        sample_ks = float(np.max(np.abs(cdf_sample - cdf_fit_s)))
        ks_samples[i_sample - 1] = sample_ks
        if empirical_ks <= sample_ks:
            success_counts[i_sample - 1] = 1
            n_successes += 1
        if n_successes == critical_threshold:
            binomial_flag = False
            stop_reason = "success_threshold"
        if p_crit != 1:
            this_likelihood = 1.0 - float(_stats.binom.cdf(
                critical_threshold - n_successes - 1,
                n_samples - i_sample, p_crit))
            if this_likelihood <= likelihood and binomial_flag:
                stop_reason = "likelihood"
        i_sample += 1

    p = float(np.sum(success_counts)) / n_samples
    if i_sample == n_samples + 1:
        sigma_tau = float(np.std(sample_tau, ddof=1))
    else:
        sigma_tau = float("nan")
    details = {"ks_samples": ks_samples, "n_done": i_sample - 1,
               "n_successes": n_successes, "early_stop": stop_reason != "completed",
               "stop_reason": stop_reason,
               "this_likelihood": this_likelihood}
    return p, empirical_ks, sigma_tau, details


# ------------------------------------------------------------------ plparams
def _plparams_candidate(args):
    """Worker for one support pair: (x, xmin, xmax, n_samples, p_crit,
    likelihood, seed). Returns (xmin, xmax, tau, p, ks, n_done)."""
    x, xmin, xmax, n_samples, p_crit, likelihood, seed = args
    tau = plmle(x, xmin=xmin, xmax=xmax)[0]
    p, ks, _sig, det = pvcalc(x, tau, xmin=xmin, xmax=xmax,
                              n_samples=n_samples, p_crit=p_crit,
                              likelihood=likelihood, seed=seed)
    return (int(xmin), int(xmax), float(tau), float(p), float(ks),
            int(det["n_done"]))


def ranked_support(x):
    """plparams.m L133-155: all non-adjacent unique pairs, ranked by
    (log(xmax/xmin)/log(max ratio))^2 descending. Returns int array
    of shape (n_support, 2) in trial order."""
    unq = np.unique(np.asarray(x))
    pairs = np.array(list(itertools.combinations(unq.tolist(), 2)),
                     dtype=np.int64)
    if len(pairs) == 0:
        return pairs
    succ = {int(v): int(unq[i + 1]) for i, v in enumerate(unq[:-1])}
    keep = np.array([succ.get(int(a), None) != int(b)
                     for a, b in pairs], dtype=bool)
    support = pairs[keep]
    if len(support) == 0:
        return support
    r_inv = support[:, 1].astype(float) / support[:, 0].astype(float)
    ln_r = np.log(r_inv) / math.log(float(np.max(r_inv)))
    rank = ln_r ** 2
    order = np.argsort(-rank, kind="stable")
    return support[order]


def plparams(x, n_samples=500, p_crit=0.2, likelihood=1e-3, seed=None,
             rng=None, n_jobs=1, max_candidates=None, log=None):
    """plparams.m L99-189. Greedy support search + final full pvcalc.
    Returns dict(tau, xmin, xmax, sigmaTau, p, pCrit, ks, accepted,
    ranges_tested, tried=[(xmin, xmax, tau, p, ks, n_done), ...]).
    n_jobs>1 evaluates ranked candidates in batches with per-candidate
    seeds (seed + candidate index); the outcome -- first accepted pair
    in ranked order -- is unchanged, only the RNG stream differs from
    the sequential run (MATLAB's stream is unreproducible in numpy
    either way). log: optional callable(str) for progress lines."""
    x = np.asarray(x)
    n_x = x.size
    x = x.reshape(n_x)
    support = ranked_support(x)
    if len(support) == 0:
        raise ValueError("plparams: fewer than 2 non-adjacent unique values.")
    if max_candidates is not None:
        support = support[:max_candidates]
    tried = []
    xmin = xmax = tau = None
    p = None
    accepted = False
    if n_jobs is None or n_jobs <= 1:
        shared_rng = _rng(seed, rng)
        for idx, (lo, hi) in enumerate(support):
            tau = plmle(x, xmin=float(lo), xmax=float(hi))[0]
            p, _ks, _s, det = pvcalc(
                x, tau, xmin=float(lo), xmax=float(hi), n_samples=n_samples,
                p_crit=p_crit, likelihood=likelihood, rng=shared_rng)
            tried.append((int(lo), int(hi), float(tau), float(p), float(_ks),
                          int(det["n_done"])))
            xmin, xmax = int(lo), int(hi)
            if log is not None:
                log(f"candidate {idx + 1}/{len(support)}: [{xmin},{xmax}] "
                    f"tau={tau:.3f} p={p:.4f} n_done={det['n_done']}")
            if p >= p_crit:
                accepted = True
                break
    else:
        from concurrent.futures import ProcessPoolExecutor
        base_seed = _DEFAULT_SEED if seed is None else seed
        done = 0
        with ProcessPoolExecutor(max_workers=n_jobs) as ex:
            while done < len(support) and not accepted:
                batch = support[done:done + n_jobs]
                jobs = [(x, int(lo), int(hi), n_samples, p_crit, likelihood,
                         base_seed + done + j)
                        for j, (lo, hi) in enumerate(batch)]
                results = list(ex.map(_plparams_candidate, jobs))
                for j, res in enumerate(results):
                    lo, hi, t, pp, kk, nd = res
                    tried.append((lo, hi, t, pp, kk, nd))
                    xmin, xmax, tau, p = lo, hi, t, pp
                    if log is not None:
                        log(f"candidate {done + j + 1}/{len(support)}: "
                            f"[{lo},{hi}] tau={t:.3f} p={pp:.4f} n_done={nd}")
                    if pp >= p_crit:
                        accepted = True
                        break
                done += len(batch)
    # Final full p-value (pvcalc.m, threshold=1): refits every sample,
    # sigmaTau = std of refit taus. NOTE: this call uses its own seed.
    final_seed = (_DEFAULT_SEED if seed is None else seed) + 1000003
    p_full, ks_full, sigma_tau, _det = pvcalc(
        x, tau, xmin=float(xmin), xmax=float(xmax), n_samples=n_samples,
        p_crit=1.0, seed=final_seed)
    return {"tau": float(tau), "xmin": int(xmin), "xmax": int(xmax),
            "sigmaTau": float(sigma_tau), "p": float(p_full),
            "pCrit": float(p_crit), "ks": float(ks_full),
            "accepted": bool(accepted), "ranges_tested": len(tried),
            "tried": tried}


# ---------------------------------------------------------------- avpropvals
def avpropvals(av_prop, prop, n_samples=500, p_crit=0.2, likelihood=1e-3,
               seed=None, n_jobs=1, durmin=None, durmax=None, log=None):
    """avpropvals.m L120-258. prop in {'size','duration','sizgivdur'}.
    Returns a dict; for 'sizgivdur' tau is 1/(sigma nu z)."""
    if prop in ("size", "duration"):
        cells = av_prop if isinstance(av_prop, (list, tuple)) else [av_prop]
        out = []
        for c in cells:
            out.append(plparams(np.asarray(c), n_samples=n_samples,
                                p_crit=p_crit, likelihood=likelihood,
                                seed=seed, n_jobs=n_jobs, log=log))
        return out[0] if len(out) == 1 else out
    if prop == "sizgivdur":
        sizes, durations = np.asarray(av_prop[0], dtype=float), \
            np.asarray(av_prop[1])
        dmin = float(np.min(durations)) if durmin is None else durmin
        dmax = float(np.max(durations)) if durmax is None else durmax
        slope, slope_se, log_coeff = sizegivdurwls(
            sizes, durations, durmin=dmin, durmax=dmax)
        return {"tau": float(slope), "sigmaTau": float(slope_se),
                "logCoeff": float(log_coeff), "durmin": dmin, "durmax": dmax,
                "xmin": None, "xmax": None, "p": None, "pCrit": None,
                "ks": None}
    raise ValueError("Invalid property string")


# -------------------------------------------------------------- sizegivdurwls
def sizegivdurwls(sizes, durations, durmin=None, durmax=None):
    """sizegivdurwls.m L69-180. Returns (1/(sigma nu z), stderr,
    log10 coefficient)."""
    sizes = np.asarray(sizes, dtype=float)
    durations = np.asarray(durations)
    dur_min = float(np.min(durations)) if durmin is None else \
        max(float(np.min(durations)), float(durmin))
    dur_max = float(np.max(durations)) if durmax is None else \
        min(float(np.max(durations)), float(durmax))
    unq_durs = np.unique(durations)
    dur_hist = np.array([np.count_nonzero(durations == d) for d in unq_durs],
                        dtype=float)
    size_giv_dur = np.array([float(np.mean(sizes[durations == d]))
                             for d in unq_durs], dtype=float)
    # .m L: sizeGivDur = sizeGivDur(isfinite(sizeGivDur)) -- drops NaN
    # means WITHOUT dropping the matching durations (latent misalignment).
    n_finite = int(np.count_nonzero(np.isfinite(size_giv_dur)))
    if n_finite != len(size_giv_dur):
        raise ValueError(
            "sizegivdurwls: NaN mean size (as in sizegivdurwls.m, the "
            "isfinite filter would misalign durations and means).")
    size_giv_dur = size_giv_dur[np.isfinite(size_giv_dur)]
    log_unq = np.log10(unq_durs.astype(float))
    log_sgd = np.log10(size_giv_dur)
    i_min = int(np.where(unq_durs == dur_min)[0][0])
    i_max = int(np.where(unq_durs == dur_max)[0][0])
    seg = slice(i_min, i_max + 1)
    X = np.column_stack([log_unq[seg], np.ones(i_max - i_min + 1)])
    y = log_sgd[seg]
    w = dur_hist[seg]
    XtW = X.T * w
    XtWX = XtW @ X
    beta = np.linalg.solve(XtWX, XtW @ y)
    resid = y - X @ beta
    dof = max(len(y) - int(np.linalg.matrix_rank(X)), 1)
    s2 = float(np.sum(w * resid ** 2) / dof)
    cov = s2 * np.linalg.inv(XtWX)
    se = np.sqrt(np.diag(cov))
    return float(beta[0]), float(se[0]), float(beta[1])


# ------------------------------------------------------------------ avgshapes
def avgshapes(shapes, durations, selector=None, *args):
    """avgshapes.m L95-190. selector: None (all), 'limits', 'order',
    'linspace', 'logspace', 'durations', 'cutoffs'. Returns
    (profiles, durations): mean profile per sampled duration, ascending."""
    shapes = list(shapes)
    durations = np.asarray(durations)
    if selector is None:
        target = np.ones(len(durations), dtype=bool)
    elif selector == "limits":
        lo, hi = args[0], args[1]
        target = (durations >= lo) & (durations <= hi)
    elif selector == "order":
        magnitude = args[0]
        unq = np.unique(durations)
        counts = np.array([np.count_nonzero(durations == d) for d in unq])
        if np.isscalar(magnitude):
            lo, hi = 10 ** magnitude, 10 ** (magnitude + 1)
        else:
            lo, hi = 10 ** min(magnitude), 10 ** max(magnitude)
        keep = (counts >= lo) & (counts < hi)
        target = np.isin(durations, unq[keep])
    elif selector == "linspace":
        lo, hi, n = args[0], args[1], args[2]
        target = np.isin(durations,
                          np.round(np.linspace(lo, hi, n)).astype(int))
    elif selector == "logspace":
        x, lo, hi = args[0], args[1], args[2]
        target = np.isin(durations, (x ** np.arange(lo, hi + 1)).astype(int))
    elif selector == "durations":
        target = np.isin(durations, np.asarray(args[0]))
    elif selector == "cutoffs":
        lo, thresh = args[0], args[1]
        unq = np.unique(durations)
        counts = np.array([np.count_nonzero(durations == d) for d in unq])
        keep = (unq >= lo) & (counts >= thresh)
        target = np.isin(durations, unq[keep])
    else:
        raise ValueError(f"Unknown avgshapes selector {selector!r}")
    sampled_shapes = [shapes[i] for i in np.flatnonzero(target)]
    sampled_durs = durations[target]
    profiles, durs = [], []
    for d in np.unique(sampled_durs):
        block = np.array([np.asarray(s, dtype=float)
                          for s, dd in zip(sampled_shapes, sampled_durs)
                          if dd == d])
        profiles.append(np.mean(block, axis=0))
        durs.append(int(d))
    return profiles, durs


# ------------------------------------------------------------ avshapecollapse
def avshapecollapse(avg_shapes, precision=1e-3, bounds=(0.0, 4.0),
                    n_interp_points=1000):
    """avshapecollapse.m L99-245. Returns dict with sigmaNuZInv,
    secondDrv, range/errors per iteration, coeffs, best_error,
    avg_scaled_shape."""
    profiles = [np.asarray(p, dtype=float) for p in avg_shapes]
    n_avs = len(profiles)
    if n_avs == 0:
        raise ValueError("avshapecollapse: no average shapes.")
    n_iter = int(-math.log10(precision))
    if n_iter != round(n_iter):
        raise ValueError("precision must be a power of ten")
    u = np.linspace(0.0, 1.0, n_interp_points)
    interp = np.array([np.interp(u, np.linspace(0.0, 1.0, len(p)), p)
                       for p in profiles])  # (n_avs, n_pts)
    durs = np.array([len(p) for p in profiles], dtype=float)
    bounds = [float(bounds[0]), float(bounds[1])]
    ranges, errors = [], []
    scaled_last = None
    grid_last = None
    best = float("nan")
    for i_iter in range(1, n_iter + 1):
        step = 10.0 ** (-i_iter)
        grid = np.arange(bounds[0], bounds[1] + 1e-9, step)
        ranges.append(grid.copy())
        # scaled[n_prof, n_exp, n_pts] = interp * T^(1-g)
        scaled = interp[:, None, :] * (
            durs[:, None, None] ** (1.0 - grid[None, :, None]))
        var = np.var(scaled, axis=0, ddof=1)  # (n_exp, n_pts), MATLAB var
        span = scaled.max(axis=(0, 2)) - scaled.min(axis=(0, 2))
        with np.errstate(invalid="ignore", divide="ignore"):
            err = np.mean(var, axis=1) / (span ** 2)
        errors.append(err.copy())
        best_idx = int(np.nanargmin(err)) if np.any(np.isfinite(err)) \
            else int(np.argmin(err))
        best = float(grid[best_idx])
        if i_iter < n_iter:
            bounds = [best - 10.0 ** (1 - i_iter),
                      best + 10.0 ** (1 - i_iter)]
        scaled_last = scaled
        grid_last = grid
    best_idx = int(np.argmin(errors[-1]))
    best = float(grid_last[best_idx])
    avg_scaled = np.mean(scaled_last[:, best_idx, :], axis=0)
    coeffs = np.polyfit(u, avg_scaled, 2)
    return {"sigmaNuZInv": best, "secondDrv": float(2.0 * coeffs[0]),
            "range": ranges, "errors": errors, "coeffs": coeffs,
            "best_error": float(errors[-1][best_idx]),
            "avg_scaled_shape": avg_scaled}


# --------------------------------------------------------- avshapecollapsestd
def avshapecollapsestd(avg_shapes, precision=1e-3, bounds=(0.0, 4.0),
                      n_interp_points=1000, sample_size=None, n_trials=None,
                      seed=None, rng=None):
    """avshapecollapsestd.m L77-136. Subsample WITHOUT replacement,
    half the shapes, up to 100 trials. Returns (std, trial_values)."""
    rng = _rng(seed, rng)
    n_shapes = len(avg_shapes)
    if sample_size is None:
        sample_size = int(math.floor(n_shapes / 2.0 + 0.5))  # MATLAB round
    if n_trials is None:
        n_trials = min(math.comb(n_shapes, sample_size), 100)
    vals = []
    for i_trial in range(1, n_trials + 1):
        if sample_size == 1:
            idx = [i_trial - 1]
        else:
            idx = sorted(rng.permutation(n_shapes)[:sample_size].tolist())
        sub = [avg_shapes[i] for i in idx]
        vals.append(avshapecollapse(
            sub, precision=precision, bounds=bounds,
            n_interp_points=n_interp_points)["sigmaNuZInv"])
    return float(np.std(np.array(vals), ddof=1)), vals


# ----------------------------------------------------------------- brestimate
def brestimate(asdf2, actrange=None, delayrange=None, seed=None):
    """brestimate.m L68-131 (Wilting-Priesemann MR estimator).
    Returns (br, slopevals, brsimple, amplitude)."""
    nbins = _nbins(asdf2)
    nchannels = _nchannels(asdf2)
    act = np.zeros(nbins, dtype=float)
    for times in asdf2["raster"]:
        act[np.asarray(times, dtype=np.int64) - 1] += 1
    if actrange is None:
        actrange = np.arange(0, nchannels + 1)
    actrange = np.asarray(actrange)

    def _slope(at, at_k):
        keep = np.isin(at, actrange)
        a, b = at[keep], at_k[keep]
        return float(np.polyfit(a, b, 1)[0])

    brsimple = _slope(act[:-1], act[1:])
    if delayrange is None:
        delayrange = np.arange(1, 101)
    delayrange = np.asarray(delayrange)
    slopevals = np.array([_slope(act[:nbins - int(k)], act[int(k):])
                          for k in delayrange], dtype=float)

    def _resid(p, xd, yd):
        return p[1] * (p[0] ** xd) - yd

    sol = _least_squares(_resid, np.array([1.0, 1.0]), args=(delayrange, slopevals))
    br = float(sol.x[0])
    return br, slopevals, brsimple, float(sol.x[1])


# --------------------------------------------------------------------- pldist
def pldist(n_start, infimum=1, supremum=None, slope=1.5, lambda_=0.025,
           dist_type="non-truncated", xmin=None, xmax=None):
    """pldist.m L78-173. Deterministic (rounded) pdf -> rldecode."""
    if supremum is None:
        supremum = 10 ** (math.ceil(math.log10(n_start)) + 1)
    xs = np.arange(infimum, supremum + 1, dtype=float)
    if dist_type == "non-truncated":
        pdf = np.round(n_start * xs ** (-slope))
    elif dist_type == "truncated above":
        assert xmax < supremum, "xmax must be strictly less than supremum."
        c1 = n_start
        c2 = n_start * (xmax ** (-slope) / math.exp(-lambda_ * xmax))
        pdf = np.round(np.concatenate([
            c1 * np.arange(infimum, xmax + 1, dtype=float) ** (-slope),
            c2 * np.exp(-lambda_ * np.arange(xmax + 1, supremum + 1, dtype=float))]))
    elif dist_type == "truncated below":
        assert xmin > infimum, "xmin must be strictly greater than infimum."
        c1 = n_start * (xmin ** (-slope) / math.exp(-lambda_ * xmin))
        c2 = n_start
        pdf = np.round(np.concatenate([
            c1 * np.exp(-lambda_ * np.arange(infimum, xmin, dtype=float)),
            c2 * np.arange(xmin, supremum + 1, dtype=float) ** (-slope)]))
    elif dist_type == "double truncated":
        assert xmin > infimum, "xmin must be strictly greater than infimum."
        assert xmax < supremum, "xmax must be strictly less than supremum."
        c1 = n_start * (xmin ** (-slope) / math.exp(-lambda_ * xmin))
        c2 = n_start
        c3 = n_start * (xmax ** (-slope) / math.exp(-lambda_ * xmax))
        pdf = np.round(np.concatenate([
            c1 * np.exp(-lambda_ * np.arange(infimum, xmin, dtype=float)),
            c2 * np.arange(xmin, xmax + 1, dtype=float) ** (-slope),
            c3 * np.exp(-lambda_ * np.arange(xmax + 1, supremum + 1, dtype=float))]))
    else:
        raise ValueError(f"Unknown dist_type {dist_type!r}")
    return rldecode(pdf.astype(np.int64), xs.astype(np.int64))


# -------------------------------------------------------------------- gendata
def gendata(n, distribution, data_type="INT", infimum=1, supremum=100,
            xmin=1, xmax=np.inf, seed=None, rng=None):
    """gendata.m L96-238. distribution: ('exponential', lam) /
    ('lognormal', (mu, sigma)) / ('powerlaw', tau) /
    ('truncated_powerlaw', (tau, lam, xmin, xmax)) /
    ('exp_powerlaw', (tau, lam)). Returns (x, x_vals, pdf) for INT,
    x (array) for CONT to mirror the .m's single-output use in pvcalc;
    callers needing pdf use the 3-tuple form via gendata_full."""
    rng = _rng(seed, rng)
    kind = distribution[0]
    if data_type == "INT":
        x_vals = np.arange(infimum, supremum + 1, dtype=float)
        n_x = len(x_vals)
        if kind == "exponential":
            pdf = np.exp(-distribution[1] * x_vals)
        elif kind == "lognormal":
            mu, sigma = distribution[1]
            pdf = (1.0 / x_vals) * np.exp(-(np.log(x_vals) - mu) ** 2 / (2 * sigma ** 2))
        elif kind == "powerlaw":
            pdf = x_vals ** (-distribution[1])
        elif kind == "truncated_powerlaw":
            tau, lam, lo, hi = distribution[1]
            pdf = np.zeros(n_x)
            for xi in range(infimum, lo):
                pdf[xi - infimum] = (lo ** (-tau) / math.exp(-lam * lo)) * math.exp(-lam * xi)
            for xi in range(lo, hi + 1):
                pdf[xi - infimum] = xi ** (-tau)
            for xi in range(hi + 1, supremum + 1):
                pdf[xi - infimum] = (hi ** (-tau) / math.exp(-lam * hi)) * math.exp(-lam * xi)
        elif kind == "exp_powerlaw":
            tau, lam = distribution[1]
            pdf = np.exp(-lam * x_vals) * (x_vals ** (-tau))
        else:
            raise ValueError(f"Unknown distribution {kind!r}")
        pdf = pdf / np.sum(pdf)
        counts = mymnrnd(n, pdf, rng=rng)
        x = np.zeros(n, dtype=np.int64)
        idx = 0
        for xi in range(n_x):
            c = int(counts[xi])
            x[idx:idx + c] = int(x_vals[xi])
            idx += c
        return x
    # CONT
    u = rng.random(n)
    if kind == "exponential":
        lam = distribution[1]
        a = 1 - math.exp(-lam)
        u = (1 - a) * u + a
        return -(1.0 / lam) * np.log(1 - u)
    if kind == "lognormal":
        raise NotImplementedError("Continuous lognormal distribution not currently available")
    if kind == "powerlaw":
        tau = distribution[1]
        if tau <= 1:
            raise ValueError("tau must be greater than 1")
        a = 1 - xmin ** (1 - tau)
        b = 1 - xmax ** (1 - tau)
        u = (b - a) * u + a
        return np.exp(np.log(1 - u) / (1 - tau))
    if kind == "truncated_powerlaw":
        raise NotImplementedError("Continuous truncated powerlaw distribution not currently available")
    if kind == "exp_powerlaw":
        raise NotImplementedError("Continuous exponentially modified distribution not currently available")
    raise ValueError(f"Unknown distribution {kind!r}")


# -------------------------------------------------------------------- cbmodel
def cbmodel(p, method="seed", n_nodes=100, t=10 ** 6, delaydecay=2,
            spontp=None, n_sub=None, seed=None, rng=None):
    """cbmodel.m L81-294. Critical branching model on a toroidal square
    lattice. Returns an asdf2 dict (binsize 1). NOTE: as in the .m,
    nchannels is set to nNodes even when subsampled."""
    rng = _rng(seed, rng)
    if spontp is None:
        spontp = 1.0 / (n_nodes ** 2)
    if n_sub is None:
        n_sub = n_nodes
    n_nodes = int(math.ceil(math.sqrt(n_nodes)) ** 2)
    n_side = int(math.sqrt(n_nodes))
    con_mat = np.zeros((n_nodes, n_nodes), dtype=float)
    for node in range(1, n_nodes + 1):  # 1-based, as in the .m
        i = (node - 1) % n_side + 1
        j = (node - 1) // n_side + 1

        def _sub(ii, jj):
            return (jj - 1) * n_side + ii  # 1-based linear index

        for ii, jj in [(n_side if i == 1 else i - 1, j),
                       (1 if i == n_side else i + 1, j),
                       (i, n_side if j == 1 else j - 1),
                       (i, 1 if j == n_side else j + 1)]:
            con_mat[_sub(ii, jj) - 1, node - 1] = 1.0
    prob_conv = np.zeros(5)
    for k in range(1, 5):
        prob_conv[k] = prob_conv[k - 1] + p - prob_conv[k - 1] * p
    raster = np.zeros((n_sub, t), dtype=bool)
    dp = np.arange(1, 1001, dtype=float) ** (-delaydecay)
    dp = np.cumsum(dp / np.sum(dp))

    def _probs(prev):
        return prob_conv[(con_mat @ prev.astype(int)).astype(int)]

    if n_nodes == n_sub:
        if method == "seed":
            i_t = 2  # 1-based MATLAB time index; col i_t-1 (0-based)
            delay_flag = 0
            while i_t <= t:
                if not np.any(raster[:, i_t - 2]):
                    if delay_flag == 0:
                        raster[int(rng.integers(0, n_nodes)), i_t - 1] = True
                        i_t += 1
                    else:  # delay jump (already waited 1 step)
                        i_t += int(np.count_nonzero(dp < rng.random()))
                        delay_flag = 0
                else:
                    raster[:, i_t - 1] = (rng.random(n_nodes)
                                          < _probs(raster[:, i_t - 2]))
                    delay_flag = 1
                    i_t += 1
        elif method == "spont":
            i_t = 2
            while i_t <= t:
                raster[:, i_t - 1] = (rng.random(n_nodes)
                                      < _probs(raster[:, i_t - 2]))
                raster[rng.random(n_nodes) < spontp, i_t - 1] = True
                i_t += 1
        else:
            raise ValueError("Improper method chosen.")
    else:  # nNodes > nSub: simulate full network, record subsample
        sub_list = np.sort(rng.permutation(n_nodes)[:n_sub])
        wn_past = np.zeros(n_nodes, dtype=bool)
        wn_now = np.zeros(n_nodes, dtype=bool)
        if method == "seed":
            i_t = 2
            delay_flag = 0
            while i_t <= t:
                if not np.any(wn_past):
                    if delay_flag == 0:
                        wn_now = wn_now.copy()
                        wn_now[int(rng.integers(0, n_nodes))] = True
                        raster[:, i_t - 1] = wn_now[sub_list]
                        wn_past = wn_now.copy()
                        i_t += 1
                    else:
                        i_t += int(np.count_nonzero(dp < rng.random()))
                        delay_flag = 0
                else:
                    wn_now = rng.random(n_nodes) < _probs(wn_past)
                    raster[:, i_t - 1] = wn_now[sub_list]
                    wn_past = wn_now.copy()
                    delay_flag = 1
                    i_t += 1
        elif method == "spont":
            prob_conv_sp = prob_conv.copy()
            prob_conv_sp[0] = spontp
            i_t = 2
            while i_t <= t:
                wn_now = rng.random(n_nodes) < \
                    prob_conv_sp[(con_mat @ wn_past.astype(int)).astype(int)]
                raster[:, i_t - 1] = wn_now[sub_list]
                wn_past = wn_now.copy()
                i_t += 1
        else:
            raise ValueError("Improper method chosen.")
    return {
        "raster": [np.flatnonzero(raster[i, :]).astype(np.int64) + 1
                   for i in range(n_sub)],
        "binsize": 1, "binSize": 1,
        "nbins": int(t), "nBins": int(t),
        "nchannels": int(n_nodes), "nChannels": int(n_nodes),
        "expsys": "CBModel", "expSys": "CBModel",
        "datatype": "Spikes", "dataType": "Spikes",
        "dataID": "ModelX", "dataid": "ModelX",
    }
