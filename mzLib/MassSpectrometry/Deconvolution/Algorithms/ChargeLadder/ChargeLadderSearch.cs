#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;

namespace MassSpectrometry
{
    /// <summary>Settings for <see cref="ChargeLadderSearch"/>.</summary>
    /// <param name="RelativeTolerance">How far (as a fraction of m/z) a peak may sit from a charge state's predicted m/z.
    /// Unresolved charge-state apexes scatter by about 1–17 Da per charge state at 20–50 kDa (CSD A2), a few hundred ppm.</param>
    /// <param name="MinCharges">A species needs peaks at this many distinct charge states.</param>
    /// <param name="MaxNullProbability">A series is kept only if this many or more hits, within its charge range, are this
    /// unlikely by chance given the peak density around its charge states (binomial tail).</param>
    /// <param name="LocalDensityHalfWindow">The null's peak density at a predicted m/z is (peaks within ± this many Th + 1)
    /// over twice it, so crowded regions (the high charge states of many species) are harder to pass. CSD engine v2.</param>
    internal sealed record ChargeLadderOptions(int MinCharge, int MaxCharge, double MinMass, double MaxMass,
        double RelativeTolerance, int MinCharges, double MaxNullProbability = 1e-6, double LocalDensityHalfWindow = 10);

    /// <summary>One species found as a charge series: its average mass, charge range and the peaks it explains.</summary>
    /// <param name="LogNullProbability">Natural log of the chance of so many hits in its charge range from peaks placed at
    /// random with the spectrum's density.</param>
    internal sealed record LadderHypothesis(double AverageMass, int MinCharge, int MaxCharge,
        IReadOnlyList<(int Charge, int PeakIndex)> Matches, double ExplainedIntensity, int MissingInteriorCharges, double Score,
        double LogNullProbability);

    /// <summary>
    /// Finds species in isotopically unresolved MS1 centroids from their charge-state series alone.
    /// </summary>
    /// <remarks>
    /// <para>
    /// 1. <b>Votes.</b> Every centroid at m/z x votes, for each allowed charge z, for the neutral mass z·(x − p), with its
    /// intensity, into a histogram of ln mass whose bin width is the relative tolerance. A species' charge states all vote
    /// for the same bin.
    /// </para>
    /// <para>
    /// 2. <b>Candidates.</b> Local maxima of the vote (summed over neighbouring bins) supported by at least
    /// <see cref="ChargeLadderOptions.MinCharges"/> distinct charges.
    /// </para>
    /// <para>
    /// 3. <b>Refinement.</b> For each candidate, the strongest peak within tolerance of each charge state's predicted m/z;
    /// the mass is re-estimated as the intensity-weighted mean of z·(x − p) over those peaks, twice.
    /// </para>
    /// <para>
    /// 4. <b>Selection by successive subtraction.</b> A series is scored against a smooth (log-quadratic) charge
    /// distribution fitted to it: Σ 2·min(observed, fitted) − fitted over its charge range, so charge states the fit
    /// predicts but the spectrum lacks count against it. The best series is accepted and its fitted intensities removed;
    /// the rest are refined and scored again on what remains. A harmonic 2M predicts empty odd charges, M/2 explains only
    /// half the series, and once the true species is removed neither has peaks left. A true species sharing peaks with
    /// another keeps its own share.
    /// </para>
    /// <para>
    /// 5. <b>Significance.</b> A series needs at least <see cref="ChargeLadderOptions.MinCharges"/> charge states and a
    /// binomial null probability (hits in its charge range from peaks scattered at the local peak density, v2) below
    /// <see cref="ChargeLadderOptions.MaxNullProbability"/>.
    /// </para>
    /// </remarks>
    internal sealed class ChargeLadderSearch
    {
        private readonly ChargeLadderOptions _options;

        public ChargeLadderSearch(ChargeLadderOptions options)
        {
            if (options.MinCharge < 1 || options.MaxCharge < options.MinCharge)
                throw new ArgumentException("Charge range must satisfy 1 ≤ MinCharge ≤ MaxCharge.", nameof(options));
            if (!(options.MinMass > 0) || options.MaxMass <= options.MinMass)
                throw new ArgumentException("Mass range must satisfy 0 < MinMass < MaxMass.", nameof(options));
            if (!(options.RelativeTolerance > 0))
                throw new ArgumentException("The relative tolerance must be positive.", nameof(options));
            _options = options;
        }

        public List<LadderHypothesis> Find(double[] mz, double[] intensity)
        {
            ArgumentNullException.ThrowIfNull(mz);
            ArgumentNullException.ThrowIfNull(intensity);
            if (mz.Length != intensity.Length) throw new ArgumentException("m/z and intensity arrays differ in length.");
            if (mz.Length == 0) return new List<LadderHypothesis>();

            // Selection by successive subtraction: take the best-explained series, remove its fitted intensities, and score
            // the rest again on what remains. A harmonic loses because it predicts charge states that are empty; a true
            // species sharing peaks with another keeps its own once the other's share is removed.
            var candidates = Candidates(mz, intensity);
            double maxLog = Math.Log(_options.MaxNullProbability);
            var residual = (double[])intensity.Clone();
            var accepted = new List<LadderHypothesis>();

            // Each candidate's refinement depends only on the peaks its charge windows looked at, so it is recomputed only
            // when one of those peaks changed; the selection is identical to refining every candidate every round.
            var cached = new LadderHypothesis?[candidates.Count];
            var touched = new HashSet<int>[candidates.Count];
            var dirty = Enumerable.Repeat(true, candidates.Count).ToArray();
            for (int round = 0; round < MaxSpecies; round++)
            {
                LadderHypothesis? best = null;
                for (int c = 0; c < candidates.Count; c++)
                {
                    if (dirty[c])
                    {
                        touched[c] = new HashSet<int>();
                        cached[c] = Refine(candidates[c], mz, residual, touched[c]);
                        dirty[c] = false;
                    }
                    var h = cached[c];
                    if (h == null || h.LogNullProbability > maxLog || h.Score <= 0) continue;
                    if (accepted.Any(a => Math.Abs(a.AverageMass - h.AverageMass) <= _options.RelativeTolerance * a.AverageMass)) continue;
                    if (best == null || h.Score > best.Score) best = h;
                }
                if (best == null) break;
                accepted.Add(best);
                // Remove what the species explains; a peak left with under a twentieth of its intensity is spent.
                var fit = Fit(best, residual);
                var changed = new HashSet<int>();
                for (int k = 0; k < best.Matches.Count; k++)
                {
                    int i = best.Matches[k].PeakIndex;
                    double before = residual[i];
                    residual[i] = Math.Max(0, residual[i] - fit[k]);
                    if (residual[i] < 0.05 * intensity[i]) residual[i] = 0;
                    if (residual[i] != before) changed.Add(i);
                }
                for (int c = 0; c < candidates.Count; c++)
                    if (!dirty[c] && touched[c] != null && touched[c].Overlaps(changed)) dirty[c] = true;
            }
            return accepted;
        }

        private const int MaxSpecies = 500;

        /// <summary>
        /// The same selection without the refinement cache: every candidate is refined again every round. Kept as the
        /// reference the cached <see cref="Find"/> is tested against.
        /// </summary>
        internal List<LadderHypothesis> FindWithoutCache(double[] mz, double[] intensity,
            List<(LadderHypothesis Accepted, List<LadderHypothesis> Contenders)>? trace = null)
        {
            if (mz.Length == 0) return new List<LadderHypothesis>();
            var candidates = Candidates(mz, intensity);
            double maxLog = Math.Log(_options.MaxNullProbability);
            var residual = (double[])intensity.Clone();
            var accepted = new List<LadderHypothesis>();
            for (int round = 0; round < MaxSpecies; round++)
            {
                LadderHypothesis? best = null;
                var contenders = trace == null ? null : new List<LadderHypothesis>();
                foreach (double m in candidates)
                {
                    var h = Refine(m, mz, residual, null);
                    if (h == null || h.LogNullProbability > maxLog || h.Score <= 0) continue;
                    if (accepted.Any(a => Math.Abs(a.AverageMass - h.AverageMass) <= _options.RelativeTolerance * a.AverageMass)) continue;
                    contenders?.Add(h);
                    if (best == null || h.Score > best.Score) best = h;
                }
                if (best == null) break;
                accepted.Add(best);
                trace?.Add((best, contenders!.OrderByDescending(c => c.Score).Take(6).ToList()));
                var fit = Fit(best, residual);
                for (int k = 0; k < best.Matches.Count; k++)
                {
                    int i = best.Matches[k].PeakIndex;
                    residual[i] = Math.Max(0, residual[i] - fit[k]);
                    if (residual[i] < 0.05 * intensity[i]) residual[i] = 0;
                }
            }
            return accepted;
        }

        /// <summary>Every refined, significant hypothesis on the unsubtracted spectrum, best first (diagnostics and tests).</summary>
        internal List<LadderHypothesis> Hypotheses(double[] mz, double[] intensity)
        {
            double maxLog = Math.Log(_options.MaxNullProbability);
            return Candidates(mz, intensity).Select(m => Refine(m, mz, intensity, null)).Where(h => h != null).Select(h => h!)
                .Where(h => h.LogNullProbability <= maxLog)
                .OrderByDescending(h => h.Score).ToList();
        }

        /// <summary>
        /// A smooth charge distribution through the series: weighted least squares of ln intensity on (1, z, z²), weights the
        /// intensities. Returns the fitted intensity at each match (in match order), capped at what is observed. When the
        /// fit is not a peaked (concave) curve, the observed intensities stand in.
        /// </summary>
        private static double[] Fit(LadderHypothesis h, double[] intensity)
        {
            var own = OwnIntensities(h, intensity);
            var c = SmoothCoefficients(own);
            return h.Matches.Select(m =>
            {
                double obs = own[m.Charge];
                return c == null ? obs : Math.Min(obs, Math.Exp(c.Value.A + c.Value.B * m.Charge + c.Value.C * m.Charge * m.Charge));
            }).ToArray();
        }

        /// <summary>
        /// Each matched charge state's intensity, capped at the larger of its nearest matched neighbours (within two
        /// charges on each side). Where another series lands on every other charge state of this one (a true 2M's even
        /// charges fall on M's peaks), those positions alternate high and low; the cap keeps only what this series' own
        /// neighbours support, so it is neither ranked nor subtracted on the other species' signal. A series with single
        /// gaps (neighbours two apart) is unaffected. CSD engine v1.
        /// </summary>
        private static Dictionary<int, double> OwnIntensities(LadderHypothesis h, double[] intensity)
        {
            var obs = h.Matches.ToDictionary(m => m.Charge, m => intensity[m.PeakIndex]);
            var own = new Dictionary<int, double>(obs.Count);
            foreach (var (z, o) in obs)
            {
                double left = obs.TryGetValue(z - 1, out var l1) ? l1 : obs.TryGetValue(z - 2, out var l2) ? l2 : double.NaN;
                double right = obs.TryGetValue(z + 1, out var r1) ? r1 : obs.TryGetValue(z + 2, out var r2) ? r2 : double.NaN;
                double cap = double.IsNaN(left) ? (double.IsNaN(right) ? o : right) : double.IsNaN(right) ? left : Math.Max(left, right);
                own[z] = Math.Min(o, cap);
            }
            return own;
        }

        private static (double A, double B, double C)? SmoothCoefficients(Dictionary<int, double> own)
        {
            if (own.Count < 3) return null;
            // Normal equations for ln y = a + b z + c z², weighted by y.
            double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, t0 = 0, t1 = 0, t2 = 0;
            foreach (var (z, y) in own)
            {
                if (!(y > 0)) continue;
                double w = y, l = Math.Log(y), zz = z;
                s0 += w; s1 += w * zz; s2 += w * zz * zz; s3 += w * zz * zz * zz; s4 += w * zz * zz * zz * zz;
                t0 += w * l; t1 += w * zz * l; t2 += w * zz * zz * l;
            }
            double det = s0 * (s2 * s4 - s3 * s3) - s1 * (s1 * s4 - s3 * s2) + s2 * (s1 * s3 - s2 * s2);
            if (!(Math.Abs(det) > 1e-300)) return null;
            double a = (t0 * (s2 * s4 - s3 * s3) - s1 * (t1 * s4 - s3 * t2) + s2 * (t1 * s3 - s2 * t2)) / det;
            double b = (s0 * (t1 * s4 - t2 * s3) - t0 * (s1 * s4 - s3 * s2) + s2 * (s1 * t2 - t1 * s2)) / det;
            double cc = (s0 * (s2 * t2 - s3 * t1) - s1 * (s1 * t2 - s3 * t0) + t0 * (s1 * s3 - s2 * s2)) / det;
            return cc < 0 ? (a, b, cc) : null;
        }

        /// <summary>
        /// The score of a series: Σ over its charge range of 2·min(observed, fitted) − fitted. A charge state the smooth
        /// distribution predicts but the spectrum lacks counts against the series by its predicted intensity, so a
        /// harmonic (2M predicting empty odd charges) scores low. Without a peaked fit, explained × fraction present.
        /// </summary>
        private static double SmoothScore(LadderHypothesis h, double[] intensity)
        {
            var observed = OwnIntensities(h, intensity);
            var c = SmoothCoefficients(observed);
            if (c == null)
                return observed.Values.Sum() * h.Matches.Count / (h.MaxCharge - h.MinCharge + 1);
            double score = 0;
            for (int z = h.MinCharge; z <= h.MaxCharge; z++)
            {
                double f = Math.Exp(c.Value.A + c.Value.B * z + c.Value.C * z * z);
                double o = observed.TryGetValue(z, out var v) ? v : 0;
                score += 2 * Math.Min(o, f) - f;
            }
            return score;
        }

        /// <summary>Masses at local maxima of the charge-series vote that enough distinct charges support.</summary>
        private List<double> Candidates(double[] mz, double[] intensity)
        {
            double delta = _options.RelativeTolerance;
            double lnMin = Math.Log(_options.MinMass);
            int bins = (int)Math.Ceiling((Math.Log(_options.MaxMass) - lnMin) / delta) + 1;
            var vote = new double[bins];
            var massVote = new double[bins]; // intensity × mass, so a candidate sits at the masses that voted, not a bin centre
            var charges = new HashSet<int>[bins];

            for (int i = 0; i < mz.Length; i++)
            {
                if (!(intensity[i] > 0)) continue;
                for (int z = _options.MinCharge; z <= _options.MaxCharge; z++)
                {
                    double mass = z * (mz[i] - Constants.ProtonMass);
                    if (mass < _options.MinMass || mass > _options.MaxMass) continue;
                    int b = (int)((Math.Log(mass) - lnMin) / delta);
                    vote[b] += intensity[i];
                    massVote[b] += intensity[i] * mass;
                    (charges[b] ??= new HashSet<int>()).Add(z);
                }
            }

            // A candidate is a local maximum of the raw vote (ties resolved to the lower bin); its support and mass are
            // taken over it and its two neighbours, so a series straddling a bin edge still counts as one.
            var found = new List<double>();
            for (int b = 1; b < bins - 1; b++)
            {
                if (!(vote[b] > 0) || vote[b] < vote[b - 1] || vote[b] <= vote[b + 1]) continue;
                int distinct = Enumerable.Range(b - 1, 3).Where(k => charges[k] != null).SelectMany(k => charges[k]).Distinct().Count();
                if (distinct < _options.MinCharges) continue;
                double w = vote[b - 1] + vote[b] + vote[b + 1];
                found.Add((massVote[b - 1] + massVote[b] + massVote[b + 1]) / w);
            }
            return found;
        }

        /// <summary>The series a candidate mass explains: the strongest peak near each charge state, and the refined mass.</summary>
        /// <param name="touched">When given, collects every peak any charge window looked at, so a caller can tell
        /// whether the result can change after peaks are modified.</param>
        private LadderHypothesis? Refine(double mass, double[] mz, double[] intensity, HashSet<int>? touched)
        {
            List<(int Charge, int PeakIndex)> matches = new();
            for (int iteration = 0; iteration < 3; iteration++)
            {
                matches = Match(mass, mz, intensity, touched);
                if (matches.Count < _options.MinCharges) return null;
                double w = matches.Sum(m => intensity[m.PeakIndex]);
                mass = matches.Sum(m => intensity[m.PeakIndex] * m.Charge * (mz[m.PeakIndex] - Constants.ProtonMass)) / w;
            }

            int zLo = matches.Min(m => m.Charge), zHi = matches.Max(m => m.Charge);
            int missing = (zHi - zLo + 1) - matches.Count;
            double explained = matches.Sum(m => intensity[m.PeakIndex]);
            var hypothesis = new LadderHypothesis(mass, zLo, zHi, matches, explained, missing, 0,
                LogNullProbability(mass, zLo, zHi, matches.Count, mz));
            return hypothesis with { Score = SmoothScore(hypothesis, intensity) };
        }

        /// <summary>
        /// ln P(at least k hits among the L = zHi − zLo + 1 charge windows) if peaks were scattered at random with the local
        /// density: each window of width 2·tolerance·(m/z) holds a peak with probability 1 − exp(−ρ·width), where ρ is the
        /// peak density within ± <see cref="ChargeLadderOptions.LocalDensityHalfWindow"/> Th of the window (plus one peak, so
        /// an empty neighbourhood is not taken as zero density); the mean of those probabilities over the run is the binomial p.
        /// </summary>
        private double LogNullProbability(double mass, int zLo, int zHi, int k, double[] mz)
        {
            int n = zHi - zLo + 1;
            double halfWindow = _options.LocalDensityHalfWindow;
            // v3: the series' own isotope envelope (±3σ of the averagine mass spread, σ ≈ 0.0232·√M Da, at that charge) is
            // not crowding; only the rest of the neighbourhood is counted.
            double ownMass = 3 * 0.0232 * Math.Sqrt(mass);
            double p = 0;
            for (int z = zLo; z <= zHi; z++)
            {
                double target = mass / z + Constants.ProtonMass;
                double own = Math.Min(halfWindow * 0.9, ownMass / z + _options.RelativeTolerance * target);
                int count = (LowerBound(mz, target - own) - LowerBound(mz, target - halfWindow))
                          + (LowerBound(mz, target + halfWindow) - LowerBound(mz, target + own));
                double density = (count + 1) / (2 * (halfWindow - own));
                p += 1 - Math.Exp(-density * 2 * _options.RelativeTolerance * target);
            }
            p = Math.Clamp(p / n, 1e-12, 1 - 1e-12);
            // log-sum-exp over the upper tail, so tiny probabilities keep their precision
            double max = double.NegativeInfinity;
            var terms = new double[n - k + 1];
            for (int j = k; j <= n; j++) { terms[j - k] = MathNet.Numerics.Distributions.Binomial.PMFLn(p, n, j); max = Math.Max(max, terms[j - k]); }
            double sum = terms.Sum(t => Math.Exp(t - max));
            return max + Math.Log(sum);
        }

        /// <summary>
        /// The strongest peak near each charge state's predicted m/z, kept only within the series: the run of charges
        /// (single missing charges allowed) that holds the most matched intensity. A real species' charge states are
        /// contiguous; matches scattered over the whole charge range are coincidences.
        /// </summary>
        private List<(int Charge, int PeakIndex)> Match(double mass, double[] mz, double[] intensity, HashSet<int>? touched)
        {
            var all = new List<(int Charge, int PeakIndex)>();
            for (int z = _options.MinCharge; z <= _options.MaxCharge; z++)
            {
                double target = mass / z + Constants.ProtonMass;
                double tol = target * _options.RelativeTolerance;
                int lo = LowerBound(mz, target - tol);
                int best = -1;
                for (int i = lo; i < mz.Length && mz[i] <= target + tol; i++)
                {
                    touched?.Add(i);
                    if (intensity[i] > 0 && (best < 0 || intensity[i] > intensity[best])) best = i;
                }
                if (best >= 0) all.Add((z, best));
            }

            List<(int, int)> bestRun = new(), run = new();
            double bestSum = 0, sum = 0;
            for (int k = 0; k < all.Count; k++)
            {
                if (k > 0 && all[k].Charge - all[k - 1].Charge > 2) { run = new(); sum = 0; }
                run.Add(all[k]);
                sum += intensity[all[k].PeakIndex];
                if (sum > bestSum) { bestSum = sum; bestRun = new List<(int, int)>(run); }
            }
            return bestRun;
        }

        private static int LowerBound(double[] values, double target)
        {
            int lo = 0, hi = values.Length;
            while (lo < hi) { int mid = (lo + hi) >> 1; if (values[mid] < target) lo = mid + 1; else hi = mid; }
            return lo;
        }
    }
}
