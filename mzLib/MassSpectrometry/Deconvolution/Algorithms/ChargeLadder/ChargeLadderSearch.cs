#nullable enable
using System;
using System.Buffers;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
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
    /// <param name="SearchMassFactor">Species are searched up to MaxMass × this, accepted and subtracted like any other, but
    /// only those within [MinMass, MaxMass] are returned. A species above the reported range then claims its own peaks
    /// instead of leaving every third or fifth charge state to read as a complete series at 2M/3 or 2M/5. CSD engine v15.</param>
    /// <param name="YieldDecoysToDimers">With decoys on, a winning decoy yields to a real dimer at twice its mass
    /// (<see cref="ChargeLadderSearch"/> PreferDimerTarget). Off only to measure the rule.</param>
    /// <param name="ResolvingPowerAt200">The Orbitrap's resolving power at m/z 200 (FWHM = (m/z)^1.5 / (R·√200)), when
    /// known. Isotope peaks about an instrument width apart pull together, so their centroids sit closer than 1.00335/z;
    /// with R given, the isotope walk and its charge fit expect that spacing (<see cref="ChargeLadderSearch.ApparentSpacingFactor"/>,
    /// CSD engine v39). Null: the textbook spacing.</param>
    internal sealed record ChargeLadderOptions(int MinCharge, int MaxCharge, double MinMass, double MaxMass,
        double RelativeTolerance, int MinCharges, double MaxNullProbability = 1e-6, double LocalDensityHalfWindow = 10,
        double IsotopeTolerancePpm = 10, int MinClusterIsotopes = 3, double SearchMassFactor = 2, bool YieldDecoysToDimers = true,
        double? ResolvingPowerAt200 = null)
    {
        /// <summary>The largest mass searched (MaxMass × SearchMassFactor).</summary>
        public double SearchMaxMass => MaxMass * SearchMassFactor;
    }

    /// <summary>One species found as a charge series: its average mass, charge range and the peaks it explains.</summary>
    /// <param name="LogNullProbability">Natural log of the chance of so many hits in its charge range from peaks placed at
    /// random with the spectrum's density.</param>
    /// <param name="IsDecoy">A decoy series (CSD A5): its charges are labels z standing for z + ½
    /// (<see cref="ChargeLadderSearch.DecoyChargeOffset"/>), a lattice no ion occupies.</param>
    /// <param name="ChargeIntensities">Each match's intensity (in match order): the summed intensity of every usable peak in
    /// its charge window, as the refinement read it (CSD engine v27). Null: the matched peak's own intensity.</param>
    /// <param name="FormCharges">How many of its charge states it read from forms of unmixed clusters (CSD engine v34, v36).</param>
    /// <param name="SecondSpeciesMass">The mass of a second species its windows held at one offset, which its reading left
    /// alone (CSD engine v40); once it is accepted, that mass is a candidate of its own.</param>
    /// <param name="MonoisotopicMass">Read from its resolved isotopes where it has any (<see cref="ChargeLadderSearch"/>
    /// MonoisotopicFromResolvedIsotopes, CSD engine v41); null where its isotopes merge.</param>
    internal sealed record LadderHypothesis(double AverageMass, int MinCharge, int MaxCharge,
        IReadOnlyList<(int Charge, int PeakIndex)> Matches, double ExplainedIntensity, int MissingInteriorCharges, double Score,
        double LogNullProbability, int ApexCharge = 0, bool IsDecoy = false, IReadOnlyList<double>? ChargeIntensities = null,
        int FormCharges = 0, double? SecondSpeciesMass = null, double? MonoisotopicMass = null)
    {
        /// <summary>Whether it read any form of an unmixed cluster (CSD engine v34).</summary>
        public bool FromForms => FormCharges > 0;
    }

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
    /// <para>
    /// 6. <b>Decoys</b> (optional, CSD A5). Decoy series are searched on the lattice m/z = M/(z + ½) + p, which no ion
    /// occupies, and compete with targets in the same successive selection. A decoy reads a species' odd charges as the
    /// target harmonic M/2 reads its even ones, and chance aligns peaks on either lattice alike, so decoys stand for the
    /// false targets of harmonics and of chance.
    /// </para>
    /// </remarks>
    internal sealed class ChargeLadderSearch
    {
        private readonly ChargeLadderOptions _options;

        /// <summary>A decoy label z stands for the charge z + this.</summary>
        internal const double DecoyChargeOffset = 0.5;

        private static double Offset(bool decoy) => decoy ? DecoyChargeOffset : 0;

        /// <summary>A candidate mass on the target or the decoy lattice.</summary>
        private readonly record struct Candidate(double Mass, bool Decoy);

        public ChargeLadderSearch(ChargeLadderOptions options)
        {
            if (options.MinCharge < 1 || options.MaxCharge < options.MinCharge)
                throw new ArgumentException("Charge range must satisfy 1 ≤ MinCharge ≤ MaxCharge.", nameof(options));
            if (!(options.MinMass > 0) || options.MaxMass <= options.MinMass)
                throw new ArgumentException("Mass range must satisfy 0 < MinMass < MaxMass.", nameof(options));
            if (!(options.RelativeTolerance > 0))
                throw new ArgumentException("The relative tolerance must be positive.", nameof(options));
            if (!(options.SearchMassFactor >= 1))
                throw new ArgumentException("SearchMassFactor must be at least 1.", nameof(options));
            _options = options;
        }

        /// <param name="withDecoys">Also search the decoy lattice; decoys compete with targets and are returned with
        /// <see cref="LadderHypothesis.IsDecoy"/> set.</param>
        public List<LadderHypothesis> Find(double[] mz, double[] intensity, bool withDecoys = false)
        {
            ArgumentNullException.ThrowIfNull(mz);
            ArgumentNullException.ThrowIfNull(intensity);
            if (mz.Length != intensity.Length) throw new ArgumentException("m/z and intensity arrays differ in length.");
            if (mz.Length == 0) return new List<LadderHypothesis>();
            var (rawMz, rawIntensity) = (mz, intensity);
            // v4: resolved isotope clusters become single, charge-certain features (see BuildFeatures).
            var (fmz, fy, fz) = BuildFeatures(mz, intensity);
            mz = fmz; intensity = fy;

            // Selection by successive subtraction: take the best-explained series, remove its fitted intensities, and score
            // the rest again on what remains. A harmonic loses because it predicts charge states that are empty; a true
            // species sharing peaks with another keeps its own once the other's share is removed.
            var candidates = AllCandidates(mz, intensity, fz, withDecoys);
            double maxLog = Math.Log(_options.MaxNullProbability);
            var residual = (double[])intensity.Clone();
            var claimed = new bool[mz.Length];
            var accepted = new List<LadderHypothesis>();

            // Each candidate's refinement depends only on the peaks its charge windows looked at, so it is recomputed only
            // when one of those peaks changed; the selection is identical to refining every candidate every round.
            var spent = new List<LadderHypothesis>(); // v51: winners set aside as an accepted double's leftover
            var cached = new List<LadderHypothesis?>(new LadderHypothesis?[candidates.Count]);
            var touched = new List<PeakSet?>(new PeakSet?[candidates.Count]); // v54: bits, reused when a refinement is redone
            var dirty = Enumerable.Repeat(true, candidates.Count).ToList();
            // The null probability, most of a refinement's cost in a dense scan, is read only where the selection needs it:
            // contenders in score order until one passes, and the contenders the half rule weighs (v48). A cached
            // refinement's inputs (its windows' residuals and claims) are unchanged until it is marked dirty, so the
            // reading is the one an eager refinement would have made, and the selection is unchanged.
            for (int round = 0; round < MaxSpecies; round++)
            {
                LadderHypothesis? best = null;
                var contenders = new List<int>();
                for (int c = 0; c < candidates.Count; c++)
                {
                    if (dirty[c])
                    {
                        (touched[c] ??= new PeakSet(mz.Length)).Clear();
                        cached[c] = Refine(candidates[c].Mass, mz, residual, intensity, fz, claimed, touched[c], candidates[c].Decoy, deferNull: true);
                        dirty[c] = false;
                    }
                    var h = cached[c];
                    if (h == null || h.Score <= 0) continue;
                    if (AlreadyAccepted(accepted, h) || AlreadyAccepted(spent, h)) continue;
                    contenders.Add(c);
                }
                bool Valid(int c)
                {
                    cached[c] = WithNull(cached[c]!, mz, residual, intensity, claimed);
                    return cached[c]!.LogNullProbability <= maxLog;
                }
                // OrderByDescending is stable: among equal scores the earlier candidate wins, as the eager loop's did
                foreach (int c in contenders.OrderByDescending(c => cached[c]!.Score))
                    if (Valid(c)) { best = cached[c]; break; }
                if (best == null) break;
                var pool = contenders.Select(c => cached[c]!).ToList();
                var index = new Dictionary<LadderHypothesis, int>(ReferenceEqualityComparer.Instance);
                for (int k = 0; k < contenders.Count; k++) index[pool[k]] = contenders[k];
                Func<LadderHypothesis, LadderHypothesis?> validate = h => Valid(index[h]) ? cached[index[h]] : null;
                best = PreferDimerTarget(best, mz, residual, intensity, fz, claimed, accepted, maxLog);
                var preferred = PreferParentOfFraction(best, pool, mz, residual, intensity, fz, claimed, accepted, maxLog, validate);
                if (preferred == null) { spent.Add(best); continue; } // v51: an accepted double's leftover is set aside
                best = preferred;
                accepted.Add(best);
                var changed = Subtract(best, mz, intensity, residual, fz, claimed);
                for (int c = 0; c < candidates.Count; c++)
                    if (!dirty[c] && touched[c] != null && touched[c]!.Overlaps(changed)) dirty[c] = true;
                foreach (var m in NewCandidates(candidates, accepted, mz, residual, intensity, fz, claimed, withDecoys))
                {
                    candidates.Add(m);
                    cached.Add(null);
                    touched.Add(null);
                    dirty.Add(true);
                }
            }
            return WithMonoisotopic(Reported(accepted), rawMz, rawIntensity);
        }

        /// <summary>Each reported species with its monoisotopic mass read from its resolved isotopes (v41).</summary>
        private List<LadderHypothesis> WithMonoisotopic(List<LadderHypothesis> reported, double[] rawMz, double[] rawIntensity)
        {
            var read = reported.Select(h => h with { MonoisotopicMass = MonoisotopicFromResolvedIsotopes(h, rawMz, rawIntensity) }).ToList();
            return read.Where(h => !IsAShiftedReadingOf(h, read)).ToList();
        }

        /// <summary>The isotope spacing (Da) of averagine's resolved isotopes, for comparing monoisotopic readings (v47).</summary>
        internal const double AveragineIsotopeSpacing = 1.00235;

        /// <summary>
        /// Whether a reported series is another's isotopes read again (CSD engine v47): it stands on fewer than
        /// <see cref="ChargeLadderOptions.MinCharges"/> charge states (certain only by its clusters, v4), and its
        /// monoisotopic reading lies on the isotope lattice of a fuller series (more charge states, or as many and a higher
        /// score) within <see cref="MaxMonoFromAverage"/> of it. Accepted first, the shifted series takes a cluster the
        /// full one then lacks, so the full one can stand below MinCharges too. A small species' clusters at 140k can read their intensity-weighted mean
        /// an isotope off on lumpy isotope heights, so two of them form a second series a dalton from the full one, on the
        /// same isotopes (T-sim v1.3 holdout R140000_R1_family_high scan 19: 2,706.24 Da over z 2 and z 4 beside 2,705.18
        /// over z 1-5, readings 2,704.6279 and 2,703.6257; 9 such false targets in A5's 140k z 1-5 cell at G2). Two
        /// species a dalton apart that each hold a ladder of their own (T-sim's trap pair) are both kept.
        /// </summary>
        private bool IsAShiftedReadingOf(LadderHypothesis h, List<LadderHypothesis> reported)
        {
            if (h.IsDecoy || h.Matches.Count >= _options.MinCharges || h.MonoisotopicMass is not double mono) return false;
            foreach (var o in reported)
            {
                if (ReferenceEquals(o, h) || o.IsDecoy || o.MonoisotopicMass is not double other) continue;
                bool fuller = o.Matches.Count > h.Matches.Count || (o.Matches.Count == h.Matches.Count && o.Score > h.Score);
                if (!fuller) continue;
                if (Math.Abs(o.AverageMass - h.AverageMass) > MaxMonoFromAverage) continue;
                double steps = (mono - other) / AveragineIsotopeSpacing;
                int k = (int)Math.Round(steps);
                if (Math.Abs(k) <= 3 && Math.Abs(mono - other - k * AveragineIsotopeSpacing) <= _options.IsotopeTolerancePpm * 1e-6 * other) return true;
            }
            return false;
        }

        private static readonly Averagine MonoModel = new();

        /// <summary>
        /// A species' monoisotopic mass from its resolved isotopes (CSD engine v41, v46). Resolved charge states are those
        /// whose spacing 1.00335/z is at least three isotope tolerances (v11). Each proposes an anchor, its tallest peak
        /// inside the species' own envelope with an isotope neighbour, and each anchor taken as each isotope of averagine's
        /// pattern gives a candidate monoisotopic mass within <see cref="MaxMonoFromAverage"/> of the average mass's own
        /// reading. At every resolved charge the candidates' isotope positions are read; the charge counts if its readings
        /// follow averagine's shape at some candidate (<see cref="MinPatternCosine"/>), and the candidate projecting highest
        /// onto the pattern over the counted charges wins. Its isotopes there give the mass (intensity-weighted median of
        /// each reading less its isotope's offset). Null without a resolved, counted charge (merged isotopes, or a decoy).
        /// v41 took the tallest isotope for averagine's tallest: near the apex two isotopes stand about equally high, so
        /// peak-height noise put it an isotope off (T-sim v1.3 R140000_R2_single_high: exact in 27 of 44 found
        /// species-scans; v46: 43).
        /// </summary>
        internal double? MonoisotopicFromResolvedIsotopes(LadderHypothesis h, double[] rawMz, double[] rawIntensity)
        {
            if (h.IsDecoy || rawMz.Length == 0) return null;
            const double spacing = 1.00335483507;
            int modelIndex = MonoModel.GetMostIntenseMassIndex(h.AverageMass);
            double[] modelMasses = MonoModel.GetAllTheoreticalMasses(modelIndex), modelHeights = MonoModel.GetAllTheoreticalIntensities(modelIndex);
            double modelMono = modelMasses[0] - MonoModel.GetDiffToMonoisotopic(modelIndex);
            double averageToMono = modelMasses.Zip(modelHeights, (m, y) => m * y).Sum() / modelHeights.Sum() - modelMono;
            double fromAverage = h.AverageMass - averageToMono;
            // v46: averagine's pattern by isotope (its offset from the monoisotopic mass), above 1% of its tallest
            var pattern = modelMasses.Zip(modelHeights, (m, y) => (Offset: m - modelMono, Height: y))
                .Where(p => p.Height >= 0.01 * modelHeights[0]).OrderBy(p => p.Offset).ToArray();

            // The resolved charge states (spacing 1.00335/z at least three isotope tolerances, as v11), and at each its anchor:
            // the tallest peak inside the species' own envelope with an isotope neighbour at ± 1.00335/z.
            var resolved = new List<(int Z, double Tol)>();
            var anchors = new List<double>(); // each anchor's mass
            foreach (int z in h.Matches.Select(m => m.Charge).Distinct())
            {
                double centre = h.AverageMass / z + Constants.ProtonMass, d = spacing / z;
                double isotopeTol = _options.IsotopeTolerancePpm * 1e-6 * centre;
                if (d < 3 * isotopeTol) continue; // merged or at the edge of resolution: no isotope of its own
                resolved.Add((z, isotopeTol));
                double half = OwnEnvelopeHalfWidth(h.AverageMass) / z;
                int anchor = -1;
                for (int i = LowerBound(rawMz, centre - half); i < rawMz.Length && rawMz[i] <= centre + half; i++)
                {
                    if (!(rawIntensity[i] > 0) || (anchor >= 0 && rawIntensity[i] <= rawIntensity[anchor])) continue;
                    if (HasPeakNear(rawMz, rawIntensity, rawMz[i] - d, isotopeTol) || HasPeakNear(rawMz, rawIntensity, rawMz[i] + d, isotopeTol))
                        anchor = i;
                }
                if (anchor >= 0) anchors.Add(z * (rawMz[anchor] - Constants.ProtonMass));
            }
            if (anchors.Count == 0) return null;

            // v46: the anchor is some isotope of the species; each choice puts a candidate monoisotopic mass on the lattice
            // the scan shows. At every resolved charge the candidate's isotope positions are read (the tallest peak within
            // the isotope tolerance, or nothing) and projected onto averagine's pattern; the candidate whose projections sum
            // highest wins. v41 took the tallest isotope for averagine's tallest, and near the apex two isotopes stand about
            // equally high, so peak-height noise put it one isotope off (T-sim v1.3 R140000_R2_single_high: exact in 27 of
            // 44 found species-scans). The whole pattern over every resolved charge is not decided by one pair of peaks.
            // Every charge's anchor proposes candidates; an anchor that is another species' peak puts its lattice beside this
            // species' isotopes at the other charges, and scores low there (one anchor, at z 24 in scan 27, was 0.84 Da off).
            var candidates = new List<double>();
            foreach (double anchorMass in anchors)
                foreach (var (offset, _) in pattern)
                {
                    double mono = anchorMass - offset;
                    if (Math.Abs(mono - fromAverage) > MaxMonoFromAverage) continue;
                    if (candidates.Any(m => Math.Abs(m - mono) <= _options.IsotopeTolerancePpm * 1e-6 * mono)) continue;
                    candidates.Add(mono);
                }
            if (candidates.Count == 0) return null;

            // At every resolved charge, each candidate's isotope positions are read (the tallest peak within the isotope
            // tolerance, or nothing). A charge counts only where its readings follow averagine's shape at some candidate
            // (cosine at least MinPatternCosine): where another species' states coincide with this one's (a species at a
            // third of its mass fills every third isotope position at charges 3k; T-sim v1.3 R140000_R2_single_high, 5,600.7
            // and 16,807.0 Da), the borrowed peaks are tall and follow no envelope. The candidate whose readings project
            // highest onto the pattern over the counted charges wins.
            double patternNorm = Math.Sqrt(pattern.Sum(p => p.Height * p.Height));
            var projections = new double[candidates.Count];
            var counted = new List<(int Z, double Tol)>();
            foreach (var (z, tol) in resolved)
            {
                var projection = new double[candidates.Count];
                double bestCosine = 0;
                for (int c = 0; c < candidates.Count; c++)
                {
                    double dot = 0, norm = 0;
                    foreach (var p in pattern)
                    {
                        int i = TallestNear(rawMz, rawIntensity, (candidates[c] + p.Offset) / z + Constants.ProtonMass, tol);
                        if (i < 0) continue;
                        dot += rawIntensity[i] * p.Height;
                        norm += rawIntensity[i] * rawIntensity[i];
                    }
                    projection[c] = dot / patternNorm;
                    if (norm > 0) bestCosine = Math.Max(bestCosine, dot / (Math.Sqrt(norm) * patternNorm));
                }
                if (bestCosine < MinPatternCosine) continue;
                counted.Add((z, tol));
                for (int c = 0; c < candidates.Count; c++) projections[c] += projection[c];
            }
            int winner = Enumerable.Range(0, candidates.Count).MaxBy(c => projections[c]);
            if (!(projections[winner] > 0)) return null;
            double bestMono = candidates[winner];
            // the winner's isotopes at the counted charges give the mass, each its own reading less its offset;
            // intensity-weighted median
            var estimates = new List<(double Mass, double Weight)>();
            foreach (var (z, tol) in counted)
                foreach (var p in pattern)
                {
                    int i = TallestNear(rawMz, rawIntensity, (bestMono + p.Offset) / z + Constants.ProtonMass, tol);
                    if (i >= 0) estimates.Add((z * (rawMz[i] - Constants.ProtonMass) - p.Offset, rawIntensity[i]));
                }
            return estimates.Count == 0 ? null : WeightedMedian(estimates);
        }

        /// <summary>How far (Da) a monoisotopic reading may lie from the average mass's own (average less averagine's
        /// offset): a few isotopes, as the average mass is good to a few tenths of a dalton (v46).</summary>
        internal const double MaxMonoFromAverage = 2.5;

        /// <summary>The cosine a charge state's isotope readings must reach with averagine's pattern, at some candidate, to
        /// count toward the monoisotopic reading (v46): a clean envelope with per-peak noise reads well above it; peaks at
        /// every third isotope position (another species' states) reach about 0.6.</summary>
        internal const double MinPatternCosine = 0.8;

        private static int TallestNear(double[] mz, double[] intensity, double target, double tolerance)
        {
            int best = -1;
            for (int i = LowerBound(mz, target - tolerance); i < mz.Length && mz[i] <= target + tolerance; i++)
                if (intensity[i] > 0 && (best < 0 || intensity[i] > intensity[best])) best = i;
            return best;
        }

        private static bool HasPeakNear(double[] mz, double[] intensity, double target, double tolerance)
        {
            for (int i = LowerBound(mz, target - tolerance); i < mz.Length && mz[i] <= target + tolerance; i++)
                if (intensity[i] > 0) return true;
            return false;
        }

        /// <summary>
        /// The local maxima of the vote on the residual that are not already candidates (none within the relative tolerance).
        /// A species within a vote bin or two of a stronger one is no local maximum of the first vote; once the stronger one
        /// is subtracted it is, so it competes with its own fractions on equal terms. CSD engine v16. A maximum inside an
        /// accepted species' own isotope envelope is what its subtraction left, not a new species (v17).
        /// <para>v25: a maximum inside the envelope of the species just accepted is judged by where it refines, not where it
        /// sits. The first vote can merge several species into one maximum; the leftover of the accepted blend then peaks
        /// between it and a species it hid, and that species is where the maximum refines to. When the refinement lands
        /// outside every accepted species' envelope, the maximum is a candidate (T-sim v1.2 R140000_R3b_family_high: the
        /// re-vote peaked at 65,440.3 Da, inside 65,430.1's envelope and beside its spent seed; it refines to the acetylated
        /// form at 65,459.0, which was otherwise never a candidate, while a ladder at half its mass stood in every scan).</para>
        /// <para>v34: within twice that envelope. A weaker form of the accepted species beside its envelope (a water loss,
        /// 18 Da below a 40 kDa base whose envelope reaches 13.9 Da) peaks in the re-vote within the tolerance of a candidate
        /// that refines to the base, so it was never a candidate (T-sim v1.2 R140000_R3a_family_high).</para>
        /// </summary>
        private List<Candidate> NewCandidates(List<Candidate> existing, List<LadderHypothesis> accepted, double[] mz, double[] residual,
            double[] intensity, int[] featureCharge, bool[] claimed, bool withDecoys)
        {
            var fresh = new List<Candidate>();
            var latest = accepted[^1];
            // Each lattice is re-voted on its own: a species' leftover lies on the lattice it was found on.
            foreach (bool decoy in withDecoys ? new[] { false, true } : new[] { false })
            {
                var sorted = existing.Where(c => c.Decoy == decoy).Select(c => c.Mass).OrderBy(m => m).ToArray();
                var own = accepted.Where(a => a.IsDecoy == decoy).ToList();
                foreach (double m in Candidates(mz, residual, featureCharge, decoy))
                {
                    int i = Array.BinarySearch(sorted, m);
                    if (i < 0) i = ~i;
                    double tol = _options.RelativeTolerance * m;
                    bool near = (i < sorted.Length && sorted[i] - m <= tol) || (i > 0 && m - sorted[i - 1] <= tol);
                    if (!near && !own.Any(a => WithinOwnEnvelope(m, a.AverageMass))) fresh.Add(new Candidate(m, decoy));
                    else if (latest.IsDecoy == decoy && Math.Abs(m - latest.AverageMass) <= 2 * OwnEnvelopeHalfWidth(latest.AverageMass)
                             && Refine(m, mz, residual, intensity, featureCharge, claimed, null, decoy) is { } h
                             && !own.Any(a => WithinOwnEnvelope(h.AverageMass, a.AverageMass)))
                        fresh.Add(new Candidate(m, decoy));
                }
            }
            // v40: the species a split left behind shares the accepted one's vote bin, so no re-vote maximum is its own; its
            // mass is a candidate directly.
            if (latest.SecondSpeciesMass is double other && !existing.Concat(fresh).Any(c => c.Decoy == latest.IsDecoy && Math.Abs(c.Mass - other) <= 1e-6 * other))
                fresh.Add(new Candidate(other, latest.IsDecoy));
            return fresh;
        }

        private List<Candidate> AllCandidates(double[] mz, double[] intensity, int[] featureCharge, bool withDecoys)
        {
            var all = Candidates(mz, intensity, featureCharge, false).Select(m => new Candidate(m, false)).ToList();
            all.AddRange(FormSeeds(mz, intensity, featureCharge).Select(m => new Candidate(m, false)));
            if (withDecoys) all.AddRange(Candidates(mz, intensity, featureCharge, true).Select(m => new Candidate(m, true)));
            return all;
        }

        /// <summary>
        /// A decoy that wins a round yields to the target at twice its mass when that target is a valid series whose other
        /// charge states an accepted species has claimed. Every decoy at X reads exactly the odd charges of a target at 2X,
        /// since 2X/(2k+1) = X/(k + ½).
        /// <list type="bullet">
        /// <item>When a real dimer sits at 2X beside its monomer, the monomer has claimed the even charges, so they abstain.
        /// Without this rule the decoy won about half the time, hid the real 2M and stood as a strong decoy no false target
        /// mirrors (T-sim trap scenarios; CSD A5).</item>
        /// <item>When nothing real sits at 2X (chance), the even charges hold no claimed peaks and the decoy stands: in random
        /// spectra the rule moves one chance target and one chance decoy of about 2,300.</item>
        /// </list>
        /// <para>v31: the target no longer has to score at least half the decoy. A resolved dimer's even charge states can
        /// hold its own isotopes split from the monomer's cluster (v21), small beside its full odd ones, and the neighbour
        /// cap then cuts the odd ones to them, so the real dimer scored under half the decoy reading the same odd peaks (T-sim
        /// v1.2 R140000_R2_trap_high scan 17: 0.43 on v26, the decoy at 7.1e8 above most true targets on v29). The claimed
        /// even charges are the dimer's signature; the score ratio added nothing against chance.</para>
        /// </summary>
        private LadderHypothesis PreferDimerTarget(LadderHypothesis best, double[] mz, double[] residual, double[] intensity,
            int[] featureCharge, bool[] claimed, List<LadderHypothesis> accepted, double maxLog)
        {
            if (!_options.YieldDecoysToDimers || !best.IsDecoy || 2 * best.AverageMass > _options.SearchMaxMass) return best;
            var dimer = Refine(2 * best.AverageMass, mz, residual, intensity, featureCharge, claimed, null, false);
            if (dimer == null || dimer.LogNullProbability > maxLog || !(dimer.Score > 0)) return best;
            if (AlreadyAccepted(accepted, dimer)) return best;
            // The dimer's signature: its other charges are taken by an accepted species (they abstain), at least half as
            // many as it matched. Stray peaks in those windows are not enough; in random spectra they made the rule fire
            // on chance decoys (1,310 target and 1,143 decoy chance series against 1,230 and 1,260 without it).
            var matched = dimer.Matches.Select(m => m.Charge).ToHashSet();
            int abstaining = 0;
            for (int z = dimer.MinCharge; z <= dimer.MaxCharge; z++)
            {
                if (matched.Contains(z)) continue;
                double target = dimer.AverageMass / z + Constants.ProtonMass, tol = target * _options.RelativeTolerance;
                for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                    if (claimed[i]) { abstaining++; break; }
            }
            return 2 * abstaining >= dimer.Matches.Count ? dimer : best;
        }


        /// <summary>
        /// A target that wins a round yields to the target at twice its mass when it is that target's even half (CSD engine
        /// v28). The half X of a species M reads exactly M's even charge states (M/(2k) = X/k), so it competes with M on M's
        /// own signal, and where M is not a candidate (the vote can miss it among stronger species) X wins unopposed.
        /// <para>X yields when M is a valid series (null probability and score as for any contender) and:</para>
        /// <list type="bullet">
        /// <item>X carries little of its own: at each of X's charge states k, the share of its intensity above M's envelope
        /// there (the geometric mean of M's odd neighbours 2k − 1 and 2k + 1) has a median under
        /// <see cref="HalfOwnShare"/>, over at least three such charge states. A half has a share near 0: its peaks are M's
        /// envelope (scan 28: 0.003 and 0.004). A monomer beside its true dimer keeps monomer ÷ (monomer + dimer) per charge
        /// state: 0.60-0.84 in this class's monomer-and-dimer tests (T-sim trap scans at 17.5k and 140k, a dimer at half the
        /// monomer's height). Score alone cannot tell them apart: there the dimer reaches 0.07-0.73 of the monomer's score,
        /// the halves' parents 0.51 and 1.9.</item>
        /// <item>v30: the test covers X. Of X's charge states inside M's charge range, at least half
        /// (<see cref="HalfCoverage"/>) have both of M's odd neighbours matched. A half sits on M's even charge states
        /// throughout M's range, so M's odd neighbours are there; a species beside a phantom double sees odd neighbours only
        /// where other species' peaks happen to fall (T-sim v1.2 R17500_R3a_mix_pierce scan 28: halves 8 of 12 and 10 of 15;
        /// mix_6 beside the 84 kDa phantom at twice its mass, 4 of about 50).</item>
        /// </list>
        /// <para>v30 replaces v28's other condition, that M score at least half of X, as a decoy's
        /// dimer then had to. It kept halves whose parent fits worse over a wider charge range (R140000_R3b_family_high scan 21: the
        /// acetylated form's half, share 0.003 over 18 of 18 charge states, its parent at 0.44 of its score), and it was what
        /// kept mix_6 from the phantom, which the coverage now does (the phantom scored 0.34 of mix_6).</para>
        /// <para>v32: when X yields to M, M faces the same test against 2M, and so on. A quarter that wins yields to its
        /// double, which can be a half itself: where a family member at 4X was never a candidate (its vote maximum lay
        /// within the tolerance of one that refines to an accepted blend), the half 2X stood (T-sim v1.2
        /// R35000_R3b_family_high scan 17: the dehydrated form's quarter 16,350.0 Da won, its half 32,700.1 Da was reported,
        /// in 6 scans at 35k z 21-30 on v31).</para>
        /// Without this, a half accepted first claimed M's even charge states; with decoys on, its mirror decoy (M's odd
        /// charge states) then yielded to M by the dimer rule, and the false half stood with no decoy (T-sim v1.2 on v26:
        /// 15 of the 33 half-mass false targets at 17.5k z 11-20 and 140k z 21-30; R17500_R3a_mix_pierce scan 28).
        /// </summary>
        /// <param name="pool">This round's refined contenders. M is the best-scoring of the refinements started at 2X and at
        /// either end of its relative tolerance, and of any target contender within M's own envelope: X's mass error doubles in
        /// M, and a refinement keeps to the nearest of M's fixed points (scan 28: mix_7 refines to 35,028.55 Da from twice its
        /// half and to 35,034.70, its true mass and the better score, from 2X(1 + tolerance)).</param>
        /// <param name="validate">When given, the pool is unvalidated (v48): a member counts only if this returns it read
        /// with its null probability and passing; null when the pool holds only valid contenders.</param>
        /// <returns>The winner, its double, or null (v51): the winner is the leftover of a double already accepted, and is set
        /// aside rather than accepted.</returns>
        /// <param name="factor">2 for a half (v28-v32, v51, v52); 3 for a third (v53), judged the same way against its triple's
        /// neighbours 3k - 1 and 3k + 1.</param>
        private LadderHypothesis? PreferParentOfHalf(LadderHypothesis best, List<LadderHypothesis> pool, double[] mz, double[] residual,
            double[] intensity, int[] featureCharge, bool[] claimed, List<LadderHypothesis> accepted, double maxLog,
            Func<LadderHypothesis, LadderHypothesis?>? validate = null, int factor = 2)
        {
            if (best.IsDecoy || factor * best.AverageMass > _options.SearchMaxMass) return best;
            double twice = factor * best.AverageMass;
            LadderHypothesis? parent = null;
            foreach (double start in new[] { twice, twice * (1 - _options.RelativeTolerance), twice * (1 + _options.RelativeTolerance) })
            {
                var h = Refine(start, mz, residual, intensity, featureCharge, claimed, null, false);
                if (h != null && h.LogNullProbability <= maxLog && h.Score > 0 && (parent == null || h.Score > parent.Score)) parent = h;
            }
            foreach (var h in pool)
                if (!h.IsDecoy && WithinOwnEnvelope(h.AverageMass, twice) && (parent == null || h.Score > parent.Score))
                {
                    var read = validate == null ? h : validate(h);
                    if (read != null) parent = read;
                }
            // v51: where the double is already accepted, the winner may be its leftover: a family read apart (v40) takes only
            // its own peaks within half the gap between its forms, and the blend's leftovers at its even charge states read
            // as its half (T-sim v1.2 R7500_R3b_family_high scan 5: 32,710.3 Da after 65,418.4 and 65,434.4). Both are read
            // again at whole windows on the unsubtracted spectrum and judged as before either was accepted; a leftover half
            // is set aside (null). Only a double read apart leaves such leftovers; an accepted double read whole took its
            // windows, and a species beside it (a monomer beside its dimer) stands as before (v15's test: a 55.7 kDa
            // monomer beside its dimer of about its height).
            var acceptedDouble = accepted.Where(a => !a.IsDecoy && a.SecondSpeciesMass is not null && WithinOwnEnvelope(a.AverageMass, twice)).MaxBy(a => a.Score)
                ?? (parent == null ? null : accepted.FirstOrDefault(a => a.SecondSpeciesMass is not null && SameAsAccepted(a, parent)));
            if (acceptedDouble != null)
            {
                var halfWhole = Refine(best.AverageMass, mz, intensity, intensity, featureCharge, null, null, false, _options.RelativeTolerance);
                var doubleWhole = Refine(acceptedDouble.AverageMass, mz, intensity, intensity, featureCharge, null, null, false, _options.RelativeTolerance);
                return halfWhole != null && doubleWhole != null && CarriesLittleOfItsOwn(halfWhole, doubleWhole, intensity, factor) ? null : best;
            }
            // v52: no double stands on the residual, but one may on the unsubtracted spectrum: other species accepted first
            // took its peaks, and the half reads the leftovers at its even charges (T-sim v1.2 R140000_R2_mix_pierce scan 21:
            // 13,733.0 Da, half of 27,457.7, whose series scores 2.2e8 unsubtracted; reported on every engine since v38). The
            // double is read at whole windows on the unsubtracted spectrum, the half as it stands on the residual (the
            // unsubtracted half windows hold the accepted species' peaks too); where that double is a valid series and the
            // half carries little of its own above it, the half is its shadow and is set aside.
            if (parent == null)
            {
                // as the residual's double, refined from 2X and either end of its tolerance (X's mass error doubles in it)
                LadderHypothesis? doubleWhole = null;
                foreach (double start in new[] { twice, twice * (1 - _options.RelativeTolerance), twice * (1 + _options.RelativeTolerance) })
                {
                    var h = Refine(start, mz, intensity, intensity, featureCharge, null, null, false, _options.RelativeTolerance);
                    if (h != null && h.LogNullProbability <= maxLog && h.Score > 0 && (doubleWhole == null || h.Score > doubleWhole.Score)) doubleWhole = h;
                }
                return doubleWhole != null && CarriesLittleOfItsOwn(best, doubleWhole, residual, factor) ? null : best;
            }
            // v51: like with like. The winner's readings are whole windows; a double read apart from a second species (v40)
            // reads windows of half the gap between them, so its odd neighbours read low and a half of the pair seemed to
            // carry its own (T-sim v1.2 R7500_R3b_family_high scan 5: 32,712.3 Da, median share 0.76 against the base read
            // apart, accepted before it; at 7.5k z 21-30, 10 of v47's 13 false targets were such halves, FDP at q 5% 6.4%).
            // The double is judged at whole windows, and still accepted as read apart.
            var judge = parent.SecondSpeciesMass is null ? parent
                : Refine(parent.AverageMass, mz, residual, intensity, featureCharge, claimed, null, false, _options.RelativeTolerance) ?? parent;
            // v32: the double may itself be a half (a quarter wins, its double is the half), so the double faces the same
            // test. Each step doubles the mass, so the chain ends by the search's mass limit. A third's triple (v53) faces the
            // half test.
            return CarriesLittleOfItsOwn(best, judge, residual, factor)
                ? PreferParentOfHalf(parent, pool, mz, residual, intensity, featureCharge, claimed, accepted, maxLog, validate)
                : best;
        }

        /// <summary>
        /// The half rule, then the third rule (CSD engine v53): a winner that stands against its double is judged against its
        /// triple the same way. A third X of M reads M's charge states 3k; M's 3k - 1 and 3k + 1 are its neighbours there.
        /// Thirds were the largest harmonic class on v51 (T-sim v1.2: 48 of 83 harmonic reports, 24 halves), and the half rule
        /// judged halves only (R140000_R2_mix_pierce scan 26: 9,151.2 Da, a third of 27,457.7; R70000_R3b_mix_pierce scan 27:
        /// 22,091.5 Da, a third of 66,286.8).
        /// </summary>
        private LadderHypothesis? PreferParentOfFraction(LadderHypothesis best, List<LadderHypothesis> pool, double[] mz, double[] residual,
            double[] intensity, int[] featureCharge, bool[] claimed, List<LadderHypothesis> accepted, double maxLog,
            Func<LadderHypothesis, LadderHypothesis?>? validate = null)
        {
            var preferred = PreferParentOfHalf(best, pool, mz, residual, intensity, featureCharge, claimed, accepted, maxLog, validate);
            return ReferenceEquals(preferred, best)
                ? PreferParentOfHalf(best, pool, mz, residual, intensity, featureCharge, claimed, accepted, maxLog, validate, factor: 3)
                : preferred;
        }

        /// <summary>Whether a winner X carries little of its own above its multiple M's envelope (v28, v30; v53 for f = 3): at
        /// X's charge states k inside M's range, the share 1 - sqrt(M(fk - 1)·M(fk + 1)) / X(k) has a median under
        /// <see cref="HalfOwnShare"/>, over at least three such states and <see cref="HalfCoverage"/> of them.</summary>
        private static bool CarriesLittleOfItsOwn(LadderHypothesis best, LadderHypothesis parent, double[] intensity, int factor = 2)
        {
            var parentAt = Readings(parent, intensity);
            var shares = new List<double>();
            int inside = 0;
            foreach (var (z, y) in Readings(best, intensity))
            {
                if (factor * z - 1 < parent.MinCharge || factor * z + 1 > parent.MaxCharge) continue;
                inside++;
                if (y > 0 && parentAt.TryGetValue(factor * z - 1, out var below) && parentAt.TryGetValue(factor * z + 1, out var above))
                    shares.Add(1 - Math.Sqrt(below * above) / y);
            }
            if (shares.Count < 3 || shares.Count < HalfCoverage * inside) return false;
            shares.Sort();
            double median = shares.Count % 2 == 1 ? shares[shares.Count / 2] : 0.5 * (shares[shares.Count / 2 - 1] + shares[shares.Count / 2]);
            return median < HalfOwnShare;
        }

        /// <summary>The share of its own a winning target needs at its charge states, above its double's envelope, to keep its
        /// place: about 0 for a half, most of its intensity for a species beside a weaker double, so the midpoint.</summary>
        internal const double HalfOwnShare = 0.5;

        /// <summary>The share of a winning target's charge states inside its double's range at which both of the double's
        /// odd neighbours must be matched before it can be the double's half (v30): about all for a half, few for a species
        /// beside a phantom double, so the midpoint.</summary>
        internal const double HalfCoverage = 0.5;

        /// <summary>Each match's intensity as the refinement read it (v27: its window's), by charge.</summary>
        private static Dictionary<int, double> Readings(LadderHypothesis h, double[] intensity) =>
            h.Matches.Select((m, k) => (m.Charge, Y: h.ChargeIntensities?[k] ?? intensity[m.PeakIndex])).ToDictionary(p => p.Charge, p => p.Y);

        /// <summary>An accepted series on the same lattice within the relative tolerance: the same species again. v34: two
        /// series read from forms of unmixed clusters are the same only within <see cref="FormHalfWidth"/>; their masses
        /// come from fitted envelopes, and at 65 kDa a +16 Da form lies within the relative tolerance (19.6 Da) of its base,
        /// so it was never a contender and its half and third read its forms (T-sim v1.2 R140000_R3b_family_high).
        /// v35: the window is the whole FWHM, the separation the unmixing keeps between forms; two form series closer than
        /// that are one species read from forms centred a few isotopes apart at different charges. At half of it, 4.8 Da
        /// at 31 kDa, a single species came out again 5.0 Da away (T-sim v1.2 R140000_R3a_single_pierce scan 8), its
        /// second series reading forms at two charge states.
        /// v36: a series whose forms stand at <see cref="ChargeLadderOptions.MinCharges"/> charge states or more is a ladder
        /// of its own, as a form seed is (<see cref="FormSeeds"/>), and keeps v34's half width. At 65 kDa the whole FWHM
        /// (14.0 Da) took an oxidised form, read at 37 charge states 13.0 Da from its base, for the base again, and its
        /// forms came out as its half and third (T-sim v1.2 R140000_R3b_family_high scan 15).</summary>
        /// <remarks>v40: a series read apart from a second species in its windows is the same as another only within half the
        /// gap between them: at 65 kDa the relative tolerance (19.6 Da) took a +16 Da oxidised form, and an 18 Da water
        /// loss, for the base just accepted (T-sim v1.2 R35000_R3b_family_high scan 17).</remarks>
        private bool AlreadyAccepted(List<LadderHypothesis> accepted, LadderHypothesis h) => accepted.Any(a => SameAsAccepted(a, h));

        /// <summary>Whether a series is accepted species <paramref name="a"/> again (see <see cref="AlreadyAccepted"/>).</summary>
        private bool SameAsAccepted(LadderHypothesis a, LadderHypothesis h) =>
            a.IsDecoy == h.IsDecoy && Math.Abs(a.AverageMass - h.AverageMass) <=
                (a.SecondSpeciesMass is double other
                    ? 0.5 * Math.Abs(other - a.AverageMass)
                    : a.FromForms && h.FromForms
                    ? (h.FormCharges >= _options.MinCharges ? 1 : 2) * FormHalfWidth(a.AverageMass)
                    : _options.RelativeTolerance * a.AverageMass);

        /// <summary>Half the width of a species' own isotope envelope: 3σ of the averagine mass spread, σ ≈ 0.0232·√M Da.</summary>
        internal static double OwnEnvelopeHalfWidth(double mass) => 3 * 0.0232 * Math.Sqrt(mass);

        /// <summary>
        /// How far (Da) a form of an unmixed cluster may lie from a series' mass and still be matched (v34): half the
        /// averagine envelope's FWHM (2.355σ, σ ≈ 0.0232·√M), 5.5 Da at 40 kDa. Forms are at least a FWHM apart, so no window
        /// takes two; the relative tolerance (300 ppm, 12-20 Da there) would take a base and its +16 Da form together
        /// at 65 kDa, and leave one of them orphaned for a half-mass ladder (T-sim v1.2 R140000_R3b_family_high scan 13).
        /// A form's mass is read from its fitted envelope, to a Da or two.
        /// </summary>
        internal static double FormHalfWidth(double mass) => 0.5 * 2.355 * 0.0232 * Math.Sqrt(mass);

        /// <summary>
        /// The most consecutive charges another species' ladder can claim from this one's by coincidence near charge z: two
        /// ladders M and M' ≈ M·(z0+1)/z0 stay within an envelope half-width H of each other for |z − z0| ≤ H·z0²/M, so
        /// 1 + 2⌈H·z²/M⌉ (CSD engine v19).
        /// </summary>
        internal static int MaxBridgedCharges(double mass, int z) =>
            1 + 2 * (int)Math.Ceiling(OwnEnvelopeHalfWidth(mass) * z * z / mass);

        /// <summary>Whether a mass lies inside an accepted species' own isotope envelope (CSD engine v17).</summary>
        internal static bool WithinOwnEnvelope(double mass, double accepted) => Math.Abs(mass - accepted) <= OwnEnvelopeHalfWidth(accepted);

        /// <summary>
        /// The highest charge a series at this mass is read at (CSD engine v44): <see cref="ChargeLadderOptions.MaxCharge"/>
        /// within the reported mass range, and above it (v15 searches to twice the range) the charge that reaches the same
        /// lowest m/z, MaxMass / MaxCharge (533 Th at the v0 parameters). A species above the range has charges above
        /// the limit; capped there, it left them for its fractions (T-sim v1.3 holdout R140000_R3b_trap_high: a 121 kDa
        /// dimer to z 240, accepted over z 41-150, and its third reported at 40,432 Da over dimer z 153-243).
        /// </summary>
        internal int MaxChargeFor(double mass) => mass <= _options.MaxMass
            ? _options.MaxCharge
            : (int)Math.Floor(_options.MaxCharge * mass / _options.MaxMass);

        /// <summary>The accepted species within the reported mass range (v15: the search reaches beyond it).</summary>
        private List<LadderHypothesis> Reported(List<LadderHypothesis> accepted) =>
            accepted.Where(h => h.AverageMass <= _options.MaxMass).ToList();

        private const int MaxSpecies = 500;

        /// <summary>
        /// The same selection without the refinement cache: every candidate is refined again every round. Kept as the
        /// reference the cached <see cref="Find"/> is tested against.
        /// </summary>
        internal List<LadderHypothesis> FindWithoutCache(double[] mz, double[] intensity,
            List<(LadderHypothesis Accepted, List<LadderHypothesis> Contenders)>? trace = null, bool withDecoys = false)
        {
            if (mz.Length == 0) return new List<LadderHypothesis>();
            var (rawMz, rawIntensity) = (mz, intensity);
            var (fmz, fy, fz) = BuildFeatures(mz, intensity);
            mz = fmz; intensity = fy;
            var candidates = AllCandidates(mz, intensity, fz, withDecoys);
            double maxLog = Math.Log(_options.MaxNullProbability);
            var residual = (double[])intensity.Clone();
            var claimed = new bool[mz.Length];
            var accepted = new List<LadderHypothesis>();
            var spent = new List<LadderHypothesis>(); // v51
            for (int round = 0; round < MaxSpecies; round++)
            {
                LadderHypothesis? best = null;
                var contenders = new List<LadderHypothesis>();
                foreach (var m in candidates)
                {
                    var h = Refine(m.Mass, mz, residual, intensity, fz, claimed, null, m.Decoy);
                    if (h == null || h.LogNullProbability > maxLog || h.Score <= 0) continue;
                    if (AlreadyAccepted(accepted, h) || AlreadyAccepted(spent, h)) continue;
                    contenders.Add(h);
                    if (best == null || h.Score > best.Score) best = h;
                }
                if (best == null) break;
                best = PreferDimerTarget(best, mz, residual, intensity, fz, claimed, accepted, maxLog);
                var preferred = PreferParentOfFraction(best, contenders, mz, residual, intensity, fz, claimed, accepted, maxLog);
                if (preferred == null) { spent.Add(best); continue; }
                best = preferred;
                accepted.Add(best);
                trace?.Add((best, contenders.OrderByDescending(c => c.Score).Take(6).ToList()));
                Subtract(best, mz, intensity, residual, fz, claimed);
                candidates.AddRange(NewCandidates(candidates, accepted, mz, residual, intensity, fz, claimed, withDecoys));
            }
            return WithMonoisotopic(Reported(accepted), rawMz, rawIntensity);
        }

        /// <summary>
        /// Removes what an accepted species explains from the residual. At each matched charge state the matched peak loses
        /// its fitted intensity, and the charge-unknown peaks of its isotope comb lose the same share: walking out from the
        /// matched peak while each step is at most 1.5 isotope spacings (1.00335/z) and stays inside the species' own
        /// isotope envelope at that charge (± 3σ of the averagine mass spread, σ ≈ 0.0232·√M Da, divided by z). That is the
        /// rest of a resolved charge state, which would otherwise build harmonic series (CSD engine v6); in unresolved data
        /// the comb is the matched peak alone, so other species' peaks nearby are untouched. A peak left with under a
        /// twentieth of its original intensity is spent. Every peak it touches is marked claimed (v8). Returns the peaks that
        /// changed, claimed ones included.
        /// </summary>
        private PeakSet Subtract(LadderHypothesis h, double[] mz, double[] intensity, double[] residual, int[] featureCharge, bool[] claimed)
        {
            var fit = Fit(h, residual);
            var changed = new PeakSet(mz.Length);
            double ownMass = OwnEnvelopeHalfWidth(h.AverageMass), offset = Offset(h.IsDecoy);
            // v40: a series read apart from a second species takes only its own peaks, within half the gap between them, so
            // the other keeps its charge states (T-sim v1.2 R35000_R3b_family_high scan 17: the base took its oxidised
            // form's and water loss's peaks with it).
            double relative = _options.RelativeTolerance;
            if (h.SecondSpeciesMass is double other)
            {
                double halfGap = 0.5 * Math.Abs(other - h.AverageMass);
                relative = Math.Min(relative, halfGap / h.AverageMass);
                ownMass = Math.Min(ownMass, halfGap);
            }
            void Reduce(int j, double keep)
            {
                if (!claimed[j]) { claimed[j] = true; changed.Add(j); }
                double before = residual[j];
                residual[j] = Math.Max(0, residual[j] * keep);
                if (residual[j] < 0.05 * intensity[j]) residual[j] = 0;
                if (residual[j] != before) changed.Add(j);
            }
            for (int k = 0; k < h.Matches.Count; k++)
            {
                var (label, i) = h.Matches[k];
                if (!(residual[i] > 0)) continue;
                // v27: the fitted intensity is a share of the whole window (ChargeIntensities), and every peak there loses it.
                double total = h.ChargeIntensities is { } read && read[k] > 0 ? read[k] : residual[i];
                // v34: a matched form is its species' whole charge state (the unmixing gave the other forms theirs), so
                // it goes entirely; a leftover of it read as a half-mass ladder (T-sim v1.2 R140000_R3b_family_high).
                double keep = IsForm(featureCharge[i]) ? 0 : Math.Max(0, 1 - fit[k] / total);
                Reduce(i, keep);
                double z = label + offset;
                // v20: the other lobes of a merged charge state, the peaks its mass was read from (WindowMean), go with it.
                double target = h.AverageMass / z + Constants.ProtonMass, tolerance = target * relative;
                // v34: a matched form goes alone (it is the whole charge state); no other form goes with a match
                if (!IsForm(featureCharge[i]))
                    for (int j = LowerBound(mz, target - tolerance); j < mz.Length && mz[j] <= target + tolerance; j++)
                        if (j != i && !claimed[j] && residual[j] > 0 && (Label(featureCharge[j]) == 0 || Label(featureCharge[j]) == label)
                            && !IsForm(featureCharge[j])) Reduce(j, keep);
                double centre = h.AverageMass / z + Constants.ProtonMass, half = ownMass / z, maxGap = 1.5 * 1.00335483507 / z;
                foreach (int dir in new[] { 1, -1 })
                {
                    double last = mz[i];
                    for (int j = i + dir; j >= 0 && j < mz.Length && Math.Abs(mz[j] - centre) <= half; j += dir)
                    {
                        if (Math.Abs(mz[j] - last) > maxGap) break;
                        if (featureCharge[j] == 0) Reduce(j, keep);
                        last = mz[j];
                    }
                }
            }
            return changed;
        }

        /// <summary>
        /// Diagnostics: the refinement of each given mass on the unsubtracted spectrum, as <see cref="Explain"/> reads it with
        /// no rounds of selection, or null where no hypothesis forms. The spectrum's features are built once. Results-neutral:
        /// it changes nothing <see cref="Find"/> reports.
        /// </summary>
        internal List<LadderHypothesis?> Probe(IReadOnlyList<double> masses, double[] mz, double[] intensity)
        {
            var (fmz, spectrum, fz) = BuildFeatures(mz, intensity);
            var probed = new List<LadderHypothesis?>(masses.Count);
            foreach (double mass in masses)
            {
                var fy = (double[])spectrum.Clone();
                probed.Add(Refine(mass, fmz, fy, spectrum, fz, null, null, false));
            }
            return probed;
        }

        /// <summary>
        /// Diagnostics: the refinement of one candidate mass on the unsubtracted spectrum, with each match's charge, m/z,
        /// observed and own (neighbour-capped) intensity, and the smooth fit; or why there is none.
        /// </summary>
        /// <param name="afterRounds">Explain on the residual after this many rounds of selection (0: the unsubtracted spectrum).</param>
        internal string Explain(double mass, double[] mz, double[] intensity, int afterRounds = 0)
        {
            var inv = System.Globalization.CultureInfo.InvariantCulture;
            var (fmz, spectrum, fz) = BuildFeatures(mz, intensity);
            var fy = (double[])spectrum.Clone();
            var claimed = new bool[fmz.Length];
            var prefix = new System.Text.StringBuilder();
            if (afterRounds > 0)
            {
                var candidates = AllCandidates(fmz, spectrum, fz, false);
                double maxLog = Math.Log(_options.MaxNullProbability);
                var accepted = new List<LadderHypothesis>();
                var spent = new List<LadderHypothesis>(); // v51
                for (int round = 0; round < afterRounds; round++)
                {
                    LadderHypothesis? best = null;
                    var pool = new List<LadderHypothesis>();
                    foreach (var m in candidates)
                    {
                        var c0 = Refine(m.Mass, fmz, fy, spectrum, fz, claimed, null, m.Decoy);
                        if (c0 == null || c0.LogNullProbability > maxLog || c0.Score <= 0) continue;
                        if (AlreadyAccepted(accepted, c0) || AlreadyAccepted(spent, c0)) continue;
                        pool.Add(c0);
                        if (best == null || c0.Score > best.Score) best = c0;
                    }
                    if (best == null) break;
                    var preferred = PreferParentOfFraction(best, pool, fmz, fy, spectrum, fz, claimed, accepted, maxLog);
                    if (preferred == null) { spent.Add(best); continue; }
                    best = preferred;
                    accepted.Add(best);
                    Subtract(best, fmz, spectrum, fy, fz, claimed);
                    candidates.AddRange(NewCandidates(candidates, accepted, fmz, fy, spectrum, fz, claimed, false));
                    prefix.AppendLine($"after round {round}: subtracted {best.AverageMass.ToString("F2", inv)}");
                }
            }
            var h = Refine(mass, fmz, fy, spectrum, fz, afterRounds > 0 ? claimed : null, null, false);
            if (h == null)
            {
                var raw = Match(mass, fmz, fy, fz, null, null, 0);
                int unclaimed = raw.Count(m => !claimed[m.PeakIndex]);
                return prefix + $"{mass.ToString("F2", inv)}: no hypothesis ({raw.Count} contiguous matches, {unclaimed} unclaimed)" + Environment.NewLine;
            }
            var own = OwnIntensities(h, fy);
            var c = SmoothCoefficients(own);
            var sb = new System.Text.StringBuilder();
            sb.AppendLine($"{h.AverageMass.ToString("F2", inv)} z{h.MinCharge}-{h.MaxCharge} n={h.Matches.Count} score={h.Score.ToString("G4", inv)} " +
                          $"lnP0={h.LogNullProbability.ToString("F1", inv)} fit={(c == null ? "none (not concave)" : "concave")}");
            for (int k = 0; k < h.Matches.Count; k++)
            {
                var (z, i) = h.Matches[k];
                double f = c == null ? double.NaN : Math.Exp(c.Value.A + c.Value.B * z + c.Value.C * z * z);
                double obs = h.ChargeIntensities?[k] ?? fy[i];
                sb.AppendLine($"  z{z} mz={fmz[i].ToString("F4", inv)} obs={obs.ToString("G4", inv)} peak={fy[i].ToString("G4", inv)} own={own[z].ToString("G4", inv)} " +
                              $"fit={f.ToString("G4", inv)}{(Label(fz[i]) > 0 ? $" cluster z{Label(fz[i])}" : "")}{(IsForm(fz[i]) ? " form" : "")}");
            }
            // the charges inside the range with no match: abstaining (an accepted species claimed a peak in the window, v12)
            // or empty
            var matchedCharges = h.Matches.Select(m => m.Charge).ToHashSet();
            var unmatched = new List<string>();
            for (int z = h.MinCharge; z <= h.MaxCharge; z++)
            {
                if (matchedCharges.Contains(z)) continue;
                double target = h.AverageMass / z + Constants.ProtonMass, tol = target * _options.RelativeTolerance;
                bool abstains = false;
                var held = new List<string>(); // what the window holds: each feature's height and charge label
                for (int i = LowerBound(fmz, target - tol); i < fmz.Length && fmz[i] <= target + tol; i++)
                {
                    if (claimed[i]) abstains = true;
                    held.Add($"{fy[i].ToString("G2", inv)}{(Label(fz[i]) > 0 ? $"@z{Label(fz[i])}" : "")}{(IsForm(fz[i]) ? "f" : "")}{(claimed[i] ? "c" : "")}");
                }
                unmatched.Add($"z{z} {(abstains ? "abstains" : "empty")} [{string.Join(" ", held)}]");
            }
            if (unmatched.Count > 0) sb.AppendLine("  unmatched: " + string.Join(", ", unmatched));
            return prefix + sb.ToString();
        }

        /// <summary>Every refined, significant hypothesis on the unsubtracted spectrum, best first (diagnostics and tests).</summary>
        internal List<LadderHypothesis> Hypotheses(double[] mz, double[] intensity, bool withDecoys = false)
        {
            double maxLog = Math.Log(_options.MaxNullProbability);
            var (fmz, fy, fz) = BuildFeatures(mz, intensity);
            return AllCandidates(fmz, fy, fz, withDecoys).Select(m => Refine(m.Mass, fmz, fy, fy, fz, null, null, m.Decoy))
                .Where(h => h != null).Select(h => h!)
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
            var obs = h.Matches.Select((m, k) => (m.Charge, Y: h.ChargeIntensities?[k] ?? intensity[m.PeakIndex]))
                .ToDictionary(p => p.Charge, p => p.Y);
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

        internal static (double A, double B, double C)? SmoothCoefficients(Dictionary<int, double> own)
        {
            var points = own.Where(p => p.Value > 0).Select(p => (Z: (double)p.Key, Y: p.Value)).OrderBy(p => p.Z).ToList();
            // v13: a run of up to three contaminated charge states escapes the neighbour cap and drags the first fit so far
            // that none sits twice above it. Before fitting, set aside those more than twice the median of their
            // neighbourhood; a smooth distribution never is, and a run of three still leaves the median of seven clean.
            // v14: the neighbourhood is the seven nearest matched charge states (three on each side, shifted inward at the
            // series' edges), not z ± 3, which at an edge held four points and let two contaminants keep each other.
            const int Neighbourhood = 7;
            var clean = new List<(double Z, double Y)>(points.Count);
            Span<double> near = stackalloc double[Neighbourhood]; // v54: sorted in place, not a list per charge state
            for (int i = 0; i < points.Count; i++)
            {
                int from = Math.Max(0, Math.Min(i - Neighbourhood / 2, points.Count - Neighbourhood));
                int count = Math.Min(Neighbourhood, points.Count - from);
                for (int q = 0; q < count; q++) near[q] = points[from + q].Y;
                near[..count].Sort();
                double median = count % 2 == 1 ? near[count / 2] : 0.5 * (near[count / 2 - 1] + near[count / 2]);
                if (points[i].Y <= 2 * median) clean.Add(points[i]);
            }
            if (clean.Count >= 3) points = clean;
            // v10: a co-eluting species adds to a charge state, never subtracts, so contamination sits above the curve. Refit
            // without the charge states more than twice above it until the set no longer changes (at most five passes);
            // adjacent contaminated pairs, which the neighbour cap cannot clip, no longer bend the fit.
            for (int pass = 0; pass < 5; pass++)
            {
                var fit = WeightedQuadratic(points);
                if (fit == null) return null;
                var (a, b, c) = fit.Value;
                var kept = points.Where(p => Math.Log(p.Y) - (a + b * p.Z + c * p.Z * p.Z) <= Math.Log(2)).ToList();
                if (kept.Count == points.Count || kept.Count < 3) return c < 0 ? fit : null;
                points = kept;
            }
            var last = WeightedQuadratic(points);
            return last is { C: < 0 } ? last : null;
        }

        /// <summary>
        /// Weighted least squares of ln y on (1, z, z²), weights y, whatever the curvature's sign; null when singular.
        /// Normal equations in centred and scaled charge u = (z − z̄)/s, solved by Cramer's rule, then mapped back to z.
        /// v8: the curvature's cofactor was wrong before (s3·t0 for s2·t1), and raw z (z⁴ ~ 10⁸) was poorly conditioned.
        /// </summary>
        private static (double A, double B, double C)? WeightedQuadratic(List<(double Z, double Y)> points)
        {
            if (points.Count < 3) return null;
            double wSum = points.Sum(p => p.Y);
            double zc = points.Sum(p => p.Y * p.Z) / wSum;
            double scale = Math.Max(1, Math.Sqrt(points.Sum(p => p.Y * (p.Z - zc) * (p.Z - zc)) / wSum));
            double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, t0 = 0, t1 = 0, t2 = 0;
            foreach (var (z, y) in points)
            {
                double w = y, l = Math.Log(y), u = (z - zc) / scale;
                s0 += w; s1 += w * u; s2 += w * u * u; s3 += w * u * u * u; s4 += w * u * u * u * u;
                t0 += w * l; t1 += w * u * l; t2 += w * u * u * l;
            }
            double det = s0 * (s2 * s4 - s3 * s3) - s1 * (s1 * s4 - s3 * s2) + s2 * (s1 * s3 - s2 * s2);
            if (!(Math.Abs(det) > 1e-12 * s0 * s0 * s0)) return null;
            double a = (t0 * (s2 * s4 - s3 * s3) - s1 * (t1 * s4 - s3 * t2) + s2 * (t1 * s3 - s2 * t2)) / det;
            double b = (s0 * (t1 * s4 - t2 * s3) - t0 * (s1 * s4 - s3 * s2) + s2 * (s1 * t2 - t1 * s2)) / det;
            double c = (s0 * (s2 * t2 - s3 * t1) - s1 * (s1 * t2 - s2 * t1) + t0 * (s1 * s3 - s2 * s2)) / det;
            // ln y = a + b (z − zc)/s + c (z − zc)²/s² = A + B z + C z²
            double cz = c / (scale * scale), bz = b / scale;
            return (a - bz * zc + cz * zc * zc, bz - 2 * cz * zc, cz);
        }

        /// <summary>
        /// The score of a series: Σ over its charge range of 2·min(observed, fitted) − fitted. A charge state the smooth
        /// distribution predicts but the spectrum lacks counts against the series by its predicted intensity, so a
        /// harmonic (2M predicting empty odd charges) scores low. Without a peaked fit, explained × fraction present.
        /// Charges in <paramref name="masked"/> are skipped: an accepted species took the signal there, so the window says
        /// nothing about this one (v8/v12; a true 2M's even charges, taken by M).
        /// </summary>
        private static double SmoothScore(LadderHypothesis h, double[] intensity, IReadOnlySet<int> masked)
        {
            var observed = OwnIntensities(h, intensity);
            var c = SmoothCoefficients(observed);
            int informative = h.MaxCharge - h.MinCharge + 1;
            if (c == null)
                return observed.Values.Sum() * h.Matches.Count / (informative - masked.Count);
            double score = 0;
            for (int z = h.MinCharge; z <= h.MaxCharge; z++)
            {
                if (masked.Contains(z)) continue;
                double f = Math.Exp(c.Value.A + c.Value.B * z + c.Value.C * z * z);
                double o = observed.TryGetValue(z, out var v) ? v : 0;
                score += 2 * Math.Min(o, f) - f;
            }
            return score;
        }

        /// <summary>Masses at local maxima of the charge-series vote that enough distinct charges support. On the decoy
        /// lattice a peak votes for (z + ½)·(x − p) at each label z; a cluster votes at the label of its own charge.</summary>
        internal List<double> Candidates(double[] mz, double[] intensity, int[] featureCharge, bool decoy)
        {
            double offset = Offset(decoy);
            double delta = _options.RelativeTolerance;
            double lnMin = Math.Log(_options.MinMass);
            int bins = (int)Math.Ceiling((Math.Log(_options.SearchMaxMass) - lnMin) / delta) + 1;
            // v54: the charges voting in a bin are bits (words per bin), not a hash set per bin: the same distinct counts
            // without ~1.4 million insertions, and their allocation, every round of a dense scan. The arrays are pooled.
            int zTop = MaxChargeFor(_options.SearchMaxMass);
            foreach (int code in featureCharge) zTop = Math.Max(zTop, Label(code));
            int words = (zTop >> 6) + 1;
            double[] vote = ArrayPool<double>.Shared.Rent(bins);
            double[] massVote = ArrayPool<double>.Shared.Rent(bins); // intensity × mass, so a candidate sits at the masses that voted, not a bin centre
            ulong[] charges = ArrayPool<ulong>.Shared.Rent(bins * words);
            ulong[] clusterCharges = ArrayPool<ulong>.Shared.Rent(bins * words);
            try
            {
                Array.Clear(vote, 0, bins);
                Array.Clear(massVote, 0, bins);
                Array.Clear(charges, 0, bins * words);
                Array.Clear(clusterCharges, 0, bins * words);
                for (int i = 0; i < mz.Length; i++)
                {
                    if (!(intensity[i] > 0)) continue;
                    // A resolved isotope cluster knows its charge and votes only there (v4).
                    int label = Label(featureCharge[i]);
                    int zFrom = label > 0 ? label : _options.MinCharge;
                    int zTo = label > 0 ? label : MaxChargeFor(_options.SearchMaxMass);
                    for (int z = zFrom; z <= zTo; z++)
                    {
                        double mass = (z + offset) * (mz[i] - Constants.ProtonMass);
                        if (mass > _options.SearchMaxMass) break; // the mass grows with z
                        if (mass < _options.MinMass || z > MaxChargeFor(mass)) continue;
                        int b = (int)((Math.Log(mass) - lnMin) / delta);
                        vote[b] += intensity[i];
                        massVote[b] += intensity[i] * mass;
                        charges[b * words + (z >> 6)] |= 1UL << (z & 63);
                        if (label > 0) clusterCharges[b * words + (z >> 6)] |= 1UL << (z & 63);
                    }
                }

                // A candidate is a local maximum of the raw vote (ties resolved to the lower bin); its support and mass are
                // taken over it and its two neighbours, so a series straddling a bin edge still counts as one.
                var found = new List<double>();
                for (int b = 1; b < bins - 1; b++)
                {
                    if (!(vote[b] > 0) || vote[b] < vote[b - 1] || vote[b] <= vote[b + 1]) continue;
                    int distinct = 0, certain = 0;
                    for (int k = b * words; k < (b + 1) * words; k++)
                    {
                        distinct += BitOperations.PopCount(charges[k - words] | charges[k] | charges[k + words]);
                        certain += BitOperations.PopCount(clusterCharges[k - words] | clusterCharges[k] | clusterCharges[k + words]);
                    }
                    if (distinct + certain < _options.MinCharges) continue; // a charge fixed by a resolved cluster counts twice
                    double w = vote[b - 1] + vote[b] + vote[b + 1];
                    found.Add((massVote[b - 1] + massVote[b] + massVote[b + 1]) / w);
                }
                return found;
            }
            finally
            {
                ArrayPool<double>.Shared.Return(vote);
                ArrayPool<double>.Shared.Return(massVote);
                ArrayPool<ulong>.Shared.Return(charges);
                ArrayPool<ulong>.Shared.Return(clusterCharges);
            }
        }

        /// <summary>The series a candidate mass explains: the strongest peak near each charge state, and the refined mass.</summary>
        /// <param name="touched">When given, collects every peak any charge window looked at, so a caller can tell
        /// whether the result can change after peaks are modified.</param>
        /// <param name="spectrum">The unsubtracted intensities: the null probability's neighbourhood is read from them, so it
        /// does not change as other species are subtracted and the refinement cache stays exact.</param>
        /// <param name="claimed">Peaks accepted species have claimed (null: none). They are never matched, and a charge
        /// window holding one abstains from the null probability and the score (v12): the accepted species explains that
        /// window, so it is evidence neither for nor against this one. A harmonic of an accepted species, whose windows all
        /// hold its peaks, is left with no evidence; a true 2M keeps its odd charges.</param>
        /// <param name="decoy">Refine on the decoy lattice: label z stands for charge z + ½.</param>
        /// <param name="windowTolerance">The relative half-width of every charge window (null: the configured tolerance). Set
        /// only when a second species shares the windows (v40), to keep this one's reading to its own peaks.</param>
        /// <param name="deferNull">Leave the null probability NaN, to be read by <see cref="WithNull"/> when the selection
        /// needs it (two charge-certain clusters still give −∞ at once); a split series is read in full.</param>
        private LadderHypothesis? Refine(double mass, double[] mz, double[] intensity, double[] spectrum, int[] featureCharge,
            bool[]? claimed, PeakSet? touched, bool decoy, double? windowTolerance = null, bool deferNull = false)
        {
            double offset = Offset(decoy);
            double rel = windowTolerance ?? _options.RelativeTolerance;
            List<(int Charge, int PeakIndex)> matches = new();
            for (int iteration = 0; iteration < 3; iteration++)
            {
                matches = Match(mass, mz, intensity, featureCharge, claimed, touched, offset, rel);
                // A charge state fixed by a resolved isotope cluster counts twice toward MinCharges (v4).
                if (matches.Count + matches.Count(m => Certain(featureCharge[m.PeakIndex], m.Charge)) < _options.MinCharges) return null;
                // v20: each charge state is read at the intensity-weighted mean of every peak in its window, not at its
                // tallest peak alone: real merged charge states are lobed, one centroid per lobe.
                var readings = matches.Select(m =>
                {
                    var (meanMz, weight) = WindowMean(mass, m.Charge, offset, mz, intensity, featureCharge, claimed, m.PeakIndex, rel);
                    return (Mass: (m.Charge + offset) * (meanMz - Constants.ProtonMass), Weight: weight);
                }).ToList();
                // v34: a series that reads any form of an unmixed cluster takes the intensity-weighted median of its charge
                // states' masses. A form's centre can sit a few isotopes off where its cluster holds only part of its
                // envelope, and where isotopes merge a window holds the family's neighbours too; the mean then drifted 5-13
                // Da toward the stronger neighbour (T-sim v1.2 R140000_R3a_family_high scan 15, the water loss;
                // R140000_R3b_family_high scan 13, the acetylated form). Elsewhere the v20 weighted mean stands.
                mass = matches.Any(m => IsForm(featureCharge[m.PeakIndex]))
                    ? WeightedMedian(readings)
                    : readings.Sum(r => r.Weight * r.Mass) / readings.Sum(r => r.Weight);
            }

            // v40: two species at one mass offset in many windows (a form 16 Da from its base, both inside every ±300 ppm
            // window at 45 kDa) read as their blend; this one is read from its own peaks, the other left for its own series.
            if (windowTolerance is null && !decoy
                && SecondSpecies(mass, matches, offset, mz, intensity, featureCharge, claimed) is { } split)
                return Refine(split.OwnMass, mz, intensity, spectrum, featureCharge, claimed, touched, decoy, split.HalfGap / split.OwnMass)
                    is { } own ? own with { SecondSpeciesMass = split.OtherMass } : null;

            int zLo = matches.Min(m => m.Charge), zHi = matches.Max(m => m.Charge);
            var abstaining = new HashSet<int>();
            if (claimed != null)
            {
                var matched = matches.Select(m => m.Charge).ToHashSet();
                for (int z = zLo; z <= zHi; z++)
                {
                    if (matched.Contains(z)) continue;
                    double target = mass / (z + offset) + Constants.ProtonMass, tol = target * rel;
                    for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                        if (claimed[i]) { abstaining.Add(z); break; }
                }
            }
            int missing = (zHi - zLo + 1) - matches.Count;
            // v27: each charge state's intensity is its whole window's, read at the refined mass from the peaks its mass was
            // read from (v20) and that subtraction takes with it.
            var read = matches.Select(m => WindowSum(mass, m.Charge, offset, mz, intensity, featureCharge, claimed, m.PeakIndex, touched, rel)).ToList();
            double explained = read.Sum();
            // Two or more charge states fixed by resolved isotope clusters (v4) are judged against how often clusters fixed at
            // those charges coincide at one mass by chance (v58): where no such cluster stands near any window, as in a sparse
            // scan, that is never, as v4 had it. Where the coincidence is not rare enough, the single-peak chance model reads
            // the matched peaks themselves, as for a series without clusters.
            int certainWindows = matches.Count(m => Certain(featureCharge[m.PeakIndex], m.Charge));
            double coincidence = certainWindows >= 2
                ? ClusterCoincidenceLogProbability(mass, zLo, zHi, abstaining, certainWindows, mz, featureCharge, offset, rel)
                : 0;
            double logNull = certainWindows >= 2 && coincidence <= Math.Log(_options.MaxNullProbability)
                ? coincidence
                : deferNull ? double.NaN
                : Math.Min(coincidence, LogNullProbability(mass, zLo, zHi, abstaining, matches.Select(m => intensity[m.PeakIndex]).ToList(), mz, spectrum, offset));
            // The reported (apex) charge stays the tallest matched peak's (v29): it sets each report's charge stratum for the
            // calibrated FDR, which was designed and measured on it, and v27's move to the largest window moved reports
            // between strata (T-sim v1.2, 17.5k z 11-20: 505 targets on v26, 347 on v27).
            int apex = matches.MaxBy(m => intensity[m.PeakIndex]).Charge;
            var hypothesis = new LadderHypothesis(mass, zLo, zHi, matches, explained, missing, 0, logNull, apex, decoy, read,
                matches.Where(m => IsForm(featureCharge[m.PeakIndex])).Select(m => m.Charge).Distinct().Count());
            return hypothesis with { Score = SmoothScore(hypothesis, intensity, abstaining) };
        }

        /// <summary>
        /// The intensity-weighted mean m/z and summed intensity of every usable peak in one charge state's window: positive,
        /// unclaimed, and charge-unknown or a cluster of this charge, within the relative tolerance of the predicted m/z.
        /// Real merged charge states on Orbitraps at R 15,000-17,500 are lobed, with one centroid per lobe and the tallest lobe
        /// changing from scan to scan; reading the tallest alone put thioredoxin about 1.5 Da light, the lobes' mean
        /// about 0.6 (CSD results/b2_mass_bias). CSD engine v20.
        /// </summary>
        /// <summary>
        /// A charge state's intensity: the summed intensity of every usable peak in its window (as <see cref="WindowMean"/>),
        /// the matched peak always included. CSD engine v27. Reading the matched peak alone made the intensity depend on
        /// whether the charge state's isotope walk completed: a complete walk becomes one feature with the cluster's summed
        /// intensity, and a walk broken by a missing isotope leaves single centroids, of which only the tallest was read. At
        /// R 140,000 a 42 kDa species read 1.8e7 at z 56 (one feature) and 3.5e6 at z 55 (eight centroids, 1.1e7 in all);
        /// the neighbour cap then cut its complete charge states, and its half, reading only those, outscored it (T-sim v1.2
        /// R140000_R3a_mix_pierce scan 24). Merged charge states at R 15,000-17,500 are lobed the same way (v20).
        /// </summary>
        /// <param name="touched">Collects the window's peaks, so a cached refinement is redone when any of them changes.</param>
        private double WindowSum(double mass, int label, double offset, double[] mz, double[] intensity, int[] featureCharge,
            bool[]? claimed, int matched, PeakSet? touched, double relativeTolerance)
        {
            double target = mass / (label + offset) + Constants.ProtonMass, tol = target * relativeTolerance;
            if (IsForm(featureCharge[matched])) return intensity[matched]; // v34: a matched form is read alone
            double w = 0;
            bool sawMatched = false;
            for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
            {
                touched?.Add(i);
                if (!(intensity[i] > 0)) continue;
                if (Label(featureCharge[i]) > 0 && Label(featureCharge[i]) != label) continue;
                if (IsForm(featureCharge[i])) continue; // v34: forms take no part in a window matched elsewhere
                if (claimed != null && claimed[i]) continue;
                w += intensity[i];
                if (i == matched) sawMatched = true;
            }
            return sawMatched ? w : w + intensity[matched];
        }

        private (double MeanMz, double Weight) WindowMean(double mass, int label, double offset, double[] mz, double[] intensity,
            int[] featureCharge, bool[]? claimed, int matched, double relativeTolerance)
        {
            // v34: a matched form is one species' whole charge state, read alone; otherwise forms take no part
            if (IsForm(featureCharge[matched])) return (mz[matched], intensity[matched]);
            double target = mass / (label + offset) + Constants.ProtonMass, tol = target * relativeTolerance;
            double w = 0, m = 0;
            for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
            {
                if (!(intensity[i] > 0)) continue;
                if (Label(featureCharge[i]) > 0 && Label(featureCharge[i]) != label) continue;
                if (IsForm(featureCharge[i])) continue;
                if (claimed != null && claimed[i]) continue;
                w += intensity[i];
                m += intensity[i] * mz[i];
            }
            return (m / w, w);
        }

        /// <summary>The smallest gap, over either cluster's spread, at which two clusters of a series' window masses are two
        /// species (CSD engine v40). Two-means splits one normal cluster at about 2.7 spreads and a flat one at 3.5, so lobes
        /// of one merged charge state stay one species.</summary>
        internal const double SecondSpeciesGapInSpreads = 4;

        /// <summary>The smallest gap between two species in one series' windows, in averagine envelope FWHMs at its mass (v40).
        /// A merged charge state's lobes come from its own ions, all within its envelope, so they lie within about one
        /// envelope width of each other (thioredoxin z 10 on an Exploris 240: two lobes 6 Da apart at 20 kDa, 0.8 of the
        /// width); species further apart cannot be one envelope's lobes (a base and its +16 Da form at 45 kDa: 1.4).</summary>
        internal const double SecondSpeciesMinGapInEnvelopeWidths = 1;

        /// <summary>
        /// Whether a series' windows hold two species at one mass offset (CSD engine v40). Every usable peak in every matched
        /// window (as <see cref="WindowMean"/> reads them) gives a mass, (z + offset)(m/z − p); the masses, weighted by
        /// intensity, are split in two by weighted two-means. Two species when the gap is at least
        /// <see cref="SecondSpeciesGapInSpreads"/> times either cluster's weighted spread and at least
        /// <see cref="SecondSpeciesMinGapDa"/>, each cluster stands in at least MinCharges windows, and each holds a tenth
        /// of the intensity. Then this series is the stronger cluster: its mass, and half the gap as its windows' reach.
        /// Lobes of one merged charge state scatter at random from charge to charge; a second species sits at the same
        /// mass in every window.
        /// </summary>
        private (double OwnMass, double HalfGap, double OtherMass)? SecondSpecies(double mass, List<(int Charge, int PeakIndex)> matches, double offset,
            double[] mz, double[] intensity, int[] featureCharge, bool[]? claimed)
        {
            var points = new List<(double Mass, double Weight, int Charge)>();
            foreach (var (z, matched) in matches)
            {
                if (IsForm(featureCharge[matched])) continue;
                double target = mass / (z + offset) + Constants.ProtonMass, tol = target * _options.RelativeTolerance;
                for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                {
                    if (!(intensity[i] > 0)) continue;
                    if (Label(featureCharge[i]) > 0 && Label(featureCharge[i]) != z) continue;
                    if (IsForm(featureCharge[i])) continue;
                    if (claimed != null && claimed[i]) continue;
                    points.Add(((z + offset) * (mz[i] - Constants.ProtonMass), intensity[i], z));
                }
            }
            if (points.Count < 2 * _options.MinCharges) return null;
            double c1 = points.Min(p => p.Mass), c2 = points.Max(p => p.Mass);
            bool[] second = new bool[points.Count];
            for (int it = 0; it < 30; it++)
            {
                for (int k = 0; k < points.Count; k++) second[k] = Math.Abs(points[k].Mass - c2) < Math.Abs(points[k].Mass - c1);
                double w1 = 0, m1 = 0, w2 = 0, m2 = 0;
                for (int k = 0; k < points.Count; k++)
                    if (second[k]) { w2 += points[k].Weight; m2 += points[k].Weight * points[k].Mass; }
                    else { w1 += points[k].Weight; m1 += points[k].Weight * points[k].Mass; }
                if (w1 == 0 || w2 == 0) return null;
                double n1 = m1 / w1, n2 = m2 / w2;
                if (n1 == c1 && n2 == c2) break;
                (c1, c2) = (n1, n2);
            }
            double Spread(bool inSecond, double centre)
            {
                double w = 0, v = 0;
                for (int k = 0; k < points.Count; k++)
                    if (second[k] == inSecond) { w += points[k].Weight; v += points[k].Weight * (points[k].Mass - centre) * (points[k].Mass - centre); }
                return Math.Sqrt(v / w);
            }
            double gap = c2 - c1, s1 = Spread(false, c1), s2 = Spread(true, c2);
            double weight1 = points.Where((_, k) => !second[k]).Sum(p => p.Weight), weight2 = points.Where((_, k) => second[k]).Sum(p => p.Weight);
            int windows1 = points.Where((_, k) => !second[k]).Select(p => p.Charge).Distinct().Count();
            int windows2 = points.Where((_, k) => second[k]).Select(p => p.Charge).Distinct().Count();
            if (gap < SecondSpeciesMinGapInEnvelopeWidths * 2 * FormHalfWidth(mass) || gap < SecondSpeciesGapInSpreads * Math.Max(s1, s2)) return null;
            if (windows1 < _options.MinCharges || windows2 < _options.MinCharges) return null;
            if (Math.Min(weight1, weight2) < 0.1 * (weight1 + weight2)) return null;
            return weight1 >= weight2 ? (c1, gap / 2, c2) : (c2, gap / 2, c1);
        }

        /// <summary>A refinement read with its null probability, if it was deferred (v48): its windows' abstentions and matched
        /// residuals are read as <see cref="Refine"/> reads them, unchanged since while the refinement is not dirty.</summary>
        private LadderHypothesis WithNull(LadderHypothesis h, double[] mz, double[] residual, double[] spectrum, bool[]? claimed)
        {
            if (!double.IsNaN(h.LogNullProbability)) return h;
            double offset = Offset(h.IsDecoy), rel = _options.RelativeTolerance, mass = h.AverageMass;
            int zLo = h.Matches.Min(m => m.Charge), zHi = h.Matches.Max(m => m.Charge);
            var abstaining = new HashSet<int>();
            if (claimed != null)
            {
                var matched = h.Matches.Select(m => m.Charge).ToHashSet();
                for (int z = zLo; z <= zHi; z++)
                {
                    if (matched.Contains(z)) continue;
                    double target = mass / (z + offset) + Constants.ProtonMass, tol = target * rel;
                    for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                        if (claimed[i]) { abstaining.Add(z); break; }
                }
            }
            return h with { LogNullProbability = LogNullProbability(mass, zLo, zHi, abstaining, h.Matches.Select(m => residual[m.PeakIndex]).ToList(), mz, spectrum, offset) };
        }

        /// <summary>
        /// ln P that peaks scattered at random would give the series' hits. For a threshold T, a charge window of width
        /// 2·tolerance·(m/z) holds a peak at least as intense as T with probability 1 − exp(−ρ_T·width), where ρ_T is the
        /// density of peaks of intensity ≥ T within ± <see cref="ChargeLadderOptions.LocalDensityHalfWindow"/> Th, the
        /// series' own isotope envelope excluded (plus one peak, so an empty neighbourhood is not taken as zero density).
        /// The mean of those probabilities over the L = zHi − zLo + 1 windows is the binomial p, and the upper tail at
        /// k_T = the number of matched peaks ≥ T is the probability. T runs over the matched intensities; the smallest
        /// probability is kept, times the number of thresholds tried (Bonferroni). At T = the weakest match every
        /// neighbour of that intensity counts, as in v3; a series far above its neighbours is no longer taken for chance
        /// because weak peaks crowd it (CSD engine v7).
        /// </summary>
        /// <summary>
        /// ln P that clusters fixed at each window's charge, standing at random at their local density, would give a series
        /// this many charge-certain windows beside its first (CSD engine v58). In each window (as <see cref="LogNullProbability"/>
        /// lays them out: non-abstaining charges zLo-zHi) the clusters fixed at that window's charge within ±
        /// <see cref="ChargeLadderOptions.LocalDensityHalfWindow"/> Th, the series' own envelope excluded, give a density ρ, and
        /// the window holds one by chance with probability 1 − exp(−ρ·width), width = 2·tolerance·(m/z). The mean over the L
        /// windows is the binomial p; the series' first certain window anchors its mass, so the tail is P(X ≥ k − 1) over the
        /// other L − 1. With no such cluster near any window the coincidence is impossible: −∞, as v4 had every two-cluster
        /// series. On crowded resolved scans v4's rule certified chance: on Jurkat rep1 fract5 (R 240,000) one-scan target
        /// features were 8,705 and one-scan decoy features 8,745, nearly every report with lnP0 = −∞.
        /// </summary>
        internal double ClusterCoincidenceLogProbability(double mass, int zLo, int zHi, IReadOnlySet<int> abstaining, int certainWindows,
            double[] mz, int[] featureCharge, double offset, double relativeTolerance)
        {
            if (certainWindows < 2) return 0;
            var windows = Enumerable.Range(zLo, zHi - zLo + 1).Where(z => !abstaining.Contains(z)).ToList();
            int n = windows.Count;
            if (n < 2) return 0;
            double halfWindow = _options.LocalDensityHalfWindow, ownMass = OwnEnvelopeHalfWidth(mass), sum = 0;
            foreach (int label in windows)
            {
                double z = label + offset, target = mass / z + Constants.ProtonMass;
                double own = Math.Min(halfWindow * 0.9, ownMass / z + relativeTolerance * target);
                int count = 0;
                for (int i = LowerBound(mz, target - halfWindow); i < mz.Length && mz[i] <= target + halfWindow; i++)
                    if (Math.Abs(mz[i] - target) >= own && CertainAt(featureCharge[i], label)) count++;
                double width = 2 * relativeTolerance * target, span = 2 * (halfWindow - own);
                sum += 1 - Math.Exp(-count / span * width);
            }
            double p = sum / n;
            if (!(p > 0)) return double.NegativeInfinity;
            return UpperTailLn(Math.Min(p, 1 - 1e-12), n - 1, Math.Min(certainWindows - 1, n - 1));
        }

        /// <summary>Whether a feature is a cluster fixed at this charge: a resolved cluster labelled with it, or a form of an
        /// unmixed cluster walked at it (as <see cref="Certain"/> reads a matched window's feature).</summary>
        private static bool CertainAt(int code, int charge) => Label(code) == charge || (IsForm(code) && WalkCharge(code) == charge);

        internal double LogNullProbability(double mass, int zLo, int zHi, IReadOnlySet<int> abstaining, IReadOnlyList<double> matchedIntensities,
            double[] mz, double[] intensity, double offset)
        {
            var thresholds = matchedIntensities.Where(v => v > 0).Distinct().OrderBy(v => v).ToArray();
            if (thresholds.Length == 0) return 0;
            // v12: windows an accepted species explains abstain; the binomial runs over the rest.
            var windows = Enumerable.Range(zLo, zHi - zLo + 1).Where(z => !abstaining.Contains(z)).ToList();
            int n = windows.Count, levels = thresholds.Length;
            double halfWindow = _options.LocalDensityHalfWindow;
            // v3: the series' own isotope envelope (±3σ of the averagine mass spread, σ ≈ 0.0232·√M Da, at that charge) is
            // not crowding; only the rest of the neighbourhood is counted.
            double ownMass = OwnEnvelopeHalfWidth(mass);
            // v54: each window's neighbours are counted against the thresholds as they are read (reach[r]: neighbours at
            // least as intense as r thresholds), not copied and sorted; a dense scan has ~560 per window, and sorting them
            // was two-fifths of its time. The counts, and the sums over windows in window order, are those of v7-v53.
            // How many thresholds a neighbour reaches is looked up by its rank among the spectrum's intensities, ranked once
            // per spectrum (a dense yeast scan: ~35,000 calls, each over ~65 windows and ~16,500 neighbours).
            // A spectrum intensity v reaches threshold t (v >= t) exactly when more intensities are at most v than are below
            // t: atMost[i] > below[j]. A neighbour of rank u = atMost[i] reaches none when u <= below[0], all when
            // u > below[levels - 1], else reachOf[u - below[0] - 1].
            var ranks = RanksOf(intensity);
            Span<int> below = levels < 512 ? stackalloc int[levels] : new int[levels];
            for (int j = 0; j < levels; j++) below[j] = LowerBound(ranks.Ascending, thresholds[j]);
            int first = below[0], last = below[levels - 1];
            int[] reachOf = ArrayPool<int>.Shared.Rent(Math.Max(1, last - first));
            Span<int> reach = levels < 512 ? stackalloc int[levels + 1] : new int[levels + 1];
            Span<double> p = levels < 512 ? stackalloc double[levels] : new double[levels];
            try
            {
                for (int j = 0, u = first + 1; u <= last; u++)
                {
                    while (j < levels && below[j] < u) j++;
                    reachOf[u - first - 1] = j;
                }
                p.Clear();
                int[] atMost = ranks.AtMost;
                for (int w = 0; w < n; w++)
                {
                    double z = windows[w] + offset;
                    double target = mass / z + Constants.ProtonMass;
                    double own = Math.Min(halfWindow * 0.9, ownMass / z + _options.RelativeTolerance * target);
                    reach.Clear();
                    // The neighbours lie within ± halfWindow and outside the series' own envelope (|m/z − target| >= own):
                    // two runs of the sorted m/z, bounded by the comparisons v7-v53 made peak by peak.
                    int from = LowerBound(mz, target - halfWindow), to = LowerBound(mz, target + halfWindow);
                    int ownFrom = from;
                    for (int count = to - from; count > 0;)
                    {
                        int half = count >> 1;
                        if (mz[ownFrom + half] - target > -own) count = half;
                        else { ownFrom += half + 1; count -= half + 1; }
                    }
                    int ownTo = ownFrom;
                    for (int count = to - ownFrom; count > 0;)
                    {
                        int half = count >> 1;
                        if (mz[ownTo + half] - target >= own) count = half;
                        else { ownTo += half + 1; count -= half + 1; }
                    }
                    for (int i = from; i < ownFrom; i++)
                        if (atMost[i] > first) reach[atMost[i] > last ? levels : reachOf[atMost[i] - first - 1]]++;
                    for (int i = ownTo; i < to; i++)
                        if (atMost[i] > first) reach[atMost[i] > last ? levels : reachOf[atMost[i] - first - 1]]++;
                    double width = 2 * _options.RelativeTolerance * target, span = 2 * (halfWindow - own);
                    // neighbours at least as intense as threshold j: those reaching more than j thresholds
                    int atLeast = 0;
                    for (int j = levels - 1; j >= 0; j--)
                    {
                        atLeast += reach[j + 1];
                        p[j] += 1 - Math.Exp(-(atLeast + 1) / span * width);
                    }
                }
            }
            finally
            {
                ArrayPool<int>.Shared.Return(reachOf);
            }

            double best = 0;
            for (int j = 0; j < levels; j++)
            {
                double t = thresholds[j];
                int k = matchedIntensities.Count(v => v >= t);
                best = Math.Min(best, UpperTailLn(Math.Clamp(p[j] / n, 1e-12, 1 - 1e-12), n, k));
            }
            return Math.Min(0, best + Math.Log(levels));
        }

        /// <summary>ln P(X ≥ k) for X ~ Binomial(n, p), by log-sum-exp so tiny probabilities keep their precision.</summary>
        private static double UpperTailLn(double p, int n, int k)
        {
            double max = double.NegativeInfinity;
            Span<double> terms = n - k + 1 <= 512 ? stackalloc double[n - k + 1] : new double[n - k + 1];
            for (int j = k; j <= n; j++) { terms[j - k] = MathNet.Numerics.Distributions.Binomial.PMFLn(p, n, j); max = Math.Max(max, terms[j - k]); }
            double sum = 0;
            foreach (double t in terms) sum += Math.Exp(t - max);
            return max + Math.Log(sum);
        }

        /// <summary>
        /// The strongest peak near each charge state's predicted m/z, kept only within the series: the run of charges
        /// (single missing charges allowed) that holds the most matched intensity. A real species' charge states are
        /// contiguous; matches scattered over the whole charge range are coincidences. A window holding a claimed peak and
        /// no unclaimed match abstains (v12) and is not missing: another species explains it, so it neither supports nor
        /// breaks the run (v18; two species whose ladders coincide over a few charges otherwise cut the weaker one in two).
        /// Only as many consecutive abstaining charges as such a coincidence can span are bridged
        /// (<see cref="MaxBridgedCharges"/>, v19): a longer stretch is a fraction lying along an accepted species.
        /// </summary>
        /// <param name="offset">0 for targets; for decoys label z stands for charge z + offset.</param>
        private List<(int Charge, int PeakIndex)> Match(double mass, double[] mz, double[] intensity, int[] featureCharge, bool[]? claimed,
            PeakSet? touched, double offset, double? relativeTolerance = null)
        {
            var all = new List<(int Charge, int PeakIndex)>();
            int zMax = MaxChargeFor(mass);
            Span<bool> abstaining = zMax < 1024 ? stackalloc bool[zMax + 1] : new bool[zMax + 1]; // v54: flags by charge
            abstaining.Clear();
            for (int z = _options.MinCharge; z <= zMax; z++)
            {
                double target = mass / (z + offset) + Constants.ProtonMass;
                double tol = target * (relativeTolerance ?? _options.RelativeTolerance);
                int lo = LowerBound(mz, target - tol);
                int best = -1;
                bool sawClaimed = false;
                for (int i = lo; i < mz.Length && mz[i] <= target + tol; i++)
                {
                    touched?.Add(i);
                    if (Label(featureCharge[i]) > 0 && Label(featureCharge[i]) != z) continue; // a cluster matches only at its own charge
                    if (IsForm(featureCharge[i]) && Math.Abs(mz[i] - target) * (z + offset) > FormHalfWidth(mass)) continue; // v34
                    // A5 variant A: a form is one species' charge state at its walk charge, read by a target only there and
                    // at its own mass; a decoy (charge z + 1/2) reading it at label z has no target mirror.
                    if (offset != 0 && IsForm(featureCharge[i])) continue;
                    if (claimed != null && claimed[i]) { sawClaimed = true; continue; } // v12: what an accepted species explains is not evidence
                    if (intensity[i] > 0 && (best < 0 || intensity[i] > intensity[best])) best = i;
                }
                if (best >= 0) all.Add((z, best));
                else if (sawClaimed) abstaining[z] = true;
                // v44: above the charge limit a series goes on only while it holds every charge. A species there has its
                // own peaks at each one; a double read over its half's peaks finds them only at even charges, and bridging
                // the odd ones took the half's every charge state (a 111 kDa phantom double of 55.7 kDa).
                else if (z > _options.MaxCharge) break;
            }

            // The run of all[runStart..k]; v54 keeps the best run's bounds, not a copy of it at every improvement.
            int runStart = 0, bestStart = 0, bestEnd = -1;
            double bestSum = 0, sum = 0;
            for (int k = 0; k < all.Count; k++)
            {
                int missing = 0, bridged = 0;
                if (k > 0)
                    for (int z = all[k - 1].Charge + 1; z < all[k].Charge; z++)
                        if (abstaining[z]) bridged++;
                        else missing++;
                bool tooLong = k > 0 && bridged > MaxBridgedCharges(mass, (all[k - 1].Charge + all[k].Charge) / 2);
                if (missing > 1 || tooLong) { runStart = k; sum = 0; }
                sum += intensity[all[k].PeakIndex];
                if (sum > bestSum) { bestSum = sum; bestStart = runStart; bestEnd = k; }
            }
            return all.GetRange(bestStart, bestEnd - bestStart + 1);
        }

        /// <summary>
        /// Resolved isotope clusters become single features (CSD engine v4). Starting from the strongest unassigned peak,
        /// for each charge z walk up and down in steps of the isotope spacing 1.00335/z, taking the strongest unassigned peak
        /// within <see cref="ChargeLadderOptions.IsotopeTolerancePpm"/>, or within a third of the spacing where that is
        /// tighter, so neighbouring isotope windows never overlap (v9; v4–v8 skipped such charges, and at 140k the true
        /// charge of a large protein was never tried).
        /// The charge giving the most peaks wins (ties to the higher charge), and at least
        /// <see cref="ChargeLadderOptions.MinClusterIsotopes"/> peaks make a cluster. A cluster becomes one feature at its
        /// intensity-weighted mean m/z (the average-mass m/z when the envelope is complete) with its summed intensity and
        /// its charge; every other peak passes through with charge 0 (unknown). Features are sorted by m/z.
        /// </summary>
        /// <param name="clusters">Receives each cluster made (diagnostics): the charge it was walked at, whether that charge
        /// is kept on the feature (v11 leaves it to the ladder at the edge of resolution), and its member peaks' indices.</param>
        private (double[] Mz, double[] Intensity, int[] Charge) BuildFeatures(double[] mz, double[] intensity,
            List<(int Z, bool ChargeKept, int[] Members)>? clusters = null)
        {
            var splits = new List<(int Z, int F, double Mass)>();
            var built = BuildFeatures(mz, intensity, null, splits, clusters);
            // v24: a cluster is split into two species only where its species shows the second at two or more charge states.
            var corroborated = splits.Where(s => splits.Where(o => o.F == s.F && SameSpecies(o.Mass, s.Mass)).Select(o => o.Z).Distinct()
                .Count() >= MinSuperposedCharges).ToList();
            if (corroborated.Count == splits.Count) return built;
            clusters?.Clear();
            return BuildFeatures(mz, intensity, corroborated, null, clusters);
        }

        /// <summary>The features this search builds from a spectrum (diagnostics): m/z, intensity and charge (0 when unknown).</summary>
        internal (double[] Mz, double[] Intensity, int[] Charge) Features(double[] mz, double[] intensity) => BuildFeatures(mz, intensity);

        [ThreadStatic] private static List<string>? _walkTrace;
        [ThreadStatic] private static (double Lo, double Hi) _walkTraceRange;

        /// <summary>
        /// Diagnostics: the feature-building pass over a spectrum, traced for every walk started at a peak inside
        /// [<paramref name="lo"/>, <paramref name="hi"/>] m/z: whether the peak was already in a cluster when its turn came,
        /// each charge whose walk gathered enough peaks (members, fitted charge, and the check that set it aside), and for
        /// the walk chosen the checks that follow (v6 peaks between isotopes, a finer lattice, v43 chance) and what was made.
        /// Results-neutral: the pass is the one <see cref="Find"/> makes.
        /// </summary>
        internal List<string> ExplainWalks(double[] mz, double[] intensity, double lo, double hi)
        {
            _walkTrace = new List<string>();
            _walkTraceRange = (lo, hi);
            try { BuildFeatures(mz, intensity); return _walkTrace; }
            finally { _walkTrace = null; }
        }

        /// <summary>Tests: the features with every walk traced, so each walk's checks run in their written order (v57 runs
        /// v43's chance test first when nothing is traced).</summary>
        internal (double[] Mz, double[] Intensity, int[] Charge) FeaturesInWrittenOrder(double[] mz, double[] intensity)
        {
            _walkTrace = new List<string>();
            _walkTraceRange = (double.NegativeInfinity, double.PositiveInfinity);
            try { return BuildFeatures(mz, intensity); }
            finally { _walkTrace = null; }
        }

        /// <summary>The isotope clusters this search makes of a spectrum (diagnostics: their charges against the truth).</summary>
        internal List<(int Z, bool ChargeKept, int[] Members)> Clusters(double[] mz, double[] intensity)
        {
            var clusters = new List<(int Z, bool ChargeKept, int[] Members)>();
            BuildFeatures(mz, intensity, clusters);
            return clusters;
        }

        /// <summary>
        /// The number of a species' charge states at which its clusters must each hold a second species at a fraction of
        /// the charge before any of them is split (CSD engine v24). A real monomer beside its dimer is on every even charge
        /// state of the dimer where the monomer's own charge state is, and each reads 7-15x its neighbours (T-sim v1.2
        /// R140000_R1_trap_high: z 4, 6 and 8 of 6,883.8 Da). Chance does not repeat that way: a faint real cluster whose
        /// isotope near the noise dipped reads 2-4x at one charge state (MSV000084001 Cyto_1 scan 428: z 14 of 12,244 Da).
        /// </summary>
        internal const int MinSuperposedCharges = 2;

        /// <summary>The largest chance probability a walked cluster may have and still be a cluster (CSD engine v43).</summary>
        internal const double MaxChanceClusterProbability = 1e-3;

        /// <summary>
        /// Whether a walked cluster is what chance gives at its local peak density (CSD engine v43). Each step of the walk
        /// takes a peak within tolerance t of its target; peaks at density ρ (per Th, within ± 1 Th of the cluster, its own
        /// members left out) put one there with probability p = 1 − exp(−2ρt), so n members in a row arise by chance with
        /// probability p^(n−1). Above <see cref="MaxChanceClusterProbability"/> the cluster is not made: its peaks stay single
        /// and charge-unknown. In a dense CE-MS scan (PXD059108 SunLab run 1, scan 1432: 28 peaks per Th near m/z 945, p ≈
        /// 0.4 at z 24) chance clusters fixed wrong charges and, two of them, made a third of Exo Klenow certain (v4); in
        /// sparse spectra p is a few percent and real clusters stand.
        /// </summary>
        private static bool IsChanceCluster(List<int> members, int z, double[] mz, double[] intensity, double configuredTol)
        {
            double centre = members.Average(j => mz[j]);
            double d = 1.00335483507 / z, tol = Math.Min(configuredTol, d / 3);
            var own = members.ToHashSet();
            int count = 0;
            for (int i = LowerBound(mz, centre - 1); i < mz.Length && mz[i] <= centre + 1; i++)
                if (intensity[i] > 0 && !own.Contains(i)) count++;
            double p = 1 - Math.Exp(-(count / 2.0) * 2 * tol);
            return Math.Pow(p, members.Count - 1) > MaxChanceClusterProbability;
        }

        /// <summary>How far below the walked charge the members' fitted charge may fall with the charge still kept on the
        /// cluster (CSD engine v38): a quarter, half of the walk's own limit (0.5).</summary>
        internal const double CompressedChargeMargin = 0.25;

        /// <summary>The charge from which the walk expects the textbook spacing even with the resolving power given (v50).
        /// Pulled-together peaks read a z cluster as z + 1 and pulled-apart expectation reads a z + 1 cluster as z; the
        /// spacing cannot tell which, and a family's overlapping forms do not pull together as one averagine envelope does
        /// (T-sim v1.2 R70000_R3a_family_high: with v39's compression its z 53 clusters walked at z 52, and their forms,
        /// certain at the walk charge (v34), made 13 of 25 distinct masses at 70k; 84.6 -> 48.0% precision). Below it a
        /// species holds few charge states and needs its clusters' charges (v39's recall gains at 7.5k R1 and 17.5k R2,
        /// a z 11 envelope kept at z 11); above it v38's margin leaves a compressed cluster's charge to the ladder, which
        /// holds many charge states to tell z from z + 1 (v39 changed neither precision nor recall at 35k).</summary>
        internal const int CompressionMaxCharge = 20;

        private static readonly System.Collections.Concurrent.ConcurrentDictionary<(double R, int Z, int MzBucket), double> Compression = new();

        /// <summary>The walk's spacing factor at a peak's m/z and a charge: <see cref="ApparentSpacingFactor"/> for the
        /// mass that charge implies, under the instrument width there. 1 without a resolving power, and from
        /// <see cref="CompressionMaxCharge"/> up (v50); 1 where the spacing is
        /// over 2.5 line widths (the maxima sit at the isotopes) or under 0.4 (the isotopes merge, and the walk finds no
        /// cluster); 1 where the envelope shows no separate maxima. Cached for every search, per resolving power, charge
        /// and whole m/z.</summary>
        internal double CompressionAt(double mz, int z)
        {
            if (_options.ResolvingPowerAt200 is not double r || z >= CompressionMaxCharge) return 1;
            double fwhm = Math.Pow(mz, 1.5) / (r * Math.Sqrt(200)), ratio = 1.00335483507 / z / fwhm;
            if (ratio >= 2.5 || ratio < 0.4) return 1;
            return Compression.GetOrAdd((r, z, (int)Math.Round(mz)), key =>
            {
                double f = ApparentSpacingFactor(z * (key.MzBucket - Constants.ProtonMass), z, Math.Pow(key.MzBucket, 1.5) / (r * Math.Sqrt(200)));
                return double.IsFinite(f) ? f : 1;
            });
        }

        /// <summary>
        /// How far apart an averagine envelope's centroids sit, over its isotope spacing, at charge
        /// <paramref name="charge"/> under a Gaussian line of FWHM <paramref name="fwhmTh"/> (CSD engine v39). The
        /// isotopologues are summed on a fine grid, the local maxima above a tenth of the highest are refined by a parabola,
        /// and their least-squares spacing over consecutive isotope steps is divided by 1.00335/z, as the walk fits its
        /// members. Overlapping peaks pull each maximum toward its stronger neighbour, so the factor falls below 1 as the
        /// spacing nears the line width. NaN when fewer than three maxima stand apart (the isotopes merge) or two
        /// neighbouring maxima are more than 1.5 spacings apart (one has merged away).
        /// </summary>
        internal static double ApparentSpacingFactor(double mass, int charge, double fwhmTh)
        {
            const double spacing = 1.00335483507;
            var averagine = new Averagine();
            int index = averagine.GetMostIntenseMassIndex(mass);
            var masses = averagine.GetAllTheoreticalMasses(index);
            var intensities = averagine.GetAllTheoreticalIntensities(index);
            var lines = masses.Zip(intensities, (m, y) => ((m + charge * Constants.ProtonMass) / charge, y)).OrderBy(l => l.Item1).ToArray();
            double sigma = fwhmTh / 2.354820045030949, d = spacing / charge;
            double lo = lines[0].Item1 - 4 * sigma, hi = lines[^1].Item1 + 4 * sigma, step = Math.Min(sigma, d) / 20;
            int n = (int)((hi - lo) / step) + 1;
            var y = new double[n];
            // v48: only the lines within 8σ of x contribute (u² < 64); x rises, so the first of them only moves right. The same
            // terms in the same order as testing every line.
            int first = 0;
            for (int k = 0; k < n; k++)
            {
                double x = lo + k * step, sum = 0;
                while (first < lines.Length && (x - lines[first].Item1) / sigma >= 8) first++;
                for (int l = first; l < lines.Length; l++)
                {
                    double u = (x - lines[l].Item1) / sigma;
                    if (u <= -8) break;
                    if (u * u < 64) sum += lines[l].Item2 * Math.Exp(-0.5 * u * u);
                }
                y[k] = sum;
            }
            double top = y.Max();
            var maxima = new List<double>();
            for (int k = 1; k + 1 < n; k++)
            {
                if (!(y[k] > y[k - 1] && y[k] >= y[k + 1]) || y[k] < 0.1 * top) continue;
                double denom = y[k - 1] - 2 * y[k] + y[k + 1];
                maxima.Add(lo + k * step + (denom < 0 ? 0.5 * (y[k - 1] - y[k + 1]) / denom * step : 0));
            }
            if (maxima.Count < 3) return double.NaN;
            for (int k = 1; k < maxima.Count; k++)
                if (maxima[k] - maxima[k - 1] > 1.5 * d) return double.NaN;
            double kMean = (maxima.Count - 1) / 2.0, mMean = maxima.Average(), sxx = 0, sxy = 0;
            for (int k = 0; k < maxima.Count; k++) { sxx += (k - kMean) * (k - kMean); sxy += (k - kMean) * (maxima[k] - mMean); }
            return sxy / sxx / d;
        }

        /// <summary>Two masses the ladder would take for one species (as for accepted species, within the relative tolerance).</summary>
        private bool SameSpecies(double a, double b) => Math.Abs(a - b) <= _options.RelativeTolerance * Math.Max(a, b);

        /// <param name="allowed">The splits (charge, fraction, cluster mass) that may be made; null allows every one.</param>
        /// <param name="splits">Receives every split the clusters call for, when not null.</param>
        private (double[] Mz, double[] Intensity, int[] Charge) BuildFeatures(double[] mz, double[] intensity,
            List<(int Z, int F, double Mass)>? allowed, List<(int Z, int F, double Mass)>? splits,
            List<(int Z, bool ChargeKept, int[] Members)>? clusters = null)
        {
            const double spacing = 1.00335483507;
            int n = mz.Length;
            var assigned = new bool[n];
            var features = new List<(double Mz, double Y, int Z)>();
            foreach (int i in Enumerable.Range(0, n).OrderByDescending(k => intensity[k]))
            {
                var trace = _walkTrace != null && mz[i] >= _walkTraceRange.Lo && mz[i] <= _walkTraceRange.Hi ? _walkTrace : null;
                if (assigned[i] || !(intensity[i] > 0))
                {
                    if (trace != null && intensity[i] > 0) trace.Add($"peak {mz[i].ToString("F4", System.Globalization.CultureInfo.InvariantCulture)} ({intensity[i].ToString("G3", System.Globalization.CultureInfo.InvariantCulture)}): already in a cluster");
                    continue;
                }
                double configuredTol = _options.IsotopeTolerancePpm * 1e-6 * mz[i];
                trace?.Add($"peak {mz[i].ToString("F4", System.Globalization.CultureInfo.InvariantCulture)} ({intensity[i].ToString("G3", System.Globalization.CultureInfo.InvariantCulture)}): walks");
                List<int>? best = null, bestSteps = null;
                int bestZ = 0;
                double bestDeviation = double.PositiveInfinity, bestFitted = double.NaN;
                for (int z = _options.MaxCharge; z >= _options.MinCharge; z--)
                {
                    double d = spacing / z;
                    // v39: with the resolving power known, the walk expects the spacing the centroids actually show.
                    double compression = CompressionAt(mz[i], z);
                    d *= compression;
                    double tol = Math.Min(configuredTol, d / 3);
                    var members = new List<int> { i };
                    var steps = new List<int> { 0 };
                    foreach (int dir in new[] { 1, -1 })
                        for (int k = 1; ; k++)
                        {
                            double target = mz[i] + dir * k * d;
                            int lo = LowerBound(mz, target - tol), pick = -1;
                            for (int j = lo; j < n && mz[j] <= target + tol; j++)
                                if (!assigned[j] && j != i && intensity[j] > 0 && (pick < 0 || intensity[j] > intensity[pick])) pick = j;
                            if (pick < 0) break;
                            members.Add(pick);
                            steps.Add(dir * k);
                        }
                    if (members.Count < _options.MinClusterIsotopes) continue;
                    string Walked() => $"  z{z}: {members.Count} peaks";
                    // v9: the members' own spacing (least-squares slope of m/z on isotope step) fixes the charge. A walk at
                    // z ± 1 drifts by only d/z per step, so at high charge it collects the same isotopes; it is kept only if
                    // its charge is within half a unit of the fitted one, and among equal counts the nearer charge wins.
                    // v45: weighted by intensity. Walks at z and z ± 1 share the cluster's strong core isotopes and differ at
                    // its weak edges, where a dense spectrum offers a peak at any step: unweighted, the edges set the slope
                    // (PXD059108 SunLab run 1 scan 1408: carbonic anhydrase's z 41 cluster walked one step further at z 42 on
                    // a stray peak and fitted 42).
                    double wSum = members.Sum(j => intensity[j]);
                    double kMean = steps.Select((k, q) => k * intensity[members[q]]).Sum() / wSum;
                    double mMean = members.Sum(j => intensity[j] * mz[j]) / wSum;
                    double sxx = steps.Select((k, q) => intensity[members[q]] * (k - kMean) * (k - kMean)).Sum();
                    double sxy = steps.Select((k, q) => intensity[members[q]] * (k - kMean) * (mz[members[q]] - mMean)).Sum();
                    double fitted = spacing / (sxy / sxx) * compression, deviation = Math.Abs(fitted - z);
                    if (!(deviation <= 0.5)) { trace?.Add(Walked() + $", fits z {fitted.ToString("F2", System.Globalization.CultureInfo.InvariantCulture)}: off by over half a charge (v9)"); continue; }
                    if (best != null && (members.Count < best.Count || (members.Count == best.Count && deviation >= bestDeviation))) { trace?.Add(Walked() + $", fits {fitted.ToString("F2", System.Globalization.CultureInfo.InvariantCulture)}: fewer than z{bestZ}'s {best.Count}"); continue; }
                    // v5: a real envelope shows most of the isotopes averagine predicts for its mass; a few peaks that
                    // happen to sit one spacing apart in a dense spectrum do not.
                    double clusterMz = members.Sum(j => intensity[j] * mz[j]) / members.Sum(j => intensity[j]);
                    if (members.Count < Math.Ceiling(0.5 * ExpectedIsotopes(z * (clusterMz - Constants.ProtonMass)))) { trace?.Add(Walked() + ": under half the isotopes averagine expects (v5)"); continue; }
                    trace?.Add(Walked() + $", fits {fitted.ToString("F2", System.Globalization.CultureInfo.InvariantCulture)}: best so far");
                    best = members;
                    bestSteps = steps;
                    bestZ = z;
                    bestDeviation = deviation;
                    bestFitted = fitted;
                }
                if (best == null) { trace?.Add("  no walk kept"); continue; }
                // v57 (speed only): untraced, v43's chance test runs first: it is the cheapest, and in a dense scan it sets
                // aside most walks. Each check only reads, so their order changes nothing made; traced walks keep the
                // written order below, for their reasons.
                if (trace == null && IsChanceCluster(best, bestZ, mz, intensity, configuredTol)) continue;
                // v6: every other (or every third) isotope of a higher charge also walks as a cluster; it is not made.
                if (HasPeaksBetweenIsotopes(best, spacing / bestZ, mz, intensity)) { trace?.Add($"  z{bestZ} ({best.Count} peaks): peaks between its isotopes (v6), not made"); continue; }
                if (IsOnAFinerLattice(best, bestZ, mz, intensity)) { trace?.Add($"  z{bestZ} ({best.Count} peaks): on a finer lattice, not made"); continue; }
                // v43: in a dense forest every step of a walk finds a peak by chance; such a cluster is no cluster.
                if (trace != null && IsChanceCluster(best, bestZ, mz, intensity, configuredTol)) { trace.Add($"  z{bestZ} ({best.Count} peaks): chance at its local density (v43), not made"); continue; }
                // v56: a walk threaded through a regular isotope lattice of a higher charge is that lattice walked at a wrong charge.
                if (IsInAHigherChargeLattice(best, bestZ, i, mz, intensity, configuredTol) is int lattice) { trace?.Add($"  z{bestZ} ({best.Count} peaks): its span is a z{lattice} lattice, not made"); continue; }
                // v22: two envelopes on one isotope lattice, joined by their tails, are two species; keep the starting one.
                (best, bestSteps) = SeparateJoinedEnvelopes(best, bestSteps!, bestZ, mz, intensity);
                foreach (int j in best) assigned[j] = true;

                double w = best.Sum(j => intensity[j]);
                // v11: a cluster walked at a tolerance tighter than the configured one (spacing under three configured
                // tolerances) is at the edge of resolution, where peaks pull together and the spacing reads short; it is
                // merged into one feature, but its charge is left to the ladder.
                // v38: the same pull reads a charge one too high wherever isotopes are about an instrument width apart, at
                // any tolerance. Pulling together only shortens the spacing, so a true z cluster fits above z, never below.
                // Members fitting more than a quarter charge below the walked charge are the next charge down, compressed:
                // that charge too is left to the ladder (T-sim v1.2: 941 of 1,675 charge-kept clusters one charge high,
                // and 26 of about 60,000 right ones).
                int featureZ = spacing / bestZ >= 3 * configuredTol && !(bestFitted < bestZ - CompressedChargeMargin) ? bestZ : 0;
                trace?.Add($"  made: z{bestZ}, {best.Count} peaks, charge {(featureZ > 0 ? "kept" : "left to the ladder")}");
                // v21: a charge-certain cluster may be two species, one at its charge and one at a fraction of it.
                var superposed = featureZ > 0 ? Superposed(best, bestSteps!, bestZ, mz, intensity) : null;
                if (superposed is { } candidate)
                {
                    double clusterMass = bestZ * (best.Sum(j => intensity[j] * mz[j]) / w - Constants.ProtonMass);
                    int f = bestZ / candidate.LowZ;
                    splits?.Add((bestZ, f, clusterMass));
                    if (allowed != null && !allowed.Any(a => a.Z == bestZ && a.F == f && SameSpecies(a.Mass, clusterMass))) superposed = null;
                }
                // v34: a cluster on one isotope lattice may be several forms of one protein (a base, its
                // oxidised form, its water loss), joined without a valley. Each further form recurs at two charge states
                // before it is split off (v24), as a superposition must.
                var forms = superposed == null ? Unmix(best, bestSteps!, bestZ, mz, intensity) : null;
                // a form's m/z is its fitted envelope's mean, on the line the members' m/z follow over their steps: a weak
                // form whose far isotopes the walk did not reach would read toward its neighbour from its members alone
                var walk = bestSteps!;
                double walkStep = walk.Average(), walkMz = best.Average(j => mz[j]);
                double walkSxx = walk.Sum(t => (t - walkStep) * (t - walkStep));
                double slope = walkSxx > 0 ? walk.Select((t, q) => (t - walkStep) * (mz[best[q]] - walkMz)).Sum() / walkSxx : spacing / bestZ;
                double FormMz(double step) => walkMz + slope * (step - walkStep);
                if (forms != null)
                {
                    var formMasses = forms.Select(f => bestZ * (FormMz(f.MeanStep) - Constants.ProtonMass)).ToList();
                    for (int j = 1; j < forms.Count; j++) splits?.Add((bestZ, UnmixSplit, formMasses[j]));
                    if (allowed != null)
                    {
                        for (int j = forms.Count - 1; j >= 1; j--)
                        {
                            if (allowed.Any(a => a.Z == bestZ && a.F == UnmixSplit && SameSpecies(a.Mass, formMasses[j]))) continue;
                            for (int q = 0; q < best.Count; q++) forms[0].Share[q] += forms[j].Share[q]; // an uncorroborated form stays with the main one
                            forms.RemoveAt(j);
                        }
                        if (forms.Count == 1) forms = null;
                    }
                }
                if (forms != null)
                {
                    // each form keeps the cluster's charge, or none at the edge of resolution (v11)
                    foreach (var f in forms) features.Add((FormMz(f.MeanStep), f.Share.Sum(), featureZ | FormFlag | (bestZ << WalkShift)));
                    foreach (var f in forms) clusters?.Add((bestZ, featureZ > 0, best.Where((_, q) => f.Share[q] > 0).ToArray()));
                }
                else if (superposed is { } two)
                {
                    // The species at Z/f goes on past the cluster where the walk at Z stopped at a gap in its own isotopes:
                    // left behind, its last isotopes formed a ladder of their own about 5 Da heavy (T-sim v1.2, 140k).
                    var lowMembers = new List<int>(best);
                    var lowShare = new List<double>(two.Low);
                    double lowStep = spacing / two.LowZ, lowTol = Math.Min(configuredTol, lowStep / 3);
                    foreach (int dir in new[] { 1, -1 })
                    {
                        double edge = Enumerable.Range(0, best.Count).Where(q => two.Low[q] > 0).Max(q => dir * mz[best[q]]) * dir;
                        for (int k = 1; ; k++)
                        {
                            double target = edge + dir * k * lowStep;
                            int lo = LowerBound(mz, target - lowTol), pick = -1;
                            for (int j = lo; j < n && mz[j] <= target + lowTol; j++)
                                if (!assigned[j] && intensity[j] > 0 && (pick < 0 || intensity[j] > intensity[pick])) pick = j;
                            if (pick < 0) break;
                            assigned[pick] = true;
                            lowMembers.Add(pick);
                            lowShare.Add(intensity[pick]);
                        }
                    }
                    features.Add(Feature(lowMembers, lowShare.ToArray(), mz, two.LowZ));
                    features.Add(Feature(best, two.High, mz, bestZ));
                    clusters?.Add((two.LowZ, true, lowMembers.ToArray()));
                    clusters?.Add((bestZ, true, best.ToArray()));
                }
                else
                {
                    // v49: the walk stops at the first missing isotope; a species' far isotopes go on past one, and left
                    // behind they read as a ladder 13-23 Da off it at its high charges (T-sim v1.2 R140000_R3a_single_high scan
                    // 30: 37,853.4 Da over z 55-75 beside 37,836.6, from isotopes 41-42 past a missing 40). The cluster goes on
                    // along its own lattice past single missing isotopes, within its species' envelope (6σ of averagine),
                    // taking only a tail: peaks under TailFraction of its tallest member. A strong peak past a gap is another
                    // species', and a walk on another charge's lattice reaches other forms there (T-sim v1.2
                    // R70000_R3a_family_high scan 13, its z 53 clusters walked at z 52); the extension stops at it.
                    double walkD = spacing / bestZ * CompressionAt(mz[i], bestZ), walkTol = Math.Min(configuredTol, walkD / 3);
                    double clusterMz = best.Sum(j => intensity[j] * mz[j]) / w, tallestMember = best.Max(j => intensity[j]);
                    double envelope = 2 * OwnEnvelopeHalfWidth(bestZ * (clusterMz - Constants.ProtonMass)) / bestZ;
                    foreach (int dir in new[] { 1, -1 })
                    {
                        double edge = dir > 0 ? best.Max(j => mz[j]) : best.Min(j => mz[j]);
                        int missing = 0;
                        for (int k = 1; missing < 2; k++)
                        {
                            double target = edge + dir * k * walkD;
                            if (Math.Abs(target - clusterMz) > envelope) break;
                            int pick = -1;
                            for (int j = LowerBound(mz, target - walkTol); j < n && mz[j] <= target + walkTol; j++)
                                if (!assigned[j] && intensity[j] > 0 && (pick < 0 || intensity[j] > intensity[pick])) pick = j;
                            if (pick < 0) { missing++; continue; }
                            if (intensity[pick] > TailFraction * tallestMember) break;
                            missing = 0;
                            assigned[pick] = true;
                            best.Add(pick);
                        }
                    }
                    w = best.Sum(j => intensity[j]);
                    features.Add((best.Sum(j => intensity[j] * mz[j]) / w, w, featureZ));
                    clusters?.Add((bestZ, featureZ > 0, best.ToArray()));
                }
            }
            for (int i = 0; i < n; i++)
                if (!assigned[i] && intensity[i] > 0) features.Add((mz[i], intensity[i], 0));
            features.Sort((a, b) => a.Mz.CompareTo(b.Mz));
            return (features.Select(f => f.Mz).ToArray(), features.Select(f => f.Y).ToArray(), features.Select(f => f.Z).ToArray());
        }

        /// <summary>
        /// How far below the strongest member on each side a run of cluster members must fall for the walk to have joined
        /// two envelopes there. A single species' envelope is unimodal; an isotope at under a tenth of its maximum on both
        /// sides is where two envelopes' tails meet.
        /// </summary>
        internal const double ValleyDepth = 10;

        /// <summary>The share of a cluster's tallest member under which a peak past a missing isotope is its tail (v49): its
        /// far isotopes past a gap are a few percent of it (T-sim v1.2 140k: under 1%); a family's other forms reached on a
        /// wrong lattice are 10-50%.</summary>
        internal const double TailFraction = 0.1;

        /// <summary>
        /// The part of a walked cluster that holds its starting peak (step 0), once it is cut where it joins two envelopes
        /// (CSD engine v22). A proteoform and its oxidised form (+15.995 Da, 15.94 isotope spacings) or its water loss
        /// (−18.011 Da, −17.95) sit on one isotope lattice within a few ppm; at high resolving power their faint tails meet
        /// and the walk ran on through both, giving one cluster read at an in-between mass (T-sim v1.2
        /// R140000_R2_family_high: 8,754.7 Da from 8,748.7 and 8,764.7). The cut is made at the faintest member of a run of
        /// at least two consecutive members each under 1/<see cref="ValleyDepth"/> of the strongest member on both sides,
        /// and only when both sides are clusters in their own right (enough isotopes for their mass, as in v5). A single
        /// weak isotope between strong ones (a dimer's isotopes between its monomer's, v21) is no such run.
        /// </summary>
        private (List<int> Members, List<int> Steps) SeparateJoinedEnvelopes(List<int> members, List<int> steps, int z, double[] mz, double[] intensity)
        {
            var order = Enumerable.Range(0, members.Count).OrderBy(q => steps[q]).ToList();
            var m = order.Select(q => members[q]).ToList();
            var s = order.Select(q => steps[q]).ToList();
            bool Viable(List<int> part)
            {
                if (part.Count < _options.MinClusterIsotopes) return false;
                double partMz = part.Sum(j => intensity[j] * mz[j]) / part.Sum(j => intensity[j]);
                return part.Count >= Math.Ceiling(0.5 * ExpectedIsotopes(z * (partMz - Constants.ProtonMass)));
            }
            while (true)
            {
                int n = m.Count;
                var leftMax = new double[n];
                var rightMax = new double[n];
                for (int a = 1; a < n; a++) leftMax[a] = Math.Max(leftMax[a - 1], intensity[m[a - 1]]);
                for (int b = n - 2; b >= 0; b--) rightMax[b] = Math.Max(rightMax[b + 1], intensity[m[b + 1]]);
                bool Faint(int v) => v > 0 && v < n - 1 && intensity[m[v]] * ValleyDepth <= Math.Min(leftMax[v], rightMax[v]);
                int cut = -1;
                foreach (int v in Enumerable.Range(1, Math.Max(0, n - 2)).Where(v => Faint(v) && (Faint(v - 1) || Faint(v + 1)))
                             .OrderBy(v => intensity[m[v]]))
                    if (Viable(m.GetRange(0, v)) && Viable(m.GetRange(v + 1, n - v - 1))) { cut = v; break; }
                if (cut < 0) return (m, s);
                if (s.IndexOf(0) < cut) { m = m.GetRange(0, cut); s = s.GetRange(0, cut); }
                else { m = m.GetRange(cut + 1, n - cut - 1); s = s.GetRange(cut + 1, n - cut - 1); }
            }
        }

        /// <summary>The split code v34's forms carry in the corroboration list (v21's superpositions carry their fraction f).</summary>
        private const int UnmixSplit = -1;

        /// <summary>
        /// The flag on a feature's charge code that marks it one form of an unmixed cluster (v34). Forms of one cluster are
        /// separate species, each the whole of its charge state: a window whose matched peak is a form reads that form
        /// alone, and a window matched elsewhere reads no form (<see cref="WindowMean"/>, <see cref="WindowSum"/>,
        /// <see cref="Subtract"/>). Averaged with the rest of the window, as v20 averages the lobes of a merged charge state,
        /// a refinement started between two forms stayed at their blend.
        /// </summary>
        private const int FormFlag = 1 << 16;

        /// <summary>Where a form's code keeps the charge its cluster was walked at (v34), above the label and the flag.</summary>
        private const int WalkShift = 17;

        /// <summary>A feature's charge (0 when unknown), without the form flag.</summary>
        internal static int Label(int code) => code & (FormFlag - 1);

        /// <summary>
        /// Whether a matched feature fixes its charge state as a resolved cluster does (v4): a charge-certain cluster, or a
        /// form of an unmixed cluster matched at the charge its cluster was walked at (v34). A form is an averagine envelope
        /// fitted on a resolved isotope lattice, no chance peak; a ladder at a fraction of its mass reads it at another
        /// charge and gains nothing from it.
        /// </summary>
        private static bool Certain(int code, int charge) => Label(code) > 0 || (IsForm(code) && WalkCharge(code) == charge);

        /// <summary>The charge a form's cluster was walked at (v34); 0 for any other feature.</summary>
        private static int WalkCharge(int code) => IsForm(code) ? code >> WalkShift : 0;

        /// <summary>
        /// Candidate masses the forms of unmixed clusters give directly (v34): each form is one species' charge state at its
        /// cluster's walk charge, so forms of one mass at enough distinct charges (MinCharges) are a candidate at their
        /// intensity-weighted median. A weak form beside a strong one need not peak in the vote, where leftovers of the
        /// stronger form, already accepted, still count (T-sim v1.2 R140000_R3a_family_high: the water loss, 18 Da from
        /// the base).
        /// </summary>
        private List<double> FormSeeds(double[] mz, double[] intensity, int[] featureCharge)
        {
            var left = Enumerable.Range(0, mz.Length).Where(i => IsForm(featureCharge[i]) && intensity[i] > 0)
                .Select(i => (Mass: WalkCharge(featureCharge[i]) * (mz[i] - Constants.ProtonMass), Z: WalkCharge(featureCharge[i]), Weight: intensity[i]))
                .ToList();
            var seeds = new List<double>();
            // Around the strongest form left, the forms within the tolerance of it; not a chain of neighbours, which runs
            // from a water loss through a mis-centred form or two into its base.
            while (left.Count > 0)
            {
                var top = left.MaxBy(f => f.Weight);
                double tol = _options.RelativeTolerance * top.Mass;
                var group = left.Where(f => Math.Abs(f.Mass - top.Mass) <= tol).ToList();
                left.RemoveAll(f => Math.Abs(f.Mass - top.Mass) <= tol);
                if (group.Select(f => f.Z).Distinct().Count() >= _options.MinCharges)
                    seeds.Add(WeightedMedian(group.Select(f => (f.Mass, f.Weight)).ToList()));
            }
            return seeds;
        }

        /// <summary>Whether a feature is one form of an unmixed cluster (v34).</summary>
        private static bool IsForm(int code) => (code & FormFlag) != 0;


        /// <summary>A further form's fitted height, as a share of the main form's, below which it is not split off (v34).</summary>
        internal const double UnmixMinShare = 0.05;

        /// <summary>
        /// On a further form's own isotopes (near its apex, where its model is at least twice the other forms' together), the
        /// observed intensity above the other forms' model must reach this share of its own model on at least three quarters
        /// of at least three isotopes (v34), as v23 asks of a superposition.
        /// </summary>
        internal const double UnmixOwnExcess = 0.5;

        /// <summary>
        /// The forms a walked cluster holds on one isotope lattice (CSD engine v34), or null when it is one. A
        /// proteoform's oxidised form (+15.995 Da, 15.94 isotope spacings) and water loss (−18.011 Da, −17.95) lie on its
        /// isotope lattice within 0.06 spacing, so at high resolving power one walk takes all three. v22 cuts them apart
        /// only at a valley; a weaker form beside a strong one leaves none (T-sim v1.2 R140000_R3a_family_high: 89-93
        /// isotopes per cluster, the base read at the blend, 5 Da heavy, and the water loss, a tenth of the base, never
        /// found).
        /// <para>The main form is an averagine envelope at the cluster's smoothed apex. A further form is the averagine
        /// envelope, at least one envelope width (FWHM, in isotopes) from every form so far, that explains most of what the
        /// forms so far leave; it is kept when its height is at least <see cref="UnmixMinShare"/> of the main form's and its
        /// own isotopes stand above the other forms (<see cref="UnmixOwnExcess"/>). Heights are refitted together
        /// (non-negative least squares by coordinate descent) after each form. Each member's intensity is shared among the
        /// forms in proportion to their fitted envelopes there.</para>
        /// </summary>
        /// <returns>Each form's share of every member's intensity, in <paramref name="members"/>' order, and the walk step
        /// of its fitted envelope's mean; the main form first.</returns>
        private List<(double[] Share, double MeanStep)>? Unmix(List<int> members, List<int> steps, int z, double[] mz, double[] intensity)
        {
            int n = members.Count;
            if (n < 2 * _options.MinClusterIsotopes) return null;
            int s0 = steps.Min(), length = steps.Max() - s0 + 1;
            var obs = new double[length];
            for (int q = 0; q < n; q++) obs[steps[q] - s0] += intensity[members[q]];
            double clusterMz = members.Sum(j => intensity[j] * mz[j]) / members.Sum(j => intensity[j]);
            double clusterMass = z * (clusterMz - Constants.ProtonMass);
            var (profile, apex) = AveragineProfile(clusterMass);
            // Forms at least an envelope width (FWHM) apart; each is matched only within half that (FormHalfWidth), so no
            // charge-state window ever takes two.
            int width = Math.Max(1, profile.Count(v => v >= 0.5));
            double Model(int centre, int t) { int k = t - centre + apex; return k >= 0 && k < profile.Length ? profile[k] : 0; }

            var smooth = Enumerable.Range(0, length).Select(t => obs[Math.Max(0, t - 1)] + obs[t] + obs[Math.Min(length - 1, t + 1)]).ToArray();
            var centres = new List<int> { Array.IndexOf(smooth, smooth.Max()) };
            var heights = new List<double> { 0 };
            void Refit()
            {
                for (int round = 0; round < 20; round++)
                    for (int j = 0; j < centres.Count; j++)
                    {
                        double num = 0, den = 0;
                        for (int t = 0; t < length; t++)
                        {
                            double others = 0;
                            for (int i = 0; i < centres.Count; i++) if (i != j) others += heights[i] * Model(centres[i], t);
                            double m = Model(centres[j], t);
                            num += (obs[t] - others) * m;
                            den += m * m;
                        }
                        heights[j] = den > 0 ? Math.Max(0, num / den) : 0;
                    }
            }
            double Fitted(int t) { double f = 0; for (int i = 0; i < centres.Count; i++) f += heights[i] * Model(centres[i], t); return f; }
            Refit();

            while (centres.Count < MaxForms)
            {
                int bestCentre = -1;
                double bestGain = 0, bestHeight = 0;
                for (int c = 0; c < length; c++)
                {
                    if (centres.Any(e => Math.Abs(e - c) < width)) continue;
                    double num = 0, den = 0;
                    for (int t = 0; t < length; t++) { double m = Model(c, t); num += (obs[t] - Fitted(t)) * m; den += m * m; }
                    double h = den > 0 ? num / den : 0;
                    if (h > 0 && h * h * den > bestGain) { bestGain = h * h * den; bestCentre = c; bestHeight = h; }
                }
                if (bestCentre < 0 || bestHeight < UnmixMinShare * heights[0]) break;
                // its own isotopes: near its apex, where it is at least twice the other forms' model together
                var own = Enumerable.Range(0, length)
                    .Where(t => Model(bestCentre, t) >= 0.5 && bestHeight * Model(bestCentre, t) >= 2 * Fitted(t)).ToList();
                int standing = own.Count(t => obs[t] - Fitted(t) >= UnmixOwnExcess * bestHeight * Model(bestCentre, t));
                if (own.Count < _options.MinClusterIsotopes || 4 * standing < 3 * own.Count) break;
                centres.Add(bestCentre);
                heights.Add(bestHeight);
                Refit();
                if (heights.Skip(1).Any(h => h < UnmixMinShare * heights[0])) { centres.RemoveAt(centres.Count - 1); heights.RemoveAt(heights.Count - 1); Refit(); break; }
            }
            if (centres.Count == 1) return null;

            // Each centre was placed as it was added; with isotope heights scattered a form can sit an isotope or a few off
            // (a weak form's centre pulled toward its stronger neighbour, the main form's toward a further one). Least
            // squares over all centres together, one isotope at a time, settles them.
            double Sse() { double e = 0; for (int t = 0; t < length; t++) { double d = obs[t] - Fitted(t); e += d * d; } return e; }
            for (int pass = 0, moved = 1; moved > 0 && pass < 20; pass++)
            {
                moved = 0;
                for (int j = 0; j < centres.Count; j++)
                    foreach (int step in new[] { -1, 1 })
                    {
                        int from = centres[j], to = from + step;
                        if (to < 0 || to >= length || Enumerable.Range(0, centres.Count).Any(i => i != j && Math.Abs(centres[i] - to) < width)) continue;
                        var kept = heights.ToArray();
                        double before = Sse();
                        centres[j] = to;
                        Refit();
                        if (Sse() < before * (1 - 1e-9)) { moved++; break; }
                        centres[j] = from;
                        for (int i = 0; i < kept.Length; i++) heights[i] = kept[i];
                    }
            }
            if (heights.Skip(1).Any(h => h < UnmixMinShare * heights[0])) return null;

            var shares = centres.Select(_ => new double[n]).ToList();
            for (int q = 0; q < n; q++)
            {
                int t = steps[q] - s0;
                double total = Fitted(t);
                for (int j = 0; j < centres.Count; j++)
                    shares[j][q] = total > 0 ? intensity[members[q]] * heights[j] * Model(centres[j], t) / total
                        : (j == Enumerable.Range(0, centres.Count).MinBy(i => Math.Abs(centres[i] - t)) ? intensity[members[q]] : 0);
            }
            // the envelope's mean isotope, as a walk step: the apex step plus the averagine's mean offset from its apex
            double meanOffset = Enumerable.Range(0, profile.Length).Sum(k => k * profile[k]) / profile.Sum() - apex;
            return centres.Select((c, j) => (shares[j], s0 + c + meanOffset)).ToList();
        }

        /// <summary>The value at which the cumulative weight first reaches half the total (values sorted ascending).</summary>
        private static double WeightedMedian(List<(double Mass, double Weight)> values)
        {
            var sorted = values.OrderBy(v => v.Mass).ToList();
            double half = 0.5 * sorted.Sum(v => v.Weight), running = 0;
            foreach (var v in sorted)
            {
                running += v.Weight;
                if (running >= half) return v.Mass;
            }
            return sorted[^1].Mass;
        }

        /// <summary>The most forms one cluster is unmixed into (v34): a base and three modified forms.</summary>
        private const int MaxForms = 4;

        /// <summary>The averagine isotope profile nearest a mass, in isotope order, as a share of its tallest isotope, and the
        /// tallest isotope's index.</summary>
        private static (double[] Profile, int Apex) AveragineProfile(double mass)
        {
            int index = AveragineModel.GetMostIntenseMassIndex(mass);
            double[] masses = AveragineModel.GetAllTheoreticalMasses(index), heights = AveragineModel.GetAllTheoreticalIntensities(index);
            var order = Enumerable.Range(0, masses.Length).OrderBy(i => masses[i]).ToArray();
            double max = heights.Max();
            var profile = order.Select(i => heights[i] / max).ToArray();
            return (profile, Array.IndexOf(profile, profile.Max()));
        }

        /// <summary>One feature from a cluster's members, each carrying the given share of its intensity.</summary>
        private static (double Mz, double Y, int Z) Feature(List<int> members, double[] share, double[] mz, int z)
        {
            double w = share.Sum();
            return (members.Select((j, q) => share[q] * mz[j]).Sum() / w, w, z);
        }

        /// <summary>
        /// The ratio of observed to predicted intensity at which every f-th isotope of a charge-Z cluster is taken for a
        /// second species at Z/f: at 3, at least two thirds of those isotopes' intensity is not the charge-Z species'. A
        /// lone envelope reads about 1.15 at its apex phase (a Gaussian envelope of σ ≈ 2 isotopes), up to 1.5 for the
        /// narrowest envelopes the engine reports.
        /// </summary>
        internal const double SuperposedExcess = 3;

        /// <summary>
        /// The excess each interior isotope of the phase must show on its own, on at least three quarters of at least three
        /// such isotopes (CSD engine v23). A real monomer beside its dimer reads 6-24x on every one (T-sim v1.2
        /// R140000_R1_trap_high); a jagged lone envelope reached 3.1x in sum from two isotopes, its others reading 0.2-1.2x
        /// (R140000_R2_single_high scan 3, where v21 reported a third of 8,073 Da).
        /// </summary>
        internal const double SuperposedMemberExcess = 2;

        /// <summary>
        /// A charge-Z cluster that is two species (CSD engine v21): one at Z, and one at Z/f (f = 2 or 3) whose isotopes
        /// are every f-th isotope of the cluster. A monomer at z k beside its dimer at 2k is the case: M's isotopes at z k
        /// lie on every other isotope of 2M's, summed into one centroid, and the walk at 2k takes them all, so M had no
        /// charge state of its own (T-sim v1.2 trap scenarios at R ≥ 35k). The charge-Z species' envelope is smooth, so
        /// at each of those isotopes it is about the geometric mean of the two neighbouring isotopes. When the isotopes of
        /// one phase (interior ones, with both neighbours in the cluster) carry at least <see cref="SuperposedExcess"/>
        /// times that in sum, the excess is the species at Z/f. Returns each member's intensity for the species at Z/f
        /// and at Z, or null when the cluster is one species or the species at Z/f is too short to be a cluster itself.
        /// </summary>
        private (int LowZ, double[] Low, double[] High)? Superposed(List<int> members, List<int> steps, int z, double[] mz, double[] intensity)
        {
            var byStep = new Dictionary<int, int>();
            for (int q = 0; q < members.Count; q++) byStep[steps[q]] = members[q];
            static int Mod(int a, int f) => ((a % f) + f) % f;
            (int F, int Phase, double Ratio)? pick = null;
            foreach (int f in new[] { 2, 3 })
            {
                if (z % f != 0 || z / f < _options.MinCharge) continue;
                for (int phase = 0; phase < f; phase++)
                {
                    double observed = 0, predicted = 0;
                    int interior = 0, consistent = 0;
                    foreach (var (s, j) in byStep)
                    {
                        if (Mod(s - phase, f) != 0) continue;
                        if (!byStep.TryGetValue(s - 1, out int a) || !byStep.TryGetValue(s + 1, out int b)) continue;
                        interior++;
                        double expected = Math.Sqrt(intensity[a] * intensity[b]);
                        if (intensity[j] >= SuperposedMemberExcess * expected) consistent++;
                        observed += intensity[j];
                        predicted += expected;
                    }
                    // v23: a second species shows on most of its isotopes; one or two isotopes of a jagged envelope do not
                    // make one.
                    if (interior < 3 || 4 * consistent < 3 * interior || !(predicted > 0)) continue;
                    double ratio = observed / predicted;
                    if (ratio >= SuperposedExcess && (pick == null || ratio > pick.Value.Ratio)) pick = (f, phase, ratio);
                }
            }
            if (pick is not { } chosen) return null;
            var low = new double[members.Count];
            var high = new double[members.Count];
            for (int q = 0; q < members.Count; q++)
            {
                int s = steps[q];
                double y = intensity[members[q]];
                if (Mod(s - chosen.Phase, chosen.F) != 0) { high[q] = y; continue; }
                bool hasA = byStep.TryGetValue(s - 1, out int a), hasB = byStep.TryGetValue(s + 1, out int b);
                double share = hasA && hasB ? Math.Sqrt(intensity[a] * intensity[b]) : hasA ? intensity[a] : hasB ? intensity[b] : 0;
                high[q] = Math.Min(share, y);
                low[q] = y - high[q];
            }
            int lowZ = z / chosen.F, lowCount = low.Count(v => v > 0);
            double lowMz = members.Select((j, q) => low[q] * mz[j]).Sum() / low.Sum();
            if (lowCount < _options.MinClusterIsotopes || lowCount < Math.Ceiling(0.5 * ExpectedIsotopes(lowZ * (lowMz - Constants.ProtonMass))))
                return null;
            return (lowZ, low, high);
        }

        /// <summary>
        /// The higher charge whose isotope lattice the walk's span is, or null (CSD engine v56). Through the walk's starting
        /// peak, for each charge c above the walk's up to MaxCharge, the lattice positions at c's spacing across the walk's
        /// m/z span are counted as filled when a peak at no less than a fifth of the walk's weakest member stands within the
        /// isotope tolerance (or a third of c's spacing where tighter); only positions off the walk's own isotope grid count,
        /// since a multiple of z holds the walk's own isotopes and they are no evidence of another lattice. The chance of a filled position is read from the
        /// span's peaks off that lattice (their density over the span outside the lattice windows), so a lattice does not
        /// raise its own baseline, and the binomial chance of as many filled positions must be at most
        /// <see cref="MaxChanceClusterProbability"/> over the number of charges tried. A walk a regular higher-charge lattice
        /// explains, with at least as many filled positions as the walk has members, is that lattice threaded at a wrong
        /// charge: at high charge a 10 ppm window is a large share of the spacing, and a walk at another charge finds a peak
        /// at nearly every step. In T-sim v1.2 R140000_R3a_family_high scan 27 the five forms of a 39.8 kDa family stand at
        /// z 69 on nearly one lattice; its own z 69 walk stopped at a missing isotope (4 peaks, under v5's count), and a walk
        /// at z 52 took 13 of its isotopes and read 30,058.7 Da. v6 had set such walks aside for the peaks between their
        /// isotopes; judged against off-lattice positions it no longer does, as an incommensurate lattice fills those too.
        /// In a random forest the positions of any lattice through the start fill at the off-lattice rate.
        /// </summary>
        /// <remarks>v57 (speed only, the same answer): each peak of the span is placed on its nearest position at c, where
        /// v56 looked every position up (a window is at most a third of the spacing wide, so a peak can stand in one window
        /// only, and the window tests are v56's own); positions are counted only where three or more are filled; and the
        /// binomial chance is decided by <see cref="AtMostByChance"/>.</remarks>
        internal int? IsInAHigherChargeLattice(List<int> members, int z, int start, double[] mz, double[] intensity, double configuredTol)
        {
            double lo = members.Min(j => mz[j]), hi = members.Max(j => mz[j]), span = hi - lo;
            double own = 1.00335483507 / z * CompressionAt(mz[start], z);
            if (span <= 0) return null;
            double floor = 0.2 * members.Min(j => intensity[j]);
            int first = LowerBound(mz, lo), total = 0;
            for (int i = first; i < mz.Length && mz[i] <= hi; i++) if (intensity[i] >= floor) total++;
            int charges = _options.MaxCharge - z;
            if (charges <= 0) return null;
            double alpha = MaxChanceClusterProbability / charges;
            // every peak at or above the floor that a window can hold: windows are at most the configured tolerance wide
            // around positions within the span
            var near = new List<double>();
            for (int i = LowerBound(mz, lo - 2 * configuredTol); i < mz.Length && mz[i] <= hi + 2 * configuredTol; i++)
                if (intensity[i] >= floor) near.Add(mz[i]);
            if (near.Count < MinClusterIsotopesForLattice) return null; // no charge can fill three positions
            for (int c = z + 1; c <= _options.MaxCharge; c++)
            {
                double d = 1.00335483507 / c * CompressionAt(mz[start], c), tol = Math.Min(configuredTol, d / 3);
                int kLo = (int)Math.Ceiling((lo - mz[start]) / d), kHi = (int)Math.Floor((hi - mz[start]) / d);
                int all = kHi - kLo + 1, filled = 0, onLattice = 0, lastK = int.MinValue;
                if (all < MinClusterIsotopesForLattice) continue;
                foreach (double x in near) // in m/z order, so a position's peaks come together
                {
                    int k = (int)Math.Round((x - mz[start]) / d);
                    if (k < kLo || k > kHi) continue;
                    double target = mz[start] + k * d;
                    if (!(x >= target - tol && x <= target + tol)) continue;
                    onLattice++;
                    if (k == lastK) continue;
                    lastK = k;
                    // a position on the walk's own grid holds the walk's own isotope: no evidence of another lattice
                    double offset = (target - mz[start]) / own;
                    if (Math.Abs(offset - Math.Round(offset)) * own <= tol) continue;
                    filled++;
                }
                if (filled < MinClusterIsotopesForLattice) continue;
                double offWidth = span - all * 2 * tol;
                if (offWidth <= 0) continue;
                int positions = 0;
                for (int k = kLo; k <= kHi; k++)
                {
                    double target = mz[start] + k * d;
                    double offset = (target - mz[start]) / own;
                    if (Math.Abs(offset - Math.Round(offset)) * own <= tol) continue;
                    positions++;
                }
                if (positions < MinClusterIsotopesForLattice) continue;
                double rate = Math.Max(0, total - onLattice) / offWidth;
                double p = 1 - Math.Exp(-rate * 2 * tol);
                if (AtMostByChance(positions, p, filled, alpha)) return c;
            }
            return null;
        }

        /// <summary>The fewest lattice positions a span must hold for <see cref="IsInAHigherChargeLattice"/> to judge it.</summary>
        private const int MinClusterIsotopesForLattice = 3;

        /// <summary>P(X ≥ <paramref name="k"/>) for X ~ Binomial(<paramref name="n"/>, <paramref name="p"/>), summed
        /// trial by trial (v56's arithmetic, with one probability for every trial: v57).</summary>
        internal static double AtLeastByChance(int n, double p, int k)
        {
            if (k <= 0) return 1;
            Span<double> dist = n + 1 <= 1024 ? stackalloc double[n + 1] : new double[n + 1];
            dist.Clear();
            dist[0] = 1;
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j >= 0; j--)
                    dist[j] = dist[j] * (1 - p) + (j > 0 ? dist[j - 1] * p : 0);
            double tail = 0;
            for (int j = k; j <= n; j++) tail += dist[j];
            return Math.Min(1, tail);
        }

        /// <summary>The smallest alpha <see cref="AtMostByChance"/> decides by bounds (v57).</summary>
        internal const double MinBoundedAlpha = 1e-250;

        /// <summary>
        /// Whether <see cref="AtLeastByChance"/>(n, p, k) is at most <paramref name="alpha"/> (CSD engine v57, speed only).
        /// The sum is O(n²); bounds decide first where the tail is far from alpha. P(X = k) is a lower bound on the tail, and
        /// for k above n·p the Chernoff bound exp(−n·D(k/n ‖ p)) an upper bound; each decides only beyond a margin of 1e-6 in
        /// ln alpha, far past the rounding of the bounds and of the sum. Otherwise the sum decides, as before. Below
        /// <see cref="MinBoundedAlpha"/> the sum's terms reach the subnormal range, where it is no longer that precise, and
        /// the sum alone decides (the engine's alphas are 1e-3 over at most 150 charges).
        /// </summary>
        internal static bool AtMostByChance(int n, double p, int k, double alpha)
        {
            if (k >= 1 && k <= n && p > 0 && p < 1 && alpha >= MinBoundedAlpha)
            {
                const double margin = 1e-6;
                double lnAlpha = Math.Log(alpha);
                double lnTerm = MathNet.Numerics.SpecialFunctions.FactorialLn(n) - MathNet.Numerics.SpecialFunctions.FactorialLn(k)
                    - MathNet.Numerics.SpecialFunctions.FactorialLn(n - k) + k * Math.Log(p) + (n - k) * Math.Log(1 - p);
                if (lnTerm > lnAlpha + margin) return false;
                double a = (double)k / n;
                if (a > p)
                {
                    double divergence = a * Math.Log(a / p) + (a < 1 ? (1 - a) * Math.Log((1 - a) / (1 - p)) : 0);
                    if (-n * divergence < lnAlpha - margin) return true;
                }
            }
            return AtLeastByChance(n, p, k) <= alpha;
        }

        /// <summary>
        /// True when at least half the gaps between consecutive cluster members hold a peak at a multiple of 1/f of the
        /// spacing (f = 2 or 3), at no less than a fifth of the weaker member's intensity: the cluster is then every f-th
        /// isotope of a charge f times higher, whose own spacing may be too fine to walk at the isotope tolerance (CSD
        /// engine v6).
        /// <para>v26: a gap counts when any of its f − 1 positions holds a peak, not only when all do. With real intensity
        /// scatter and a detection floor, a high-charge envelope loses isotopes at random; at f = 3 both positions of a gap
        /// survive only (1 − p)² of the time, so with a third of the isotopes gone the test missed true every-third-isotope
        /// clusters (T-sim v1.2 R140000_R3a_mix_pierce scan 15: mix_7, 35,034.7 Da at z 42, lost isotopes 16, 19, 22 and
        /// 24; the walk at z 14 took 17, 20, 23, 26, 29 with one of four gaps full, and a ladder at a third of mix_7 stood in
        /// four scans). At f = 2 a gap has one position, so nothing changes there.</para>
        /// <para>v56: the in-between positions must also be filled more often than positions off the f lattice in the same
        /// gaps (at 1/4 and 3/4 of the spacing for f = 2, at 1/6 and 5/6 for f = 3), at the same floor and tolerance: the
        /// binomial chance of as many filled in-between positions at the off-lattice positions' rate must be at most
        /// <see cref="MaxChanceClusterProbability"/>. In a dense forest random peaks fill half the gaps of any cluster: at
        /// Jurkat R 240,000 (about 30 centroids per Th) v6 took the right-charge walk of species the engine then missed for
        /// every other isotope of a higher charge (rep1 fract2 scan 3158, 6,657.6 Da at z 9: ten isotopes, not made; in three
        /// other missed species' envelopes 54, 14 and 38 walks set aside by v6 against 2 to 4 clusters made). Random peaks
        /// fill the off-lattice positions as often; a charge f times higher fills its own positions only. A chance model from
        /// the local density (v56's first form) failed there: a large protein's isotopes at high charge are the dense
        /// neighbourhood, and its in-between isotopes read as chance (T-sim v1.2 R140000_R3a_mix_high scan 26: a third of
        /// mix_7 from its z 69 state, 140k R3a harmonics 5 -> 14).</para>
        /// </summary>
        private bool HasPeaksBetweenIsotopes(List<int> members, double isotopeSpacingMz, double[] mz, double[] intensity)
        {
            var sorted = members.OrderBy(j => mz[j]).ToList();
            int gaps = sorted.Count - 1;
            foreach (int f in new[] { 2, 3 })
            {
                int occupied = 0, latticeFilled = 0, latticeTotal = 0, offFilled = 0, offTotal = 0;
                double[] off = f == 2 ? new[] { 0.25, 0.75 } : new[] { 1 / 6.0, 5 / 6.0 };
                for (int a = 0; a < gaps; a++)
                {
                    double floor = 0.2 * Math.Min(intensity[sorted[a]], intensity[sorted[a + 1]]);
                    bool Filled(double fraction)
                    {
                        double target = mz[sorted[a]] + fraction * isotopeSpacingMz;
                        // windows at 1/f of the spacing stay clear of the members themselves (v9)
                        double tol = Math.Min(_options.IsotopeTolerancePpm * 1e-6 * target, isotopeSpacingMz / (3 * f));
                        for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                            if (intensity[i] >= floor) return true;
                        return false;
                    }
                    bool any = false;
                    for (int j = 1; j < f; j++)
                    {
                        latticeTotal++;
                        if (Filled((double)j / f)) { latticeFilled++; any = true; }
                    }
                    if (any) occupied++;
                }
                // v57: the off-lattice positions are read only where half the gaps are occupied (the same answer)
                if (2 * occupied < gaps) continue;
                for (int a = 0; a < gaps; a++)
                {
                    double floor = 0.2 * Math.Min(intensity[sorted[a]], intensity[sorted[a + 1]]);
                    // v56: the same gap's positions off the f lattice, filled only by peaks that have nothing to do with it
                    foreach (double q in off)
                    {
                        offTotal++;
                        double target = mz[sorted[a]] + q * isotopeSpacingMz;
                        double tol = Math.Min(_options.IsotopeTolerancePpm * 1e-6 * target, isotopeSpacingMz / (3 * f));
                        for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                            if (intensity[i] >= floor) { offFilled++; break; }
                    }
                }
                double offRate = (offFilled + 1.0) / (offTotal + 2.0);
                if (AtMostByChance(latticeTotal, offRate, latticeFilled, MaxChanceClusterProbability))
                    return true;
            }
            return false;
        }

        /// <summary>
        /// True when a walked cluster is more likely every f-th isotope of a charge f times higher than a cluster at its own
        /// charge, for some f whose in-between positions are resolvable (spacing/f at least three isotope tolerances) and
        /// whose charge f·z the search allows (CSD engine v33). The f − 1 positions in each gap between consecutive members
        /// are counted as filled when a peak at no less than a fifth of the weaker member stands within the tolerance; the
        /// chance of that is set by the density of such peaks within <see cref="ChargeLadderOptions.LocalDensityHalfWindow"/>
        /// around the cluster, members excluded. A filled position's peak lies between a fifth of the weaker and five times
        /// the stronger of the two members beside it, as an isotope of their envelope would; at least
        /// <see cref="MinFinerLatticePeaks"/> must be filled. See <see cref="LogBayesFactorFinerLattice"/>.
        /// <para>v6 asks that half the gaps hold a peak, and only for f = 2 and 3. A high-charge envelope near the detection
        /// floor loses most of its isotopes; its own cluster then fails the isotope count its mass asks (v5), while every
        /// f-th isotope, walked at z/f, implies a mass f times smaller, asks for few and stands. T-sim v1.2 at 140k on v32
        /// (CSD results/b_engine/clusters): of the charge-kept clusters of true charge above 50, 2,401 of 3,423 carried a
        /// charge that is neither theirs nor a half or third of it, most of them a quarter to a twentieth; at true charge
        /// 21-30, 140 of 3,400 carried half of it. Such a cluster hides its species (a cluster matches only at its own
        /// charge) and offers a ladder at a fraction of its mass a charge-certain feature.</para>
        /// </summary>
        private bool IsOnAFinerLattice(List<int> members, int z, double[] mz, double[] intensity)
        {
            var sorted = members.OrderBy(j => mz[j]).ToList();
            int gaps = sorted.Count - 1;
            if (gaps < 1) return false;
            double lo = mz[sorted[0]], hi = mz[sorted[^1]];
            double configured = _options.IsotopeTolerancePpm * 1e-6 * 0.5 * (lo + hi);
            double d = 1.00335483507 / z;
            // Chance: peaks that could fill a position (within the intensity band any position allows), per m/z, around
            // the cluster.
            double floorMin = 0.2 * members.Min(j => intensity[j]), ceilingMax = 5 * members.Max(j => intensity[j]);
            double w = _options.LocalDensityHalfWindow;
            var memberSet = members.ToHashSet();
            int count = 0;
            for (int i = LowerBound(mz, lo - w); i < mz.Length && mz[i] <= hi + w; i++)
                if (!memberSet.Contains(i) && intensity[i] >= floorMin && intensity[i] <= ceilingMax) count++;
            double density = count / (hi - lo + 2 * w);
            for (int f = 2; f * z <= _options.MaxCharge && d / f >= 3 * configured; f++)
            {
                double tol = Math.Min(configured, d / (3 * f));
                double chance = 1 - Math.Exp(-density * 2 * tol);
                int positions = 0, filled = 0;
                for (int a = 0; a < gaps; a++)
                {
                    // an isotope between two of its envelope's isotopes is of their order: a fifth of the weaker to five
                    // times the stronger
                    double floor = 0.2 * Math.Min(intensity[sorted[a]], intensity[sorted[a + 1]]);
                    double ceiling = 5 * Math.Max(intensity[sorted[a]], intensity[sorted[a + 1]]);
                    double gap = mz[sorted[a + 1]] - mz[sorted[a]];
                    for (int j = 1; j < f; j++)
                    {
                        positions++;
                        // the members' own spacing places the positions: a walk at z/f follows a finer lattice whose
                        // spacing is not exactly f times its own (z 51 walked at z 26)
                        double target = mz[sorted[a]] + j * gap / f;
                        for (int i = LowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++)
                            if (intensity[i] >= floor && intensity[i] <= ceiling) { filled++; break; }
                    }
                }
                if (filled >= MinFinerLatticePeaks && LogBayesFactorFinerLattice(positions, filled, chance) > 0) return true;
            }
            return false;
        }

        /// <summary>The in-between peaks a finer lattice needs before it is weighed at all: one peak is no lattice. A single
        /// tall background peak inside a sparse low-charge cluster otherwise filled one position at several f and, where few
        /// peaks stand around, outweighed chance (T-sim v1.2 R140000_R1_family_high scan 4: 7.1e7 among a z 1 envelope's
        /// isotopes at 1-7e5).</summary>
        internal const int MinFinerLatticePeaks = 2;

        /// <summary>
        /// The log Bayes factor of a finer lattice against chance, given <paramref name="filled"/> of
        /// <paramref name="positions"/> in-between positions holding a peak where chance fills each with probability
        /// <paramref name="chance"/>. On the finer lattice each position is an isotope that survived, or one that dropped out
        /// and chance filled: 1 − p + p·chance, with the dropout p unknown (uniform on 0-1, integrated). Against the cluster's
        /// own charge, only chance fills them. With nothing filled the finer lattice gains nothing however dense the peaks.
        /// </summary>
        internal static double LogBayesFactorFinerLattice(int positions, int filled, double chance)
        {
            const int steps = 400;
            int empty = positions - filled;
            var terms = new double[steps];
            for (int s = 0; s < steps; s++)
            {
                double p = (s + 0.5) / steps;
                terms[s] = filled * Math.Log(1 - p + p * chance) + empty * Math.Log(p * (1 - chance));
            }
            double max = terms.Max();
            double finer = max + Math.Log(terms.Sum(t => Math.Exp(t - max)) / steps);
            double own = (filled > 0 ? filled * Math.Log(chance) : 0) + (empty > 0 ? empty * Math.Log(1 - chance) : 0);
            return finer - own;
        }

        private static readonly Averagine AveragineModel = new();

        /// <summary>
        /// How many isotopes of the mzLib averagine envelope nearest <paramref name="mass"/> reach 20% of its most intense
        /// one (about 3 at 3 kDa, 12 at 20 kDa, 17 at 40 kDa). The averagine tables are precomputed and read-only.
        /// </summary>
        private static int ExpectedIsotopes(double mass)
        {
            if (!(mass > 0)) return 0;
            double[] y = AveragineModel.GetAllTheoreticalIntensities(AveragineModel.GetMostIntenseMassIndex(mass));
            double max = y.Max();
            return y.Count(v => v >= 0.2 * max);
        }

        private static int LowerBound(double[] values, double target)
        {
            int lo = 0, hi = values.Length;
            while (lo < hi) { int mid = (lo + hi) >> 1; if (values[mid] < target) lo = mid + 1; else hi = mid; }
            return lo;
        }

        /// <summary>A set of a spectrum's peak indices as bits (v54): what a refinement's windows looked at, and what a
        /// subtraction changed; the selection asks only whether two of them overlap. Reused from round to round, where a
        /// hash set per refinement was most of a dense scan's allocation.</summary>
        internal sealed class PeakSet
        {
            private readonly ulong[] _words;
            private int _low = int.MaxValue, _high = -1; // the words that may hold bits

            public PeakSet(int peaks) => _words = new ulong[(peaks >> 6) + 1];

            public void Add(int i)
            {
                int w = i >> 6;
                _words[w] |= 1UL << (i & 63);
                if (w < _low) _low = w;
                if (w > _high) _high = w;
            }

            public bool Contains(int i) => (_words[i >> 6] & (1UL << (i & 63))) != 0;

            public void Clear()
            {
                if (_high >= _low) Array.Clear(_words, _low, _high - _low + 1);
                _low = int.MaxValue;
                _high = -1;
            }

            public bool Overlaps(PeakSet other)
            {
                for (int w = Math.Max(_low, other._low), end = Math.Min(_high, other._high); w <= end; w++)
                    if ((_words[w] & other._words[w]) != 0) return true;
                return false;
            }
        }

        /// <summary>A spectrum's intensities ranked (v54): ascending (NaN left out), and each peak's count of intensities at
        /// most its own (0 for NaN).</summary>
        private sealed class IntensityRanks
        {
            public readonly double[] Source, Ascending;
            public readonly int[] AtMost;

            public IntensityRanks(double[] intensity)
            {
                Source = intensity;
                Ascending = intensity.Where(v => !double.IsNaN(v)).ToArray();
                Array.Sort(Ascending);
                AtMost = new int[intensity.Length];
                for (int i = 0; i < intensity.Length; i++) AtMost[i] = UpperBound(Ascending, intensity[i]);
            }
        }

        /// <summary>The last spectrum ranked on this thread: a search reads one unsubtracted spectrum throughout, and never
        /// changes it (the refinement cache rests on the same), so it is ranked once per search.</summary>
        [ThreadStatic] private static IntensityRanks? _lastRanks;

        private static IntensityRanks RanksOf(double[] intensity)
        {
            var ranks = _lastRanks;
            if (ranks == null || !ReferenceEquals(ranks.Source, intensity)) _lastRanks = ranks = new IntensityRanks(intensity);
            return ranks;
        }

        /// <summary>The number of ascending values at most <paramref name="target"/> (the first index above it).</summary>
        private static int UpperBound(double[] values, double target)
        {
            int lo = 0, hi = values.Length;
            while (lo < hi) { int mid = (lo + hi) >> 1; if (values[mid] <= target) lo = mid + 1; else hi = mid; }
            return lo;
        }
    }
}
