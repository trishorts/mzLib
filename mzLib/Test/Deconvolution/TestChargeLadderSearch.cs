using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;
using MassSpectrometry;
using NUnit.Framework;

namespace Test.Deconvolution
{
    /// <summary>
    /// Charge-series detection for isotopically unresolved MS1 (CSD project, design/ENGINE.md): one centroid per charge
    /// state at the average-mass m/z, as low-resolution centroiding leaves it. Each test is a situation real data
    /// produce: a lone series, its harmonics, a true double-mass species, split charge states, and noise.
    /// </summary>
    [TestFixture]
    public class TestChargeLadderSearch
    {
        private const double Proton = Constants.ProtonMass;

        private static ChargeLadderOptions Options() =>
            new(MinCharge: 1, MaxCharge: 80, MinMass: 2_000, MaxMass: 80_000, RelativeTolerance: 300e-6, MinCharges: 4);

        /// <summary>A Gaussian charge series of an average mass M: one peak per charge at (M + z·p)/z.</summary>
        private static List<(double Mz, double Intensity)> Series(double mass, double muZ, double sigmaZ, double height, int zLo, int zHi)
        {
            var peaks = new List<(double, double)>();
            for (int z = zLo; z <= zHi; z++)
                peaks.Add(((mass + z * Proton) / z, height * Math.Exp(-0.5 * Math.Pow((z - muZ) / sigmaZ, 2))));
            return peaks;
        }

        private static (double[] Mz, double[] Intensity) Spectrum(IEnumerable<(double Mz, double Intensity)> peaks)
        {
            var sorted = peaks.OrderBy(p => p.Mz).ToArray();
            return (sorted.Select(p => p.Mz).ToArray(), sorted.Select(p => p.Intensity).ToArray());
        }

        [Test]
        public void ALoneSeriesGivesOneSpeciesAtItsAverageMass_WithItsChargeRange()
        {
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found, Has.Count.EqualTo(1));
            Assert.That(found[0].AverageMass, Is.EqualTo(20_000).Within(0.5));
            Assert.That(found[0].MinCharge, Is.EqualTo(10));
            Assert.That(found[0].MaxCharge, Is.EqualTo(28));
        }

        [Test]
        public void ProbeRefinesGivenMassesOnTheWholeSpectrumAsExplainReadsThem()
        {
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28).Concat(Series(31_000, 25, 5, 2e5, 15, 40)));
            var search = new ChargeLadderSearch(Options());

            var probed = search.Probe(new[] { 20_000.3, 31_000.0, 25_123.4 }, mz, y);

            Assert.That(probed, Has.Count.EqualTo(3));
            var h = probed[0]!;
            Assert.That(h.AverageMass, Is.EqualTo(20_000).Within(0.5));
            Assert.That((h.MinCharge, h.MaxCharge), Is.EqualTo((10, 28)));
            Assert.That(h.LogNullProbability, Is.LessThan(Math.Log(1e-6)));
            Assert.That(search.Explain(20_000.3, mz, y),
                Does.StartWith($"{h.AverageMass.ToString("F2", System.Globalization.CultureInfo.InvariantCulture)} z10-28 "),
                "the reading Explain prints");
            Assert.That(probed[1]!.AverageMass, Is.EqualTo(31_000).Within(0.5));
            Assert.That(probed[2] is null || probed[2]!.LogNullProbability > Math.Log(0.01), "no ladder at 25,123.4 Da");
        }

        [Test, Explicit("diagnostic")]
        public void Diagnostic_LoneSeriesHypotheses()
        {
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28));
            foreach (var h in new ChargeLadderSearch(Options()).Hypotheses(mz, y))
                TestContext.WriteLine($"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge} n={h.Matches.Count} missing={h.MissingInteriorCharges} explained={h.ExplainedIntensity:G4} score={h.Score:G4} lnP0={h.LogNullProbability:F1}");
        }

        [Test, Explicit("diagnostic")]
        public void Diagnostic_DoubleMassHypotheses()
        {
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28).Concat(Series(40_000, 36, 6, 5e5, 24, 50)));
            var search = new ChargeLadderSearch(Options());
            foreach (var h in search.Hypotheses(mz, y))
                TestContext.WriteLine($"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge} n={h.Matches.Count} missing={h.MissingInteriorCharges} score={h.Score:G4} lnP0={h.LogNullProbability:F1}");
            TestContext.WriteLine("found: " + string.Join(", ", search.Find(mz, y).Select(h => h.AverageMass.ToString("F2"))));
        }

        [Test, Explicit("diagnostic")]
        public void Diagnostic_ProportionalDoubleTrace()
        {
            const double m = 31_220.705;
            var rng = new Random(20261201);
            var noise = Enumerable.Range(0, 450).Select(_ => (500 + 2500 * rng.NextDouble(), 5e3 * Math.Exp(0.7 * (rng.NextDouble() * 2 - 1))));
            var peaks = Series(m, 34.07, 9.12, 1e6, 11, 62).Concat(Series(2 * m, 46.53, 12.46, 3.66e5, 21, 124))
                .Concat(Series(49_256.5, 39.6, 10.6, 1.4e6, 17, 98))
                .GroupBy(p => Math.Round(p.Mz, 6)).Select(g => (g.Key, g.Sum(p => p.Intensity)))
                .Concat(noise);
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options());
            TestContext.WriteLine(search.Explain(2 * m, mz, y).Split('\n')[0]);
            TestContext.WriteLine(search.Explain(m, mz, y).Split('\n')[0]);
            var trace = new List<(LadderHypothesis Accepted, List<LadderHypothesis> Contenders)>();
            search.FindWithoutCache(mz, y, trace);
            foreach (var (a, c) in trace)
                TestContext.WriteLine($"accepted {a.AverageMass:F1} z{a.MinCharge}-{a.MaxCharge} s={a.Score:G3} | " +
                    string.Join(" | ", c.Skip(1).Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} n{h.Matches.Count} s={h.Score:G3}")));
        }

        [Test]
        public void ALobedChargeStateIsReadAtTheMeanOfItsLobesNotItsTallestOne()
        {
            // Real merged charge states on Orbitraps at R 15,000-17,500 are lobed, and the instrument writes one centroid
            // per lobe: thioredoxin z 10 on an Exploris 240 at 1187.48 (4.45e6) and 1187.81 (2.86e6) around an average-mass
            // m/z of 1187.56 (CSD results/b2_mass_bias). Taking the tallest lobe reads the mass about 1.5 Da light.
            // Here every charge state is two lobes, 2.4 Da (in mass) below and 3.6 Da above M, at 0.6 and 0.4 of its
            // height: their intensity-weighted mean is exactly M.
            const double mass = 20_000;
            var peaks = Series(mass, 18, 4, 1e6, 10, 28).SelectMany(p =>
            {
                int z = (int)Math.Round(mass / (p.Mz - Proton));
                return new[] { (p.Mz - 2.4 / z, 0.6 * p.Intensity), (p.Mz + 3.6 / z, 0.4 * p.Intensity) };
            });
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            // Before engine v20 each lobe set read as its own species (19,997.6 and 20,003.6): a split as well as a bias.
            Assert.That(found.Select(h => h.AverageMass), Is.EqualTo(new[] { mass }).Within(0.3),
                string.Join(", ", found.Select(h => h.AverageMass.ToString("F2"))));
        }

        [Test]
        public void HarmonicsOfALoneSeriesAreNotReported()
        {
            // 2M explains every peak at even charges but predicts empty odd-charge positions; M/2 explains only the
            // even-charge half of the series.
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28));

            var masses = new ChargeLadderSearch(Options()).Find(mz, y).Select(h => h.AverageMass).ToList();

            Assert.That(masses.Any(m => Math.Abs(m - 40_000) < 20), Is.False, "2M harmonic reported");
            Assert.That(masses.Any(m => Math.Abs(m - 10_000) < 10), Is.False, "M/2 harmonic reported");
        }

        [Test]
        public void TheApexChargeIsTheTallestMatchedPeaksNotTheLargestWindows()
        {
            // The reported charge, the apex, sets each report's charge stratum for the calibrated FDR (CSD A5), which was
            // designed and measured with the apex at the tallest matched peak. v27 read each charge state as its whole window
            // for scoring and moved the apex with it, which moved reports between strata (T-sim v1.2, 17.5k z 11-20: 505
            // targets on v26, 347 on v27). Here z 12 is three lobes whose sum (1.5e6) exceeds the tallest peak (1e6, z 18).
            double mz12 = (20_000 + 12 * Proton) / 12;
            var peaks = Series(20_000, 18, 4, 1e6, 10, 28).Where(p => Math.Abs(p.Mz - mz12) > 1e-6).ToList();
            peaks.Add((mz12, 3e5));
            peaks.Add((mz12 * (1 - 100e-6), 6e5));
            peaks.Add((mz12 * (1 + 100e-6), 6e5));
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y).Single(h => Math.Abs(h.AverageMass - 20_000) < 1);

            Assert.That(found.ApexCharge, Is.EqualTo(18));
        }

        [Test]
        public void ATrueDoubleMassSpeciesBesideTheSeriesIsReported()
        {
            // A real 40 kDa species at half height, with its own (odd and even) charges, overlapping the 20 kDa series.
            var peaks = Series(20_000, 18, 4, 1e6, 10, 28).Concat(Series(40_000, 36, 6, 5e5, 24, 50));
            var (mz, y) = Spectrum(peaks);

            var masses = new ChargeLadderSearch(Options()).Find(mz, y).Select(h => h.AverageMass).ToList();

            Assert.That(masses.Any(m => Math.Abs(m - 20_000) < 1), Is.True);
            Assert.That(masses.Any(m => Math.Abs(m - 40_000) < 2), Is.True);
        }

        [Test]
        public void ASpeciesAndItsTrueDoubleWithProportionalChargesAreBothReported()
        {
            // Real proteins carry charge roughly in proportion to mass, so a true 2M peaks near twice M's charge and its
            // even charge states land on M's peaks (summed into one centroid, as an instrument reports them). Found on
            // T-sim v1.1 (R17500_R3a_trap_high): the 2M series' smooth fit followed M's peaks at its even charges, outranked
            // M, and its subtraction removed M. CSD engine v1 change.
            // The scenario's own parameters: M μz 34.07 σ 9.12; 2M (half the signal) μz 46.53 σ 12.46, so per-charge height
            // 0.5 · 9.12 / 12.46 ≈ 0.366 of M's; charges inside m/z 500–3000; ~450 noise peaks at about 0.5% of the maximum.
            const double m = 31_220.705;
            var rng = new Random(20261201);
            var noise = Enumerable.Range(0, 450).Select(_ => (500 + 2500 * rng.NextDouble(), 5e3 * Math.Exp(0.7 * (rng.NextDouble() * 2 - 1))));
            // Plus the scenario's third species: an isotope-offset pair at 49,256.17 and 49,257.17 Da (abundance 1 and 0.5),
            // which the centroider merges into one series at their weighted mean. In the trace it is accepted first, and
            // only then does 2M (3.83e8) outscore M (3.67e8).
            var peaks = Series(m, 34.07, 9.12, 1e6, 11, 62).Concat(Series(2 * m, 46.53, 12.46, 3.66e5, 21, 124))
                .Concat(Series(49_256.5, 39.6, 10.6, 1.4e6, 17, 98))
                .GroupBy(p => Math.Round(p.Mz, 6)).Select(g => (g.Key, g.Sum(p => p.Intensity)))
                .Concat(noise);
            var (mz, y) = Spectrum(peaks);

            var masses = new ChargeLadderSearch(Options()).Find(mz, y).Select(h => h.AverageMass).ToList();

            Assert.That(masses.Any(x => Math.Abs(x - m) < 2), Is.True, "M lost");
            Assert.That(masses.Any(x => Math.Abs(x - 2 * m) < 4), Is.True, "2M lost");
        }

        [Test]
        public void TheSimulatedTrapScanGivesAllThreeSpecies()
        {
            // The exact centroids of the T-sim v1.1 scan where v0 lost M: M 31,220.7 Da beside its true double 62,441.4 Da
            // (half the signal) and an isotope-offset pair at 49,256.2 / 49,257.2 Da that centroids as one series.
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R17500_R3a_trap_high_scan16.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);

            // The prototype's v0 parameters (design/ENGINE.md): charges to 150, so 2M's series (z 21–124) is not truncated.
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);
            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            Assert.That(masses.Any(x => Math.Abs(x - 31_220.7) < 2), Is.True, "M lost");
            Assert.That(masses.Any(x => Math.Abs(x - 62_441.4) < 4), Is.True, "2M lost");
            Assert.That(masses.Any(x => Math.Abs(x - 49_256.5) < 3), Is.True, "the isotope-offset pair lost");
        }

        [Test]
        public void TheSimulatedResolvedTrapScanGivesTheMonomerBesideItsDimer()
        {
            // T-sim v1.2 R140000_R1_trap_high, scan 15: M 3,441.88 Da (z 1–4) beside its true double 2M (half the signal).
            // Isotopes are resolved, and every charge state of M lies on an even charge state of 2M: M's isotopes at z k
            // are every other isotope of 2M's at z 2k, summed into one centroid. Until v21 the z-2k walk took them all into
            // one z-2k cluster, M had no charge state of its own, and a ladder of 2M's unclaimed heavy isotopes stood as a
            // false species at M + 5.4 Da (CSD results/a5_fdr, v20 at 140k).
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R140000_R1_trap_high_scan15.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 3_441.88) < 1), Is.True, "M lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 6_883.86) < 2), Is.True, "2M lost: " + all);
            Assert.That(masses.Any(x => x > 3_444 && x < 3_450), Is.False, "the heavy-isotope ladder at M + 5 Da: " + all);
        }

        [Test]
        public void AJaggedLoneEnvelopeIsNotTakenForTwoSpecies()
        {
            // T-sim v1.2 R140000_R2_single_high, scan 3: six lone species. 8,073.2 Da at z 12 has a jagged envelope
            // (isotopes 4 and 7 at 3.1e8 and 2.8e8, a dip of 1.2e8-1.6e8 between), so the phase holding those two carried
            // 3.1x its neighbours' prediction in sum, while its other members read 0.2-1.2x. v21 split it, and a third of
            // 8,073 (2,691.2 Da) was reported from the z 4 feature it made. A second species must show on most members.
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R140000_R2_single_high_scan3.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 8_073.18) < 1), Is.True, "8,073 lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 8_073.18 / 3) < 2 || Math.Abs(x - 8_073.18 / 2) < 2), Is.False, "a fraction of 8,073: " + all);
        }

        [Test]
        public void AFaintRealCytochromeScanIsNotTakenForAFractionOfItsMass()
        {
            // MSV000084001 190226_Cyto_1 scan 428 (Q Exactive, R 70,000): bovine cytochrome c late in its elution, three
            // variants (12,228.9, 12,243.8, 12,257.6 Da) whose clusters are hundreds to a few thousand counts. Where an
            // isotope near the noise dips, the isotopes beside it read two to four times the geometric mean of their
            // neighbours by chance. v21-v23 took such clusters for a second species at half their charge and reported
            // 6,123.0 Da, half of 12,243.8 (CSD results/b_engine, v23 on T-std).
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "Cytc_MSV000084001_Cyto1_scan428.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 12_228.88) < 1), Is.True, "12,228.9 lost: " + all);
            Assert.That(masses.Any(x => x > 12_228.88 / 2 - 3 && x < 12_257.58 / 2 + 3), Is.False, "half of cytochrome c: " + all);
            Assert.That(masses.Any(x => x > 12_228.88 / 3 - 3 && x < 12_257.58 / 3 + 3), Is.False, "a third of cytochrome c: " + all);
        }

        [Test]
        public void TheSimulatedLargeFamilyScanReportsTheAcetylatedFormNotItsHalf()
        {
            // T-sim v1.2 R140000_R3b_family_high, scan 13: a 65 kDa proteoform family (base, +O, +Ac, +P, -H2O). Until
            // v25 the acetylated form (65,460.4 Da, 0.3) was never a candidate, and from its even charge states a ladder
            // at half its mass (32,729.4 Da, z 11-29) stood in every scan: 48 of the 67 half-mass false targets at 140k,
            // z 11-30 (CSD results/a5_fdr, v23).
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R140000_R3b_family_high_scan13.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 65_460.39) < 3), Is.True, "the acetylated form lost: " + all);
            Assert.That(masses.Any(x => x > 32_690 && x < 32_760), Is.False, "half of a family member: " + all);
        }

        [Test]
        public void TheSimulatedHighChargeMixScanReportsNoThirdOfASpecies()
        {
            // T-sim v1.2 R140000_R3a_mix_pierce, scan 15: eight 30-50 kDa species. Since at least v20 a ladder at a third of
            // mix_7 (35,034.7 Da), 11,678.3 Da at z 14-20, stood in four scans, three of its charge states charge-certain
            // clusters at z 14, 18 and 20 where mix_7 sits at z 42, 54 and 60 (CSD results/a5_fdr, 140k z 11-20 on v25).
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R140000_R3a_mix_pierce_scan15.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70) < 3), Is.True, "mix_7 lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70 / 3) < 3), Is.False, "a third of mix_7: " + all);
        }

        [Test]
        public void TheHighChargeMixScanAt140kReportsNoThirdOfMix7()
        {
            // T-sim v1.2 R140000_R3a_mix_high scan 26, run at R 140,000 as the evaluation runs it. v56's first form of v6
            // (chance from the local density) let a walk at z 23 over every third isotope of mix_7's z 69 state stand:
            // mix_7's own isotopes made the neighbourhood dense, so its in-between isotopes read as chance, and a third of
            // mix_7 (11,677 Da) was reported (T-sim v1.2 140k R3a: harmonics 5 -> 14).
            var (mz, y) = TSimScan("TSim_R140000_R3a_mix_high_scan26.tsv");
            var options = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6) with { ResolvingPowerAt200 = 140_000 };

            var masses = new ChargeLadderSearch(options).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70 / 3) < 3), Is.False, "a third of mix_7: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70) < 3), Is.True, "mix_7 lost: " + all);
        }

        [TestCase("TSim_R140000_R3a_family_high_scan27.tsv", 30_058.7)]
        [TestCase("TSim_R140000_R3a_family_pierce_scan9.tsv", 30_112.9)]
        [TestCase("TSim_R140000_R3a_family_pierce_scan9.tsv", 17_108.7)]
        public void AFamilysLeftoverIsotopesWalkedAtAnotherChargeAreNoSpecies(string file, double falseMass)
        {
            // T-sim v1.2 R140000_R3a_family scenarios at R 140,000: five forms of a 39.8 kDa protein (base, +16, +42, +80, -18
            // Da) on nearly one isotope lattice at high charge. v56b (v6 against off-lattice positions) reported masses that
            // are none of them, from walks over the family's leftover isotopes at another charge (at z 52 over its z 69
            // states for 30,058.7 Da), which v6 had set aside for the peaks between their isotopes (CSD engine v56).
            var (mz, y) = TSimScan(file);
            var options = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6) with { ResolvingPowerAt200 = 140_000 };

            var masses = new ChargeLadderSearch(options).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - falseMass) < 3), Is.False, "a mass of no species: " + all);
            foreach (double form in new[] { 39_846.68, 39_862.67, 39_926.68 })
                Assert.That(masses.Any(x => Math.Abs(x - form) < 3), Is.True, $"family form {form} lost: " + all);
        }

        private static (double[] Mz, double[] Intensity) TSimScan(string file)
        {
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData", file);
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            return Spectrum(rows);
        }

        [Test]
        public void TheSimulatedUnresolvedMixScanReportsNoHalfOfASpecies()
        {
            // T-sim v1.2 R17500_R3a_mix_pierce, scan 28: eight 30-50 kDa species, unresolved at R 17,500. Through v26 the
            // halves of mix_2 (44,591.2 Da) and mix_7 (35,034.7 Da) outscored their parents and were accepted first, at
            // 22,299.9 and 17,513.2 Da; each reads its parent's even charge states. With decoys on, each half's mirror (the
            // parent's odd charge states) then yielded to the parent by the dimer rule, so the false halves kept no decoy
            // (CSD results/a5_fdr, 17.5k z 11-20 on v26). Reading whole windows (v27) does not help here: mix_7 is never a
            // candidate (the vote misses it among stronger species), and mix_2 (apex S/N 0.7) scores half what its half does.
            var (mz, y) = TSimScan("TSim_R17500_R3a_mix_pierce_scan28.tsv");
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70) < 3), Is.True, "mix_7 lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 41_995.90) < 3), Is.True, "mix_6 lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 35_034.70 / 2) < 10), Is.False, "half of mix_7: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 44_591.23 / 2) < 10), Is.False, "half of mix_2: " + all);
        }

        [Test]
        public void TheSimulatedResolvedMixScanReportsNoHalfOfItsLargestSpecies()
        {
            // T-sim v1.2 R140000_R3a_mix_pierce, scan 24. Through v26 the half of mix_6 (41,995.9 Da, two thirds of the
            // signal), 20,998.1 Da at z 15-40, outscored mix_6 itself (6.1e7 against 4.0e7 before any subtraction):
            // mix_6's even charge states at z 56-60 read 5-12x its odd ones between them, and each charge state is capped by
            // its neighbours, so mix_6 lost what its half, reading only the even ones, kept. The spectrum has no such
            // alternation: at z 56 the isotope walk completed and the cluster became one feature (1.8e7), while at z 55 a
            // missing isotope broke it and only the tallest of its eight centroids (3.5e6 of 1.1e7) was read (CSD engine v27).
            var (mz, y) = TSimScan("TSim_R140000_R3a_mix_pierce_scan24.tsv");
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 41_995.90) < 3), Is.True, "mix_6 lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 41_995.90 / 2) < 10), Is.False, "half of mix_6: " + all);
        }

        [Test]
        public void TheSimulatedLargeFamilyScanGivesTheAcetylatedFormNotItsHalfWhereItsHalfScoresBetter()
        {
            // T-sim v1.2 R140000_R3b_family_high, scan 21: a 65 kDa family. On v28 the half of the acetylated form
            // (65,460.4 Da), 32,729.5 Da at z 11-29, was accepted in round 2 and the acetylated form only in round 3. The half
            // is its double's even half (median own share 0.003 over 18 charge states), but the double scored 0.44 of it,
            // below the score fraction v28 also required, so the half stood (140k z 21-30, CSD results/a5_fdr on v28).
            var (mz, y) = TSimScan("TSim_R140000_R3b_family_high_scan21.tsv");
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 65_460.39) < 3), Is.True, "the acetylated form lost: " + all);
            Assert.That(masses.Any(x => x > 32_690 && x < 32_760), Is.False, "half of a family member: " + all);
        }

        [Test]
        public void TheSimulatedUnresolvedFamilyScanGivesTheDehydratedFormNotItsHalfWhenItsQuarterWins()
        {
            // T-sim v1.2 R35000_R3b_family_high, scan 17: a 65 kDa family, unresolved at R 35,000. On v31 the dehydrated
            // form (65,400.3 Da, a tenth of the base) was never a candidate: its vote maximum lay within the tolerance of a
            // candidate that refines to the accepted base blend. After three rounds its quarter, 16,350.0 Da, won; the half
            // rule raised it to its double, 32,700.1 Da, which is the dehydrated form's half, and stopped there. The half was
            // reported in 6 scans at 35k z 21-30, with no decoy to stand for it (CSD results/a5_fdr on v31).
            var (mz, y) = TSimScan("TSim_R35000_R3b_family_high_scan17.tsv");
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var masses = new ChargeLadderSearch(v0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => x > 32_690 && x < 32_710), Is.False, "half of the dehydrated form: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 65_400.35) < 3), Is.True, "the dehydrated form lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 65_460.39) < 3), Is.True, "the acetylated form lost: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 65_498.39) < 3), Is.True, "the phosphorylated form lost: " + all);
        }

        private static ChargeLadderOptions V0 => new(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
            RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

        [Test]
        public void ASparseHighChargeEnvelopeIsNotClusteredAtAQuarterOfItsCharge()
        {
            // T-sim v1.2 R140000_R2_mix_high, scan 12: mix_6 (27,457.7 Da) at z 52 shows 8 of about 30 isotopes near
            // m/z 529.1 (13, 15, 18-21, 23, 27). Its own cluster needs about half the isotopes averagine predicts at
            // 27 kDa and fails; every fourth isotope (15, 19, 23, 27), walked at z 13, implies 6.9 kDa, needs three, and on
            // v32 stood as a z 13 cluster. 18, 20 and 21 sit between them, on the z 52 lattice (CSD
            // results/b_engine/clusters: at 140k, 2,401 of 3,423 charge-kept clusters of true charge above 50 carry neither
            // their charge nor a half or third of it).
            var (mz, y) = TSimScan("TSim_R140000_R2_mix_high_scan12.tsv");

            var clusters = new ChargeLadderSearch(V0).Clusters(mz, y);

            var near = clusters.Where(c => c.Members.Any(j => mz[j] > 528.95 && mz[j] < 529.25)).ToList();
            string all = string.Join(", ", near.Select(c => $"z{c.Z} n{c.Members.Length} at {c.Members.Average(j => mz[j]):F3}"));
            Assert.That(near.Any(c => c.Z == 13), Is.False, "every fourth isotope of z 52 walked at z 13: " + all);
        }

        [Test]
        public void AHighChargeEnvelopeMissingItsOddIsotopesIsNotClusteredAtHalfItsCharge()
        {
            // T-sim v1.2 R140000_R2_mix_pierce, scan 16: mix_6 at z 40 near m/z 687.4 lost isotopes 10, 11, 13, 15 and
            // 17. The walk at z 40 breaks at each gap; at z 20 it steps over them (12, 14, 16, 18, 20, 22) and wins with six
            // members. Only two of its five gaps hold a peak at the half step (19 and 21), under the half v6 asks, so on
            // v32 a z 20 cluster stood; with the true species unable to use it, a ladder at half its mass read it (13.7 kDa,
            // reported in 4 scans at 140k, no decoy standing for it; CSD results/a5_fdr on v31).
            var (mz, y) = TSimScan("TSim_R140000_R2_mix_pierce_scan16.tsv");

            var clusters = new ChargeLadderSearch(V0).Clusters(mz, y);

            var near = clusters.Where(c => c.Members.Any(j => mz[j] > 687.30 && mz[j] < 687.60)).ToList();
            string all = string.Join(", ", near.Select(c => $"z{c.Z} n{c.Members.Length} at {c.Members.Average(j => mz[j]):F3}"));
            Assert.That(near.Any(c => c.Z == 20), Is.False, "every other isotope of z 40 walked at z 20: " + all);
        }

        [Test]
        public void AnEnvelopeWhoseIsotopesPullTogetherIsNotGivenTheNextCharge()
        {
            // T-sim v1.2 R17500_R2_family_high, scan 1: family_base (8,748.7 Da) at z 11 near m/z 796.3. Its isotopes are
            // 0.091 Th apart, about one instrument FWHM at R 17,500, so the overlapping peaks pull their maxima together
            // and the centroids sit 0.084-0.087 Th apart. At 10 ppm the z 11 walk keeps three, the z 12 walk all five, and
            // the members' own spacing (z 11.6) passes for z 12. On v37 the cluster stood at z 12 in every scan of both
            // R2 family scenarios (CSD results/b_engine/clusters: 283 of 1,740 charge-kept clusters at 17.5k z 11-20).
            var (mz, y) = TSimScan("TSim_R17500_R2_family_high_scan1.tsv");

            var clusters = new ChargeLadderSearch(V0).Clusters(mz, y);

            var near = clusters.Where(c => c.Members.Any(j => mz[j] > 796.10 && mz[j] < 796.50)).ToList();
            string all = string.Join(", ", near.Select(c => $"z{c.Z}{(c.ChargeKept ? "" : "?")} n{c.Members.Length} at {c.Members.Average(j => mz[j]):F3}"));
            Assert.That(near, Is.Not.Empty, "no cluster: " + all);
            Assert.That(near.Any(c => c.ChargeKept && c.Z != 11), Is.False, "a z 11 envelope kept at another charge: " + all);
        }

        [Test]
        public void ASpeciesAboveTheReportedRangeClaimsChargesAboveTheChargeLimit()
        {
            // T-sim v1.3 holdout R140000_R3b_trap_high, scan 17 (opened at G2): a 60,660 Da monomer and its 121,297 Da dimer,
            // whose charge states run to about z 240 (m/z 500). v15 searches up to twice the reported range so a species
            // above it claims its own peaks, but only to z 150: the dimer was accepted over z 41-150 and its states above
            // 150 were left for its third, reported at 40,432 Da over z 51-81 (dimer z 153-243). G2: 14 of the engine's
            // 21 harmonic reports at 140k R3b were this third, and B1's artifact rule failed there.
            var (mz, y) = TSimScan("TSim_v1_3_holdout_R140000_R3b_trap_high_scan17.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 60_660.18) < 3), Is.True, "the monomer: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 40_432.2) < 15), Is.False, "a third of the dimer: " + all);
        }

        [Test]
        public void InADenseForestCarbonicAnhydraseIsNotReadAChargeOff()
        {
            // PXD059108 SunLab run 1, scan 1408 (CE-MS, opened at G2): v38 reported 29,689.84 (z 42) and 29,767.97 (z 38),
            // carbonic anhydrase II (28,981.29 Da) read one charge off, with no charge states of their own.
            var (mz, y) = TSimScan("PXD059108_SunLab1_scan1408.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 29_689.84) < 10 || Math.Abs(x - 29_767.97) < 10), Is.False, "carbonic anhydrase a charge off: " + all);
        }

        [Test]
        public void KnowingTheResolvingPowerAFamilyIsNotReadAChargeLow()
        {
            // T-sim v1.2 R70000_R3a_family_high, scan 13: a 39,846.7 Da base with four forms (-18 to +80 Da). At 70k and
            // z 50-57 isotopes sit about an instrument width apart, where v39's walk expects pulled-together spacing: the
            // base's z 53 cluster walked at z 52 (39,102 Da), and v39's evaluation reported 39,110-39,231 Da in the family
            // scenarios at 70k from such clusters (precision 90.6 -> 73.4%). Later candidates leave those charges to the
            // ladder; this keeps it so.
            var (mz, y) = TSimScan("TSim_v1_2_R70000_R3a_family_high_scan13.tsv");

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 70_000 }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => x > 39_050 && x < 39_300), Is.False, "the family a charge low: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 39_846.68) < 3), Is.True, "the base: " + all);
        }

        [Test]
        public void InADenseForestAThirdOfProteinAgIsNotReported()
        {
            // PXD059108 SunLab run 1, scan 1690: v38 reported 16,822.03 (z 16, score 1.8e8), a third of Protein AG
            // (50,459.74 Da), with one charge state of its own.
            var (mz, y) = TSimScan("PXD059108_SunLab1_scan1690.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 16_822.03) < 10), Is.False, "a third of Protein AG: " + all);
        }

        /// <summary>A crowded isotope-resolved scan of unrelated species each seen at one charge state only: about 2.5 resolved
        /// clusters per Th over 500-1,100 Th, at charges 5-30 (Jurkat at R 240,000, where one-scan target features were as
        /// many as one-scan decoy features, engine v57). Any series made of these is a coincidence of unrelated clusters.</summary>
        private static List<(double Mz, double Intensity)> SingleChargeCrowd(int seed)
        {
            var rng = new Random(seed);
            var peaks = new List<(double Mz, double Intensity)>();
            for (int s = 0; s < 1_500; s++)
            {
                int z = 5 + rng.Next(26);
                double mz = 500 + 600 * rng.NextDouble(), m = z * (mz - Proton);
                peaks.AddRange(Resolved(m, z, 1e5 * Math.Exp(2 * rng.NextDouble()), 0.0232 * Math.Sqrt(m)));
            }
            return peaks.Where(p => p.Mz >= 500 && p.Mz <= 1_100).ToList();
        }

        [Test]
        public void InACrowdedScanUnrelatedClustersAtOneMassAreJudgedAgainstHowOftenSuchCoincidencesOccur()
        {
            // Engine v58 (CSD, 2026-12-08): two charge states fixed by resolved clusters made a series certain (v4), with no
            // chance test. On crowded scans clusters at a consistent mass coincide by chance: on Jurkat rep1 fract5 one-scan
            // target features were 8,705 and one-scan decoy features 8,745, nearly all with lnP0 = -inf. The coincidences are
            // now judged against the density of clusters fixed at each window's charge near it.
            var (mz, y) = Spectrum(SingleChargeCrowd(20261208));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count, Is.LessThanOrEqualTo(2), $"{found.Count} series from unrelated single-charge clusters: " +
                string.Join(", ", found.Take(10).Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} lnP0 {h.LogNullProbability:F1}")));
        }

        [Test]
        public void InACrowdedScanASpeciesWithManyResolvedChargeStatesIsStillReported()
        {
            const double mass = 13_500.0;
            var species = Enumerable.Range(10, 8).SelectMany(z => Resolved(mass, z, 4e5, 0.0232 * Math.Sqrt(mass))).ToList();
            var (mz, y) = Spectrum(SingleChargeCrowd(20261208).Concat(species));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Any(h => Math.Abs(h.AverageMass - mass) < 2), Is.True,
                "the 13,500 Da species at z 10-17: " + string.Join(", ", found.Select(h => $"{h.AverageMass:F1}")));
        }

        [Test]
        public void InASparseScanTwoResolvedChargeStatesStillMakeASpecies()
        {
            // nothing else in the scan: two clusters at one mass cannot be a coincidence of other clusters
            const double mass = 5_200.0;
            var species = new[] { 6, 8 }.SelectMany(z => Resolved(mass, z, 1e6, 0.0232 * Math.Sqrt(mass))).ToList();
            var (mz, y) = Spectrum(species);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Any(h => Math.Abs(h.AverageMass - mass) < 2), Is.True,
                "the 5,200 Da species at z 6 and 8: " + string.Join(", ", found.Select(h => $"{h.AverageMass:F1}")));
        }

        [Test]
        public void InADenseForestChanceClustersDoNotMakeAThirdOfAProteinCertain()
        {
            // PXD059108 SunLab run 1, scan 1432 (CE-MS of the Pierce standard; opened at G2): 11,437 centroids, about 28 per
            // Th near m/z 945. A walk at z 24 (steps of 0.042 Th) finds a peak within 10 ppm at each step about 40% of the
            // time by chance, so "resolved clusters" formed at z 24 and z 28 from unrelated peaks. Two charge-certain clusters
            // make a series certain (v4), so a third of Exo Klenow (22,667 Da) stood with lnP0 = -inf and was reported (score
            // 2.8e8), while Klenow itself (68,002.5 Da, score 6.2e8) failed the chance test in so dense a scan.
            var (mz, y) = TSimScan("PXD059108_SunLab1_scan1432.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 22_667) < 10), Is.False, "a third of Exo Klenow: " + all);
        }

        [Test]
        public void ResolvedIsotopesGiveTheMonoisotopicMassFromTheTallestIsotope()
        {
            // T-sim v1.3 R140000_R2_single_high, scan 15: at 140k a 5 kDa species' isotopes are resolved. v38 stated its
            // monoisotopic mass as its average mass less averagine's offset, 5,193.024 for 5,192.417 (117 ppm): a few tenths of
            // a dalton in the average mass carry straight over. The tallest isotope's centroid is good to a few ppm; less
            // averagine's tallest-to-monoisotopic difference it gives the monoisotopic mass, as Classic reads it.
            var (mz, y) = TSimScan("TSim_v1_3_R140000_R2_single_high_scan15.tsv");

            var found = new ChargeLadderSearch(V0).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2}/{h.MonoisotopicMass:F4}"));
            var small = found.Single(h => Math.Abs(h.AverageMass - 5_195.65) < 3);
            Assert.That(small.MonoisotopicMass, Is.EqualTo(5_192.4168).Within(10e-6 * 5_192.4168), all);
            var large = found.Single(h => Math.Abs(h.AverageMass - 22_475.03) < 3);
            Assert.That(large.MonoisotopicMass, Is.EqualTo(22_461.0311).Within(10e-6 * 22_461.0311), all);
        }

        [Test]
        public void TheIsotopePatternAcrossChargesFixesTheMonoisotopicMassWhereTheTallestIsotopeIsAmbiguous()
        {
            // T-sim v1.3 R140000_R2_single_high, scan 27: v41 read single_4 (16,806.9686) and single_5 (5,600.7058) one
            // isotope high. Near an envelope's apex two isotopes stand at nearly equal height, and peak-height noise decides
            // which is tallest; over the scenario v41's reading was exact in 27 of 44 found species-scans. The whole
            // averagine pattern, scored at every resolved charge state, is not decided by one pair of peaks.
            var (mz, y) = TSimScan("TSim_v1_3_R140000_R2_single_high_scan27.tsv");

            var found = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 140_000 }).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2}/{h.MonoisotopicMass:F4}"));
            foreach (var (avg, mono) in new[] { (16_817.44, 16_806.9686), (5_604.20, 5_600.7058) })
            {
                var h = found.Single(x => Math.Abs(x.AverageMass - avg) < 3);
                Assert.That(h.MonoisotopicMass, Is.EqualTo(mono).Within(10e-6 * mono), all);
            }
        }

        [TestCase("TSim_v1_2_R70000_R3b_mix_pierce_scan27.tsv", 70_000, 22_080.0, 22_105.0)]
        public void AThirdOfASpeciesIsNotASpecies(string scan, int resolvingPower, double thirdLo, double thirdHi)
        {
            // T-sim v1.2 R70000_R3b_mix_pierce scan 27 reported 22,091.5 Da, a third of mix_7 (66,286.8). A third X of M reads
            // M's charge states 3k, and M's 3k - 1 and 3k + 1 are its neighbours; the half rule (v28-v32, v51, v52) judged
            // halves only. Thirds were the largest harmonic class on v51 (48 of 83 harmonic reports on T-sim v1.2, against 24
            // halves). Not every third yields: R140000_R2_mix_pierce scan 26's 9,151.2 Da (a third of 27,457.7) reads more
            // at its triple's 3k states than the triple's gappy ladder shows at 3k +- 1 (median share 0.75), and stands.
            var (mz, y) = TSimScan(scan);

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = resolvingPower }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => x > thirdLo && x < thirdHi), Is.False, "a third: " + all);
        }

        [TestCase("TSim_v1_2_R140000_R2_mix_pierce_scan21.tsv", 140_000, 13_700.0, 13_760.0, 27_457.7)]
        [TestCase("TSim_v1_2_R35000_R3b_mix_pierce_scan15.tsv", 35_000, 28_250.0, 28_300.0, 57_618.9)]
        public void AHalfWhoseDoubleOtherSpeciesConsumedIsItsShadow(string scan, int resolvingPower, double halfLo, double halfHi, double kept)
        {
            // T-sim v1.2: R140000_R2_mix_pierce scan 21 reported 13,733.0 Da, half of mix_6 (27,457.7), on every engine
            // since v38; R35000_R3b_mix_pierce scan 15 reported 28,273.9 Da, half of mix_6 (56,555.7, 2% abundance), since
            // v40. Each double is a valid series on the unsubtracted scan (27,458.9: score 2.2e8, lnP0 -44.7), but other
            // species accepted first took its peaks, so no double stands on the residual and the half rule let the half
            // stand on the leftovers at the double's even charges. Read on the unsubtracted spectrum at whole windows, the
            // half carries little of its own above its double.
            var (mz, y) = TSimScan(scan);

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = resolvingPower }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => x > halfLo && x < halfHi), Is.False, "the shadow half: " + all);
            if (kept > 50_000) Assert.That(masses.Any(x => Math.Abs(x - kept) < 5), Is.True, "the strongest species: " + all);
        }

        [Test]
        public void AHalfOfAFamilyReadApartIsJudgedAgainstItsWholeWindows()
        {
            // T-sim v1.2 R7500_R3b_family_high, scan 5: at 7.5k the family's forms are merged; v40 reads the base (65,418.4
            // Da) and its oxidised form (65,434.4) apart, each taking only its own peaks within half the gap, and the blend's
            // leftovers at the family's even charge states read as its half, 32,712.3 Da (score 1.5e7), accepted first. The
            // half rule compared its whole windows with the double's windows of half the gap, so the half seemed to carry
            // its own (median share 0.76). At 7.5k z 21-30, 10 of v47's 13 false targets were such halves, and the cell's
            // FDP at q 5% was 6.4% (A5).
            var (mz, y) = TSimScan("TSim_v1_2_R7500_R3b_family_high_scan5.tsv");

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 7_500 }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 65_418.36) < 3), Is.True, "the base: " + all);
            Assert.That(masses.Any(x => x > 32_690 && x < 32_730), Is.False, "the family's half: " + all);
        }

        [Test]
        public void AtHighChargeTheWalkExpectsTheTextbookSpacingSoAFamilyIsNotReadAChargeLow()
        {
            // T-sim v1.2 R70000_R3a_family_high, scan 12: v47 reported 39,110-39,219 Da at z 52-61, the family's clusters
            // walked a charge low. At 70k and z 50-60 isotopes stand about an instrument width apart; with the resolving
            // power given (v39) the walk expects pulled-together spacing, and a family's overlapping forms do not pull
            // together as one averagine envelope does, so a z cluster walked as z - 1, and its forms, certain at the walk
            // charge (v34), made the series. Over the scenario 13 of 25 distinct masses were these (precision 84.6 ->
            // 48.0%). From z 20 the walk expects the textbook spacing (v50), and the ladder tells the charge.
            var (mz, y) = TSimScan("TSim_v1_2_R70000_R3a_family_high_scan12.tsv");

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 70_000 }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => x > 39_050 && x < 39_300), Is.False, "the family a charge low: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 39_846.68) < 3), Is.True, "the base: " + all);
        }

        [Test]
        public void AClusterGoesOnPastOneMissingIsotopeSoItsTailIsNotLeftForAShadowLadder()
        {
            // T-sim v1.2 R140000_R3a_single_high, scan 30: single_5 (37,836.6 Da) at z 55 shows isotopes 16-39 and 41-42.
            // The cluster walk stopped at the missing isotope 40, and subtraction took the comb only to 3 sigma, so its
            // far isotopes stayed in the residual at every high charge; a ladder 16.8 Da heavy read them (37,853.43 Da over
            // z 55-75, score 4.9e6 against 8.4e9). Such tail ladders were 5 of 55 reports in the scenario (precision 72%).
            var (mz, y) = TSimScan("TSim_v1_2_R140000_R3a_single_high_scan30.tsv");

            var masses = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 140_000 }).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 37_836.6) < 3), Is.True, "single_5: " + all);
            Assert.That(masses.Any(x => x > 37_845 && x < 37_870), Is.False, "a ladder on single_5's tail: " + all);
        }

        [Test]
        public void TwoReportsOnOneIsotopeLatticeAreOneSpecies()
        {
            // T-sim v1.3 holdout R140000_R1_family_high, scan 19 (opened at G2): the oxidised form (2,705.32 Da average,
            // 2,703.6257 monoisotopic) came out twice, at 2,705.18 over z 1-5 and at 2,706.24 from its z 2 and z 4 clusters,
            // whose intensity-weighted means sit 1 Da high on lumpy isotope heights. The second counted as a false target in
            // A5's 140k z 1-5 cell (9 such at G2, decoys below them). Both read the same isotopes.
            var (mz, y) = TSimScan("TSim_v1_3_holdout_R140000_R1_family_high_scan19.tsv");

            var found = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 140_000 }).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2}/{h.MonoisotopicMass:F4} z{h.MinCharge}-{h.MaxCharge} n{h.Matches.Count}"));
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 2_705.32) < 2.5), Is.EqualTo(1), "the oxidised form once: " + all);
        }

        [Test]
        public void MergedIsotopesLeaveTheMonoisotopicMassToTheAverageMass()
        {
            // At 17.5k the R3a family's charge states are merged: no isotope stands on its own, so no monoisotopic reading.
            var (mz, y) = TSimScan("TSim_v1_3_holdout_R17500_R3a_family_high_scan15.tsv");

            var found = new ChargeLadderSearch(V0).Find(mz, y);

            Assert.That(found.Where(h => h.AverageMass > 40_000).All(h => h.MonoisotopicMass is null), Is.True);
        }

        [Test]
        public void TwoFormsInEveryMergedWindowAreTwoSpeciesNotTheirBlend()
        {
            // T-sim v1.3 holdout R17500_R3a_family_high, scan 15 (opened at G2): a 45,347.3 Da base and its +16 Da oxidised
            // form at half its abundance. Their merged charge states sit 16 Da / z apart, both inside one ±300 ppm window, so
            // v20's window mean read 51 charge states at the base and 23 at the oxidised form and reported one mass,
            // 45,351.85 (G2: B2 failed on the base +4.5 Da and the oxidised form -11 Da, in every R3a family scenario at
            // 7.5k-35k).
            var (mz, y) = TSimScan("TSim_v1_3_holdout_R17500_R3a_family_high_scan15.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 45_347.29) < 1), Is.True, "the base: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 45_363.28) < 1), Is.True, "the oxidised form: " + all);
            Assert.That(masses.Any(x => x > 45_349 && x < 45_361), Is.False, "a blend: " + all);
        }

        [Test]
        public void IsotopePeaksAboutAnInstrumentWidthApartReadCloserThanTheirSpacing()
        {
            // 8,748.7 Da at z 11, R 17,500: isotopes 0.0912 Th apart under a 0.0907 Th FWHM. T-sim's centroids sat
            // 0.084-0.087 Th apart (R17500_R2_family_high scan 1), about 0.95 of the spacing.
            double mz = (8_748.7 + 11 * 1.00727646688) / 11;
            double fwhm = Math.Pow(mz, 1.5) / (17_500 * Math.Sqrt(200));
            double f = ChargeLadderSearch.ApparentSpacingFactor(8_748.7, 11, fwhm);
            Assert.That(f, Is.InRange(0.92, 0.97));
            // Well resolved, the maxima sit at the isotopes.
            Assert.That(ChargeLadderSearch.ApparentSpacingFactor(8_748.7, 11, fwhm / 10), Is.GreaterThan(0.995));
            // Merged (0.033 Th spacing under a 0.1 Th line), there are no separate maxima to space.
            Assert.That(double.IsNaN(ChargeLadderSearch.ApparentSpacingFactor(8_748.7, 30, 0.1)), Is.True);
        }

        [Test]
        public void KnowingTheResolvingPowerTheEnvelopeKeepsItsOwnCharge()
        {
            // As AnEnvelopeWhoseIsotopesPullTogetherIsNotGivenTheNextCharge, with the instrument's resolving power given:
            // the walk expects the pulled-in spacing, so the z 11 envelope is walked, and kept, at z 11.
            var (mz, y) = TSimScan("TSim_R17500_R2_family_high_scan1.tsv");

            var clusters = new ChargeLadderSearch(V0 with { ResolvingPowerAt200 = 17_500 }).Clusters(mz, y);

            var near = clusters.Where(c => c.Members.Any(j => mz[j] > 796.10 && mz[j] < 796.50)).ToList();
            string all = string.Join(", ", near.Select(c => $"z{c.Z}{(c.ChargeKept ? "" : "?")} n{c.Members.Length} at {c.Members.Average(j => mz[j]):F3}"));
            Assert.That(near.Any(c => c.ChargeKept && c.Z == 11), Is.True, "z 11 not kept: " + all);
        }

        /// <summary>Peaks within 10 ppm summed into one centroid at their weighted m/z, as an instrument centroids them.</summary>
        private static List<(double Mz, double Intensity)> Centroided(IEnumerable<(double Mz, double Intensity)> peaks)
        {
            var merged = new List<(double Mz, double Intensity)>();
            foreach (var p in peaks.OrderBy(p => p.Mz))
            {
                if (merged.Count > 0 && p.Mz - merged[^1].Mz <= 10e-6 * p.Mz)
                {
                    var q = merged[^1];
                    double w = q.Intensity + p.Intensity;
                    merged[^1] = ((q.Mz * q.Intensity + p.Mz * p.Intensity) / w, w);
                }
                else merged.Add(p);
            }
            return merged;
        }

        [Test]
        public void AFamilyOnOneIsotopeLatticeIsUnmixedIntoItsForms()
        {
            // A 40 kDa base with its oxidised form (+15.995 Da, half the signal) and its water loss (−18.011 Da, a tenth) at
            // z 28-40, isotopes resolved. Both shifts are within 0.06 isotope spacing of a whole number, so every isotope of
            // the three lies on one lattice and one walk takes them all; no valley separates the water loss (a shoulder)
            // or the oxidised form. Until v34 the cluster was one feature at their blend (T-sim v1.2
            // R140000_R3a_family_high: the base read 5 Da heavy, the water loss never found).
            const double m = 39_846.68;
            double sigma = 0.0232 * Math.Sqrt(m);
            double Charge(int z) => Math.Exp(-0.5 * Math.Pow((z - 34) / 3.5, 2));
            var peaks = Enumerable.Range(28, 13).SelectMany(z =>
                Resolved(m, z, 1e7 * Charge(z), sigma)
                    .Concat(Resolved(m + 15.995, z, 5e6 * Charge(z), sigma))
                    .Concat(Resolved(m - 18.011, z, 1e6 * Charge(z), sigma)));
            var (mz, y) = Spectrum(Centroided(peaks));

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - m) < 2), Is.True, "the base: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - (m + 15.995)) < 2), Is.True, "the oxidised form: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - (m - 18.011)) < 3), Is.True, "the water loss: " + all);
        }

        [Test]
        public void ALoneEnvelopeWithScatteredIsotopeHeightsIsNotUnmixed()
        {
            // One 40 kDa species at z 28-40, every isotope's height scattered by a log-normal factor (σ 0.3, seeded), as
            // centroid heights scatter in real and simulated spectra. It is one species.
            const double m = 39_846.68;
            double sigma = 0.0232 * Math.Sqrt(m);
            var rng = new Random(20261203);
            double Scatter() { double u1 = 1 - rng.NextDouble(), u2 = rng.NextDouble(); return Math.Exp(0.3 * Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2)); }
            var peaks = Enumerable.Range(28, 13)
                .SelectMany(z => Resolved(m, z, 1e7 * Math.Exp(-0.5 * Math.Pow((z - 34) / 3.5, 2)), sigma))
                .Select(p => (p.Mz, p.Intensity * Scatter())).ToList();
            var (mz, y) = Spectrum(peaks);

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Count(x => Math.Abs(x - m) < 40), Is.EqualTo(1), "one species near 40 kDa: " + all);
        }

        [Test]
        public void TheSimulatedResolvedFamilyScanGivesTheBaseOxidisedAndDehydratedFormsApart()
        {
            // T-sim v1.2 R140000_R3a_family_high, scan 15: the base (39,846.7 Da), its oxidised form (39,862.7, half the
            // signal) and its water loss (39,828.6, a tenth) on one isotope lattice, 89-93 isotopes per cluster. On v33
            // the scan gave 39,852.0 (the blend), 39,888.4 (acetylated) and 39,926.3 (phosphorylated); the water loss was
            // never reported in any scan, the one species engine v33 missed at 140k R3a (strict Pareto, D22).
            var (mz, y) = TSimScan("TSim_R140000_R3a_family_high_scan15.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 39_846.68) < 2), Is.True, "the base: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 39_862.67) < 2), Is.True, "the oxidised form: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 39_828.64) < 3), Is.True, "the water loss: " + all);
        }

        [Test]
        public void ASingleResolvedSpeciesIsReportedOnceNotAgainAFewDaltonsAway()
        {
            // T-sim v1.2 R140000_R3a_single_pierce, scan 8: six single species, one of them 31,417.93 Da. Engine v34 gave
            // it at 31,417.95 (score 7.3e9) and again at 31,422.94 (2.9e7): both read forms of unmixed clusters, 5.0 Da
            // apart, just outside the 4.8 Da (FormHalfWidth) within which two such series counted as the same. The second
            // is a false target; at 140k z 31-50 there were 15 like it, and FDP at q 1% read 2.3%.
            var (mz, y) = TSimScan("TSim_R140000_R3a_single_pierce_scan8.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            // within one averagine FWHM (9.6 Da at 31.4 kDa) of the species
            Assert.That(masses.Count(x => Math.Abs(x - 31_417.93) < 9.6), Is.EqualTo(1), all);
            Assert.That(masses.Any(x => Math.Abs(x - 31_417.93) < 1), Is.True, all);
        }

        [Test]
        public void AnOxidisedFormReadWithinAnEnvelopeWidthOfItsBaseIsStillItsOwnSpecies()
        {
            // T-sim v1.2 R140000_R3b_family_high, scan 15: the base (65,418.36 Da) and its oxidised form (65,434.38, half
            // the signal), 16 Da apart, which is 1.15 averagine FWHM (14.0 Da) at 65 kDa. The base reads 3 Da heavy, so
            // the two series lie 13.0 Da apart. v35 took any two form series within a FWHM for one species: the oxidised
            // form was dropped, and its forms, read at 37 charge states, came out as its half (32,717) and third (21,811).
            // A series whose forms stand at enough charge states (MinCharges) is a ladder of its own.
            var (mz, y) = TSimScan("TSim_R140000_R3b_family_high_scan15.tsv");

            var masses = new ChargeLadderSearch(V0).Find(mz, y).Select(h => h.AverageMass).ToList();

            string all = string.Join(", ", masses.Select(x => x.ToString("F2")));
            Assert.That(masses.Any(x => Math.Abs(x - 65_434.38) < 2), Is.True, "the oxidised form: " + all);
            Assert.That(masses.Any(x => Math.Abs(x - 65_434.38 / 2) < 5 || Math.Abs(x - 65_434.38 / 3) < 5), Is.False, all);
        }

        [Test]
        public void AHalfChargeDecoyNeverReadsAFormOfAnUnmixedCluster()
        {
            // T-sim v1.2 R140000_R3a_family_high, scan 20: a 40 kDa family on one isotope lattice, unmixed into its forms
            // (v34). A decoy at label z stands for charge z + 1/2; under v36 one at 40,361.98 Da (label 40) read two forms
            // walked at charge 40 and counted them as charge-certain, though a target reads a form only at its own charge
            // and mass. At 140k z 31-50 such decoys were 13 of 24, 92% demoted, and the cell's decoys scored below its
            // false targets (results/a5_fdr, decoy-feature variants).
            var (mz, y) = TSimScan("TSim_R140000_R3a_family_high_scan20.tsv");
            var search = new ChargeLadderSearch(V0);
            var (_, _, codes) = search.Features(mz, y);

            var decoys = search.Find(mz, y, withDecoys: true).Where(h => h.IsDecoy).ToList();

            var reading = decoys.Where(h => h.Matches.Any(m => (codes[m.PeakIndex] & (1 << 16)) != 0))
                .Select(h => h.AverageMass.ToString("F2")).ToList();
            Assert.That(reading, Is.Empty, "decoys reading forms: " + string.Join(", ", reading));
        }

        [Test]
        public void ALowChargeEnvelopeWithATallBackgroundPeakAmongItsIsotopesKeepsItsCharge()
        {
            // T-sim v1.2 R140000_R1_family_high, scan 4: the base form at z 1, isotopes 0-4 at m/z 2132.26-2136.27 and
            // 1-7e5, with an unattributed 7.1e7 peak at 2134.91, two thirds of the way from isotope 2 to 3. That one peak
            // sits on a finer lattice's position at f = 3, 6, 9, 11, 12, 14 and 15; where few peaks stand around, the first
            // form of the v33 test took it for one and dropped the z 1 cluster (278 true z 1-5 clusters at 140k).
            var (mz, y) = TSimScan("TSim_R140000_R1_family_high_scan4.tsv");

            var clusters = new ChargeLadderSearch(V0).Clusters(mz, y);

            var near = clusters.Where(c => c.Members.Any(j => Math.Abs(mz[j] - 2133.2598) < 0.01)).ToList();
            string all = string.Join(", ", near.Select(c => $"z{c.Z} n{c.Members.Length}"));
            Assert.That(near.Any(c => c.Z == 1 && c.Members.Length >= 5), Is.True, "the base form's z 1 cluster: " + all);
        }

        [TestCase(9, 3, 0.07, true)]    // a third of the in-between positions filled where chance fills 7%
        [TestCase(5, 2, 0.10, true)]
        [TestCase(9, 1, 0.07, false)]   // one stray peak
        [TestCase(9, 0, 0.50, false)]   // nothing between members, even where peaks are dense
        [TestCase(8, 4, 0.50, false)]   // as many filled as chance gives in a dense region
        public void TheFinerLatticeIsPreferredOnlyWhenItsPositionsHoldMoreThanChanceGives(int positions, int filled, double chance, bool finer)
        {
            Assert.That(ChargeLadderSearch.LogBayesFactorFinerLattice(positions, filled, chance) > 0, Is.EqualTo(finer));
        }

        [Test]
        public void TheSimulatedResolvedFamilyScanKeepsTheOxidisedFormApart()
        {
            // T-sim v1.2 R140000_R2_family_high, scan 18: a proteoform family at 8,748.7 Da with an oxidised form 16.0 Da
            // heavier (half the signal). +15.995 Da is 15.94 isotope spacings, so at z 8 the oxidised form's isotopes lie
            // within 7 ppm of the base's isotope lattice, and the base's faint last isotopes reach its first. Until v22 the
            // walk ran on through both into one 32-isotope cluster, read as 8,754.7 Da (CSD results/a5_fdr, v20 at 140k).
            string path = System.IO.Path.Combine(TestContext.CurrentContext.TestDirectory, "Deconvolution", "TestData",
                "TSim_R140000_R2_family_high_scan18.tsv");
            var rows = System.IO.File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#' && !l.StartsWith("mz"))
                .Select(l => l.Split('\t')).Select(f => (double.Parse(f[0], System.Globalization.CultureInfo.InvariantCulture),
                    double.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture))).ToList();
            var (mz, y) = Spectrum(rows);
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var found = new ChargeLadderSearch(v0).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2} ({h.Score:G2})"));
            var bas = found.Where(h => Math.Abs(h.AverageMass - 8_748.72) < 1).ToList();
            var ox = found.Where(h => Math.Abs(h.AverageMass - 8_764.74) < 1).ToList();
            Assert.That(bas, Has.Count.EqualTo(1), "base: " + all);
            Assert.That(ox, Has.Count.EqualTo(1), "oxidised: " + all);
            Assert.That(found.Any(h => h.AverageMass > 8_752 && h.AverageMass < 8_761), Is.False, "an in-between mass: " + all);
            Assert.That(bas[0].Score, Is.GreaterThan(ox[0].Score), "the base carries twice the oxidised form's signal: " + all);
        }

        [Test]
        public void TwoResolvedEnvelopesJoinedByTheirTailsOnOneLatticeAreTwoSpecies()
        {
            // The same situation, synthetic: 8,748.7 Da at z 6–11 and its oxidised form (+16.0 Da, half height) at z 5–10,
            // isotopes resolved, envelopes down to a thousandth of their apex so that their tails meet. Where the two tails
            // meet, an isotope of each lies about 4 ppm from the other; at R 140k (FWHM about 17 ppm there) an instrument
            // centroids them as one peak, as it does in the T-sim scan, so peaks within 10 ppm are merged here too.
            const double m = 8_748.72, ox = m + 15.995;
            double sigma = 0.0232 * Math.Sqrt(m);
            var peaks = Enumerable.Range(6, 6).SelectMany(z => Resolved(m, z, 1e8 * Math.Exp(-0.5 * Math.Pow((z - 8.0) / 2.1, 2)), sigma))
                .Concat(Enumerable.Range(5, 6).SelectMany(z => Resolved(ox, z, 5e7 * Math.Exp(-0.5 * Math.Pow((z - 7.0) / 1.9, 2)), sigma)))
                .OrderBy(p => p.Mz).ToList();
            var merged = new List<(double Mz, double Intensity)>();
            foreach (var p in peaks)
            {
                if (merged.Count > 0 && p.Mz - merged[^1].Mz <= 10e-6 * p.Mz)
                {
                    var q = merged[^1];
                    double w = q.Intensity + p.Intensity;
                    merged[^1] = ((q.Mz * q.Intensity + p.Mz * p.Intensity) / w, w);
                }
                else merged.Add(p);
            }
            var (mz, y) = Spectrum(merged);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}"));
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - m) < 1), Is.EqualTo(1), "base: " + all);
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - ox) < 1), Is.EqualTo(1), "oxidised: " + all);
            Assert.That(found, Has.Count.EqualTo(2), "nothing else: " + all);
        }

        [Test]
        public void AResolvedMonomerOnEveryOtherIsotopeOfItsDimerIsFound()
        {
            // The same situation, synthetic: M 3,441.88 Da at z 1–4 and 2M at z 2–8 at a sixth of M's height per isotope
            // (half the abundance, spread over twice the charges and wider envelopes). Coincident peaks are summed.
            const double m = 3_441.88;
            double sm = 0.0232 * Math.Sqrt(m), s2m = 0.0232 * Math.Sqrt(2 * m);
            var peaks = Enumerable.Range(1, 4).SelectMany(z => Resolved(m, z, 1e9 * Math.Exp(-0.5 * Math.Pow((z - 2.8) / 0.75, 2)), sm))
                .Concat(Enumerable.Range(2, 7).SelectMany(z => Resolved(2 * m, z, 1.7e8 * Math.Exp(-0.5 * Math.Pow((z - 5.6) / 1.5, 2)), s2m)))
                .GroupBy(p => Math.Round(p.Mz, 6)).Select(g => (g.Key, g.Sum(p => p.Intensity)));
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            string all = string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}"));
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - m) < 1), Is.EqualTo(1), "M: " + all);
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 2 * m) < 2), Is.EqualTo(1), "2M: " + all);
            Assert.That(found, Has.Count.EqualTo(2), "nothing else: " + all);
        }

        [Test]
        public void SplitChargeStatesStillGiveOneSpecies()
        {
            // Real unresolved charge states often centroid into a main peak and a shoulder 0.2 Th higher.
            var main = Series(30_000, 30, 6, 1e6, 20, 42);
            var shoulders = main.Select(p => (p.Mz + 0.2, 0.4 * p.Intensity));
            var (mz, y) = Spectrum(main.Concat(shoulders));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 30_000) < 15), Is.EqualTo(1));
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 30_000) < 300), Is.EqualTo(1), "the shoulders are not a second species");
        }

        [TestCase(1)]
        [TestCase(2)]
        [TestCase(3)]
        public void TheRefinementCacheChangesNothing(int seed)
        {
            // Mixtures of overlapping series plus noise: the cached selection must equal refining everything every round.
            var rng = new Random(seed);
            var peaks = new List<(double Mz, double Intensity)>();
            for (int s = 0; s < 6; s++)
            {
                double mass = 5_000 + 45_000 * rng.NextDouble();
                double muZ = 0.0009 * mass;
                peaks.AddRange(Series(mass, muZ, 0.22 * muZ, 1e5 + 1e6 * rng.NextDouble(), Math.Max(1, (int)(muZ * 0.5)), (int)(muZ * 1.6)));
            }
            peaks.AddRange(Enumerable.Range(0, 200).Select(_ => (500 + 2500 * rng.NextDouble(), 2e4 * rng.NextDouble())));
            var (mz, y) = Spectrum(peaks.Where(p => p.Mz >= 500 && p.Mz <= 3000));

            var search = new ChargeLadderSearch(Options());
            var cached = search.Find(mz, y).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score)).ToList();
            var reference = search.FindWithoutCache(mz, y).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score)).ToList();

            Assert.That(cached, Is.Not.Empty);
            Assert.That(cached, Is.EqualTo(reference));
        }

        [Test]
        public void ACrowdedRegionDoesNotMakeChanceSeries()
        {
            // High charge states of many species crowd the low-m/z end. With one spectrum-wide peak density the binomial
            // null under-rates how easily a run of charges hits peaks there, and chance series pass (T-sim
            // R17500_R3b_mix_high scan 16: a 10-charge "harmonic" at z 44–53, beyond its parent's charge range). CSD
            // engine v2: the null uses the peak density around each predicted m/z.
            var rng = new Random(11);
            var crowd = Enumerable.Range(0, 600).Select(_ => (500 + 200 * rng.NextDouble(), 1e4 * (0.5 + rng.NextDouble())));
            var real = Series(25_000, 20, 4, 1e6, 12, 30);
            var (mz, y) = Spectrum(crowd.Concat(real));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 25_000) < 1), Is.EqualTo(1));
            var others = found.Where(h => Math.Abs(h.AverageMass - 25_000) >= 1).ToList();
            Assert.That(others, Is.Empty, string.Join(", ", others.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void ASeriesWithResolvedIsotopesIsNotItsOwnCrowd()
        {
            // At high resolving power each charge state is a cluster of isotope peaks 1.003/z apart. v2 counted those as local
            // crowding, so a real series looked like chance (T-sim R2 recall at 70k fell from 72% to 11%). CSD engine v3: the
            // neighbourhood excludes the series' own isotope envelope (±3σ of averagine width at that charge).
            const double mass = 20_000, sigmaMass = 3.3; // averagine σ near 20 kDa
            var peaks = new List<(double Mz, double Intensity)>();
            for (int z = 12; z <= 28; z++)
            {
                double h = 1e6 * Math.Exp(-0.5 * Math.Pow((z - 18) / 4.0, 2));
                for (int k = -10; k <= 10; k++)
                    peaks.Add(((mass + k * 1.00335 + z * Proton) / z, h * Math.Exp(-0.5 * Math.Pow(k * 1.00335 / sigmaMass, 2))));
            }
            var (mz, y) = Spectrum(peaks.Where(p => p.Intensity > 1e3));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 8), Is.GreaterThanOrEqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F1}")));
        }

        /// <summary>A charge state as resolved isotope peaks around the average-mass m/z (σ in daltons of the envelope).</summary>
        private static IEnumerable<(double Mz, double Intensity)> Resolved(double averageMass, int z, double height, double sigmaMass)
        {
            for (int k = -12; k <= 12; k++)
            {
                double y = height * Math.Exp(-0.5 * Math.Pow(k * 1.00335 / sigmaMass, 2));
                if (y > 1e-3 * height) yield return ((averageMass + k * 1.00335 + z * Proton) / z, y);
            }
        }

        /// <summary>A dense forest of other species' peaks: about 30 centroids per Th over 500-1,100 Th, at intensities about
        /// those of a weak species' isotopes (Jurkat at R 240,000, where the engine missed species v6 would not make).</summary>
        private static IEnumerable<(double Mz, double Intensity)> DenseForest(int seed, double typical)
        {
            var rng = new Random(seed);
            for (int k = 0; k < 30 * 600; k++)
                yield return (500 + 600 * rng.NextDouble(), typical * Math.Exp(1.5 * (2 * rng.NextDouble() - 1)));
        }

        /// <summary>How many of a species' isotope peaks the largest cluster at charge z holds.</summary>
        private static int HeldAtCharge(ChargeLadderSearch search, double[] mz, double[] y, IEnumerable<(double Mz, double Intensity)> species, int z)
        {
            var own = species.Select(p => Array.BinarySearch(mz, p.Mz)).Where(i => i >= 0).ToHashSet();
            return search.Clusters(mz, y).Where(c => c.Z == z).Select(c => c.Members.Count(own.Contains)).DefaultIfEmpty(0).Max();
        }

        [Test]
        public void AResolvedClusterInADenseScanIsNotTakenForEveryOtherIsotopeOfAHigherCharge()
        {
            // Jurkat rep1 fract2 scan 3158 (engine v55): a 6,657.6 Da species at z 9, ten resolved isotopes, among ~30 centroids
            // per Th of other species' peaks. Random peaks at a fifth of the weaker isotope stood at half or a third of the
            // spacing in half the gaps, so v6 took the cluster for every other isotope of z 18 and did not make it (CSD engine v56).
            const double mass = 6_662.0;
            var species = Resolved(mass, 9, 1e6, 0.0232 * Math.Sqrt(mass)).Where(p => p.Intensity > 1e5).ToList();
            var (mz, y) = Spectrum(species.Concat(DenseForest(20261207, 2e5)));

            int held = HeldAtCharge(new ChargeLadderSearch(Options()), mz, y, species, 9);

            Assert.That(held, Is.GreaterThanOrEqualTo(species.Count - 2), $"the z 9 cluster holds {held} of the species' {species.Count} isotopes");
        }

        [Test]
        public void InADenseScanEveryOtherIsotopeOfAHigherChargeIsStillNotACluster()
        {
            // The guard v6 was made for, in the same forest: the species at z 18, whose every other isotope walks at z 9.
            const double mass = 13_324.0;
            var species = Resolved(mass, 18, 1e6, 0.0232 * Math.Sqrt(mass)).Where(p => p.Intensity > 1e5).ToList();
            var (mz, y) = Spectrum(species.Concat(DenseForest(20261208, 2e5)));
            var search = new ChargeLadderSearch(Options());

            Assert.That(HeldAtCharge(search, mz, y, species, 9), Is.LessThan(MinClusterIsotopesForTests), "no z 9 cluster of every other isotope");
            Assert.That(HeldAtCharge(search, mz, y, species, 18), Is.GreaterThanOrEqualTo(species.Count - 2), "the z 18 cluster");
        }

        [Test]
        public void ALargeProteinsOwnIsotopesDoNotExcuseEveryOtherIsotopeAsChance()
        {
            // T-sim v1.2 140k R3a on v56's first form: a large protein at high charge fills its own neighbourhood with
            // isotopes, so a chance model from the local density took its in-between isotopes for chance and made the walk
            // over every other isotope (a half: harmonics 5 -> 14 at 140k R3a). Here a 30 kDa species at z 30-50, resolved,
            // over a light forest: no z 20 (half-charge) cluster of every other isotope of its z 40 state.
            const double mass = 30_000.0;
            double sigma = 0.0232 * Math.Sqrt(mass);
            var peaks = Enumerable.Range(30, 21).SelectMany(z => Resolved(mass, z, 1e6 * Math.Exp(-0.5 * Math.Pow((z - 40) / 6.0, 2)), sigma))
                .Where(p => p.Intensity > 2e4).ToList();
            var z40 = Resolved(mass, 40, 1e6, sigma).Where(p => p.Intensity > 2e4).ToList();
            var (mz, y) = Spectrum(peaks.Concat(DenseForest(20261209, 2e4).Where((_, k) => k % 6 == 0)));
            var search = new ChargeLadderSearch(Options());

            Assert.That(HeldAtCharge(search, mz, y, z40, 20), Is.LessThan(MinClusterIsotopesForTests), "no z 20 cluster of every other isotope of z 40");
            Assert.That(HeldAtCharge(search, mz, y, z40, 40), Is.GreaterThanOrEqualTo(z40.Count - 3), "the z 40 cluster");
        }

        private const int MinClusterIsotopesForTests = 3;

        [Test]
        public void ExplainWalksTracesTheWalkStartedInItsRangeAndChangesNothing()
        {
            var peaks = Resolved(3_000, 2, 4e5, 1.3).Concat(Resolved(3_000, 3, 1e6, 1.3)).Concat(Resolved(3_000, 4, 6e5, 1.3)).ToList();
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options());
            double z3 = (3_000 + 3 * Proton) / 3;

            var before = search.Find(mz, y).Select(h => h.AverageMass).ToList();
            var trace = search.ExplainWalks(mz, y, z3 - 0.6, z3 + 0.6);
            var after = search.Find(mz, y).Select(h => h.AverageMass).ToList();

            Assert.That(trace, Has.Some.Contains("walks"));
            Assert.That(trace, Has.Some.Contains("made: z3"), string.Join(" | ", trace));
            Assert.That(after, Is.EqualTo(before), "tracing changes nothing the search reports");
        }

        [Test]
        public void ASmallProteinWithAFewResolvedChargeStatesIsFound()
        {
            // 3 kDa at z 2–4 (three charge states, fewer than MinCharges) with resolved isotopes, as at R ≥ 17.5k. The
            // isotope clusters fix each charge, so the short series is enough. CSD engine v4 (joint isotope path).
            var peaks = Resolved(3_000, 2, 4e5, 1.3).Concat(Resolved(3_000, 3, 1e6, 1.3)).Concat(Resolved(3_000, 4, 6e5, 1.3));
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 3_000) < 1.0), Is.EqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
            Assert.That(found, Has.Count.EqualTo(1), "nothing else: no harmonics of the clusters");
        }

        [Test]
        public void AResolvedSeriesReportsItsAverageMassFromTheClusters()
        {
            // At high resolving power the strongest isotope is not the average; the cluster centre is.
            const double mass = 20_000, sigmaMass = 3.3;
            var peaks = Enumerable.Range(12, 17).SelectMany(z => Resolved(mass, z, 1e6 * Math.Exp(-0.5 * Math.Pow((z - 18) / 4.0, 2)), sigmaMass));
            var (mz, y) = Spectrum(peaks.Where(p => p.Intensity > 1e3));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 0.5), Is.EqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void ALargeResolvedSeriesAtHighChargeGivesNoFractionalMasses()
        {
            // 40 kDa at z 25–60 with resolved isotopes (as at 140k). Above z ≈ 35 the isotope spacing is under three isotope
            // tolerances, so the true charge is never tried as a cluster; v4/v5 then formed clusters at z/2 (every other
            // isotope) and nearby charges, each giving a different wrong mass (T-sim 140k, 30–70 kDa: 2–5% precision).
            // CSD engine v6: a cluster whose half-spacing positions also hold peaks belongs to a higher charge, so it is not
            // made; those peaks stay charge-unknown.
            const double mass = 40_000, sigmaMass = 4.64;
            var peaks = Enumerable.Range(25, 36).SelectMany(z => Resolved(mass, z, 1e6 * Math.Exp(-0.5 * Math.Pow((z - 40) / 8.0, 2)), sigmaMass));
            var (mz, y) = Spectrum(peaks.Where(p => p.Intensity > 1e3));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 2.0), Is.EqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
            Assert.That(found, Has.Count.EqualTo(1), string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void ARunOfContaminatedChargeStatesDoesNotBendTheFit()
        {
            // T-sim R17500_R3b_single_high scan 9 after the strongest species was subtracted: a 61,972 Da series (peak ~z50)
            // with a run of three contaminated charge states (z26–28, ~25× the curve) besides isolated ones. The run escapes
            // the neighbour cap and drags the first fit so far that no point sits twice above it, so v10's trimming never
            // starts: the fit predicted 7.3e4 at z21 against 1.1e3 observed, M scored 3.6e3, and M/2 (no concave fit, so the
            // fallback score) won with 5.7e5. CSD engine v13: before fitting, charge states more than twice the median of
            // their neighbourhood (z ± 3) are set aside.
            var contamination = new Dictionary<int, double> { [23] = 3e5, [26] = 1.7e5, [27] = 9.6e4, [28] = 1.1e5, [40] = 1.9e5,
                [67] = 1.55e5, [69] = 4.2e5, [78] = 5.4e5, [99] = 3e5, [108] = 1e5 };
            var series = Series(61_972, 50, 14, 2.5e4, 21, 116)
                .Select((p, q) => (p.Mz, p.Intensity + contamination.GetValueOrDefault(21 + q)));
            var (mz, y) = Spectrum(series);
            var search = new ChargeLadderSearch(Options() with { MaxCharge = 150 });

            var found = search.Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} s={h.Score:G3}"));

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 61_972) < 2), Is.EqualTo(1), search.Explain(61_972, mz, y).Split('\n')[0] + " | " + list);
            Assert.That(found, Has.Count.EqualTo(1), list);
        }

        [Test]
        public void ContaminationAtTheEdgeOfASeriesStillGivesAPeakedFit()
        {
            // T-sim R140000_R3b_single_high scan 3: the half (28,913.8 Da) of a weak 57,831 Da series. Its charge states
            // z12–z57 are M's even ones (a smooth curve peaking near z31 at ~6e3), but two background peaks with no
            // contributing species (2891.56, 2.0e6; 2629.21, 4.8e6) sit in its lowest windows, z10 and z11. v13's prefilter
            // compared each charge state with the median of z ± 3, which at the edge holds four points, two of them these;
            // neither was set aside, no concave fit was found, and M/2 took the unpenalised fallback score (4.2e6) over M's
            // 1.8e5. CSD engine v14: the neighbourhood is the seven nearest matched charge states, shifted inward at an edge.
            var own = Enumerable.Range(12, 46).ToDictionary(z => z, z => 6e3 * Math.Exp(-0.5 * Math.Pow((z - 31) / 7.3, 2)));
            own[10] = 2.04e6;
            own[11] = 2.04e6;

            var fit = ChargeLadderSearch.SmoothCoefficients(own);

            Assert.That(fit, Is.Not.Null, "a peaked fit exists once the edge contamination is set aside");
            double atApex = Math.Exp(fit!.Value.A + fit.Value.B * 31 + fit.Value.C * 31 * 31);
            Assert.That(atApex, Is.EqualTo(6e3).Within(0.1 * 6e3));
        }

        [Test]
        public void ASpeciesAboveTheReportedRangeIsNotReportedAsItsFractions()
        {
            // T-sim R140000_R3b_trap_*: a 111,397 Da dimer (2M) lies above MaxMass (80,000). Every third, fifth or seventh of
            // its charge states is a complete series at 2M/3, 2M/5, 2M/7, so v13 reported 37,13x Da in nearly every scan.
            // CSD engine v15: species are searched up to SearchMassFactor × MaxMass, accepted and subtracted like any other
            // (so they claim their peaks), and only those within [MinMass, MaxMass] are reported.
            const double dimer = 111_397.2;
            var peaks = Series(dimer, 99, 26.5, 1e7, 40, 150).Concat(Series(55_707.3, 58.4, 15.6, 1e7, 25, 100));
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options() with { MaxCharge = 150 });

            var found = search.Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} s={h.Score:G3}"));

            // The dimer's even charge states land on M's peaks (2M is 17 Da short of 2·M here, as in T-sim), so M's mass is
            // pulled a few daltons; that is overlap, not this test's subject.
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 55_707.3) < 10), Is.EqualTo(1), "M: " + list);
            Assert.That(found.All(h => h.AverageMass <= 80_000), Is.True, "nothing above MaxMass is reported: " + list);
            foreach (int n in new[] { 3, 5, 7 })
                Assert.That(found.Where(h => Math.Abs(h.AverageMass - dimer / n) < 20), Is.Empty, $"2M/{n}: " + list);
        }

        [Test]
        public void ASpeciesHiddenBesideAStrongerOneIsFoundOnceItIsSubtracted()
        {
            // T-sim R140000_R3b_family_high scan 13: 65,461 Da sits 430 ppm (about 1.4 vote bins) above a stronger 65,433 Da,
            // so it is never a local maximum of the vote and has no candidate. After 65,433 is subtracted, its own charge
            // states (z85–121) remain; the full series would score 4.1e8, but only its half (32,730 Da, the even charges) has a
            // candidate, and wins with 1.8e8. CSD engine v16: after each acceptance the residual is voted again and its local
            // maxima join the candidates.
            var peaks = Series(65_433.3, 55, 15, 1e8, 22, 90).Concat(Series(65_461.2, 100, 12, 3.5e7, 70, 130));
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options() with { MaxCharge = 150 });

            var found = search.Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} s={h.Score:G3}"));

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 65_433.3) < 5), Is.EqualTo(1), list);
            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 65_461.2) < 5), Is.EqualTo(1), list);
            Assert.That(found.Where(h => h.AverageMass < 40_000), Is.Empty, "no fractions: " + list);
        }

        [Test]
        public void ChargeStatesClaimedByAnotherSpeciesDoNotCutASeriesInTwo()
        {
            // T-sim R140000_R3b_mix_high scan 19: 57,619.5 Da is almost exactly 68/67 of 56,780.8 Da, so their ladders
            // coincide around z67/68. Once the stronger 57,619.5 is accepted it claims those peaks; 56,780.8's windows there
            // hold only claimed peaks, counted as missing, and the run broke: it was accepted as z19–66 only, and its
            // unexplained z67–113 later read as its half (28,392 Da, z29–56) in scans 12–30. CSD engine v18: a window
            // holding a claimed peak and no unclaimed match (abstaining, v12) does not count as missing for contiguity.
            // Isotope peaks (unresolved at these charges, so charge-unknown) let the stronger species' comb subtraction walk
            // into the other's overlapping envelope where the ladders coincide, as in the real scan.
            IEnumerable<(double, double)> Species(double mass, double muZ, double sigmaZ, double height, int zLo, int zHi) =>
                Enumerable.Range(zLo, zHi - zLo + 1).SelectMany(z =>
                    Resolved(mass, z, height * Math.Exp(-0.5 * Math.Pow((z - muZ) / sigmaZ, 2)), 0.0232 * Math.Sqrt(mass)));
            var peaks = Species(57_619.5, 43.7, 12, 5e7, 20, 115).Concat(Species(56_780.8, 56.5, 15, 1e7, 19, 113))
                .GroupBy(p => Math.Round(p.Item1, 4)).Select(g => (g.Key, g.Sum(p => p.Item2)));
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options() with { MaxCharge = 150 });

            var found = search.Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} s={h.Score:G3}"));

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - 57_619.5) < 5), Is.EqualTo(1), list);
            var m = found.SingleOrDefault(h => Math.Abs(h.AverageMass - 56_780.8) < 5);
            Assert.That(m, Is.Not.Null, list);
            Assert.That(m!.MaxCharge, Is.GreaterThanOrEqualTo(100), "the whole series, past the shared charge states: " + list);
            Assert.That(found.Where(h => h.AverageMass < 40_000), Is.Empty, "no fractions: " + list);
        }

        [TestCase(56_781, 67, 5)]
        [TestCase(37_137, 40, 3)]
        [TestCase(8_750, 8, 3)]
        public void AbstainingChargesAreBridgedOnlyAcrossALadderCoincidence(double mass, int z, int maxBridge)
        {
            // Two ladders M1 and M2 ≈ M1·(z0+1)/z0 stay within one envelope half-width H (3σ of the averagine spread) of each
            // other for |z − z0| ≤ H·z0²/M1, so a coincidence claims at most 1 + 2⌈H·z²/M⌉ consecutive charges. v18 bridged any
            // abstaining stretch, and on T-sim R140000_R3b_trap_pierce scan 12 the dimer's third (37,137 Da) joined leftovers at
            // z13–33 to its z51–67 across 17 charges the dimer had claimed (lnP0 −10.9 → −19.9, reported). CSD engine v19.
            Assert.That(ChargeLadderSearch.MaxBridgedCharges(mass, z), Is.EqualTo(maxBridge));
        }

        [TestCase(8_750, 5, true)]
        [TestCase(8_750, -6, true)]
        [TestCase(8_750, 16, false)]
        [TestCase(65_433, 15, true)]
        [TestCase(65_433, 28, false)]
        public void AReVoteCandidateInsideAnAcceptedSpeciesEnvelopeIsItsLeftover(double accepted, double offset, bool leftover)
        {
            // T-sim R70000_R2_family_*: v16's residual re-vote turned what each subtraction left inside an accepted species'
            // own isotope envelope into new candidates, reported 2–8 Da from it (family_high splits 7 → 52; members are
            // 16–80 Da apart). CSD engine v17: a re-vote candidate within ± 3σ of the averagine mass spread of an accepted
            // species (the width Subtract walks) is its leftover. The v16 case, 65,461 beside 65,433 (28 Da), is not.
            Assert.That(ChargeLadderSearch.WithinOwnEnvelope(accepted + offset, accepted), Is.EqualTo(leftover));
        }

        [Test]
        public void PartlyResolvedIsotopesWithCompressedSpacingGiveNoOffByOneMasses()
        {
            // Partly resolved isotope peaks are pulled toward one another, so their spacing reads short and the fitted charge
            // high. v9 walked such charges at a third of the spacing and trusted the result: T-sim at 70k (30–50 kDa) and 140k
            // (50–70 kDa) gained ~1,000 masses at M·(z+1)/z each, e.g. 39,672.6 beside 38,944 (R70000_R3a_single_high scan 6).
            // CSD engine v11: a cluster walked at the tightened tolerance is merged into one feature, but its charge is left
            // unknown for the charge ladder to decide; only clusters resolved at the configured tolerance fix their charge.
            const double mass = 38_944, sigmaMass = 4.6;
            var peaks = Enumerable.Range(30, 36).SelectMany(z =>
            {
                double centre = (mass + z * Proton) / z, height = 1e6 * Math.Exp(-0.5 * Math.Pow((z - 45) / 10.0, 2));
                return Enumerable.Range(-12, 25).Select(k => (centre + k * 1.00335 / z * 0.98,
                    height * Math.Exp(-0.5 * Math.Pow(k * 1.00335 / sigmaMass, 2))));
            }).Where(p => p.Item2 > 1e3);
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} n{h.Matches.Count}"));

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 2.0), Is.EqualTo(1), list);
            Assert.That(found, Has.Count.EqualTo(1), list);
        }

        [Test]
        public void AFewResolvedChargeStatesAtHighChargeAreFound()
        {
            // 40 kDa at z 44–48 only, isotopes resolved (as at 140k) with 1 ppm centroid jitter. The isotope spacing
            // (≈ 0.022 Th at m/z 890) is under three 10 ppm tolerances, so v4–v8 never tried these charges as clusters and
            // the isotopes were matched one by one. CSD engine v9: at a charge whose spacing is too fine for the configured
            // tolerance, the walk uses a third of the spacing instead of skipping the charge (v11: such a cluster's charge is
            // left to the ladder, so five charge states are needed, as for unresolved data; v9 asked for three).
            const double mass = 40_000, sigmaMass = 4.64;
            var rng = new Random(9);
            var peaks = new[] { 44, 45, 46, 47, 48 }.SelectMany(z => Resolved(mass, z, 1e6, sigmaMass))
                .Select(p => (p.Mz * (1 + 1e-6 * (2 * rng.NextDouble() - 1)), p.Intensity));
            var (mz, y) = Spectrum(peaks);

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 1.0), Is.EqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
            Assert.That(found, Has.Count.EqualTo(1), string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void ASeriesWithContaminatedChargeStatesKeepsItsShapeAndOutranksItsHarmonic()
        {
            // T-sim R17500_R3b_single_high scan 8, after the strongest species was subtracted: a 64,441.5 Da series (smooth,
            // peak ~z55) with charge states contaminated by another species' leftovers, two of them in adjacent pairs
            // (z30–31, z39–40) that the neighbour cap cannot clip. The intensity-weighted fit followed the contaminants, came
            // out broad (predicting 1.3e5 at z22 against 1.9e3 observed), the score went negative, and M/3 (21,481 Da) was
            // reported first. CSD engine v10: the fit is refitted without charge states more than twice above it.
            var contamination = new Dictionary<int, double> { [27] = 9e4, [30] = 4.5e5, [31] = 2.2e5, [36] = 2e5, [39] = 2.2e5, [40] = 1.2e5,
                [43] = 1.6e5, [54] = 2.1e5, [58] = 2.9e5, [81] = 4.3e5, [103] = 1.3e5, [105] = 3.8e5, [120] = 2.4e5 };
            var series = Series(64_441.5, 55, 14, 5.3e4, 22, 129)
                .Select((p, q) => (p.Mz, p.Intensity + contamination.GetValueOrDefault(22 + q)));
            var (mz, y) = Spectrum(series);
            var options = Options() with { MaxCharge = 150 };
            var search = new ChargeLadderSearch(options);

            var found = search.Find(mz, y);

            Assert.That(found.Select(h => h.AverageMass), Has.One.EqualTo(64_441.5).Within(2.0),
                search.Explain(64_441.5, mz, y).Split('\n')[0] + " | " + string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge}")));
            Assert.That(found, Has.Count.EqualTo(1), string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge} n{h.Matches.Count}")));
        }

        [Test]
        public void ASeriesFarAboveWeakNeighboursIsNotChance()
        {
            // As IGF-I (9.1 kDa) in a Pierce standard run (MSV000084001 FD2, scan 546): each charge state stands 10–60 times
            // above about twenty weak peaks within ± 10 Th (adducts, noise). v2–v6 counted every neighbour as crowding, so
            // nine matched charge states looked like chance (ln P ≈ −6) and the species was lost. CSD engine v7: the null asks
            // how often a window holds a peak as intense as the matched ones.
            const double mass = 9_110;
            var rng = new Random(7);
            var series = Series(mass, 8, 2.2, 1.8e6, 4, 12);
            var weak = series.SelectMany(p => Enumerable.Range(0, 20).Select(_ =>
            {
                double offset = (1 + 9 * rng.NextDouble()) * (rng.Next(2) == 0 ? -1 : 1);
                return (p.Mz + offset, 3e4 + 1.3e5 * rng.NextDouble());
            }));
            var (mz, y) = Spectrum(series.Concat(weak));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found.Count(h => Math.Abs(h.AverageMass - mass) < 1.0), Is.EqualTo(1),
                string.Join(", ", found.Select(h => $"{h.AverageMass:F2} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void AWideGaussianChargeSeriesIsFittedAsPeaked()
        {
            // A large protein's series spans ~100 charges. Its ln intensity is exactly quadratic in z, so the smooth fit must
            // come out concave. Solving the normal equations of (1, z, z²) with z uncentred (z⁴ ~ 10⁸) lost the curvature's
            // sign (T-sim R17500_R3b_single_high scan 5: 57,840 Da, z 20–115, "not concave"), and the fallback score let
            // the species' half outrank it. CSD engine v8: the fit is solved in centred, scaled z.
            var (mz, y) = Spectrum(Series(57_840, 58, 18, 4.6e5, 20, 115));
            var options = Options() with { MaxCharge = 150 };

            string explained = new ChargeLadderSearch(options).Explain(57_840, mz, y);

            Assert.That(explained, Does.Contain("fit=concave"), explained.Split('\n')[0]);
        }

        [Test]
        public void AWeakLargeSpeciesBesideAStrongOneIsNotReplacedByItsHalf()
        {
            // T-sim R17500_R3b_single_high scan 5: 64,438.5 Da strong, 57,840 Da weak (its elution starting); v6 reported the
            // strong species and 28,920 Da (the weak one's half), never the weak species itself.
            var peaks = Series(64_438.5, 51.4, 15, 1.3e7, 22, 129).Concat(Series(57_840, 58, 18, 4.6e5, 20, 115))
                .GroupBy(p => Math.Round(p.Mz, 6)).Select(g => (g.Key, g.Sum(p => p.Intensity)));
            var (mz, y) = Spectrum(peaks);
            var options = Options() with { MaxCharge = 150 };

            var found = new ChargeLadderSearch(options).Find(mz, y);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge}"));

            Assert.That(found.Any(h => Math.Abs(h.AverageMass - 57_840) < 2), Is.True, list);
            Assert.That(found.Any(h => Math.Abs(h.AverageMass - 28_920) < 2), Is.False, list);
        }

        [Test]
        public void DenseRandomPeaksDoNotFormChargeCertainClusters()
        {
            // At high resolving power spectra are dense. Three random peaks a spacing 1.00335/z apart within 10 ppm are then
            // common, and v4 took them as charge-certain clusters that paired up into series (T-sim 140k, 30–70 kDa:
            // precision 1–5%). CSD engine v5: a cluster must hold at least half the isotopes the averagine envelope of its
            // implied mass shows above 20% of its maximum.
            var rng = new Random(5);
            var (mz, y) = Spectrum(Enumerable.Range(0, 3000).Select(_ => (500 + 2500 * rng.NextDouble(), 1e4 * (0.5 + rng.NextDouble()))));

            var found = new ChargeLadderSearch(Options()).Find(mz, y);

            Assert.That(found, Is.Empty, string.Join(", ", found.Take(10).Select(h => $"{h.AverageMass:F1} z{h.MinCharge}-{h.MaxCharge}")));
        }

        [Test]
        public void UniformNoiseGivesNoSpecies()
        {
            var rng = new Random(7);
            var (mz, y) = Spectrum(Enumerable.Range(0, 300).Select(_ => (500 + 2500 * rng.NextDouble(), 1e4 * (0.5 + rng.NextDouble()))));

            Assert.That(new ChargeLadderSearch(Options()).Find(mz, y), Is.Empty);
        }

        // Decoys (CSD A5). A decoy series sits on a lattice no ion can occupy: label z at charge z + ½, so m/z = M/(z + ½) + p.
        // Targets and decoys compete in one successive selection; a decoy wins peaks only where a target explains them no
        // better, so decoys stand for the false targets of chance and of harmonics.

        [Test]
        public void TheHalfChargeDecoyReadsTheOddChargesAsTheTargetHarmonicReadsTheEven()
        {
            // Target M/2 at label z sits at M/(2z): M's even charges, a complete ladder. Decoy M/2 at label k sits at
            // (M/2)/(k + ½) = M/(2k + 1): M's odd charges, a complete ladder too. The decoy mirrors the commonest false target.
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28));
            double MzOf(int z) => (20_000 + z * Proton) / z;

            var hypotheses = new ChargeLadderSearch(Options()).Hypotheses(mz, y, withDecoys: true);

            var harmonic = hypotheses.Single(h => !h.IsDecoy && Math.Abs(h.AverageMass - 10_000) < 1);
            var decoy = hypotheses.Single(h => h.IsDecoy && Math.Abs(h.AverageMass - 10_000) < 1);
            Assert.That(harmonic.Matches.Select(m => mz[m.PeakIndex]).OrderBy(v => v),
                Is.EqualTo(Enumerable.Range(5, 10).Select(z => MzOf(2 * z)).OrderBy(v => v)).Within(1e-6), "the even charges 10–28");
            Assert.That(decoy.Matches.Select(m => mz[m.PeakIndex]).OrderBy(v => v),
                Is.EqualTo(Enumerable.Range(5, 9).Select(k => MzOf(2 * k + 1)).OrderBy(v => v)).Within(1e-6), "the odd charges 11–27");
            Assert.That(decoy.Matches.Select(m => m.Charge), Is.EquivalentTo(Enumerable.Range(5, 9)), "labels, not charges");
        }

        [Test]
        public void ALoneSeriesBeatsItsDecoysAndLeavesThemNothing()
        {
            var (mz, y) = Spectrum(Series(20_000, 18, 4, 1e6, 10, 28));

            var found = new ChargeLadderSearch(Options()).Find(mz, y, withDecoys: true);

            Assert.That(found, Has.Count.EqualTo(1), string.Join(", ", found.Select(h => $"{h.AverageMass:F1}{(h.IsDecoy ? " decoy" : "")}")));
            Assert.That(found[0].IsDecoy, Is.False);
            Assert.That(found[0].AverageMass, Is.EqualTo(20_000).Within(0.5));
        }

        [Test]
        public void WithoutDecoysTheSearchIsUnchanged()
        {
            var rng = new Random(4);
            var peaks = Series(20_000, 18, 4, 1e6, 10, 28).Concat(Series(33_000, 30, 6, 4e5, 18, 44))
                .Concat(Enumerable.Range(0, 300).Select(_ => (500 + 2500 * rng.NextDouble(), 3e4 * rng.NextDouble())));
            var (mz, y) = Spectrum(peaks);
            var search = new ChargeLadderSearch(Options());

            var plain = search.Find(mz, y).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score, h.IsDecoy)).ToList();
            var off = search.Find(mz, y, withDecoys: false).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score, h.IsDecoy)).ToList();

            Assert.That(off, Is.EqualTo(plain));
            Assert.That(plain.Any(h => h.IsDecoy), Is.False);
        }

        [TestCase(1)]
        [TestCase(2)]
        public void TheRefinementCacheChangesNothingWithDecoys(int seed)
        {
            var rng = new Random(seed);
            var peaks = new List<(double Mz, double Intensity)>();
            for (int s = 0; s < 6; s++)
            {
                double mass = 5_000 + 45_000 * rng.NextDouble();
                double muZ = 0.0009 * mass;
                peaks.AddRange(Series(mass, muZ, 0.22 * muZ, 1e5 + 1e6 * rng.NextDouble(), Math.Max(1, (int)(muZ * 0.5)), (int)(muZ * 1.6)));
            }
            peaks.AddRange(Enumerable.Range(0, 200).Select(_ => (500 + 2500 * rng.NextDouble(), 2e4 * rng.NextDouble())));
            var (mz, y) = Spectrum(peaks.Where(p => p.Mz >= 500 && p.Mz <= 3000));

            var search = new ChargeLadderSearch(Options() with { MaxNullProbability = 1e-2 });
            var cached = search.Find(mz, y, withDecoys: true).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score, h.IsDecoy)).ToList();
            var reference = search.FindWithoutCache(mz, y, withDecoys: true).Select(h => (h.AverageMass, h.MinCharge, h.MaxCharge, h.Score, h.IsDecoy)).ToList();

            Assert.That(cached, Is.EqualTo(reference));
        }

        [Test]
        public void ADecoyDoesNotTakeTheOddChargesOfARealDimer()
        {
            // M beside its exact dimer 2M (T-sim trap scenarios). M claims its charge states, which are 2M's even charges,
            // so they abstain for 2M; 2M is left its odd charges. The decoy at M reads exactly those, 2M/(2k+1) = M/(k+1/2),
            // and before this rule won about half the time, hiding the real 2M and posing as a strong decoy no false target
            // mirrors. A decoy whose target at twice its mass explains its peaks at least half as well yields to that target.
            // T-sim's proportions (R17500_R3a_trap_high, where the decoy at M, score 1.14e7, displaced the real 2M, 1.07e7):
            // mu_z = 0.000929 M, sigma_z = 0.268 mu_z; 2M has half M's abundance spread over twice the charges, so its peaks
            // are a quarter of M's height. (A first version used 2M at half M's height and did not reproduce the failure.)
            const double m = 31_220.705;
            double muM = 0.000929 * m, mu2M = 2 * muM;
            var peaks = Series(m, muM, 0.268 * muM, 1e6, 6, 52).Concat(Series(2 * m, mu2M, 0.268 * mu2M, 2.5e5, 12, 104))
                .Where(p => p.Item1 >= 500 && p.Item1 <= 3000)
                .GroupBy(p => Math.Round(p.Item1, 6)).Select(g => (g.Key, g.Sum(p => p.Item2)));
            var (mz, y) = Spectrum(peaks);
            var options = Options() with { MaxCharge = 150 };

            var found = new ChargeLadderSearch(options).Find(mz, y, withDecoys: true);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1}{(h.IsDecoy ? " decoy" : "")}"));

            Assert.That(found.Any(h => !h.IsDecoy && Math.Abs(h.AverageMass - m) < 2), Is.True, list);
            Assert.That(found.Any(h => !h.IsDecoy && Math.Abs(h.AverageMass - 2 * m) < 4), Is.True, list);
            Assert.That(found.Any(h => h.IsDecoy && Math.Abs(h.AverageMass - m) < 20), Is.False, list);
        }

        [Test]
        public void TheSimulatedResolvedTrapScanGivesTheDimerNotADecoyOnItsOddCharges()
        {
            // T-sim v1.2 R140000_R2_trap_high, scan 17: a 22,308.5 Da monomer, its dimer (half the signal) and an isotope-offset
            // pair at 15.4 kDa. From v26 the decoy at the monomer's mass (the dimer's odd charge states) stood with a score
            // above most true targets' (7.1e8 on v29), while the dimer scored under half of it; v25 had the dimer, at 0.68 of
            // the decoy. Such decoys made 140k z 21-30 fail conservative (CSD results/a5_fdr, v26-v29).
            var (mz, y) = TSimScan("TSim_R140000_R2_trap_high_scan17.tsv");
            var v0 = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6);

            var found = new ChargeLadderSearch(v0).Find(mz, y, withDecoys: true);
            string list = string.Join(", ", found.Select(h => $"{h.AverageMass:F1}{(h.IsDecoy ? " decoy" : "")}"));

            Assert.That(found.Any(h => !h.IsDecoy && Math.Abs(h.AverageMass - 22_308.53) < 2), Is.True, "monomer lost: " + list);
            Assert.That(found.Any(h => !h.IsDecoy && Math.Abs(h.AverageMass - 44_617.19) < 4), Is.True, "dimer lost: " + list);
            Assert.That(found.Any(h => h.IsDecoy && Math.Abs(h.AverageMass - 22_308.53) < 20), Is.False, "decoy on the dimer: " + list);
        }

        [Test]
        public void TheDimerRuleLeavesChanceDecoysAlone()
        {
            // In random peaks the target at twice a chance decoy's mass has no claimed even charges, so the rule should
            // almost never fire: the same spectra, with and without it, give the same chance decoys to within 1%.
            // (A first version of the rule, without the abstaining condition, moved the counts by about 9%.)
            (int Targets, int Decoys) Count(bool rule)
            {
                var search = new ChargeLadderSearch(Options() with { MaxNullProbability = 1e-2, YieldDecoysToDimers = rule });
                int targets = 0, decoys = 0;
                for (int seed = 0; seed < 60; seed++)
                {
                    var rng = new Random(1000 + seed);
                    var (mz, y) = Spectrum(Enumerable.Range(0, 600).Select(_ => (500 + 2500 * rng.NextDouble(), 1e4 * Math.Exp(rng.NextDouble() * 2))));
                    foreach (var h in search.Find(mz, y, withDecoys: true))
                        if (h.IsDecoy) decoys++; else targets++;
                }
                return (targets, decoys);
            }

            var without = Count(false);
            var with = Count(true);
            TestContext.WriteLine($"without the rule {without}, with it {with}");

            Assert.That(Math.Abs(with.Decoys - without.Decoys), Is.LessThanOrEqualTo(0.01 * without.Decoys), $"{without} -> {with}");
            Assert.That(Math.Abs(with.Targets - without.Targets), Is.LessThanOrEqualTo(0.01 * without.Targets), $"{without} -> {with}");
        }

        [Test]
        public void ChanceSeriesInRandomPeaksAreAsOftenDecoysAsTargets()
        {
            // With no species present every accepted series is chance, so a fair decoy lattice wins as often as the target
            // one. The null is loosened so chance series pass in useful numbers.
            var search = new ChargeLadderSearch(Options() with { MaxNullProbability = 1e-2 });
            int targets = 0, decoys = 0;
            for (int seed = 0; seed < 60; seed++)
            {
                var rng = new Random(1000 + seed);
                var (mz, y) = Spectrum(Enumerable.Range(0, 600).Select(_ => (500 + 2500 * rng.NextDouble(), 1e4 * Math.Exp(rng.NextDouble() * 2))));
                foreach (var h in search.Find(mz, y, withDecoys: true))
                    if (h.IsDecoy) decoys++; else targets++;
            }

            TestContext.WriteLine($"chance series: targets {targets}, decoys {decoys}");
            Assert.That(Math.Min(targets, decoys), Is.GreaterThanOrEqualTo(30), $"targets {targets}, decoys {decoys}");
            Assert.That((double)decoys / targets, Is.InRange(0.67, 1.5), $"targets {targets}, decoys {decoys}");
        }

        [Test]
        public void TheNullProbabilityCountsEachWindowsNeighboursAsSortingThemDid()
        {
            // CSD engine v54 (speed only): each window's neighbours are counted against the thresholds, not copied and sorted
            // (two-fifths of a dense yeast scan's time went to the sorting). The probability must be the same to the last
            // bit: zero intensities, ties between neighbours and thresholds, repeated thresholds, abstaining windows, decoys.
            var rng = new Random(54);
            var options = Options();
            var search = new ChargeLadderSearch(options);
            for (int trial = 0; trial < 300; trial++)
            {
                int count = rng.Next(20, 4000);
                var mz = Enumerable.Range(0, count).Select(_ => 400 + 1600 * rng.NextDouble()).OrderBy(x => x).ToArray();
                double[] levels = Enumerable.Range(0, 40).Select(_ => Math.Exp(8 + 6 * rng.NextDouble())).ToArray();
                var y = mz.Select(_ => rng.Next(8) == 0 ? 0 : rng.Next(3) == 0 ? levels[rng.Next(levels.Length)] : Math.Exp(8 + 6 * rng.NextDouble())).ToArray();
                double mass = 3_000 + 70_000 * rng.NextDouble();
                int zLo = rng.Next(1, 40), zHi = zLo + rng.Next(0, 60);
                var abstaining = Enumerable.Range(zLo, zHi - zLo + 1).Where(_ => rng.Next(5) == 0).ToHashSet();
                int open = zHi - zLo + 1 - abstaining.Count;
                if (open == 0) continue;
                var matched = Enumerable.Range(0, rng.Next(1, open + 1))
                    .Select(_ => rng.Next(6) == 0 ? 0 : rng.Next(2) == 0 ? levels[rng.Next(levels.Length)] : y[rng.Next(y.Length)]).ToList();
                double offset = rng.Next(3) == 0 ? ChargeLadderSearch.DecoyChargeOffset : 0;

                double actual = search.LogNullProbability(mass, zLo, zHi, abstaining, matched, mz, y, offset);
                double expected = SortedNeighboursLogNullProbability(options, mass, zLo, zHi, abstaining, matched, mz, y, offset);

                Assert.That(BitConverter.DoubleToInt64Bits(actual), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)),
                    $"trial {trial}: {actual:R} against {expected:R}");
            }
        }

        [Test]
        public void TheVoteFindsTheCandidatesItFoundWithASetOfChargesPerBin()
        {
            // CSD engine v54 (speed only): the vote records the charges voting in each mass bin as bits, not as a hash set
            // per bin (about 1.4 million insertions, and most of a dense scan's allocation, every round). The candidates
            // must be the same to the last bit, on spectra whose resolved clusters carry charges and forms, and on decoys.
            var rng = new Random(541);
            var options = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4);
            var search = new ChargeLadderSearch(options);
            for (int trial = 0; trial < 40; trial++)
            {
                var peaks = new List<(double Mz, double Intensity)>();
                for (int s = 0; s < rng.Next(1, 8); s++)
                {
                    double mass = 3_000 + 60_000 * rng.NextDouble(), muZ = 0.0009 * mass, height = 1e5 + 1e6 * rng.NextDouble();
                    for (int z = Math.Max(1, (int)(muZ * 0.5)); z <= (int)(muZ * 1.6); z++)
                    {
                        double y = height * Math.Exp(-0.5 * Math.Pow((z - muZ) / (0.22 * muZ), 2));
                        // resolved isotopes at low charge (clusters with a charge), one centroid at high charge
                        if (z <= 12)
                            for (int k = -3; k <= 3; k++) peaks.Add(((mass + k * 1.00335483507 + z * Proton) / z, y * Math.Exp(-0.5 * k * k / 2.0)));
                        else peaks.Add(((mass + z * Proton) / z, y));
                    }
                }
                peaks.AddRange(Enumerable.Range(0, rng.Next(0, 3000)).Select(_ => (400 + 2600 * rng.NextDouble(), 3e4 * rng.NextDouble())));
                var (rawMz, rawY) = Spectrum(peaks);
                var (mz, y2, fz) = search.Features(rawMz, rawY);
                if (trial % 4 == 3) fz = fz.Select(_ => rng.Next(10) == 0 ? rng.Next(1, 151) : 0).ToArray();
                foreach (bool decoy in new[] { false, true })
                {
                    var actual = search.Candidates(mz, y2, fz, decoy);
                    var expected = HashSetVoteCandidates(search, options, mz, y2, fz, decoy);
                    Assert.That(actual.Select(BitConverter.DoubleToInt64Bits), Is.EqualTo(expected.Select(BitConverter.DoubleToInt64Bits)),
                        $"trial {trial}, decoy {decoy}: {actual.Count} candidates against {expected.Count}");
                }
            }
        }

        /// <summary>The vote as engine v4-v53 ran it, a hash set of charges per bin: the reference v54's bits are held to.</summary>
        private static List<double> HashSetVoteCandidates(ChargeLadderSearch search, ChargeLadderOptions options, double[] mz,
            double[] intensity, int[] featureCharge, bool decoy)
        {
            double offset = decoy ? ChargeLadderSearch.DecoyChargeOffset : 0;
            double delta = options.RelativeTolerance;
            double lnMin = Math.Log(options.MinMass);
            int bins = (int)Math.Ceiling((Math.Log(options.SearchMaxMass) - lnMin) / delta) + 1;
            var vote = new double[bins];
            var massVote = new double[bins];
            var charges = new HashSet<int>[bins];
            var clusterCharges = new HashSet<int>[bins];
            for (int i = 0; i < mz.Length; i++)
            {
                if (!(intensity[i] > 0)) continue;
                int label = ChargeLadderSearch.Label(featureCharge[i]);
                int zFrom = label > 0 ? label : options.MinCharge;
                int zTo = label > 0 ? label : search.MaxChargeFor(options.SearchMaxMass);
                for (int z = zFrom; z <= zTo; z++)
                {
                    double mass = (z + offset) * (mz[i] - Constants.ProtonMass);
                    if (mass > options.SearchMaxMass) break;
                    if (mass < options.MinMass || z > search.MaxChargeFor(mass)) continue;
                    int b = (int)((Math.Log(mass) - lnMin) / delta);
                    vote[b] += intensity[i];
                    massVote[b] += intensity[i] * mass;
                    (charges[b] ??= new HashSet<int>()).Add(z);
                    if (label > 0) (clusterCharges[b] ??= new HashSet<int>()).Add(z);
                }
            }
            var found = new List<double>();
            for (int b = 1; b < bins - 1; b++)
            {
                if (!(vote[b] > 0) || vote[b] < vote[b - 1] || vote[b] <= vote[b + 1]) continue;
                int distinct = Enumerable.Range(b - 1, 3).Where(k => charges[k] != null).SelectMany(k => charges[k]).Distinct().Count();
                int certain = Enumerable.Range(b - 1, 3).Where(k => clusterCharges[k] != null).SelectMany(k => clusterCharges[k]).Distinct().Count();
                if (distinct + certain < options.MinCharges) continue;
                double w = vote[b - 1] + vote[b] + vote[b + 1];
                found.Add((massVote[b - 1] + massVote[b] + massVote[b + 1]) / w);
            }
            return found;
        }

        /// <summary>The null probability as engine v7-v53 computed it, each window's neighbours copied and sorted: the
        /// reference v54's counting is held to.</summary>
        private static double SortedNeighboursLogNullProbability(ChargeLadderOptions options, double mass, int zLo, int zHi,
            IReadOnlySet<int> abstaining, IReadOnlyList<double> matchedIntensities, double[] mz, double[] intensity, double offset)
        {
            static int LowerBound(double[] values, double target)
            {
                int lo = 0, hi = values.Length;
                while (lo < hi) { int mid = (lo + hi) >> 1; if (values[mid] < target) lo = mid + 1; else hi = mid; }
                return lo;
            }
            static double UpperTailLn(double p, int n, int k)
            {
                double max = double.NegativeInfinity;
                var terms = new double[n - k + 1];
                for (int j = k; j <= n; j++) { terms[j - k] = MathNet.Numerics.Distributions.Binomial.PMFLn(p, n, j); max = Math.Max(max, terms[j - k]); }
                double sum = terms.Sum(t => Math.Exp(t - max));
                return max + Math.Log(sum);
            }
            var windows = Enumerable.Range(zLo, zHi - zLo + 1).Where(z => !abstaining.Contains(z)).ToList();
            int n = windows.Count;
            double halfWindow = options.LocalDensityHalfWindow;
            double ownMass = ChargeLadderSearch.OwnEnvelopeHalfWidth(mass);
            var neighbours = new List<double[]>(n);
            var widths = new double[n];
            var spans = new double[n];
            for (int w = 0; w < n; w++)
            {
                double z = windows[w] + offset;
                double target = mass / z + Constants.ProtonMass;
                double own = Math.Min(halfWindow * 0.9, ownMass / z + options.RelativeTolerance * target);
                int from = LowerBound(mz, target - halfWindow), count = 0;
                for (int i = from; i < mz.Length && mz[i] < target + halfWindow; i++)
                    if (Math.Abs(mz[i] - target) >= own && intensity[i] > 0) count++;
                var near = new double[count];
                count = 0;
                for (int i = from; i < mz.Length && mz[i] < target + halfWindow; i++)
                    if (Math.Abs(mz[i] - target) >= own && intensity[i] > 0) near[count++] = intensity[i];
                Array.Sort(near);
                neighbours.Add(near);
                widths[w] = 2 * options.RelativeTolerance * target;
                spans[w] = 2 * (halfWindow - own);
            }
            var thresholds = matchedIntensities.Where(v => v > 0).Distinct().OrderBy(v => v).ToList();
            if (thresholds.Count == 0) return 0;
            double best = 0;
            foreach (double t in thresholds)
            {
                int k = matchedIntensities.Count(v => v >= t);
                double p = 0;
                for (int w = 0; w < n; w++)
                {
                    var near = neighbours[w];
                    int atLeast = near.Length - LowerBound(near, t);
                    p += 1 - Math.Exp(-(atLeast + 1) / spans[w] * widths[w]);
                }
                p = Math.Clamp(p / n, 1e-12, 1 - 1e-12);
                best = Math.Min(best, UpperTailLn(p, n, k));
            }
            return Math.Min(0, best + Math.Log(thresholds.Count));
        }

        [Test]
        public void TheBinomialDecisionIsTheV56SumsToTheLastBit()
        {
            // CSD engine v57 (speed only): v56's chance tests summed a binomial tail position by position, O(n²); at Jurkat R
            // 240,000 a walk's span at charge 150 holds hundreds of positions and the sum ran for every charge above the walk's.
            // v57 sums with one probability (the same arithmetic), and bounds decide where the tail is far from alpha. Every
            // decision must be the v56 sum's, with alpha at the sum's own value and one bit either side.
            var rng = new Random(57);
            for (int trial = 0; trial < 3000; trial++)
            {
                int n = rng.Next(0, 400);
                double p = rng.Next(8) switch { 0 => 0, 1 => 1e-4 * rng.NextDouble(), 2 => 1 - 1e-6 * rng.NextDouble(), _ => rng.NextDouble() };
                int k = rng.Next(4) == 0 ? rng.Next(-1, n + 3) : (int)Math.Round(n * p + rng.Next(-5, 25));
                double v56 = V56AtLeastByChance(Enumerable.Repeat(p, n).ToList(), k);

                Assert.That(BitConverter.DoubleToInt64Bits(ChargeLadderSearch.AtLeastByChance(n, p, k)), Is.EqualTo(BitConverter.DoubleToInt64Bits(v56)),
                    $"n {n} p {p:R} k {k}");
                foreach (double alpha in new[] { 1e-3, 1e-3 / 149, 1e-9, v56, Math.BitIncrement(v56), Math.BitDecrement(v56) })
                {
                    if (!(alpha > 0)) continue;
                    Assert.That(ChargeLadderSearch.AtMostByChance(n, p, k, alpha), Is.EqualTo(v56 <= alpha), $"n {n} p {p:R} k {k} alpha {alpha:R}");
                }
            }
        }

        [TestCase("TSim_R140000_R3a_mix_high_scan26.tsv", 140_000)]
        [TestCase("TSim_R140000_R3a_family_high_scan27.tsv", 140_000)]
        [TestCase("TSim_R140000_R3a_family_pierce_scan9.tsv", 140_000)]
        [TestCase("TSim_R140000_R3a_mix_high_scan26.tsv", 0)]
        [TestCase("dense forest", 240_000)]
        public void TheHigherChargeLatticeTestReadsPeaksAsV56ReadPositions(string file, int resolvingPower)
        {
            // CSD engine v57 (speed only): v56 looked up every lattice position at every charge above the walk's (hundreds of
            // binary searches per charge); v57 places each peak of the span on its nearest position. The answer must be v56's
            // for walks as the engine makes them, at every charge, with and without the resolving power.
            var (mz, y) = file == "dense forest" ? DenseScan(57) : TSimScan(file);
            var options = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6) with { ResolvingPowerAt200 = resolvingPower > 0 ? resolvingPower : null };
            var search = new ChargeLadderSearch(options);
            int compared = 0, lattices = 0;
            var starts = Enumerable.Range(0, mz.Length).OrderByDescending(i => y[i]).Take(300).ToList();
            foreach (int i in starts)
            {
                double configuredTol = options.IsotopeTolerancePpm * 1e-6 * mz[i];
                foreach (int z in new[] { 1, 2, 3, 5, 8, 9, 13, 17, 19, 21, 26, 34, 46, 52 })
                {
                    double d = 1.00335483507 / z * search.CompressionAt(mz[i], z), tol = Math.Min(configuredTol, d / 3);
                    var members = new List<int> { i };
                    foreach (int dir in new[] { 1, -1 })
                        for (int k = 1; ; k++)
                        {
                            double target = mz[i] + dir * k * d;
                            int pick = -1;
                            for (int j = WalkLowerBound(mz, target - tol); j < mz.Length && mz[j] <= target + tol; j++)
                                if (j != i && y[j] > 0 && (pick < 0 || y[j] > y[pick])) pick = j;
                            if (pick < 0) break;
                            members.Add(pick);
                        }
                    if (members.Count < 3) continue;
                    int? v57 = search.IsInAHigherChargeLattice(members, z, i, mz, y, configuredTol);
                    int? v56 = V56IsInAHigherChargeLattice(search, options.MaxCharge, members, z, i, mz, y, configuredTol);
                    Assert.That(v57, Is.EqualTo(v56), $"start {mz[i]:R} z {z} members {members.Count}");
                    compared++;
                    if (v56 != null) lattices++;
                }
            }
            TestContext.WriteLine($"{compared} walks compared, {lattices} on a higher-charge lattice");
            Assert.That(compared, Is.GreaterThan(100));
        }

        [TestCase("TSim_R140000_R3a_mix_high_scan26.tsv", 140_000)]
        [TestCase("TSim_R140000_R3a_family_high_scan27.tsv", 140_000)]
        [TestCase("TSim_R140000_R3a_family_pierce_scan9.tsv", 140_000)]
        [TestCase("dense forest", 240_000)]
        [TestCase("dense forest", 0)]
        public void TheChecksMakeTheSameFeaturesInAnyOrder(string file, int resolvingPower)
        {
            // CSD engine v57 (speed only): when no walk is traced, v43's chance test runs first (it is the cheapest, and in a
            // dense scan it sets aside most walks), before v6, the finer lattice and v56's higher-charge lattice. Each check
            // only reads, so the order changes nothing made; traced walks keep the written order, for their reasons.
            var (mz, y) = file == "dense forest" ? DenseScan(58) : TSimScan(file);
            var options = new ChargeLadderOptions(MinCharge: 1, MaxCharge: 150, MinMass: 2_000, MaxMass: 80_000,
                RelativeTolerance: 300e-6, MinCharges: 4, MaxNullProbability: 1e-6) with { ResolvingPowerAt200 = resolvingPower > 0 ? resolvingPower : null };
            var search = new ChargeLadderSearch(options);

            var fast = search.Features(mz, y);
            var written = search.FeaturesInWrittenOrder(mz, y);

            Assert.That(fast.Charge.Count(c => c != 0), Is.GreaterThan(0), "clusters were made");
            Assert.That(fast.Mz.Select(BitConverter.DoubleToInt64Bits), Is.EqualTo(written.Mz.Select(BitConverter.DoubleToInt64Bits)));
            Assert.That(fast.Intensity.Select(BitConverter.DoubleToInt64Bits), Is.EqualTo(written.Intensity.Select(BitConverter.DoubleToInt64Bits)));
            Assert.That(fast.Charge, Is.EqualTo(written.Charge));
        }

        /// <summary>A dense isotope-resolved scan: species at 5-40 kDa over their charge states, inside a forest of about 30
        /// centroids per Th (Jurkat at R 240,000).</summary>
        private static (double[] Mz, double[] Intensity) DenseScan(int seed)
        {
            var rng = new Random(seed);
            var peaks = new List<(double Mz, double Intensity)>(DenseForest(seed, 2e4));
            for (int s = 0; s < 25; s++)
            {
                double m = 5_000 + 35_000 * rng.NextDouble(), muZ = 0.0011 * m, sigma = 0.25 * Math.Sqrt(m) / 4;
                double height = 2e4 * Math.Exp(4 * rng.NextDouble());
                for (int z = Math.Max(1, (int)(0.6 * muZ)); z <= (int)(1.4 * muZ); z++)
                    peaks.AddRange(Resolved(m, z, height * Math.Exp(-0.5 * Math.Pow((z - muZ) / (0.2 * muZ), 2)), sigma));
            }
            return Spectrum(peaks.Where(p => p.Mz >= 500 && p.Mz <= 1_100));
        }

        private static int WalkLowerBound(double[] values, double target)
        {
            int lo = 0, hi = values.Length;
            while (lo < hi) { int mid = (lo + hi) >> 1; if (values[mid] < target) lo = mid + 1; else hi = mid; }
            return lo;
        }

        /// <summary>CSD engine v56's binomial tail, position by position (the reference v57 is held to).</summary>
        private static double V56AtLeastByChance(IReadOnlyList<double> p, int k)
        {
            if (k <= 0) return 1;
            var dist = new double[p.Count + 1];
            dist[0] = 1;
            for (int i = 0; i < p.Count; i++)
                for (int j = i + 1; j >= 0; j--)
                    dist[j] = dist[j] * (1 - p[i]) + (j > 0 ? dist[j - 1] * p[i] : 0);
            double tail = 0;
            for (int j = k; j <= p.Count; j++) tail += dist[j];
            return Math.Min(1, tail);
        }

        /// <summary>CSD engine v56's higher-charge lattice test, every position looked up (the reference v57 is held to).</summary>
        private static int? V56IsInAHigherChargeLattice(ChargeLadderSearch search, int maxCharge, List<int> members, int z, int start,
            double[] mz, double[] intensity, double configuredTol)
        {
            double lo = members.Min(j => mz[j]), hi = members.Max(j => mz[j]), span = hi - lo;
            double own = 1.00335483507 / z * search.CompressionAt(mz[start], z);
            if (span <= 0) return null;
            double floor = 0.2 * members.Min(j => intensity[j]);
            int first = WalkLowerBound(mz, lo), total = 0;
            for (int i = first; i < mz.Length && mz[i] <= hi; i++) if (intensity[i] >= floor) total++;
            int charges = maxCharge - z;
            if (charges <= 0) return null;
            double alpha = ChargeLadderSearch.MaxChanceClusterProbability / charges;
            for (int c = z + 1; c <= maxCharge; c++)
            {
                double d = 1.00335483507 / c * search.CompressionAt(mz[start], c), tol = Math.Min(configuredTol, d / 3);
                int kLo = (int)Math.Ceiling((lo - mz[start]) / d), kHi = (int)Math.Floor((hi - mz[start]) / d);
                int all = kHi - kLo + 1, positions = 0, filled = 0, onLattice = 0;
                if (all < 3) continue;
                for (int k = kLo; k <= kHi; k++)
                {
                    double target = mz[start] + k * d;
                    int here = 0;
                    for (int i = WalkLowerBound(mz, target - tol); i < mz.Length && mz[i] <= target + tol; i++) if (intensity[i] >= floor) here++;
                    onLattice += here;
                    double offset = (target - mz[start]) / own;
                    if (Math.Abs(offset - Math.Round(offset)) * own <= tol) continue;
                    positions++;
                    if (here > 0) filled++;
                }
                if (positions < 3 || filled < 3) continue;
                double offWidth = span - all * 2 * tol;
                if (offWidth <= 0) continue;
                double rate = Math.Max(0, total - onLattice) / offWidth;
                double p = 1 - Math.Exp(-rate * 2 * tol);
                if (V56AtLeastByChance(Enumerable.Repeat(p, positions).ToList(), filled) <= alpha) return c;
            }
            return null;
        }
    }
}
