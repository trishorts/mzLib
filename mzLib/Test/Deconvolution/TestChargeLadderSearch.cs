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
        public void UniformNoiseGivesNoSpecies()
        {
            var rng = new Random(7);
            var (mz, y) = Spectrum(Enumerable.Range(0, 300).Select(_ => (500 + 2500 * rng.NextDouble(), 1e4 * (0.5 + rng.NextDouble()))));

            Assert.That(new ChargeLadderSearch(Options()).Find(mz, y), Is.Empty);
        }
    }
}
