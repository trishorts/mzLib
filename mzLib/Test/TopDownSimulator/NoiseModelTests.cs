using System;
using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// A seeded noise model for simulated MS1: ion-counting (shot) noise on every signal peak, multiplicative
/// intensity jitter, and random chemical-noise peaks. The same seed must give the same spectra, and the
/// statistics must be the ones asked for.
/// </summary>
[TestFixture]
public class NoiseModelTests
{
    private static ProteoformModel Model(double mass = 15000.0, string id = "A") =>
        new(mass, 1.0e7, new EmgProfile(Mu: 20.0, Sigma: 0.22, Tau: 0.08), new GaussianChargeDistribution(12, 1.5), id);

    private static double[] ScanTimes(int n) => Enumerable.Range(0, n).Select(i => 19.6 + i * 0.05).ToArray();

    private static (MsDataScan[] Scans, System.Collections.Generic.IReadOnlyList<LabeledPeak> Labels) Clean(int scans = 9)
    {
        var models = new[] { Model() };
        var sim = new Simulator().SimulateCentroided(models, 8, 18, 0.01, ScanTimes(scans));
        var labels = PeakTruth.Label(models, 8, 18, new ConstantPeakWidth(0.01), sim.Grid,
            Enumerable.Range(1, scans).ToArray(), intensityFloor: 0, minShare: 0.001);
        return (sim.Scans, labels);
    }

    [Test]
    public void SameSeedGivesIdenticalSpectra_DifferentSeedDoesNot()
    {
        var (scans, labels) = Clean();
        var noise = new NoiseModel(Seed: 7, IonsPerUnitIntensity: 1e-3, RelativeJitter: 0.05, NoisePeaksPer100Th: 20,
            NoiseIntensityMedian: 1e3, NoiseIntensityLogSigma: 1.0);

        var a = NoiseModel.Apply(scans, labels, noise);
        var b = NoiseModel.Apply(scans, labels, noise);
        var c = NoiseModel.Apply(scans, labels, noise with { Seed = 8 });

        for (int s = 0; s < scans.Length; s++)
        {
            Assert.That(a.Scans[s].MassSpectrum.XArray, Is.EqualTo(b.Scans[s].MassSpectrum.XArray));
            Assert.That(a.Scans[s].MassSpectrum.YArray, Is.EqualTo(b.Scans[s].MassSpectrum.YArray));
        }
        Assert.That(c.Scans.Select(x => x.MassSpectrum.YArray.Sum()), Is.Not.EqualTo(a.Scans.Select(x => x.MassSpectrum.YArray.Sum())));
    }

    [Test]
    public void ShotNoiseHasThePoissonRelativeSpread()
    {
        // Each peak of intensity I becomes n/k with n ~ Poisson(k·I): relative SD = 1/sqrt(k·I).
        var (scans, labels) = Clean(scans: 21);
        const double k = 1e-2;
        var noisy = NoiseModel.Apply(scans, labels, new NoiseModel(Seed: 3, IonsPerUnitIntensity: k));

        var z = new System.Collections.Generic.List<double>();
        for (int s = 0; s < scans.Length; s++)
        {
            var x0 = scans[s].MassSpectrum.XArray; var y0 = scans[s].MassSpectrum.YArray;
            var y1 = noisy.Scans[s].MassSpectrum.XArray.Zip(noisy.Scans[s].MassSpectrum.YArray).ToDictionary(p => p.First, p => p.Second);
            for (int i = 0; i < x0.Length; i++)
            {
                double ions = k * y0[i];
                if (ions < 50) continue;                       // stay in the Gaussian regime of the Poisson
                double after = y1.TryGetValue(x0[i], out var v) ? v : 0;
                z.Add((after - y0[i]) / y0[i] * Math.Sqrt(ions)); // standardised deviation
            }
        }
        Assert.That(z.Count, Is.GreaterThan(200));
        double mean = z.Average();
        double sd = Math.Sqrt(z.Select(v => (v - mean) * (v - mean)).Sum() / (z.Count - 1));
        Assert.That(mean, Is.EqualTo(0).Within(0.2));
        Assert.That(sd, Is.EqualTo(1).Within(0.15));
    }

    [Test]
    public void NoisePeaksArriveAtTheRequestedDensity_AndAreLabelledAsNoise()
    {
        var (scans, labels) = Clean(scans: 15);
        const double density = 40; // peaks per 100 m/z per scan
        var noisy = NoiseModel.Apply(scans, labels, new NoiseModel(Seed: 11, NoisePeaksPer100Th: density,
            NoiseIntensityMedian: 1e3, NoiseIntensityLogSigma: 0.5));

        double width = scans[0].ScanWindowRange.Maximum - scans[0].ScanWindowRange.Minimum;
        double expected = density * width / 100 * scans.Length;
        int noiseLabels = noisy.Labels.Count(l => l.Contributors.Count == 0);
        Assert.That(noiseLabels, Is.EqualTo(expected).Within(4 * Math.Sqrt(expected)));

        int added = noisy.Scans.Sum(x => x.MassSpectrum.Size) - scans.Sum(x => x.MassSpectrum.Size);
        Assert.That(added, Is.EqualTo(noiseLabels));
    }

    [Test]
    public void AModelWithEverythingOffChangesNothing()
    {
        var (scans, labels) = Clean();
        var same = NoiseModel.Apply(scans, labels, new NoiseModel(Seed: 1));
        for (int s = 0; s < scans.Length; s++)
            Assert.That(same.Scans[s].MassSpectrum.YArray, Is.EqualTo(scans[s].MassSpectrum.YArray));
        Assert.That(same.Labels.Count, Is.EqualTo(labels.Count));
    }

    [Test]
    public void WriteMzmlWithNoiseLabelsEveryWrittenPeak()
    {
        string dir = Path.Combine(Path.GetTempPath(), "noise_mzml_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        try
        {
            string mzml = Path.Combine(dir, "sim.mzML");
            var export = new Simulator().WriteMzml(new[] { Model() }, 8, 18, new ConstantPeakWidth(0.01), ScanTimes(5), mzml,
                noise: new NoiseModel(Seed: 5, IonsPerUnitIntensity: 1e-3, NoisePeaksPer100Th: 10, NoiseIntensityMedian: 1e5));
            // Noise below the reducer's floor (1e-4 of the base peak) is rightly not written; 1e5 sits above it.
            var labels = PeakTruth.Read(export.PeakTruthPath!);
            var file = Readers.MsDataFileReader.GetDataFile(mzml).LoadAllStaticData();
            int written = file.GetAllScansList().Sum(s => s.MassSpectrum.Size);
            Assert.That(labels.Count, Is.EqualTo(written));
            Assert.That(labels.Any(l => l.Contributors.Count == 0), Is.True, "Noise peaks must be written and labelled.");
        }
        finally { Directory.Delete(dir, recursive: true); }
    }
}
