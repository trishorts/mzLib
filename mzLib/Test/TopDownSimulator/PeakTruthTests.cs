using System;
using System.IO;
using System.Linq;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// Per-peak ground truth for MS1: which proteoform, at which charge and which isotopologue, produced
/// each simulated centroid, and what share of its intensity. Deconvolution benchmarks need this to score
/// charge assignment peak by peak and to keep coincident species (for example a mass and its harmonic)
/// apart, which the summed intensity alone cannot do.
/// </summary>
[TestFixture]
public class PeakTruthTests
{
    private const double Mass = 10000.0;
    private const int MinCharge = 6;
    private const int MaxCharge = 11;
    private const double SigmaMz = 0.012;
    private const double ProtonMass = 1.007276466812;
    private const double Isotope = 1.00335483507;

    private static ProteoformModel Model(double mass, string id, double muZ = 8.3) =>
        new(mass, 1.5e6, new EmgProfile(Mu: 20.0, Sigma: 0.22, Tau: 0.08), new GaussianChargeDistribution(muZ, 1.15), id);

    private static double[] ScanTimes(int count = 5) => Enumerable.Range(0, count).Select(i => 19.8 + i * 0.1).ToArray();

    [Test]
    public void ContributionsSumToEachPeaksIntensity()
    {
        var models = new[] { Model(Mass, "A") };
        var sim = new Simulator().SimulateCentroided(models, MinCharge, MaxCharge, SigmaMz, ScanTimes());
        var peaks = PeakTruth.Label(models, MinCharge, MaxCharge, new ConstantPeakWidth(SigmaMz), sim.Grid,
            Enumerable.Range(1, sim.Grid.ScanTimes.Length).ToArray(), intensityFloor: 0, minShare: 0);

        Assert.That(peaks, Is.Not.Empty);
        foreach (var p in peaks)
        {
            double expected = sim.Grid.Intensities[p.ScanNumber - 1, Array.IndexOf(sim.Grid.MzGrid, p.Mz)];
            Assert.That(p.Intensity, Is.EqualTo(expected).Within(1e-9 * Math.Max(1, expected)));
            Assert.That(p.Contributors.Sum(c => c.Share), Is.EqualTo(1.0).Within(1e-9));
        }
    }

    [Test]
    public void AnIsolatedPeakIsLabelledWithItsChargeAndIsotopologueIndex()
    {
        var models = new[] { Model(Mass, "A") };
        var sim = new Simulator().SimulateCentroided(models, MinCharge, MaxCharge, SigmaMz, ScanTimes());
        var peaks = PeakTruth.Label(models, MinCharge, MaxCharge, new ConstantPeakWidth(SigmaMz), sim.Grid,
            Enumerable.Range(1, sim.Grid.ScanTimes.Length).ToArray(), intensityFloor: 0, minShare: 0.01);

        // The tallest peak in the middle scan: one dominant contributor whose charge and isotope index
        // reproduce the peak's m/z from the true monoisotopic mass.
        var top = peaks.Where(p => p.ScanNumber == 3).OrderByDescending(p => p.Intensity).First();
        var main = top.Contributors.OrderByDescending(c => c.Share).First();
        Assert.That(main.Share, Is.GreaterThan(0.99));
        Assert.That(main.Identifier, Is.EqualTo("A"));
        double predictedMz = (Mass + main.IsotopeIndex * Isotope) / main.Charge + ProtonMass;
        Assert.That(top.Mz, Is.EqualTo(predictedMz).Within(0.01));
    }

    [Test]
    public void AMassAndItsDoubleKeepBothContributorsOnTheirSharedPeaks()
    {
        // 2M at charge 2z lands on the same m/z as M at z; the label must keep both species.
        var models = new[] { Model(Mass, "M", muZ: 8.3), Model(2 * Mass, "2M", muZ: 16.6) };
        var sim = new Simulator().SimulateCentroided(models, MinCharge, 2 * MaxCharge, SigmaMz, ScanTimes());
        var peaks = PeakTruth.Label(models, MinCharge, 2 * MaxCharge, new ConstantPeakWidth(SigmaMz), sim.Grid,
            Enumerable.Range(1, sim.Grid.ScanTimes.Length).ToArray(), intensityFloor: 0, minShare: 0.05);

        var shared = peaks.Where(p => p.Contributors.Select(c => c.Identifier).Distinct().Count() == 2).ToList();
        Assert.That(shared, Is.Not.Empty, "Some peaks must carry both M and 2M.");
        foreach (var p in shared)
        {
            int zM = p.Contributors.First(c => c.Identifier == "M").Charge;
            int z2M = p.Contributors.First(c => c.Identifier == "2M").Charge;
            Assert.That(z2M, Is.EqualTo(2 * zM));
        }
    }

    [Test]
    public void WriteMzmlLabelsEveryWrittenPeak()
    {
        var models = new[] { Model(Mass, "A"), Model(2 * Mass, "2M", muZ: 16.6) };
        string dir = Path.Combine(Path.GetTempPath(), "peaktruth_mzml_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        try
        {
            string mzml = Path.Combine(dir, "sim.mzML");
            var export = new Simulator().WriteMzml(models, MinCharge, 2 * MaxCharge, new ConstantPeakWidth(SigmaMz), ScanTimes(), mzml);

            Assert.That(export.PeakTruthPath, Is.Not.Null);
            var labels = PeakTruth.Read(export.PeakTruthPath!);
            var file = Readers.MsDataFileReader.GetDataFile(mzml).LoadAllStaticData();

            int written = 0;
            foreach (var scan in file.GetAllScansList())
            {
                var byMz = labels.Where(l => l.ScanNumber == scan.OneBasedScanNumber).ToDictionary(l => Math.Round(l.Mz, 4));
                foreach (double mz in scan.MassSpectrum.XArray)
                {
                    written++;
                    Assert.That(byMz.ContainsKey(Math.Round(mz, 4)), Is.True, $"Scan {scan.OneBasedScanNumber} peak {mz} has no label.");
                }
            }
            Assert.That(labels.Count, Is.EqualTo(written));
            Assert.That(export.PeakCount, Is.EqualTo(written));
        }
        finally { Directory.Delete(dir, recursive: true); }
    }

    [Test]
    public void LabelsRoundTripThroughTheirTsv()
    {
        var models = new[] { Model(Mass, "A") };
        var sim = new Simulator().SimulateCentroided(models, MinCharge, MaxCharge, SigmaMz, ScanTimes(3));
        var peaks = PeakTruth.Label(models, MinCharge, MaxCharge, new ConstantPeakWidth(SigmaMz), sim.Grid,
            new[] { 1, 2, 3 }, intensityFloor: 0, minShare: 0.01);

        string path = Path.Combine(Path.GetTempPath(), "peaktruth_" + Guid.NewGuid().ToString("N") + ".tsv");
        try
        {
            PeakTruth.Write(peaks, path);
            var back = PeakTruth.Read(path);
            Assert.That(back.Count, Is.EqualTo(peaks.Count));
            for (int i = 0; i < peaks.Count; i++)
            {
                Assert.That(back[i].ScanNumber, Is.EqualTo(peaks[i].ScanNumber));
                Assert.That(back[i].Mz, Is.EqualTo(peaks[i].Mz));
                Assert.That(back[i].Intensity, Is.EqualTo(peaks[i].Intensity));
                Assert.That(back[i].Contributors, Is.EqualTo(peaks[i].Contributors));
            }
        }
        finally { File.Delete(path); }
    }
}
