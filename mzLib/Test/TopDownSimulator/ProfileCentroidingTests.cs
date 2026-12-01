using System;
using System.IO;
using System.Linq;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// Rendering through a profile and an instrument-style centroider. At high resolving power the picked peaks must
/// reproduce the exact isotopologue positions; at low resolving power isotopologues merge and each charge state
/// must come out as one picked peak, labelled with its charge — the isotopically unresolved regime that
/// envelope-only deconvolution has to handle.
/// </summary>
[TestFixture]
public class ProfileCentroidingTests
{
    private static ProteoformModel Model(double mass, double muZ, string id = "A") =>
        new(mass, 1.0e7, new EmgProfile(Mu: 20.0, Sigma: 0.22, Tau: 0.08), new GaussianChargeDistribution(muZ, 1.5), id);

    private static readonly double[] OneScan = { 20.0 };

    [Test]
    public void AtHighResolutionPickedPeaksSitOnTheIsotopologues()
    {
        var model = Model(10_000, 10);
        var width = new ConstantPeakWidth(0.002); // isotopes 1.003/z ≈ 0.1 Th apart at z = 10: fully resolved
        var picked = ProfileCentroider.SimulatePicked(new[] { model }, 6, 14, width, OneScan, pointsPerSigma: 8);

        var exact = new Simulator().SimulateCentroided(new[] { model }, 6, 14, width, OneScan).Scans[0].MassSpectrum;
        double maxI = exact.YArray.Max();
        var px = picked.Scans[0].MassSpectrum.XArray;
        for (int i = 0; i < exact.Size; i++)
        {
            if (exact.YArray[i] < 0.01 * maxI) continue;
            double nearest = px.OrderBy(m => Math.Abs(m - exact.XArray[i])).First();
            Assert.That(nearest, Is.EqualTo(exact.XArray[i]).Within(0.0005), $"No picked peak at isotopologue {exact.XArray[i]}");
        }
    }

    [Test]
    public void AtLowResolutionEachChargeStateIsOnePickedPeak()
    {
        var model = Model(30_000, 22);
        var width = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 7_500 / OrbitrapPeakWidth.FwhmPerSigma); // R 7.5k at m/z 200
        var picked = ProfileCentroider.SimulatePicked(new[] { model }, 15, 30, width, OneScan, pointsPerSigma: 6);

        var spectrum = picked.Scans[0].MassSpectrum;
        double maxI = spectrum.YArray.Max();
        var strong = picked.Labels.Where(l => l.Intensity >= 0.01 * maxI).ToList();
        Assert.That(strong, Is.Not.Empty);

        var dominantCharges = strong.Select(l => l.Contributors.OrderByDescending(c => c.Share).First().Charge).ToList();
        Assert.That(dominantCharges, Is.Unique, "Isotopologues merged, so each charge state must give exactly one peak.");
        Assert.That(dominantCharges.Count, Is.GreaterThanOrEqualTo(8));
        foreach (var l in strong)
            Assert.That(l.Contributors.Sum(c => c.Share), Is.EqualTo(1).Within(0.01));
    }

    [Test]
    public void PickedPeaksAreDeterministicAndAllLabelled()
    {
        var models = new[] { Model(20_000, 16), Model(40_000, 32, "2M") };
        var width = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 17_500 / OrbitrapPeakWidth.FwhmPerSigma);
        var a = ProfileCentroider.SimulatePicked(models, 10, 45, width, new[] { 19.9, 20.0, 20.1 }, pointsPerSigma: 5);
        var b = ProfileCentroider.SimulatePicked(models, 10, 45, width, new[] { 19.9, 20.0, 20.1 }, pointsPerSigma: 5);

        for (int s = 0; s < a.Scans.Length; s++)
        {
            Assert.That(a.Scans[s].MassSpectrum.XArray, Is.EqualTo(b.Scans[s].MassSpectrum.XArray));
            Assert.That(a.Scans[s].MassSpectrum.YArray, Is.EqualTo(b.Scans[s].MassSpectrum.YArray));
            Assert.That(a.Labels.Count(l => l.ScanNumber == a.Scans[s].OneBasedScanNumber), Is.EqualTo(a.Scans[s].MassSpectrum.Size));
        }
    }

    [Test]
    public void WriteMzmlCanRenderThroughTheCentroider()
    {
        string dir = Path.Combine(Path.GetTempPath(), "profile_mzml_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        try
        {
            string mzml = Path.Combine(dir, "sim.mzML");
            var width = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 17_500 / OrbitrapPeakWidth.FwhmPerSigma);
            var export = new Simulator().WriteMzml(new[] { Model(30_000, 22) }, 15, 30, width, new[] { 19.9, 20.0, 20.1 }, mzml,
                rendering: SimulationRendering.ProfileCentroided);
            var labels = PeakTruth.Read(export.PeakTruthPath!);
            var file = Readers.MsDataFileReader.GetDataFile(mzml).LoadAllStaticData();
            Assert.That(labels.Count, Is.EqualTo(file.GetAllScansList().Sum(s => s.MassSpectrum.Size)));
            Assert.That(export.PeakCount, Is.GreaterThan(0));
        }
        finally { Directory.Delete(dir, recursive: true); }
    }
}
