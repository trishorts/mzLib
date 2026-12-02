using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// An instrument reports only the centroids within a limited range of each scan's strongest one. Real Orbitrap MS1
/// centroids (Q Exactive, MassIVE MSV000084001) span a median of 2.1 decades per scan at R 17,500 and 2.4 at 70,000,
/// and the weakest centroid scales with the strongest (CSD project, design/TSIM.md v1.2). A forward model without a
/// floor keeps isotope tails nine or ten decades down, which an algorithm can then mistake for signal.
/// </summary>
[TestFixture]
public class DetectionFloorTests
{
    private static MsDataScan Scan(int number, double[] mz, double[] y) =>
        new(new MzSpectrum(mz, y, false), number, 1, true, Polarity.Positive, number / 60.0, new MzRange(500, 3000), "synthetic",
            MZAnalyzerType.Orbitrap, y.Sum(), 1.0, null, $"scan={number}");

    [Test]
    public void EachScanKeepsOnlyCentroidsWithinTheRangeOfItsOwnStrongest()
    {
        var scans = new[]
        {
            Scan(1, new[] { 600.0, 700, 800, 900 }, new[] { 1e6, 2e4, 9e3, 50 }),   // floor 1e4: keeps 1e6 and 2e4
            Scan(2, new[] { 600.0, 700, 800 }, new[] { 1e3, 15, 5 }),               // floor 10: its own strongest sets it
        };

        var (kept, _) = DetectionFloor.Apply(scans, new List<LabeledPeak>(), log10DynamicRange: 2);

        Assert.That(kept[0].MassSpectrum.YArray, Is.EqualTo(new[] { 1e6, 2e4 }));
        Assert.That(kept[1].MassSpectrum.YArray, Is.EqualTo(new[] { 1e3, 15 }));
        Assert.That(kept[1].MassSpectrum.XArray, Is.EqualTo(new[] { 600.0, 700 }));
    }

    [Test]
    public void TheScanKeepsItsWindowNumberAndTime()
    {
        var scans = new[] { Scan(7, new[] { 600.0, 2900 }, new[] { 1e6, 1.0 }) };

        var (kept, _) = DetectionFloor.Apply(scans, new List<LabeledPeak>(), log10DynamicRange: 2);

        Assert.That(kept[0].ScanWindowRange.Minimum, Is.EqualTo(500));
        Assert.That(kept[0].ScanWindowRange.Maximum, Is.EqualTo(3000));
        Assert.That((kept[0].OneBasedScanNumber, kept[0].RetentionTime), Is.EqualTo((7, 7 / 60.0)));
    }

    [Test]
    public void LabelsOfDroppedCentroidsAreDroppedToo()
    {
        var scans = new[] { Scan(1, new[] { 600.0, 700 }, new[] { 1e6, 5.0 }), Scan(2, new[] { 650.0 }, new[] { 4.0 }) };
        var labels = new List<LabeledPeak>
        {
            new(1, 600.0, 1e6, new List<PeakContributor>()),
            new(1, 700.0, 5.0, new List<PeakContributor>()),
            new(2, 650.0, 4.0, new List<PeakContributor>()), // the only (so strongest) centroid of scan 2
        };

        var (_, kept) = DetectionFloor.Apply(scans, labels, log10DynamicRange: 2);

        Assert.That(kept.Select(l => (l.ScanNumber, l.Mz)), Is.EqualTo(new[] { (1, 600.0), (2, 650.0) }));
    }
}
