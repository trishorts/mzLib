#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;

namespace TopDownSimulator.Simulation;

/// <summary>
/// The intensity range an instrument reports within one scan. Centroids weaker than 10^−D times the scan's strongest
/// centroid are not detected, and their peak-truth labels go with them.
/// </summary>
/// <remarks>
/// Real Orbitrap MS1 centroids (Q Exactive, MassIVE MSV000084001) span a median D of 2.1 decades per scan at R 17,500
/// and 2.4 at 70,000, and the weakest centroid scales with the strongest. Signal-to-noise in an image-current
/// instrument grows with √(transient length), that is with √R, which accounts for the difference. Without a floor the
/// forward model keeps isotope tails nine or ten decades below the apex. Unlike <see cref="SimulatedScanReducer"/>,
/// whose floor is a share of the whole simulation's brightest peak, this floor is per scan, and each scan keeps its
/// window, number and time.
/// </remarks>
public static class DetectionFloor
{
    public static (MsDataScan[] Scans, IReadOnlyList<LabeledPeak> Labels) Apply(MsDataScan[] scans, IReadOnlyList<LabeledPeak> labels,
        double log10DynamicRange)
    {
        ArgumentNullException.ThrowIfNull(scans);
        ArgumentNullException.ThrowIfNull(labels);
        if (!(log10DynamicRange > 0))
            throw new ArgumentOutOfRangeException(nameof(log10DynamicRange), "The dynamic range must be positive.");
        double share = Math.Pow(10, -log10DynamicRange);
        var floors = new Dictionary<int, double>(scans.Length);
        var outScans = new MsDataScan[scans.Length];
        for (int s = 0; s < scans.Length; s++)
        {
            var scan = scans[s];
            var x = scan.MassSpectrum.XArray;
            var y = scan.MassSpectrum.YArray;
            double floor = y.Length == 0 ? 0 : y.Max() * share;
            floors[scan.OneBasedScanNumber] = floor;
            var keep = Enumerable.Range(0, y.Length).Where(i => y[i] >= floor && y[i] > 0).ToArray();
            var mz = keep.Select(i => x[i]).ToArray();
            var intensities = keep.Select(i => y[i]).ToArray();
            outScans[s] = new MsDataScan(new MzSpectrum(mz, intensities, false), scan.OneBasedScanNumber, scan.MsnOrder, scan.IsCentroid,
                scan.Polarity, scan.RetentionTime, scan.ScanWindowRange, scan.ScanFilter, scan.MzAnalyzer, intensities.Sum(),
                scan.InjectionTime, null, scan.NativeId);
        }
        var outLabels = labels.Where(l => floors.TryGetValue(l.ScanNumber, out double f) && l.Intensity >= f && l.Intensity > 0).ToList();
        return (outScans, outLabels);
    }
}
