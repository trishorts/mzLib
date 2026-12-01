#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;

namespace TopDownSimulator.Simulation;

/// <summary>
/// Seeded noise for simulated centroid MS1 spectra. Every term is off at its default of 0.
/// </summary>
/// <param name="Seed">The same seed gives the same spectra; each scan draws from its own stream, seeded from
/// <paramref name="Seed"/> and the scan number, so the result does not depend on the order scans are processed.</param>
/// <param name="IonsPerUnitIntensity">Ion-counting (shot) noise: a peak of intensity I becomes n/k with
/// n ~ Poisson(k·I), k = this value, so its relative SD is 1/√(k·I). A peak that draws no ions becomes 0.</param>
/// <param name="RelativeJitter">Multiplicative, mean-preserving log-normal jitter with this SD of log intensity,
/// applied to signal peaks after shot noise (for example, scan-to-scan instability).</param>
/// <param name="NoisePeaksPer100Th">Chemical-noise peaks added per scan per 100 m/z of the scan window, uniform in
/// m/z, with a Poisson-distributed count.</param>
/// <param name="NoiseIntensityMedian">Median intensity of a chemical-noise peak.</param>
/// <param name="NoiseIntensityLogSigma">SD of the natural log of a chemical-noise peak's intensity.</param>
public sealed record NoiseModel(
    int Seed,
    double IonsPerUnitIntensity = 0,
    double RelativeJitter = 0,
    double NoisePeaksPer100Th = 0,
    double NoiseIntensityMedian = 0,
    double NoiseIntensityLogSigma = 0)
{
    /// <summary>
    /// Applies the noise to every scan and carries the per-peak labels along: signal peaks keep their contributors
    /// with the new intensity; added noise peaks are labelled with no contributors.
    /// </summary>
    public static (MsDataScan[] Scans, IReadOnlyList<LabeledPeak> Labels) Apply(
        MsDataScan[] scans, IReadOnlyList<LabeledPeak> labels, NoiseModel noise)
    {
        ArgumentNullException.ThrowIfNull(scans);
        ArgumentNullException.ThrowIfNull(labels);
        ArgumentNullException.ThrowIfNull(noise);
        if (noise.IonsPerUnitIntensity < 0 || noise.RelativeJitter < 0 || noise.NoisePeaksPer100Th < 0
            || noise.NoiseIntensityMedian < 0 || noise.NoiseIntensityLogSigma < 0)
            throw new ArgumentOutOfRangeException(nameof(noise), "Noise parameters must be non-negative.");

        var labelsByScan = labels.GroupBy(l => l.ScanNumber).ToDictionary(g => g.Key, g => g.ToDictionary(l => l.Mz));
        var outScans = new MsDataScan[scans.Length];
        var outLabels = new List<LabeledPeak>(labels.Count);

        foreach (var (scan, s) in scans.Select((x, i) => (x, i)))
        {
            var rng = new Random(unchecked(noise.Seed * 1_000_003 + scan.OneBasedScanNumber * 7_919));
            labelsByScan.TryGetValue(scan.OneBasedScanNumber, out var scanLabels);

            var x = scan.MassSpectrum.XArray;
            var y = scan.MassSpectrum.YArray;
            var points = new List<(double mz, double intensity, LabeledPeak? label)>(x.Length);

            for (int i = 0; i < x.Length; i++)
            {
                double intensity = y[i];
                if (intensity > 0)
                {
                    if (noise.IonsPerUnitIntensity > 0)
                        intensity = Poisson(rng, intensity * noise.IonsPerUnitIntensity) / noise.IonsPerUnitIntensity;
                    if (noise.RelativeJitter > 0 && intensity > 0)
                        intensity *= Math.Exp(noise.RelativeJitter * Normal(rng) - 0.5 * noise.RelativeJitter * noise.RelativeJitter);
                }
                LabeledPeak? label = null;
                if (scanLabels != null && scanLabels.TryGetValue(x[i], out var l)) label = l with { Intensity = intensity };
                points.Add((x[i], intensity, label));
            }

            if (noise.NoisePeaksPer100Th > 0 && noise.NoiseIntensityMedian > 0)
            {
                double lo = scan.ScanWindowRange.Minimum, hi = scan.ScanWindowRange.Maximum;
                int count = Poisson(rng, noise.NoisePeaksPer100Th * (hi - lo) / 100.0);
                for (int n = 0; n < count; n++)
                {
                    double mz = lo + rng.NextDouble() * (hi - lo);
                    double intensity = noise.NoiseIntensityMedian * Math.Exp(noise.NoiseIntensityLogSigma * Normal(rng));
                    points.Add((mz, intensity, new LabeledPeak(scan.OneBasedScanNumber, mz, intensity, Array.Empty<PeakContributor>())));
                }
            }

            points.Sort((a, b) => a.mz.CompareTo(b.mz));
            var mzOut = points.Select(p => p.mz).ToArray();
            var intOut = points.Select(p => p.intensity).ToArray();
            outScans[s] = WithSpectrum(scan, mzOut, intOut);
            foreach (var p in points)
                if (p.label != null) outLabels.Add(p.label);
        }

        return (outScans, outLabels);
    }

    /// <summary>Poisson draw: exact (Knuth) for λ &lt; 30, normal approximation above (rounded, floored at 0).</summary>
    private static int Poisson(Random rng, double lambda)
    {
        if (lambda <= 0) return 0;
        if (lambda < 30)
        {
            double limit = Math.Exp(-lambda), product = rng.NextDouble();
            int k = 0;
            while (product > limit) { k++; product *= rng.NextDouble(); }
            return k;
        }
        return (int)Math.Max(0, Math.Round(lambda + Math.Sqrt(lambda) * Normal(rng)));
    }

    /// <summary>Standard normal draw (Box–Muller).</summary>
    private static double Normal(Random rng)
    {
        double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }

    private static MsDataScan WithSpectrum(MsDataScan source, double[] mz, double[] intensities)
    {
        double tic = 0;
        foreach (double v in intensities) tic += v;
        return new MsDataScan(
            massSpectrum: new MzSpectrum(mz, intensities, false),
            oneBasedScanNumber: source.OneBasedScanNumber,
            msnOrder: source.MsnOrder,
            isCentroid: source.IsCentroid,
            polarity: source.Polarity,
            retentionTime: source.RetentionTime,
            scanWindowRange: source.ScanWindowRange,
            scanFilter: source.ScanFilter,
            mzAnalyzer: source.MzAnalyzer,
            totalIonCurrent: tic,
            injectionTime: source.InjectionTime,
            noiseData: null,
            nativeId: source.NativeId);
    }
}
