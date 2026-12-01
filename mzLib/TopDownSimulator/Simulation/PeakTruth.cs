#nullable enable
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using Chemistry;
using TopDownSimulator.Model;

namespace TopDownSimulator.Simulation;

/// <summary>
/// One species' part of a simulated peak: which proteoform (index into the simulated list, and its identifier),
/// at which charge, at which isotopologue (0 = monoisotopic; the index of the nearest isotopologue to the peak),
/// and its share of the peak's intensity.
/// </summary>
public sealed record PeakContributor(int ProteoformIndex, string? Identifier, int Charge, int IsotopeIndex, double Share);

/// <summary>A simulated MS1 centroid and the species that produced it.</summary>
public sealed record LabeledPeak(int ScanNumber, double Mz, double Intensity, IReadOnlyList<PeakContributor> Contributors);

/// <summary>
/// Per-peak MS1 ground truth for a simulation on a centroid (or any) m/z axis.
/// </summary>
/// <remarks>
/// The forward model sums, at every grid point, the terms A_p · g_p(t) · f_p(z) · φ(b; M_p, z, σ) over proteoforms
/// and charges. <see cref="Label"/> evaluates the same terms — the same kernels, windows and cut-offs as
/// <see cref="ForwardModel.Rasterize"/> — but keeps them apart, so each point's intensity is split exactly
/// among the (proteoform, charge) pairs that produced it. A benchmark can then score charge assignment peak by
/// peak, and tell coincident species apart (a mass and its harmonic land on the same m/z; the summed intensity
/// cannot say which produced it, the labels can).
/// </remarks>
public static class PeakTruth
{
    private const double EvaluationWindowInSigmas = 6.0;        // as ForwardModel
    private const double MinimumContributionWeight = 1e-18;     // as ForwardModel
    private const double IsotopeSpacing = 1.00335483507;        // 13C − 12C

    /// <param name="scanNumbers">One-based scan number for each row of <paramref name="grid"/>.</param>
    /// <param name="intensityFloor">Points below this intensity are not labelled; this matches <see cref="SimulatedScanReducer"/>, which drops them from the written file.</param>
    /// <param name="minShare">Contributors below this share of a point's intensity are dropped from its label; the
    /// remaining shares then sum to less than 1 by exactly what was dropped.</param>
    public static IReadOnlyList<LabeledPeak> Label(
        IReadOnlyList<ProteoformModel> proteoforms, int minCharge, int maxCharge, IPeakWidthModel widthModel,
        RasterizedScanGrid grid, int[] scanNumbers, double intensityFloor, double minShare)
    {
        ArgumentNullException.ThrowIfNull(proteoforms);
        ArgumentNullException.ThrowIfNull(widthModel);
        ArgumentNullException.ThrowIfNull(grid);
        if (scanNumbers.Length != grid.ScanTimes.Length)
            throw new ArgumentException("One scan number is needed per grid row.", nameof(scanNumbers));
        if (minCharge < 1 || maxCharge < minCharge)
            throw new ArgumentException("Charge range must satisfy 1 ≤ minCharge ≤ maxCharge.");

        double[] mzGrid = grid.MzGrid;
        int scanCount = grid.ScanTimes.Length;
        // Contributions are gathered only for points that will be written.
        var cells = new Dictionary<long, List<(int p, int z, double value)>>();
        long Key(int s, int b) => (long)s * mzGrid.Length + b;

        for (int p = 0; p < proteoforms.Count; p++)
        {
            var model = proteoforms[p];
            var kernel = new IsotopeEnvelopeKernel(model.MonoisotopicMass);

            var scaled = new double[scanCount];
            for (int s = 0; s < scanCount; s++)
            {
                double rt = model.RtProfile.Evaluate(grid.ScanTimes[s]);
                scaled[s] = rt > 0 ? model.Abundance * rt : 0;
            }

            for (int z = minCharge; z <= maxCharge; z++)
            {
                double fz = model.ChargeDistribution.Evaluate(z);
                if (fz <= 0) continue;

                var (minMz, maxMz) = kernel.GetMzBounds(z);
                if (!double.IsFinite(minMz) || !double.IsFinite(maxMz)) continue;
                double pad = EvaluationWindowInSigmas * widthModel.MaxSigmaOver(minMz, maxMz);
                int start = LowerBound(mzGrid, minMz - pad);
                int end = UpperBound(mzGrid, maxMz + pad);
                if (end <= start) continue;

                var kernelValues = new double[end - start];
                for (int b = start; b < end; b++) kernelValues[b - start] = kernel.Evaluate(mzGrid[b], z, widthModel);

                for (int s = 0; s < scanCount; s++)
                {
                    double weight = scaled[s] * fz;
                    if (scaled[s] <= MinimumContributionWeight || weight <= MinimumContributionWeight) continue;
                    for (int b = start; b < end; b++)
                    {
                        double v = weight * kernelValues[b - start];
                        // Same rule as SimulatedScanReducer: a point below the floor is not written, one at it is.
                        if (v <= 0 || grid.Intensities[s, b] < intensityFloor || grid.Intensities[s, b] <= 0) continue;
                        long k = Key(s, b);
                        if (!cells.TryGetValue(k, out var list)) cells[k] = list = new List<(int, int, double)>(2);
                        list.Add((p, z, v));
                    }
                }
            }
        }

        var result = new List<LabeledPeak>(cells.Count);
        foreach (var kv in cells.OrderBy(kv => kv.Key))
        {
            int s = (int)(kv.Key / mzGrid.Length);
            int b = (int)(kv.Key % mzGrid.Length);
            double total = 0;
            foreach (var c in kv.Value) total += c.value;
            double mz = mzGrid[b];

            var contributors = kv.Value
                .Select(c => new PeakContributor(c.p, proteoforms[c.p].Identifier, c.z,
                    IsotopeIndexAt(mz, c.z, proteoforms[c.p].MonoisotopicMass), c.value / total))
                .Where(c => c.Share >= minShare)
                .OrderByDescending(c => c.Share).ThenBy(c => c.ProteoformIndex).ThenBy(c => c.Charge)
                .ToList();
            result.Add(new LabeledPeak(scanNumbers[s], mz, grid.Intensities[s, b], contributors));
        }
        return result;
    }

    /// <summary>The isotopologue index (0 = monoisotopic) nearest to <paramref name="mz"/> for this mass and charge.</summary>
    public static int IsotopeIndexAt(double mz, int charge, double monoisotopicMass) =>
        (int)Math.Round(((mz - Constants.ProtonMass) * charge - monoisotopicMass) / IsotopeSpacing);

    // Columns: scan, mz, intensity, contributors as "index|identifier|charge|isotope|share" joined by ';'.
    // Identifiers are percent-encoded so they may contain the separators.
    public static void Write(IEnumerable<LabeledPeak> peaks, string path)
    {
        var inv = CultureInfo.InvariantCulture;
        var sb = new StringBuilder("ScanNumber\tMz\tIntensity\tContributors\n");
        foreach (var p in peaks)
        {
            sb.Append(p.ScanNumber.ToString(inv)).Append('\t')
              .Append(p.Mz.ToString("R", inv)).Append('\t')
              .Append(p.Intensity.ToString("R", inv)).Append('\t')
              .Append(string.Join(';', p.Contributors.Select(c => string.Join('|',
                  c.ProteoformIndex.ToString(inv), Uri.EscapeDataString(c.Identifier ?? ""), c.Charge.ToString(inv),
                  c.IsotopeIndex.ToString(inv), c.Share.ToString("R", inv)))))
              .Append('\n');
        }
        File.WriteAllText(path, sb.ToString(), new UTF8Encoding(false));
    }

    public static List<LabeledPeak> Read(string path)
    {
        var inv = CultureInfo.InvariantCulture;
        var list = new List<LabeledPeak>();
        foreach (var line in File.ReadLines(path).Skip(1))
        {
            if (line.Length == 0) continue;
            var f = line.Split('\t');
            var contributors = f.Length < 4 || f[3].Length == 0
                ? new List<PeakContributor>()
                : f[3].Split(';').Select(c =>
                {
                    var x = c.Split('|');
                    string id = Uri.UnescapeDataString(x[1]);
                    return new PeakContributor(int.Parse(x[0], inv), id.Length == 0 ? null : id, int.Parse(x[2], inv),
                        int.Parse(x[3], inv), double.Parse(x[4], inv));
                }).ToList();
            list.Add(new LabeledPeak(int.Parse(f[0], inv), double.Parse(f[1], inv), double.Parse(f[2], inv), contributors));
        }
        return list;
    }

    private static int LowerBound(double[] values, double target)
    {
        int lo = 0, hi = values.Length;
        while (lo < hi) { int mid = lo + ((hi - lo) >> 1); if (values[mid] < target) lo = mid + 1; else hi = mid; }
        return lo;
    }

    private static int UpperBound(double[] values, double target)
    {
        int lo = 0, hi = values.Length;
        while (lo < hi) { int mid = lo + ((hi - lo) >> 1); if (values[mid] <= target) lo = mid + 1; else hi = mid; }
        return lo;
    }
}
