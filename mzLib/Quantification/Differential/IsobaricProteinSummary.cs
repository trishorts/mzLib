using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using MathNet.Numerics.Statistics;
using StatisticalModels;

namespace Quantification.Differential;

/// <summary>
/// An isobaric stratum's proteins, summarized as MSstatsTMT summarizes them (Huang et al. 2020, Mol. Cell. Proteomics 19,
/// 1706; QuantProject REQ-QP-15 PLAN 6k): one log2 value per protein group, plex run and sample, from the median polish of the
/// group's ions, then each sample's median protein evened within its plex run.
/// </summary>
/// <remarks>
/// <para>
/// <b>The polish</b> (<see cref="MedianPolish"/>) sets aside each ion's own level, so the values of one protein in one plex run
/// differ by sample only. Outlying ions are dealt with here; nothing is down-weighted in the test that follows. Nothing is
/// imputed: a sample in which no ion of the protein has a value has no value.
/// </para>
/// <para>
/// <b>Evening the proteins.</b> <see cref="IsobaricNormalization"/> evens each channel's median ion, so proteins with many ions
/// decide it. In each plex run, over the proteins with a value in every sample that has any value there, each sample's median
/// of (value minus the protein's mean over those samples) is subtracted. A run with fewer such proteins than the floor is left
/// as it is, with a warning.
/// </para>
/// </remarks>
internal sealed class IsobaricProteinSummary
{
    private IsobaricProteinSummary(IReadOnlyDictionary<string, FeatureObservations> features, RandomStructure structure,
        IReadOnlyDictionary<string, double> shifts, int referenceSetSize, IReadOnlyList<string> warnings)
    {
        Features = features;
        Structure = structure;
        Shifts = shifts;
        ReferenceSetSize = referenceSetSize;
        Warnings = warnings;
    }

    /// <summary>Each group's values, one per plex run and sample; the plex run is the nuisance level.</summary>
    public IReadOnlyDictionary<string, FeatureObservations> Features { get; }

    /// <summary>
    /// The random terms the stratum's layout calls for: the sample when one was injected more than once, and the individual
    /// when one has several samples. With neither there is none, because a sample then has one value per protein.
    /// </summary>
    public RandomStructure Structure { get; }

    /// <summary>What was subtracted from each sample's proteins in each plex run, by <see cref="Key"/>.</summary>
    public IReadOnlyDictionary<string, double> Shifts { get; }

    /// <summary>The fewest proteins a plex run was evened on; 0 when none was.</summary>
    public int ReferenceSetSize { get; }

    /// <summary>The plex runs that were not evened.</summary>
    public IReadOnlyList<string> Warnings { get; }

    /// <summary>The name of a sample in a plex run.</summary>
    public static string Key(string sampleId, string run) => $"{sampleId}@{run}";

    /// <summary>The name of a plex run.</summary>
    public static string Run(int plex, int technicalReplicate) =>
        string.Create(CultureInfo.InvariantCulture, $"plex{plex}.run{technicalReplicate}");

    /// <summary>Summarizes a stratum's ions.</summary>
    /// <param name="ions">Each group's usable ions (<see cref="FeatureObservationBuilder.FromIsobaric"/>).</param>
    /// <param name="rowSet">The groups that get rows: the only ones summarized.</param>
    /// <param name="floor">The fewest proteins a plex run is evened on.</param>
    /// <param name="even">Whether to even the proteins.</param>
    public static IsobaricProteinSummary Summarize(IReadOnlyDictionary<string, FeatureObservations> ions,
        IReadOnlyCollection<string> rowSet, int floor, bool even)
    {
        var groups = rowSet.Where(ions.ContainsKey).Order(StringComparer.Ordinal).Select(g => ions[g]).ToList();
        var all = groups.SelectMany(g => g.Values).ToList();
        bool individuals = all.Where(v => v.RandomIndividual is not null).GroupBy(v => v.RandomIndividual!, StringComparer.Ordinal)
            .Any(g => g.Select(v => v.SampleId).Distinct(StringComparer.Ordinal).Skip(1).Any());
        bool injections = all.GroupBy(v => v.SampleId, StringComparer.Ordinal)
            .Any(g => g.Select(v => v.Run).Distinct(StringComparer.Ordinal).Skip(1).Any());
        var structure = individuals
            ? injections ? RandomStructure.IndividualAndSample : RandomStructure.Individual
            : injections ? RandomStructure.Sample : RandomStructure.None;

        // run -> group -> sample -> value
        var runs = new SortedDictionary<string, Dictionary<string, Dictionary<string, double>>>(StringComparer.Ordinal);
        foreach (var group in groups)
            foreach (var run in group.Values.GroupBy(v => v.Run!, StringComparer.Ordinal))
            {
                if (!runs.TryGetValue(run.Key, out var proteins))
                    runs[run.Key] = proteins = new Dictionary<string, Dictionary<string, double>>(StringComparer.Ordinal);
                proteins[group.Group] = Polish(run.ToList());
            }

        var shifts = new Dictionary<string, double>(StringComparer.Ordinal);
        var warnings = new List<string>();
        int smallest = 0;
        if (even)
            foreach (var (run, proteins) in runs)
            {
                var samples = proteins.Values.SelectMany(p => p.Keys).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();
                var complete = proteins.Values.Where(p => p.Count == samples.Count).ToList();
                if (complete.Count < floor)
                {
                    warnings.Add(string.Create(CultureInfo.InvariantCulture,
                        $"{run}: {complete.Count} protein(s) have a value in every sample, fewer than {floor}, so its samples' proteins were not evened"));
                    continue;
                }
                smallest = smallest == 0 ? complete.Count : Math.Min(smallest, complete.Count);
                var means = complete.Select(p => p.Values.Average()).ToArray();
                foreach (string sample in samples)
                    shifts[Key(sample, run)] = complete.Select((p, i) => p[sample] - means[i]).Median();
            }

        var features = groups.ToDictionary(g => g.Group, g =>
        {
            var info = g.Values.DistinctBy(v => v.SampleId).ToDictionary(v => v.SampleId, v => v.RandomIndividual, StringComparer.Ordinal);
            var values = runs.Where(r => r.Value.ContainsKey(g.Group)).SelectMany(r => r.Value[g.Group]
                .OrderBy(s => s.Key, StringComparer.Ordinal)
                .Select(s => new FeatureValue(s.Value - shifts.GetValueOrDefault(Key(s.Key, r.Key)), r.Key, g.Group, s.Key, s.Key,
                    individuals ? info[s.Key] : null, false, r.Key))).ToArray();
            return new FeatureObservations(g.Group, values, g.UniqueLevels, g.UsableLevels, g.PeptideCount);
        }, StringComparer.Ordinal);
        return new IsobaricProteinSummary(features, structure, shifts, smallest, warnings);
    }

    /// <summary>One protein in one plex run: its ions by its samples, polished to a value per sample.</summary>
    private static Dictionary<string, double> Polish(IReadOnlyList<FeatureValue> values)
    {
        var samples = values.Select(v => v.SampleId).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToArray();
        var column = samples.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i, StringComparer.Ordinal);
        var rows = values.GroupBy(v => v.Nuisance, StringComparer.Ordinal).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g =>
        {
            var row = Enumerable.Repeat(double.NaN, samples.Length).ToArray();
            foreach (var v in g) row[column[v.SampleId]] = v.Log2;
            return row;
        }).ToArray();
        double[] polished = MedianPolish(rows);
        return samples.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => polished[t.i], StringComparer.Ordinal);
    }

    /// <summary>
    /// Tukey's median polish, as R's <c>medpolish(x, eps = 0.01, maxiter = 10, na.rm = TRUE)</c>: the overall effect plus each
    /// column's. (<see cref="Quantification.Strategies.MedianPolishRollUp.MedianPolish"/> is a weighted mean polish.)
    /// </summary>
    /// <param name="table">Rows of equal length; NaN is missing. Every row and column has a value.</param>
    internal static double[] MedianPolish(IReadOnlyList<double[]> table)
    {
        var z = table.Select(r => (double[])r.Clone()).ToArray();
        var rows = new double[z.Length];
        var columns = new double[z[0].Length];
        double overall = 0, previous = 0;
        for (int round = 0; round < 10; round++)
        {
            for (int r = 0; r < z.Length; r++)
            {
                double median = z[r].Where(v => !double.IsNaN(v)).Median();
                rows[r] += median;
                for (int c = 0; c < columns.Length; c++) z[r][c] -= median;
            }
            overall += Centre(columns);
            for (int c = 0; c < columns.Length; c++)
            {
                double median = z.Select(r => r[c]).Where(v => !double.IsNaN(v)).Median();
                columns[c] += median;
                foreach (double[] r in z) r[c] -= median;
            }
            overall += Centre(rows);
            double left = z.Sum(r => r.Where(v => !double.IsNaN(v)).Sum(Math.Abs));
            if (left == 0 || Math.Abs(left - previous) < 0.01 * left) break;
            previous = left;
        }
        return columns.Select(c => overall + c).ToArray();
    }

    /// <summary>Moves the effects so that their median is 0, and returns what that median was.</summary>
    private static double Centre(double[] effects)
    {
        double median = effects.Median();
        for (int i = 0; i < effects.Length; i++) effects[i] -= median;
        return median;
    }
}
