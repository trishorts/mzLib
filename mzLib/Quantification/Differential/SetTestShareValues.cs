using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.CompilerServices;

namespace Quantification.Differential;

/// <summary>What the share test reads of an observation table, label-free or isobaric.</summary>
internal sealed class ShareValues
{
    // A freeze tests many parts on one table; what evens it takes a pass over every protein.
    private static readonly ConditionalWeakTable<IsobaricObservationTable, ShareValues> Isobaric = new();
    private readonly ConcurrentDictionary<string, IReadOnlyDictionary<string, double>?> _evening = new(StringComparer.Ordinal);
    private readonly ObservationTable? _labelFree;
    private readonly IsobaricObservationTable? _isobaric;
    private readonly ILookup<ObservedPeptide, int> _rows;

    private ShareValues(ObservationTable? labelFree, IsobaricObservationTable? isobaric, IReadOnlyList<ObservedPeptide> rows)
    {
        _labelFree = labelFree;
        _isobaric = isobaric;
        _rows = Enumerable.Range(0, rows.Count).ToLookup<int, ObservedPeptide>(i => rows[i], ReferenceEqualityComparer.Instance);
        Peptides = rows.Distinct<ObservedPeptide>(ReferenceEqualityComparer.Instance).ToList();
    }

    /// <summary>A label-free table's values.</summary>
    public static ShareValues Of(ObservationTable table)
    {
        ArgumentNullException.ThrowIfNull(table);
        return new ShareValues(table, null, table.Peptides);
    }

    /// <summary>An isobaric table's values.</summary>
    public static ShareValues Of(IsobaricObservationTable table)
    {
        ArgumentNullException.ThrowIfNull(table);
        return Isobaric.GetValue(table, t => new ShareValues(null, t, t.Rows.Select(r => r.Peptide).ToList()));
    }

    /// <summary>Whether the values are reporter intensities.</summary>
    public bool IsIsobaric => _isobaric is not null;

    /// <summary>The table's samples, in its order.</summary>
    public IReadOnlyList<string> Samples => _labelFree?.Samples ?? _isobaric!.Samples;

    /// <summary>The table's peptides, each once.</summary>
    public IReadOnlyList<ObservedPeptide> Peptides { get; }

    /// <summary>Whether <paramref name="peptide"/> (isobaric: any of its ions) has a value in the sample at <paramref name="sample"/>.</summary>
    public bool HasValue(ObservedPeptide peptide, int sample) => _rows[peptide].Any(r =>
        double.IsFinite(_labelFree?.Log2Intensity(r, sample) ?? _isobaric!.Log2Intensity(r, sample)));

    /// <summary>The usable peptides (isobaric: ions) by the group <paramref name="groupOf"/> gives them; by default the one each is unique to.</summary>
    public IReadOnlyDictionary<string, FeatureObservations> Observations(IReadOnlyDictionary<string, AnalysisSample> samples,
        Func<ObservedPeptide, string?>? groupOf = null) => _labelFree is not null
        ? FeatureObservationBuilder.FromTable(_labelFree, samples, DifferentialAnalysis.UsableMinimumSamples, groupOf)
        : FeatureObservationBuilder.FromIsobaric(_isobaric!, samples, DifferentialAnalysis.UsableMinimumSamples, groupOf);

    /// <summary>
    /// Isobaric: what evens each sample's median protein within its plex, over the row set, as an isobaric protein analysis does
    /// (<see cref="ProteinSummary"/>). Null when a plex has too few proteins to be evened on.
    /// </summary>
    public IReadOnlyDictionary<string, double>? Evening(IReadOnlyDictionary<string, AnalysisSample> samples) =>
        _evening.GetOrAdd(string.Join('\t', samples.Keys.Order(StringComparer.Ordinal)), _ => MeasureEvening(samples));

    private IReadOnlyDictionary<string, double>? MeasureEvening(IReadOnlyDictionary<string, AnalysisSample> samples)
    {
        var proteins = Observations(samples);
        var summary = ProteinSummary.Summarize(proteins,
            proteins.Keys.Where(g => FeatureObservationBuilder.RowSetExclusion(g, _isobaric!.ProteinGroups) is null).ToList(),
            samples.Keys.ToDictionary(s => s, StringComparer.Ordinal), new DifferentialSettings().NormalizationFloor, even: true);
        return summary.Warnings.Count > 0 || summary.Shifts.Count == 0 ? null : summary.Shifts;
    }
}
