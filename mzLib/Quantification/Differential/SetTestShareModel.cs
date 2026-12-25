using System;
using System.Collections.Generic;
using System.Linq;

namespace Quantification.Differential;

/// <summary>
/// The share model (QuantProject <c>DEF-DIFF-SHARE-MODEL</c> v2): how much more, or less, a member's marker peptides change than
/// its reference peptides, in log2. The reference peptides are in every form of the protein, so it is the change of the marked
/// form's share of the whole protein. One value per member and sample, then the set model (<see cref="SetModel"/>) on those values.
/// </summary>
/// <remarks>
/// <b>Isobaric reporters.</b> Co-isolated ions pull every reporter ratio toward 0, one peptide's more than another's, so when a
/// whole protein changes its share seems to change too. The estimate's variance therefore gains <see cref="CompressionVariance"/>,
/// which grows with each protein's own measured change. Its two constants were fixed on two-species mixtures read at MS2 and at MS3
/// and tested on mixtures and studies not used to fix them (QuantProject <c>results/sharetmt</c>). Shares are taken within each plex, and each
/// plex is a term. Reporters also show only part of a true change, so the effect's size is a lower bound.
/// </remarks>
public static class ShareModel
{
    /// <summary>The <c>model_used</c> of one member alone.</summary>
    public const string ShareSummary = "share_summary";
    /// <summary>The <c>model_used</c> of a set.</summary>
    public const string ShareSetSummary = "share_set_summary";
    /// <summary>The <c>df_method</c> of a share read from isobaric reporters: Satterthwaite's, the added variance taken as known.</summary>
    public const string DfCompression = "satterthwaite_compression";
    /// <summary>The compression all of a set's proteins share, per unit of their average change.</summary>
    internal const double CommonCompression = 0.15;
    /// <summary>The compression of each protein's own, per unit of its change.</summary>
    internal const double OwnCompression = 0.5;

    /// <summary>
    /// The variance unequal ratio compression adds to an average share change: (0.15 x the sum of c)^2 + the sum of (0.5 c)^2, where a
    /// member's c is what its own log2 change (its reference peptides') would add to the average: with every value present, its
    /// change over the number of members.
    /// </summary>
    internal static double CompressionVariance(IReadOnlyCollection<double> contributions)
    {
        double common = CommonCompression * contributions.Sum();
        return common * common + contributions.Sum(c => OwnCompression * c * OwnCompression * c);
    }

    /// <summary>
    /// Fits the members' shares. In each sample a member's value is the median polish of its marker peptides less that of its
    /// reference peptides (<see cref="ProteinSummary"/>); a sample without both has none, and nothing is imputed. The sample's
    /// normalization and each peptide's own response cancel from the effect.
    /// </summary>
    /// <param name="setup">The contrast's setup; must be run.</param>
    /// <param name="members">The members in the estimate, each once, with their peptides classed on <paramref name="normalized"/>.</param>
    /// <param name="normalized">The stratum's normalized observation table; only <paramref name="setup"/>'s samples are read.</param>
    /// <param name="notRun">Why no estimate came out, when it is null: a <see cref="SetNotRunReason"/>, or <c>not_estimable:*</c>.</param>
    /// <exception cref="ArgumentException">The setup is not run; a member is listed twice; or the table lacks one of the setup's samples.</exception>
    public static SetEstimate? Fit(SetContrastSetup setup, IReadOnlyList<(string Member, SharePeptides Peptides)> members,
        ObservationTable normalized, out string? notRun) => Fit(setup, members, ShareValues.Of(normalized), out notRun);

    /// <summary>Fits the members' shares read from isobaric reporters: within each plex, with the variance unequal compression adds.</summary>
    /// <param name="setup">The contrast's setup; must be run.</param>
    /// <param name="members">The members in the estimate, each once, with their peptides classed on <paramref name="normalized"/>.</param>
    /// <param name="normalized">The dataset's normalized isobaric table (<see cref="IsobaricNormalization.Apply"/>), with its protein
    /// groups: a protein's own change is measured against the groups in the row set.</param>
    /// <param name="notRun">Why no estimate came out, when it is null: as for a label-free table, or <see cref="SetNotRunReason.PlexNotEvened"/>.</param>
    /// <exception cref="ArgumentException">The setup is not run; a member is listed twice; or the table lacks one of the setup's samples.</exception>
    public static SetEstimate? Fit(SetContrastSetup setup, IReadOnlyList<(string Member, SharePeptides Peptides)> members,
        IsobaricObservationTable normalized, out string? notRun) => Fit(setup, members, ShareValues.Of(normalized), out notRun);

    internal static SetEstimate? Fit(SetContrastSetup setup, IReadOnlyList<(string Member, SharePeptides Peptides)> members,
        ShareValues normalized, out string? notRun)
    {
        ArgumentNullException.ThrowIfNull(setup);
        ArgumentNullException.ThrowIfNull(members);
        if (setup.NotRun is not null || setup.Design is null || setup.Contrast is null)
            throw new ArgumentException("The setup is not run, so there is no model to fit.", nameof(setup));
        if (members.Select(m => m.Member).Distinct(StringComparer.Ordinal).Count() != members.Count)
            throw new ArgumentException("A member enters a share set at most once.", nameof(members));
        var samples = setup.Design.Samples.ToDictionary(s => s.SampleId, StringComparer.Ordinal);
        if (samples.Keys.Except(normalized.Samples, StringComparer.Ordinal).FirstOrDefault() is { } absent)
            throw new ArgumentException($"The table has no sample '{absent}'.", nameof(normalized));

        IReadOnlyDictionary<string, double>? shifts = null;
        if (normalized.IsIsobaric && (shifts = normalized.Evening(samples)) is null)
        {
            notRun = SetNotRunReason.PlexNotEvened;
            return null;
        }
        var values = new List<(string Level, string Sample, double Log2)>();
        var plexOf = normalized.IsIsobaric ? new Dictionary<string, string>(StringComparer.Ordinal) : null;
        var ownChange = new List<(string Member, double Log2)>(); // evened, beside each value
        int peptides = 0;
        foreach (var (member, classes) in members)
        {
            var markers = classes.Markers.ToHashSet<ObservedPeptide>(ReferenceEqualityComparer.Instance);
            var references = classes.References.ToHashSet<ObservedPeptide>(ReferenceEqualityComparer.Instance);
            var usable = normalized.Observations(samples,
                p => markers.Contains(p) ? "marker" : references.Contains(p) ? "reference" : null);
            var features = ProteinSummary.Summarize(usable, new[] { "marker", "reference" }, samples.Keys.ToDictionary(s => s, StringComparer.Ordinal), floor: 1, even: false).Features;
            if (!features.TryGetValue("marker", out var marker) || !features.TryGetValue("reference", out var reference)) continue;
            peptides += marker.PeptideCount + reference.PeptideCount;
            // Peptides summarized in parts (samples no chain of them links) make a level per part.
            var shares = marker.Values.Join(reference.Values, m => m.SampleId, r => r.SampleId, (m, r) => (Marker: m, Reference: r)).ToList();
            values.AddRange(shares.Select(s => (string.Join('\t', member, s.Marker.Nuisance, s.Reference.Nuisance), s.Marker.SampleId, s.Marker.Log2 - s.Reference.Log2)));
            if (plexOf is null) continue;
            foreach (var (_, r) in shares) plexOf[r.SampleId] = r.Plex!;
            ownChange.AddRange(shares.Select(s => (member, s.Reference.Log2 - shifts![s.Reference.SampleId])));
        }
        if (values.Count == 0)
        {
            notRun = SetNotRunReason.NotLinked;
            return null;
        }
        if (SetModel.FitValues(setup, values, out notRun, plexOf) is not { } fit) return null;
        fit = fit with { ModelUsed = members.Count == 1 ? ShareSummary : ShareSetSummary, Terms = members.Count, Peptides = peptides };
        if (plexOf is null) return fit;
        // Each protein's own change, weighed as its shares weigh in the effect.
        var changes = ownChange.Zip(fit.ValueWeights).GroupBy(t => t.First.Member, StringComparer.Ordinal).Select(g => g.Sum(t => t.First.Log2 * t.Second)).ToList();
        double sampled = fit.StandardError * fit.StandardError, added = CompressionVariance(changes), total = sampled + added;
        return fit with
        {
            StandardError = Math.Sqrt(total),
            Df = fit.Df * (total / sampled) * (total / sampled),
            DfMethod = DfCompression,
            ReferenceChange = changes.Sum(),
            CompressionVariance = added,
        };
    }
}

/// <summary>Runs one share part on one dataset contrast (<c>DEF-DIFF-SHARE-MODEL</c>, <c>-PART</c>; <c>DEF-DIFF-SET-VERDICT</c>).</summary>
public static class ShareTest
{
    /// <summary>
    /// Tests one share part on one dataset contrast: each member's share state (<see cref="ShareMemberStates"/>), <see cref="ShareModel"/>, the prediction's test on the share effect, and <c>DEF-DIFF-SET-VERDICT</c>'s guards. The
    /// outcome's <see cref="SetContrastOutcome.ShareMembers"/> carries the members; pooling and the family are as for a
    /// protein part.
    /// </summary>
    /// <param name="part">A share part (<see cref="SetHypothesisPart.Measure"/> is <see cref="SetTestFreeze.ShareMeasure"/>).</param>
    /// <param name="contrast">One of its dataset contrasts.</param>
    /// <param name="setup">The contrast's setup (<see cref="SetContrastSetup.Build"/>).</param>
    /// <param name="resolved">Its members, resolved (<see cref="SetMemberResolver.Resolve"/>) on the same samples.</param>
    /// <param name="normalized">The stratum's normalized observation table.</param>
    /// <param name="sequences">The search's databases' sequences.</param>
    /// <param name="genes">The same databases' gene names.</param>
    public static SetContrastOutcome Run(SetHypothesisPart part, SetDatasetContrast contrast, SetContrastSetup setup,
        IReadOnlyList<SetMemberAssignment> resolved, ObservationTable normalized, ShareSequenceIndex sequences, SetGeneIndex genes) =>
        Run(part, contrast, setup, resolved, ShareValues.Of(normalized), readAtMs2: false, sequences, genes);

    /// <summary>
    /// As the label-free overload, on reporters (<see cref="ShareModel"/>'s remarks). A prediction of no change, or of less change than
    /// the mRNA's, is not run on reporters read at MS2 (<see cref="SetNotRunReason.NoChangeFromMs2Reporters"/>).
    /// </summary>
    /// <param name="part">A share part.</param>
    /// <param name="contrast">One of its dataset contrasts.</param>
    /// <param name="setup">The contrast's setup.</param>
    /// <param name="resolved">Its members, resolved on the same samples.</param>
    /// <param name="normalized">The dataset's normalized isobaric table (<see cref="IsobaricNormalization.Apply"/>).</param>
    /// <param name="readAtMs2">Whether the reporters were read in the MS2 scans; false when they were read at MS3.</param>
    /// <param name="sequences">The search's databases' sequences.</param>
    /// <param name="genes">The same databases' gene names.</param>
    public static SetContrastOutcome Run(SetHypothesisPart part, SetDatasetContrast contrast, SetContrastSetup setup,
        IReadOnlyList<SetMemberAssignment> resolved, IsobaricObservationTable normalized, bool readAtMs2, ShareSequenceIndex sequences,
        SetGeneIndex genes) => Run(part, contrast, setup, resolved, ShareValues.Of(normalized), readAtMs2, sequences, genes);

    private static SetContrastOutcome Run(SetHypothesisPart part, SetDatasetContrast contrast, SetContrastSetup setup,
        IReadOnlyList<SetMemberAssignment> resolved, ShareValues normalized, bool readAtMs2, ShareSequenceIndex sequences, SetGeneIndex genes)
    {
        ArgumentNullException.ThrowIfNull(part);
        ArgumentNullException.ThrowIfNull(contrast);
        ArgumentNullException.ThrowIfNull(setup);
        if (!string.Equals(part.Measure, SetTestFreeze.ShareMeasure, StringComparison.Ordinal))
            throw new ArgumentException($"{part.HypothesisId} {SetTestFreeze.PredictionName(part.Prediction)} is a {part.Measure} part; SetTest.Run tests it.", nameof(part));
        var outcome = new SetContrastOutcome { Part = part, Contrast = contrast, Setup = setup };
        if (setup.NotRun is not null)
            return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = setup.NotRun };
        if (readAtMs2 && SetVerdict.IsNoChange(part.Prediction))
            return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = SetNotRunReason.NoChangeFromMs2Reporters };

        var members = ShareMemberStates.Apply(contrast, part.Prediction, resolved, setup, normalized, sequences, genes);
        outcome = outcome with { ShareMembers = members };
        var tested = members.Where(x => x.InEstimate).ToList();

        double? margin = SetTest.OneMargin(contrast.Rows.Select(r => r.MarginLog2), "margin_log2", contrast);
        double? attenuation = SetTest.OneMargin(contrast.Rows.Select(r => r.AttenuationFraction), "attenuation_fraction", contrast);
        double? mrnaMean = null;
        if ((part.Prediction is SetPrediction.AttenuatedDown or SetPrediction.AttenuatedUp) && tested.Count > 0)
        {
            // m̄ over the tested members, each weighted 1/m as β̄ weighs them (v3.25's rule; a share member is its own unit).
            if (tested.Any(x => x.Row.MrnaLog2 is null))
                return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = SetNotRunReason.MrnaNotUsablePrefix + "missing" };
            mrnaMean = tested.Average(x => x.Row.MrnaLog2!.Value);
            if (part.Prediction == SetPrediction.AttenuatedDown ? mrnaMean >= 0 : mrnaMean <= 0)
                return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = SetNotRunReason.MrnaNotUsablePrefix + "direction" };
        }

        if (!part.IsSet)
        {
            if (members.Count != 1)
                throw new ArgumentException(
                    $"{part.HypothesisId} is tested as a single but lists {members.Count} members in {contrast.Dataset}.", nameof(contrast));
            if (tested.Count == 0)
                return outcome with { Untested = SetVerdictName.NotTestable, UntestedReason = "no_tested_member" };
        }
        else if (tested.Count < SetTest.MinimumTestedMembers)
            return outcome with { Untested = SetVerdictName.NotTestable, UntestedReason = "fewer_than_3_tested" };
        var estimate = ShareModel.Fit(setup, tested.Select(x => (x.Assignment.Member, x.Peptides!)).ToList(), normalized, out string? notRun);
        if (estimate is null)
            return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = notRun };

        var test = SetVerdict.Test(part.Prediction, estimate, margin, attenuation, mrnaMean);
        var (blocked, agree, disagree) = SetTest.Guards(part.Prediction, members.Select(x => (x.Assignment.Member, x.Assignment.State)));
        return outcome with { Test = test, BlockedBy = blocked, OneSideAgree = agree, OneSideDisagree = disagree };
    }
}
