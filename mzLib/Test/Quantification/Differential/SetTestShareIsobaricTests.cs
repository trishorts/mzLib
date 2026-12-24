using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using System.Text;
using MassSpectrometry;
using MathNet.Numerics.Statistics;
using NUnit.Framework;
using Quantification.Differential;

namespace Test.Quantification.Differential;

/// <summary>
/// The share test on isobaric reporters: shares within each plex, and the variance unequal ratio compression adds. How often it raises a
/// false alarm was measured on two-species mixtures and real studies (QuantProject <c>results/sharetmt</c>).
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class SetTestShareIsobaricTests
{
    // Each member has a form with the exon QQFtSGR (residues 21-27) and one without, told apart from other members by its residue t.
    private static readonly string[] Members = { "Ga", "Gb", "Gc" };
    private const int Background = 120;

    private static string Tag(string member) => "WYH"[Array.IndexOf(Members, member)].ToString();
    private static string Marker(string member) => $"QQF{Tag(member)}SGR";
    private static string Form(string member, bool exon) =>
        $"MS{Tag(member)}RKAAPEG{Tag(member)}KVDL{Tag(member)}EWNR{(exon ? Marker(member) : "")}LLN{Tag(member)}AMKTTP{Tag(member)}WR";

    /// <summary>Small fixed noise, different in every cell.</summary>
    private static double Noise(int peptide, int channel) => 0.05 * Math.Sin(12.9898 * (peptide + 1) + 78.233 * (channel + 1));

    /// <summary>
    /// A toy dataset: plex p's channels hold <paramref name="plexes"/>[p]'s samples, "o*" old and "y*" young. <paramref name="value"/> gives a
    /// member's (member, peptide, sample) log2 value, NaN for none; by default 15 with the references 1 up in old and the marker 0.2.
    /// The background proteins do not change; <paramref name="channel"/> is added to every value of a sample.
    /// </summary>
    private static SetContrastOutcome Run(string[] members, string prediction = "down", bool readAtMs2 = true, string[][]? plexes = null,
        Func<string, string, string, double?>? value = null, Func<string, double>? channel = null, int background = Background)
    {
        var t = Toy(members, prediction, plexes, value, channel, background);
        return ShareTest.Run(t.Part, t.Part.Contrasts.Single(), t.Setup, t.Resolved, t.Table, readAtMs2, t.Sequences, t.Genes);
    }

    private static (SetHypothesisPart Part, SetContrastSetup Setup, IsobaricObservationTable Table, ShareSequenceIndex Sequences, SetGeneIndex Genes,
        IReadOnlyList<SetMemberAssignment> Resolved) Toy(string[] members, string prediction = "down", string[][]? plexes = null,
            Func<string, string, string, double?>? value = null, Func<string, double>? channel = null, int background = Background)
    {
        plexes ??= new[] { new[] { "o1", "o2", "o3", "o4", "o5", "y1", "y2", "y3", "y4", "y5" } };
        string[] channels = { "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131" };
        var design = new SampleExperimentalDesign();
        for (int p = 0; p < plexes.Length; p++)
            design.Add($@"C:\data\f{p + 1}.raw", plexes[p].Select((s, i) => (ISampleInfo)new IsobaricQuantSampleInfo($@"C:\data\f{p + 1}.raw", s[0] == 'o' ? "old" : "young",
                0, 0, 0, p + 1, channels[i], 126 + i, false) { SampleName = s }).ToArray());

        var psms = new List<IsobaricPsm>();
        int scan = 0;
        void Add(string peptide, string group, Func<string, double> log2)
        {
            int own = scan;
            for (int p = 0; p < plexes.Length; p++)
            {
                int plex = p;
                psms.Add(new IsobaricPsm($"f{p + 1}", ++scan, peptide, peptide, 2, new[] { group }, plexes[p].Select((s, i) =>
                    log2(s) + (channel?.Invoke(s) ?? 0) + Noise(own + plex, i) is var v && double.IsFinite(v) ? Math.Pow(2, v) : 0).ToArray()));
            }
        }
        foreach (string m in members)
            foreach (string peptide in new[] { $"AAPEG{Tag(m)}K", $"LLN{Tag(m)}AMK", Marker(m) })
                Add(peptide, m + "_C1", s => value?.Invoke(m, peptide, s) ?? 15 + (s[0] != 'o' ? 0 : peptide == Marker(m) ? 0.2 : 1));
        for (int b = 0; b < background; b++)
            Add($"PEPTIDE{(char)('A' + b / 26)}{(char)('A' + b % 26)}K", $"B{b}", _ => 14);

        var groups = members.Select(m => m + "_C1").Concat(Enumerable.Range(0, background).Select(b => $"B{b}")).Select(g => new ProteinGroupInfo(g, 0.001, false, false));
        var table = IsobaricObservationTable.Build(design, psms, groups);
        var part = SetTestFreeze.Read(Encoding.UTF8.GetBytes(
            "hypothesis_id\tkind\tprediction\tmember\tspecies\tdataset\tfactor\ttest_level\treference_level\tcontexts\tmrna_log2\tindependence\tpost_hoc\tmeasure\tisoform_accession\tmarker_region\n"
            + string.Concat(members.Select(m => string.Join('\t', "H1", members.Length == 1 ? "single" : "set", prediction, m, "mouse", "D1", AnalysisSample.ConditionFactor,
                "old", "young", "", "", "independent", "no", "exon_peptide", m + "_C1", m + "_C1:21-27") + "\n"))), "t").Parts.Single();
        var setup = SetContrastSetup.Build(part.Contrasts.Single(), AnalysisSample.FromExperimentalDesign(design),
            new DesignSpec { Factors = new[] { new FactorSpec(AnalysisSample.ConditionFactor, "young") } });
        return (part, setup, table,
            ShareSequenceIndex.FromSequences(members.SelectMany(m => new[] { (m + "_C1", Form(m, true)), (m + "_I1", Form(m, false)) })),
            SetGeneIndex.FromPrimaryNames(members.SelectMany(m => new[] { (m + "_C1", (IEnumerable<string>)new[] { m }), (m + "_I1", new[] { m }) })),
            members.Select(m => new SetMemberAssignment { Member = m, ProteinGroup = m + "_C1" }).ToList());
    }

    /// <summary>Changes of 1, 2 and 3 add a third of each: (0.15 x 2)^2 = 0.09, and (0.25 + 1 + 2.25) / 9 = 0.3889. One of -2: 0.09 + 1.</summary>
    [Test]
    public void TheAddedVariance_IsTheSharedPartAndEachProteinsOwn()
    {
        Assert.That(ShareModel.CompressionVariance(new[] { 1 / 3.0, 2 / 3.0, 1 }), Is.EqualTo(0.09 + 3.5 / 9).Within(1e-12));
        Assert.That(ShareModel.CompressionVariance(new[] { -2.0 }), Is.EqualTo(1.09).Within(1e-12));
        Assert.That(ShareModel.CompressionVariance(new[] { 0.5, -0.5 }), Is.EqualTo(0.125).Within(1e-12), "opposite changes share no direction");
    }

    /// <summary>
    /// Worked out here from the table: the share is the marker less the references' mean in each channel and its sampling error the
    /// pooled two-sample t's; r is the references' change, less the background proteins' median change.
    /// </summary>
    [Test]
    public void AShareFromReporters_CarriesAnErrorThatGrowsWithItsProteinsChange()
    {
        var t = Toy(new[] { "Ga" });
        double V(string peptide, string s) => t.Table.Log2Intensity(Enumerable.Range(0, t.Table.Rows.Count).Single(r => t.Table.Rows[r].Peptide.BaseSequence == peptide), t.Table.Samples.ToList().IndexOf(s));
        string[] old = { "o1", "o2", "o3", "o4", "o5" }, young = { "y1", "y2", "y3", "y4", "y5" };
        double Share(string s) => V("QQFWSGR", s) - (V("AAPEGWK", s) + V("LLNWAMK", s)) / 2;
        double sampled = (old.Select(Share).Variance() + young.Select(Share).Variance()) / 2 * (2.0 / 5);

        var e = ShareTest.Run(t.Part, t.Part.Contrasts.Single(), t.Setup, t.Resolved, t.Table, true, t.Sequences, t.Genes).Test!.Estimate;

        Assert.That(e.Log2Effect, Is.EqualTo(old.Select(Share).Mean() - young.Select(Share).Mean()).Within(1e-9));
        Assert.That(e.ReferenceChange, Is.EqualTo(1).Within(0.05));
        double r = e.ReferenceChange!.Value, total = sampled + (0.15 * 0.15 + 0.25) * r * r;
        Assert.That(e.CompressionVariance, Is.EqualTo(total - sampled).Within(1e-9));
        Assert.That(e.StandardError, Is.EqualTo(Math.Sqrt(total)).Within(1e-9));
        Assert.That(e.Df, Is.EqualTo(total * total / (sampled * sampled / 8)).Within(1e-6 * e.Df));
        Assert.That((e.DfMethod, e.ModelUsed, e.Terms, e.Peptides, e.Observations), Is.EqualTo((ShareModel.DfCompression, ShareModel.ShareSummary, 1, 3, 10)));
    }

    /// <summary>The marker is 0.8 lower in old in both. Where the protein itself rises 1 that could be compression; where it does not change, it is a finding.</summary>
    [Test]
    public void TheSameShareChange_IsAFindingOnlyWhereTheProteinItselfIsStill()
    {
        var moving = Run(new[] { "Ga" }).Test!;
        var still = Run(new[] { "Ga" }, value: (m, p, s) => 15 - (s[0] == 'o' && p == Marker(m) ? 0.8 : 0)).Test!;
        Assert.That(still.Estimate.Log2Effect, Is.EqualTo(moving.Estimate.Log2Effect).Within(1e-6));
        Assert.That((still.PValue < 0.001, moving.PValue > 0.05), Is.EqualTo((true, true)), $"{still.PValue}, {moving.PValue}");
    }

    /// <summary>Old channels loaded 1 higher raise every protein alike: neither the share nor the protein's own change moves.</summary>
    [Test]
    public void AChannelLoadedHigher_IsNotAProteinsChange()
    {
        var plain = Run(new[] { "Ga" }).Test!.Estimate;
        var loaded = Run(new[] { "Ga" }, channel: s => s[0] == 'o' ? 1 : 0).Test!.Estimate;
        Assert.That(loaded.ReferenceChange, Is.EqualTo(plain.ReferenceChange).Within(1e-9));
        Assert.That((loaded.Log2Effect, loaded.StandardError), Is.EqualTo((plain.Log2Effect, plain.StandardError)).Within(1e-9));
    }

    /// <summary>
    /// Two plexes with unequal groups, where the second plex's marker reads 2 higher throughout: the plex term takes it up. Read as one plex it
    /// would move the effect by 2 x (3/4 - 1/4). 8 samples less group, plex and intercept leave 5 df before the added variance.
    /// </summary>
    [Test]
    public void SharesAreComparedWithinEachPlex()
    {
        string[][] plexes = { new[] { "o1", "y1", "y2", "y3" }, new[] { "o2", "o3", "o4", "y4" } };
        double Value(string m, string p, string s, double shift) => 15 + (p != Marker(m) ? 0 : (s[0] == 'o' ? 0.6 : 0) + (plexes[1].Contains(s) ? shift : 0));
        var level = Run(new[] { "Ga" }, "up", plexes: plexes, value: (m, p, s) => Value(m, p, s, 0)).Test!.Estimate;
        var shifted = Run(new[] { "Ga" }, "up", plexes: plexes, value: (m, p, s) => Value(m, p, s, 2)).Test!.Estimate;

        Assert.That(level.Log2Effect, Is.EqualTo(0.6).Within(0.1));
        Assert.That(shifted.Log2Effect, Is.EqualTo(level.Log2Effect).Within(1e-9));
        Assert.That(shifted.StandardError, Is.EqualTo(level.StandardError).Within(1e-9));

        // The plex is a term of its own: samples that do not name it as their batch give the same answer.
        var t = Toy(new[] { "Ga" }, "up", plexes, (m, p, s) => Value(m, p, s, 2));
        var bare = SetContrastSetup.Build(t.Part.Contrasts.Single(), t.Setup.Samples.Select(s => s with { Batch = null }).ToList(),
            new DesignSpec { Factors = new[] { new FactorSpec(AnalysisSample.ConditionFactor, "young") } });
        var unnamed = ShareTest.Run(t.Part, t.Part.Contrasts.Single(), bare, t.Resolved, t.Table, true, t.Sequences, t.Genes).Test!.Estimate;
        Assert.That((unnamed.Log2Effect, unnamed.StandardError, unnamed.Df), Is.EqualTo((shifted.Log2Effect, shifted.StandardError, shifted.Df)).Within(1e-6));

        double sampled = shifted.StandardError * shifted.StandardError - shifted.CompressionVariance;
        Assert.That(shifted.Df * Math.Pow(sampled / (sampled + shifted.CompressionVariance), 2), Is.EqualTo(5).Within(1e-6));
    }

    /// <summary>Gb is missing from the second plex: the set's average there is Ga's and Gc's, and the plex term takes up the difference in level.</summary>
    [Test]
    public void AMemberMissingFromAPlex_DoesNotShiftTheSet()
    {
        string[][] plexes = { new[] { "o1", "o2", "y1", "y2" }, new[] { "o3", "y3", "y4", "y5" } };
        var e = Run(Members, "up", plexes: plexes, value: (m, p, s) => m == "Gb" && plexes[1].Contains(s) ? double.NaN
            : 15 + (p == Marker(m) ? (m == "Gb" ? 4 : 0) + (s[0] == 'o' ? 0.5 : 0) : 0)).Test!.Estimate;
        Assert.That(e.Log2Effect, Is.EqualTo(0.5).Within(0.1));
        Assert.That((e.ModelUsed, e.Terms, e.Observations), Is.EqualTo((ShareModel.ShareSetSummary, 3, 20)));
    }

    /// <summary>The three proteins change by 1, 1 and -2, so they share no direction but each still brings its own error.</summary>
    [Test]
    public void ASetsError_AddsEachMembersOwnChange()
    {
        var e = Run(Members, "up", value: (m, _, s) => 15 + (s[0] == 'o' ? (m == "Gc" ? -2 : 1) : 0)).Test!.Estimate;
        Assert.That(e.ReferenceChange, Is.EqualTo(0).Within(0.05));
        Assert.That(e.CompressionVariance, Is.EqualTo(0.25 * 6 / 9).Within(0.01));
    }

    [Test]
    public void APredictionOfNoChange_IsNotRunOnReportersReadAtMs2()
    {
        var atMs2 = Run(new[] { "Ga" }, "unchanged");
        Assert.That((atMs2.Untested, atMs2.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, SetNotRunReason.NoChangeFromMs2Reporters)));
        Assert.That(Run(new[] { "Ga" }, "unchanged", readAtMs2: false).Test, Is.Not.Null);
        Assert.That(Run(new[] { "Ga" }, "up").Test, Is.Not.Null);
    }

    /// <summary>With few proteins, nothing says how much the protein itself changed.</summary>
    [Test]
    public void APlexWithTooFewProteins_IsNotRun()
    {
        var o = Run(new[] { "Ga" }, background: 90);
        Assert.That((o.Untested, o.UntestedReason, o.Test), Is.EqualTo((SetVerdictName.NotRun, SetNotRunReason.PlexNotEvened, (SetVerdict?)null)));
    }

    /// <summary>
    /// Gb is seen in old samples only in the first plex and in young only in the second, so alone it is not run: its change is one with the
    /// plexes'. In a set it does not stop the others: they carry the effect, and the values' weights add up to it.
    /// </summary>
    [Test]
    public void AMemberThatCannotBeTestedAlone_DoesNotStopItsSet()
    {
        string[][] plexes = { new[] { "o1", "o2", "o3", "y1", "y2" }, new[] { "o4", "o5", "y3", "y4", "y5" } };
        double? Value(string m, string p, string s) => m == "Gb" && (s is "y1" or "y2" or "o4" or "o5") ? double.NaN : null;
        var alone = Run(new[] { "Gb" }, plexes: plexes, value: Value);
        Assert.That(alone.ShareMembers.Single().Assignment.State, Is.EqualTo(SetMemberStateFromRow.Tested));
        Assert.That((alone.Untested, alone.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, AnalysisDesign.NotEstimableConfounded)));

        var e = Run(Members, plexes: plexes, value: Value).Test!.Estimate;
        Assert.That(e.Terms, Is.EqualTo(3));
        Assert.That(e.Log2Effect, Is.EqualTo(-0.8).Within(0.1));
        Assert.That(e.ReferenceChange, Is.EqualTo(1).Within(0.1));
    }

    /// <summary>The weights reproduce the effect from the values, with members missing from samples and a plex.</summary>
    [Test]
    public void EachValuesWeight_IsWhatItAddsToTheEffect()
    {
        var t = Toy(new[] { "Ga" }, plexes: new[] { new[] { "o1", "o2", "y1", "y2" }, new[] { "o3", "y3", "y4", "y5" } });
        var plexOf = t.Table.Samples.ToDictionary(s => s, s => s is "o1" or "o2" or "y1" or "y2" ? "plex1" : "plex2");
        var rng = new Random(3);
        var values = t.Table.Samples.SelectMany(s => new[] { "A", "B", "C" }.Where(m => !(m == "B" && s == "o1") && !(m == "C" && plexOf[s] == "plex2"))
            .Select(m => (Level: m + plexOf[s], Sample: s, Log2: 10 * rng.NextDouble()))).ToList();
        var e = SetModel.FitValues(t.Setup, values, out _, plexOf)!;
        Assert.That(e.ValueWeights.Zip(values, (w, v) => w * v.Log2).Sum(), Is.EqualTo(e.Log2Effect).Within(1e-9));
        for (int i = 0; i < values.Count; i++)
        {
            var moved = values.ToList();
            moved[i] = (moved[i].Level, moved[i].Sample, moved[i].Log2 + 1);
            Assert.That(SetModel.FitValues(t.Setup, moved, out _, plexOf)!.Log2Effect - e.Log2Effect, Is.EqualTo(e.ValueWeights[i]).Within(1e-9));
        }
    }

    /// <summary>The member states are the label-free ones.</summary>
    [Test]
    public void AMarkerSeenOnOneSide_HasTheLabelFreeState()
    {
        var o = Run(new[] { "Ga" }, value: (m, p, s) => p == Marker(m) && s[0] == 'y' ? double.NaN : null);
        Assert.That(o.ShareMembers.Single().Assignment.State, Is.EqualTo(SetMemberStateFromRow.SeenNumeratorOnly));
        Assert.That(o.UntestedReason, Is.EqualTo("no_tested_member"));
    }

    [Test]
    public void AMissingTableOrSample_IsRefused()
    {
        var t = Toy(new[] { "Ga" });
        var peptides = new SharePeptides { Markers = new[] { t.Table.Rows[0].Peptide }, References = Array.Empty<ObservedPeptide>() };
        Assert.That(() => ShareModel.Fit(t.Setup, new[] { ("Ga", peptides) }, (IsobaricObservationTable)null!, out _), Throws.ArgumentNullException);
        var other = Toy(new[] { "Ga" }, plexes: new[] { new[] { "o1", "o2", "o3", "y1", "y2", "y6" } }).Table;
        Assert.That(() => ShareModel.Fit(t.Setup, new[] { ("Ga", peptides) }, other, out _), Throws.ArgumentException.With.Message.Contains("no sample 'o4'"));
    }
}
