using System.Globalization;
using System.Text.RegularExpressions;
using PredictionClients.Koina.SupportedModels;

namespace PredictionClients.LocalModels;

/// <summary>A peptide as <see cref="PrositNetwork"/> reads it, padded to 30 residues or the next ten.</summary>
internal sealed record PrositInput(long[] Tokens, float[] Atoms, float[] Metadata, int Length)
{
    /// <summary>H, C, N, O, P and S gained, then the same lost.</summary>
    public const int AtomsPerPosition = 12;

    /// <summary>The collision energy, the charge as six flags, and the fragmentation type.</summary>
    public const int MetadataSize = 8;

    private const string Elements = "HCNOPS";
    private const string Residues = "ACDEFGHIKLMNPQRSTVWY"; // tokens 1 to 20
    private const int NTerminus = 21, CTerminus = 22;

    public int PaddedLength => Tokens.Length - 2;

    /// <param name="sequence">In Koina's notation, "[UNIMOD:737]-PEPS[UNIMOD:21]TIDEK", with nothing <see cref="Prosit2025ModificationRules"/> refuses.</param>
    public static PrositInput Create(string sequence, int charge, double collisionEnergy, bool hcd)
    {
        var parts = Regex.Match(sequence, @"^(?:\[UNIMOD:(\d+)\]-)?(.+?)(?:-\[UNIMOD:(\d+)\])?$").Groups;
        var positions = Regex.Matches(parts[2].Value, @"([A-Z])(?:\[UNIMOD:(\d+)\])*").Select(m => (Residue: m.Groups[1].Value, Unimod: m.Groups[2]))
            .Prepend((Residue: "", Unimod: parts[1])).Append((Residue: "", Unimod: parts[3])).ToList();
        int length = positions.Count - 2, padded = Math.Max(30, (length + 9) / 10 * 10);
        var tokens = new long[padded + 2];
        var atoms = new float[(padded + 2) * AtomsPerPosition];
        Array.Fill(atoms, 1f); // the model was trained on counts that start at one
        for (int i = 0; i < positions.Count; i++)
        {
            var (residue, unimod) = positions[i];
            tokens[i] = i == 0 ? NTerminus : i == positions.Count - 1 ? CTerminus : Residues.IndexOf(residue, StringComparison.Ordinal) + 1;
            if (!unimod.Success) continue;
            // Every modification on the residue (Koina reads only the first): each adds its composition, and the attachment group is lost once.
            // So a TMTpro-labelled GG remnant, K[UNIMOD:2016][UNIMOD:121], is lysine with both.
            for (int m = 0; m < unimod.Captures.Count; m++)
            {
                var (gain, loss) = AtomCounts(residue, int.Parse(unimod.Captures[m].Value, CultureInfo.InvariantCulture));
                for (int e = 0; e < Elements.Length; e++)
                {
                    atoms[i * AtomsPerPosition + e] += gain[e] - (m > 0 ? loss[e] : 0);
                    if (m == 0) atoms[i * AtomsPerPosition + Elements.Length + e] += loss[e];
                }
            }
        }
        return new PrositInput(tokens, atoms, MetadataOf(charge, collisionEnergy, hcd), length);
    }

    /// <summary>The same peptide at another charge or energy. It shares this one's <see cref="Tokens"/>, so the two can be encoded once.</summary>
    public PrositInput At(int charge, double collisionEnergy, bool hcd) => this with { Metadata = MetadataOf(charge, collisionEnergy, hcd) };

    private static float[] MetadataOf(int charge, double collisionEnergy, bool hcd)
    {
        var metadata = new float[MetadataSize];
        metadata[0] = (float)(collisionEnergy / 100);
        metadata[charge] = 1;
        metadata[7] = hcd ? 2 : 1;
        return metadata;
    }

    /// <summary>The atoms a modification adds to its residue and removes, as <see cref="Prosit2025ModificationRules"/> says Koina counts them.</summary>
    private static (int[] Gain, int[] Loss) AtomCounts(string residue, int unimod)
    {
        if (Trained.Value.TryGetValue((residue, unimod), out var trained)) return trained;
        var group = Prosit2025ModificationRules.AttachmentGroups[residue];
        var added = Prosit2025ModificationRules.UnimodFormulas.Value[unimod];
        var loss = Elements.Select(e => group.CountWithIsotopes(e.ToString())).ToArray();
        return (Elements.Select((e, i) => loss[i] + added.CountWithIsotopes(e.ToString())).ToArray(), loss);
    }

    private static readonly Lazy<Dictionary<(string, int), (int[], int[])>> Trained = new(() =>
    {
        using var stream = typeof(PrositInput).Assembly.GetManifestResourceStream($"{typeof(PrositInput).Namespace}.PrositAtomCounts.tsv")!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries).Where(l => l[0] != '#').Skip(1).Select(l => l.TrimEnd('\r').Split('\t'))
            .ToDictionary(f => (f[0], int.Parse(f[1], CultureInfo.InvariantCulture)), f => (Counts(f[2]), Counts(f[3])));
    });

    /// <summary>"H(4) C(2) N O S" to counts in the order of <see cref="Elements"/>.</summary>
    private static int[] Counts(string formula)
    {
        var counts = new int[Elements.Length];
        foreach (Match m in Regex.Matches(formula, @"([HCNOPS])(?:\((\d+)\))?"))
            counts[Elements.IndexOf(m.Groups[1].Value, StringComparison.Ordinal)] += m.Groups[2].Success ? int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture) : 1;
        return counts;
    }
}
