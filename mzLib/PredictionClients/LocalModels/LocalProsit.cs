using System.ComponentModel;
using Chemistry;
using MassSpectrometry;
using Omics.Fragmentation;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.Koina.Util;
using Proteomics.ProteolyticDigestion;
using static TorchSharp.torch;

namespace PredictionClients.LocalModels;

/// <summary>
/// Prosit 2025 40PTM on this computer, with no call to Koina: tuned weights, and peptides up to 50 residues. It is used as
/// <see cref="Prosit2025Intensity40PTM"/> is.
/// </summary>
/// <remarks>The weights are two files that mzLib does not include, read on the first prediction.</remarks>
public class LocalProsit : Prosit2025Intensity40PTM
{
    internal const string WeightsTo30 = "Prosit_to30_TorchSharp.dat", WeightsOver30 = "Prosit_over30_TorchSharp.dat";
    private const int BatchSize = 64;

    private readonly Lazy<PrositNetwork> _to30, _over30;

    /// <param name="weightsFolder">The folder with the two weights files; null is the folder "Prosit" beside the application.</param>
    public LocalProsit(string? weightsFolder = null)
    {
        weightsFolder ??= Path.Combine(AppContext.BaseDirectory, "Prosit");
        _to30 = new(() => Load(Path.Combine(weightsFolder, WeightsTo30)));
        _over30 = new(() => Load(Path.Combine(weightsFolder, WeightsOver30)));
    }

    public override int MaxPeptideLength => PrositNetwork.MaxLength;
    public override int NumberOfPredictedFragmentIons => (MaxPeptideLength - 1) * PrositNetwork.IonsPerFragment;

    private static PrositNetwork Load(string path)
    {
        if (!File.Exists(path)) throw new FileNotFoundException($"Prosit's weights are not at {path}. Give {nameof(LocalProsit)} the folder that has them.", path);
        var network = new PrositNetwork();
        network.load(path);
        network.eval();
        return network;
    }

    protected override Task<(List<PeptideFragmentIntensityPrediction> Predictions, IReadOnlyDictionary<int, WarningException> RefusedInputs)> RequestPredictionsAsync(
        List<FragmentIntensityPredictionInput> validInputs, bool[] validInputsMask,
        Func<IReadOnlyList<string>, List<FragmentIntensityPredictionInput>, List<PeptideFragmentIntensityPrediction>> responseToPredictions)
    {
        var first = new Dictionary<string, PrositInput>(); // of a peptide asked for at several charges
        var peptides = validInputs.Select(input =>
        {
            bool hcd = input.FragmentationType != "CID";
            if (first.TryGetValue(input.ValidatedFullSequence!, out var same)) return same.At(input.PrecursorCharge, input.CollisionEnergy!.Value, hcd);
            return first[input.ValidatedFullSequence!] = PrositInput.Create(input.ValidatedFullSequence!, input.PrecursorCharge, input.CollisionEnergy!.Value, hcd);
        }).ToList();
        var intensities = Intensities(peptides);
        return Task.FromResult((validInputs.Select((input, i) => ToPrediction(input, intensities[i])).ToList(),
            (IReadOnlyDictionary<int, WarningException>)new Dictionary<int, WarningException>()));
    }

    private PeptideFragmentIntensityPrediction ToPrediction(FragmentIntensityPredictionInput input, float[] intensities)
    {
        var products = new List<Product>();
        new PeptideWithSetModifications(FragmentIonMappingMode == FragmentIonMappingMode.MapToValidatedFullSequence ? input.CleanedFullSequence! : input.FullSequence)
            .Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
        var masses = products.DistinctBy(p => p.Annotation).ToDictionary(p => p.Annotation, p => p.NeutralMass);
        var annotations = new List<string>(intensities.Length);
        var mzs = new List<double>(intensities.Length);
        var values = new List<double>(intensities.Length);
        for (int i = 0; i < intensities.Length; i++)
        {
            string ion = (i % PrositNetwork.IonsPerFragment < 3 ? "y" : "b") + (i / PrositNetwork.IonsPerFragment + 1);
            int charge = i % 3 + 1;
            if (charge > input.PrecursorCharge || !masses.TryGetValue(ion, out double mass)) continue;
            annotations.Add($"{ion}+{charge}");
            mzs.Add(mass.ToMz(charge));
            values.Add(intensities[i]);
        }
        return new PeptideFragmentIntensityPrediction(input.FullSequence, input.ValidatedFullSequence!, input.PrecursorCharge, annotations, mzs, values, input.SequenceWarning)
            { CleanedFullSequence = input.CleanedFullSequence };
    }

    /// <summary>Each peptide's ions in the network's order, relative to its strongest.</summary>
    /// <remarks>
    /// Each batch has one thread, and as many run at once as Torch has threads: the network is too small to share one batch out well.
    /// </remarks>
    private float[][] Intensities(List<PrositInput> peptides)
    {
        var intensities = new float[peptides.Count][];
        // Padded alike, as the network needs, and within that a peptide's charges together
        var batches = Enumerable.Range(0, peptides.Count).GroupBy(i => peptides[i].PaddedLength)
            .SelectMany(g => g.GroupBy(i => peptides[i].Tokens).SelectMany(p => p).Chunk(BatchSize), (g, batch) => (Network: (g.Key <= 30 ? _to30 : _over30).Value, batch)).ToList();
        int threads = get_num_threads();
        try
        {
            Parallel.ForEach(batches, new ParallelOptions { MaxDegreeOfParallelism = threads }, b =>
            {
                set_num_threads(1);
                Predict(b.Network, peptides, b.batch, intensities);
            });
        }
        finally { set_num_threads(threads); }
        return intensities;
    }

    private static void Predict(PrositNetwork network, List<PrositInput> peptides, int[] batch, float[][] intensities)
    {
        using var noGrad = no_grad();
        using var scope = NewDisposeScope();
        var distinct = batch.Select(i => peptides[i]).DistinctBy(p => p.Tokens).ToList();
        var row = distinct.Select((p, i) => (p.Tokens, i)).ToDictionary(x => x.Tokens, x => (long)x.i);
        int length = distinct[0].PaddedLength;
        var encoded = network.Encode(tensor(distinct.SelectMany(p => p.Tokens).ToArray(), [distinct.Count, length + 2]),
            tensor(distinct.SelectMany(p => p.Atoms).ToArray(), [distinct.Count, length + 2, PrositInput.AtomsPerPosition]));
        var values = network.Decode(encoded.index_select(0, tensor(batch.Select(i => row[peptides[i].Tokens]).ToArray())),
            tensor(batch.SelectMany(i => peptides[i].Metadata).ToArray(), [batch.Length, PrositInput.MetadataSize]), length - 1).data<float>().ToArray();
        for (int b = 0; b < batch.Length; b++)
        {
            // An ion the network puts below zero is zero. One charged above the peptide's precursor is impossible, so it cannot be the strongest.
            int charge = Array.IndexOf(peptides[batch[b]].Metadata, 1f, 1);
            var mine = values.AsSpan(b * (length - 1) * PrositNetwork.IonsPerFragment, (peptides[batch[b]].Length - 1) * PrositNetwork.IonsPerFragment).ToArray();
            for (int i = 0; i < mine.Length; i++) mine[i] = i % 3 + 1 > charge ? 0 : Math.Max(0, mine[i]);
            float strongest = mine.DefaultIfEmpty(0).Max();
            intensities[batch[b]] = strongest > 0 ? Array.ConvertAll(mine, v => v / strongest) : mine;
        }
    }
}
