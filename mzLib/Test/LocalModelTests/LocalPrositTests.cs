using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using NUnit.Framework;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.LocalModels;
using static TorchSharp.torch;

namespace Test.LocalModelTests;

/// <summary>
/// Made-up weights, since mzLib does not include the real ones. The expected numbers are from a port of the network that matches
/// Koina's Prosit 2025 40PTM on 7,224 peptidoforms.
/// </summary>
[TestFixture]
[System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
public class LocalPrositTests
{
    private const string FortyResidues = "PEPTIDEKPEPTIDEKPEPTIDEKPEPTIDEKPEPTIDEK";
    private const string TmtPhospho = "[Multiplex Label:TMT10 on X]PES[Common Biological:Phosphorylation on S]TIDEK[Multiplex Label:TMT10 on K]";
    private const string Zinc = "PEPD[Metal:Zinc on D]IDEK"; // an element the model does not count
    private string _folder;

    [OneTimeSetUp]
    public void WriteWeights() => _folder = Weights("LocalProsit", 0.6, 0.6);

    [OneTimeTearDown]
    public void DeleteWeights() => Directory.Delete(_folder, true);

    private static string Weights(string name, double to30, double over30)
    {
        string folder = Directory.CreateDirectory(Path.Combine(TestContext.CurrentContext.WorkDirectory, name)).FullName;
        foreach (var (file, scale) in new[] { (LocalProsit.WeightsTo30, to30), (LocalProsit.WeightsOver30, over30) })
        {
            using var network = new PrositNetwork();
            using (no_grad())
                foreach (var (_, p) in network.named_parameters())
                    p.copy_((arange(p.numel(), dtype: ScalarType.Float32) * 1.7).sin().reshape(p.shape) * scale);
            network.save(Path.Combine(folder, file));
        }
        return folder;
    }

    private static FragmentIntensityPredictionInput Input(string sequence, int charge = 2, int energy = 30, string fragmentation = "HCD") =>
        new(sequence, charge, energy, null, fragmentation);

    private List<PeptideFragmentIntensityPrediction> Predict(params FragmentIntensityPredictionInput[] inputs) => new LocalProsit(_folder).Predict(inputs.ToList());

    [TestCase("PEPTIDEK", 2, 30, "HCD", new[] { "y1+1", "y1+2", "b1+1", "b1+2", "y2+1" }, new[] { 0.23342, 0.80646, 0, 0.77404, 0.23152 })]
    [TestCase(TmtPhospho, 3, 27, "CID", new[] { "y1+1", "y1+2", "y1+3", "b1+1", "b1+2" }, new[] { 0.42071, 0.61508, 0.16725, 0, 0.92376 })]
    [TestCase(FortyResidues, 3, 30, "HCD", new[] { "y1+1", "y1+2", "y1+3", "b1+1", "b1+2" }, new[] { 0.19272, 0.79112, 0, 0, 0.68596 })]
    public void Predict_IsThePublishedNetworks(string sequence, int charge, int energy, string fragmentation, string[] ions, double[] intensities)
    {
        var p = Predict(Input(sequence, charge, energy, fragmentation)).Single();
        Assert.That(p.FragmentAnnotations.Take(5), Is.EqualTo(ions));
        Assert.That(p.FragmentIntensities.Take(5), Is.EqualTo(intensities).Within(1e-4));
    }

    [Test]
    public void Input_OfAModificationPrositWasNotTrainedOn_IsItsAttachmentGroupAndComposition() =>
        Assert.That(PrositInput.Create("PEK[UNIMOD:64]R", 2, 30, true).Atoms.Skip(3 * 12).Take(12),
            Is.EqualTo(new float[] { 7, 5, 2, 4, 1, 1, 3, 1, 2, 1, 1, 1 }), "succinyl, H4C4O3, on lysine's H2N, over a baseline of one");

    [Test]
    public void Input_OfTwoModificationsOnOneResidue_GainsBothCompositionsOnItsAttachmentGroupOnce() =>
        Assert.That(PrositInput.Create("PEK[UNIMOD:2016][UNIMOD:121]R", 2, 30, true).Atoms.Skip(3 * 12).Take(12),
            Is.EqualTo(new float[] { 34, 20, 7, 6, 1, 1, 3, 1, 2, 1, 1, 1 }), "TMTpro (H25C15N3O3) and GG (H6C4N2O2) on lysine's H2N, which is lost once");

    [Test]
    public void Predict_ALabelledUbiquitinRemnant_IsTheLabelThenGgOnItsLysine()
    {
        // TMTpro labelled after digestion labels the remnant's free amine too: one modification in mzLib, two in Koina's notation
        const string remnant = "[Trypsin Digested:TMT18-GG (Ubiquitination Site) on K]", label = "[Multiplex Label:TMT18 on K]";
        string sequence = "[Multiplex Label:TMT18 on X]PEK" + remnant + "AK" + label + "R";
        var p = Predict(Input(sequence, 3)).Single();
        var labelOnly = Predict(Input(sequence.Replace(remnant, label), 3)).Single();
        Assert.That(p.ValidatedFullSequence, Is.EqualTo("[UNIMOD:2016]-PEK[UNIMOD:2016][UNIMOD:121]AK[UNIMOD:2016]R"));
        Assert.That(p.CleanedFullSequence, Is.EqualTo(sequence));
        Assert.That(p.FragmentMZs[p.FragmentAnnotations.IndexOf("b3+1")] - labelOnly.FragmentMZs[labelOnly.FragmentAnnotations.IndexOf("b3+1")],
            Is.EqualTo(114.042927).Within(1e-4), "the GG on the fragments");
        // The network reads ValidatedFullSequence, encoded as Input_OfTwoModificationsOnOneResidue shows. These made-up weights saturate on
        // atom counts this large, so the two predictions' intensities cannot be compared here.
    }

    [Test]
    public void Predict_GivesEachIonItsMz()
    {
        var p = Predict(Input(TmtPhospho)).Single();
        Assert.That(p.FragmentAnnotations, Has.Count.EqualTo(7 * 2 * 2).And.Unique);
        Assert.That(p.FragmentMZs, Has.Count.EqualTo(p.FragmentAnnotations.Count));
        Assert.That(p.FragmentMZs[p.FragmentAnnotations.IndexOf("y1+1")], Is.EqualTo(376.2757).Within(0.001), "K and its TMT");
    }

    [Test]
    public void Predict_KeepsTheOrderAndSaysWhatItRefuses()
    {
        var model = new LocalProsit(_folder);
        var predictions = model.Predict([Input(new string('A', 51)), Input("PEPTIDEK"), Input(Zinc), Input("ELVISK")]);
        Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { false, true, false, true }));
        Assert.That(predictions.Select(p => p.FragmentIntensities?.Count), Is.EqualTo(new int?[] { null, 28, null, 20 }));
        Assert.That(predictions.Select(p => p.Warning is null), Is.EqualTo(new[] { false, true, false, true }));
    }

    [Test]
    public void Predict_APeptideAtSeveralCharges_IsAsIfEachWereAlone()
    {
        FragmentIntensityPredictionInput[] inputs = [Input("PEPTIDEK"), Input("ELVISK"), Input("PEPTIDEK", 3), Input("PEPTIDEK", 2, 20), Input("PEPTIDEK", 2, 30, "CID")];
        var together = Predict(inputs);
        for (int i = 0; i < inputs.Length; i++)
            Assert.That(together[i].FragmentIntensities, Is.EqualTo(Predict(inputs[i]).Single().FragmentIntensities).Within(1e-5));
    }

    [Test]
    public void Predict_UsesTheOtherWeightsOver30Residues()
    {
        string folder = Weights("LocalPrositOver30", 0.6, 0.3);
        var other = new LocalProsit(folder).Predict([Input(FortyResidues[..30]), Input(FortyResidues[..31])]);
        var same = Predict(Input(FortyResidues[..30]), Input(FortyResidues[..31]));
        Directory.Delete(folder, true);
        Assert.That(other[0].FragmentIntensities, Is.EqualTo(same[0].FragmentIntensities));
        Assert.That(other[1].FragmentIntensities, Is.Not.EqualTo(same[1].FragmentIntensities));
    }

    [Test]
    public void Predict_WithoutTheWeights_SaysWhereItLooked() =>
        Assert.That(() => new LocalProsit("nowhere").Predict([Input("PEPTIDEK")]), Throws.TypeOf<FileNotFoundException>().With.Message.Contains("nowhere"));

    [Test]
    public void GenerateLibrarySpectra_TakesALongPeptide()
    {
        var model = new LocalProsit(_folder);
        model.Predict([Input(FortyResidues, 3), Input(TmtPhospho)]);
        var spectra = model.GenerateLibrarySpectraFromPredictions([1.0, 2.0], out _);
        Assert.That(spectra.Select(s => s.Sequence), Is.EqualTo(new[] { FortyResidues, TmtPhospho }));
        Assert.That(spectra[0].MatchedFragmentIons.Max(i => i.NeutralTheoreticalProduct.FragmentNumber), Is.EqualTo(39));
    }
}
