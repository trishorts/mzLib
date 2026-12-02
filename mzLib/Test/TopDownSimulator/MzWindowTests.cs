using System;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// An instrument records only its scan window. Without one, the profile grid spans every isotopologue of every charge
/// state of every species: a 50 kDa protein at z = 1 alone extends it to m/z 50,000, which makes mixtures of proteins of
/// different sizes impractical to render. With a window, the grid stops at its edges and the values inside are unchanged.
/// </summary>
[TestFixture]
public class MzWindowTests
{
    private static readonly IPeakWidthModel R17k = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 17_500 / OrbitrapPeakWidth.FwhmPerSigma);

    private static ProteoformModel Model(double mass, double muZ) =>
        new(mass, 1.0e7, new EmgProfile(Mu: 20.0, Sigma: 0.2, Tau: 0.01), new GaussianChargeDistribution(muZ, 3), "A");

    [Test]
    public void WindowedGridStaysInsideTheWindow_AndAgreesWithTheFullGridThere()
    {
        var models = new[] { Model(12_000, 12) };
        var window = new MzRange(900, 1100);
        var full = new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, pointsPerSigma: 5);
        var cut = new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, pointsPerSigma: 5, mzWindow: window);

        Assert.That(cut.MzGrid.First(), Is.GreaterThanOrEqualTo(900));
        Assert.That(cut.MzGrid.Last(), Is.LessThanOrEqualTo(1100));
        Assert.That(cut.MzGrid.Length, Is.LessThan(full.MzGrid.Length));

        // Every windowed grid value is the forward model at that point.
        var model = new ForwardModel(models, 8, 16, R17k);
        for (int b = 0; b < cut.MzGrid.Length; b += 7)
        {
            double expected = model.Evaluate(20.0, cut.MzGrid[b]);
            Assert.That(cut.Intensities[0, b], Is.EqualTo(expected).Within(1e-9 * (1 + expected)), $"m/z {cut.MzGrid[b]}");
        }
    }

    [Test]
    public void ProteinsOfVeryDifferentSizesRenderTogetherInsideAWindow()
    {
        // 3 kDa and 50 kDa share charges 1–100; without a window the grid would reach m/z 50,000.
        var models = new[] { Model(3_000, 3), Model(50_000, 45) };
        var picked = ProfileCentroider.SimulatePicked(models, 1, 100, R17k, new[] { 20.0 }, pointsPerSigma: 4,
            mzWindow: new MzRange(500, 3000));

        Assert.That(picked.Profile.MzGrid.First(), Is.GreaterThanOrEqualTo(500));
        Assert.That(picked.Profile.MzGrid.Last(), Is.LessThanOrEqualTo(3000));
        var dominant = picked.Labels.Where(l => l.Contributors.Count > 0).Select(l => l.Contributors[0].ProteoformIndex).Distinct().ToList();
        Assert.That(dominant, Is.EquivalentTo(new[] { 0, 1 }), "both proteins must appear in the window");
    }

    [Test]
    public void AWindowThatMissesEverySpeciesIsAnError()
    {
        var models = new[] { Model(12_000, 12) };
        Assert.Throws<InvalidOperationException>(() =>
            new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, mzWindow: new MzRange(5000, 6000)));
    }
}
