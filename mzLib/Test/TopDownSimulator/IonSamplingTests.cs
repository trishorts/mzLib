using System;
using System.Linq;
using NUnit.Framework;
using TopDownSimulator.Model;

namespace Test.TopDownSimulator;

/// <summary>
/// Ion sampling: each scan's charge state is made of whole ions, each one isotopologue, drawn from its envelope. Real
/// single low-R Orbitrap scans show merged charge states narrower than their envelope, lobed, varying scan to scan, and
/// widening when scans are averaged (CSD results/tof_shape); a smooth envelope gives none of that.
/// </summary>
[TestFixture]
public class IonSamplingTests
{
    private static ProteoformModel Model(double mass, double abundance) => new(
        MonoisotopicMass: mass,
        Abundance: abundance,
        RtProfile: new EmgProfile(Mu: 1.0, Sigma: 0.2, Tau: 0.1),
        ChargeDistribution: new GaussianChargeDistribution(MuZ: 30, SigmaZ: 2));

    private static readonly double[] Times = { 0.9, 1.0, 1.1 };

    private static double[] Grid(double lo, double hi, double step) =>
        Enumerable.Range(0, (int)((hi - lo) / step) + 1).Select(i => lo + i * step).ToArray();

    private static double[] Row(double[,] raster, int s) =>
        Enumerable.Range(0, raster.GetLength(1)).Select(b => raster[s, b]).ToArray();

    [Test]
    public void TheSameSeedDrawsTheSameIonsAndAnotherSeedOthers()
    {
        var models = new[] { Model(28_963.7, 1e4) };
        var width = new ConstantPeakWidth(0.04);
        var grid = Grid(960, 970, 0.005);

        // c = 0.3 charges per unit: about 40 ions in z 30 per scan, so two seeds all but never draw the same ones.
        double[,] Draw(int seed) => new ForwardModel(models, 28, 32, width, ionSampling: new IonSampling(0.3, seed)).Rasterize(Times, grid);

        Assert.That(Row(Draw(1), 1), Is.EqualTo(Row(Draw(1), 1)));
        Assert.That(Row(Draw(1), 1), Is.Not.EqualTo(Row(Draw(2), 1)));
    }

    [Test]
    public void ManyIonsGiveTheSmoothEnvelope()
    {
        var models = new[] { Model(28_963.7, 1e4) };
        var width = new ConstantPeakWidth(0.04);
        var grid = Grid(960, 970, 0.005);

        var smooth = Row(new ForwardModel(models, 28, 32, width).Rasterize(Times, grid), 1);
        var sampled = Row(new ForwardModel(models, 28, 32, width, ionSampling: new IonSampling(1e4, 3)).Rasterize(Times, grid), 1);

        double max = smooth.Max();
        Assert.That(sampled.Zip(smooth, (a, b) => Math.Abs(a - b)).Max(), Is.LessThan(0.02 * max));
    }

    [Test]
    public void FewIonsKeepTheMeanAndSitOnIsotopologues()
    {
        // About 20 ions in the charge state per scan: averaged over many seeds the signal is the smooth envelope's;
        // in one scan every line sits at an isotopologue and carries a whole number of ions.
        var models = new[] { Model(28_963.7, 1e4) };
        var width = new ConstantPeakWidth(0.04);
        var grid = Grid(960, 970, 0.005);
        var smooth = new ForwardModel(models, 28, 32, width).Rasterize(Times, grid);
        double smoothArea = Row(smooth, 1).Sum();
        // Orbitrap signal is proportional to charge: c charges per unit intensity, so z 30 holds c·area/30 ions. Chosen
        // for about 20 ions in this window (z 30 only).
        double c = 20 * 30 / smoothArea / 0.005;

        double meanArea = Enumerable.Range(0, 400)
            .Select(seed => Row(new ForwardModel(models, 28, 32, width, ionSampling: new IonSampling(c, seed)).Rasterize(Times, grid), 1).Sum())
            .Average();
        Assert.That(meanArea, Is.EqualTo(smoothArea).Within(0.05 * smoothArea));

        var one = new ForwardModel(models, 28, 32, width, ionSampling: new IonSampling(c, 11)).Rasterize(Times, grid);
        double ions = Row(one, 1).Sum() * 0.005 * c / 30;
        Assert.That(ions, Is.EqualTo(Math.Round(ions)).Within(0.05)); // whole ions, each worth z/c of area
    }
}
