using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.Random;
using NUnit.Framework;
using StatisticalModels;

namespace Test.StatisticalModels;

/// <summary>
/// The indicator path (<see cref="IndicatorDesign"/>, QuantProject gap DIFFSLOW) against the dense algebra it replaces,
/// which stays reachable as the yardstick (<c>denseYardstick</c>): the same problems fitted both ways in one build must
/// agree to rule 2 of the plan (DIFFSLOW PLAN section 4b, as revised by the user after the first run). Every comparison
/// also asserts that the fast fit really took the indicator path, so a screen that never passed could not make it pass.
/// </summary>
/// <remarks>
/// <para>
/// <b>At one θ</b> (<see cref="NestedMixedModel.CriterionAt"/>) the two algebras' REML criterion and penalised residual sum
/// of squares agree within 1e-12 relative.
/// </para>
/// <para>
/// <b>End to end:</b> REML criterion and σ² 1e-7 relative; design and peptide coefficients 1e-8 absolute; unscaled
/// covariance 5e-6 relative to sqrt(Uᵢᵢ·Uⱼⱼ); Satterthwaite df of each coefficient 1e-5 relative; status, robust converged
/// and fell back identical; robust rounds within 1. The REML criterion is flat at its optimum, so rounding decides where
/// the optimiser stops: the limits were set from the dense code's own reproducibility, which each comparison reports
/// beside it (the dense fit of the same problem with its observations in reverse order).
/// </para>
/// </remarks>
[TestFixture]
[ExcludeFromCodeCoverage]
public class NestedMixedModelIndicatorTests
{
    private static readonly string[] Names = { "intercept", "group" };
    /// <summary>The shipped reweighting round limit (QuantProject ROBUSTSTAB: 1,000).</summary>
    private const int RoundLimit = 1000;

    /// <summary>
    /// A seeded protein: <paramref name="peptides"/> peptides in 8 samples (4 per group); log2 = 20 + peptide + 0.6·group
    /// + sample (and individual) effects + noise, 20% of values missing at random (a peptide keeps at least two), and with
    /// <paramref name="outliers"/> 3% of values raised by 3. Individuals: none (sample intercept); one per sample
    /// (individual intercept); or four, each with one sample in each group (individual and sample within it).
    /// </summary>
    private static NestedMixedModelProblem Simulate(int peptides, RandomStructure structure, bool outliers, int seed,
        int emptyPeptide = -1)
    {
        var rng = new MersenneTwister(seed);
        var normal = new Normal(0, 1, rng);
        const int samples = 8;
        var sampleEffect = Enumerable.Range(0, samples).Select(_ => 0.3 * normal.Sample()).ToArray();
        var individualEffect = Enumerable.Range(0, samples).Select(_ => 0.5 * normal.Sample()).ToArray();
        string? Individual(int s) => structure switch
        {
            RandomStructure.Individual => $"i{s}",
            RandomStructure.IndividualAndSample => $"i{s / 2}",
            _ => null,
        };
        var y = new List<double>();
        var common = new List<double[]>();
        var level = new List<int>();
        var sample = new List<string>();
        var individual = new List<string?>();
        for (int k = 0; k < peptides; k++)
        {
            double peptideEffect = 1.5 * normal.Sample();
            var missing = Enumerable.Range(0, samples).Select(_ => rng.NextDouble() < 0.2).ToArray();
            for (int s = 0; s < 2; s++) missing[(k + s) % samples] = false;
            for (int s = 0; s < samples; s++)
            {
                int group = s % 2;
                int ind = structure == RandomStructure.IndividualAndSample ? s / 2 : s;
                double value = 20 + peptideEffect + 0.6 * group + sampleEffect[s]
                    + (structure == RandomStructure.Sample ? 0 : individualEffect[ind]) + 0.2 * normal.Sample();
                if (outliers && rng.NextDouble() < 0.03) value += 3;
                y.Add(missing[s] || k == emptyPeptide ? double.NaN : value);
                common.Add(new[] { 1.0, group });
                level.Add(k - 1);
                sample.Add($"s{s}");
                individual.Add(Individual(s));
            }
        }
        var x = new double[y.Count, 2];
        var nuisance = peptides > 1 ? new double[y.Count, peptides - 1] : null;
        for (int i = 0; i < y.Count; i++)
        {
            x[i, 0] = common[i][0];
            x[i, 1] = common[i][1];
            if (level[i] >= 0) nuisance![i, level[i]] = 1;
        }
        return new NestedMixedModelProblem(y, x, nuisance, sample, structure == RandomStructure.Sample ? null : individual);
    }

    /// <summary>The problem with its observations in reverse order: the same model, rounded differently.</summary>
    private static NestedMixedModelProblem Reversed(NestedMixedModelProblem p)
    {
        int n = p.Response.Count, c = p.Common.GetLength(1);
        var common = new double[n, c];
        var nuisance = p.Nuisance is null ? null : new double[n, p.Nuisance.GetLength(1)];
        for (int r = 0; r < n; r++)
        {
            int i = n - 1 - r;
            for (int j = 0; j < c; j++) common[r, j] = p.Common[i, j];
            if (nuisance is not null)
                for (int j = 0; j < nuisance.GetLength(1); j++) nuisance[r, j] = p.Nuisance![i, j];
        }
        return new NestedMixedModelProblem(p.Response.Reverse().ToArray(), common, nuisance, p.Sample.Reverse().ToArray(),
            p.Individual?.Reverse().ToArray());
    }

    /// <summary>The largest difference of each compared quantity over a set of comparisons, for the PR's report.</summary>
    private sealed class Largest
    {
        public double Criterion, Sigma2, Coefficient, Unscaled, Df;
        public int Rounds;

        public void Update(Largest o)
        {
            Criterion = Math.Max(Criterion, o.Criterion);
            Sigma2 = Math.Max(Sigma2, o.Sigma2);
            Coefficient = Math.Max(Coefficient, o.Coefficient);
            Unscaled = Math.Max(Unscaled, o.Unscaled);
            Df = Math.Max(Df, o.Df);
            Rounds = Math.Max(Rounds, o.Rounds);
        }

        public override string ToString() => string.Create(CultureInfo.InvariantCulture,
            $"REML {Criterion:E2} rel; sigma2 {Sigma2:E2} rel; coefficients {Coefficient:E2} abs; unscaled {Unscaled:E2} rel; " +
            $"df {Df:E2} rel; robust rounds {Rounds}");
    }

    private static double Relative(double a, double b) => Math.Abs(a - b) / Math.Max(Math.Abs(b), double.Epsilon);

    /// <summary>
    /// Fits <paramref name="problems"/> both ways and asserts they agree; returns the largest differences, and the dense
    /// code's own differences when the same problems are given with their observations reversed.
    /// </summary>
    private static (Largest Fast, Largest DenseReversed) AssertSameFits(IReadOnlyList<NestedMixedModelProblem> problems, bool robust,
        bool estimableOnly = false)
    {
        var fast = NestedMixedModel.Fit(problems, Names, 1, robust, RoundLimit, estimableOnly);
        var dense = NestedMixedModel.Fit(problems, Names, 1, robust, RoundLimit, estimableOnly, denseYardstick: true);
        var reversed = NestedMixedModel.Fit(problems.Select(Reversed).ToList(), Names, 1, robust, RoundLimit, estimableOnly,
            denseYardstick: true);
        return (Compare(fast, dense, problems.Count, assert: true), Compare(reversed, dense, problems.Count, assert: false));
    }

    /// <summary>The differences of <paramref name="fit"/> from <paramref name="dense"/>, asserted to rule 2 when asked.</summary>
    private static Largest Compare(NestedMixedModelFit fit, NestedMixedModelFit dense, int features, bool assert, int? common = null)
    {
        var fast = fit;
        var largest = new Largest();
        int p = common ?? Names.Length;
        void That(double value, double limit, string what)
        {
            if (assert) Assert.That(value, Is.LessThanOrEqualTo(limit), what);
        }
        for (int f = 0; f < features; f++)
        {
            Assert.That(dense.IndicatorPathValues[f], Is.False, "the yardstick must take the dense path");
            if (!assert)
            {
                if (dense.Status[f] != FeatureFitStatus.Fitted || fast.Status[f] != FeatureFitStatus.Fitted) continue;
            }
            if (assert)
            {
                Assert.That(fast.Status[f], Is.EqualTo(dense.Status[f]), $"feature {f}: status");
                Assert.That(fast.RobustConverged[f], Is.EqualTo(dense.RobustConverged[f]), $"feature {f}: robust converged");
                Assert.That(fast.RobustFellBack[f], Is.EqualTo(dense.RobustFellBack[f]), $"feature {f}: robust fell back");
                // ROBUSTSTAB's rules are the same on both paths: the random structure (a term left out at w <= 0), the
                // within-level df, no reweighting at w <= 4, and a degenerate settled point falling back.
                Assert.That(fast.Structure[f], Is.EqualTo(dense.Structure[f]), $"feature {f}: random structure");
                Assert.That(fast.WithinLevelDf[f], Is.EqualTo(dense.WithinLevelDf[f]), $"feature {f}: within-level df");
                Assert.That(fast.TermLeftOutAtWithinLevelDf[f], Is.EqualTo(dense.TermLeftOutAtWithinLevelDf[f]), $"feature {f}: term left out");
                Assert.That(fast.RobustApplied[f], Is.EqualTo(dense.RobustApplied[f]), $"feature {f}: reweighted");
                Assert.That(fast.RobustDegenerate[f], Is.EqualTo(dense.RobustDegenerate[f]), $"feature {f}: degenerate point");
                Assert.That(fast.RobustAtNoiseFloor[f], Is.EqualTo(dense.RobustAtNoiseFloor[f]), $"feature {f}: at its noise floor");
            }
            int rounds = Math.Abs(fast.RobustIterations[f] - dense.RobustIterations[f]);
            That(rounds, 1, $"feature {f}: robust rounds");
            largest.Rounds = Math.Max(largest.Rounds, rounds);
            if (dense.Status[f] != FeatureFitStatus.Fitted) continue;
            if (assert)
                Assert.That(fast.IndicatorPathValues[f], Is.True, $"feature {f}: the fast fit did not take the indicator path");

            double c = Relative(fast.RemlCriterion[f], dense.RemlCriterion[f]);
            double s = Relative(fast.ResidualVariance[f], dense.ResidualVariance[f]);
            That(c, 1e-7, $"feature {f}: REML criterion");
            That(s, 1e-7, $"feature {f}: sigma2");
            largest.Criterion = Math.Max(largest.Criterion, c);
            largest.Sigma2 = Math.Max(largest.Sigma2, s);

            var fastCoefficients = Enumerable.Range(0, p).Select(i => fast.Coefficient(f, i)).Concat(fast.NuisanceCoefficients(f)!).ToArray();
            var denseCoefficients = Enumerable.Range(0, p).Select(i => dense.Coefficient(f, i)).Concat(dense.NuisanceCoefficients(f)!).ToArray();
            Assert.That(fastCoefficients.Length, Is.EqualTo(denseCoefficients.Length));
            for (int i = 0; i < fastCoefficients.Length; i++)
            {
                double d = Math.Abs(fastCoefficients[i] - denseCoefficients[i]);
                That(d, 1e-8, $"feature {f}: coefficient {i}");
                largest.Coefficient = Math.Max(largest.Coefficient, d);
            }
            for (int i = 0; i < p; i++)
                for (int j = 0; j < p; j++)
                {
                    double scale = Math.Sqrt(dense.UnscaledCovariance(f, i, i) * dense.UnscaledCovariance(f, j, j));
                    double d = Math.Abs(fast.UnscaledCovariance(f, i, j) - dense.UnscaledCovariance(f, i, j)) / scale;
                    That(d, 5e-6, $"feature {f}: unscaled covariance [{i},{j}]");
                    largest.Unscaled = Math.Max(largest.Unscaled, d);
                }
            for (int i = 0; i < p; i++)
            {
                var unit = Enumerable.Range(0, p).Select(j => j == i ? 1.0 : 0.0).ToArray();
                double d = Relative(fast.SatterthwaiteDf(f, unit), dense.SatterthwaiteDf(f, unit));
                That(d, 1e-5, $"feature {f}: Satterthwaite df of coefficient {i}");
                largest.Df = Math.Max(largest.Df, d);
            }
        }
        return largest;
    }

    private static IEnumerable<TestCaseData> Cases(params int[] sizes)
    {
        foreach (int peptides in sizes)
            foreach (var structure in new[] { RandomStructure.Sample, RandomStructure.Individual, RandomStructure.IndividualAndSample })
                foreach (bool robust in new[] { false, true })
                    yield return new TestCaseData(peptides, structure, robust);
    }

    // The 60-peptide paired robust case takes half a minute on the dense yardstick, so it runs with the large ones.
    private static bool Slow(TestCaseData c) =>
        (int)c.Arguments[0]! == 60 && (RandomStructure)c.Arguments[1]! == RandomStructure.IndividualAndSample && (bool)c.Arguments[2]!;
    private static IEnumerable<TestCaseData> RequiredCases() => Cases(20, 60).Where(c => !Slow(c));
    private static IEnumerable<TestCaseData> LargeCases() => Cases(60).Where(Slow).Concat(Cases(200, 1000));

    [TestCaseSource(nameof(RequiredCases))]
    public void TheIndicatorPathEqualsTheDenseYardstick(int peptides, RandomStructure structure, bool robust)
    {
        var problems = Enumerable.Range(0, 3).Select(seed => Simulate(peptides, structure, robust, 1000 * peptides + seed)).ToList();
        var (fast, reversed) = AssertSameFits(problems, robust);
        TestContext.Out.WriteLine($"RULE2\t{peptides}\t{structure}\t{robust}\tfast vs dense: {fast}\tdense reversed vs dense: {reversed}");
    }

    /// <summary>The plan's 200- and 1,000-peptide problems: minutes on the dense yardstick, so run on demand and reported.</summary>
    [Explicit("The dense yardstick takes minutes at these sizes; run by hand, reported in the PR.")]
    [TestCaseSource(nameof(LargeCases))]
    public void TheIndicatorPathEqualsTheDenseYardstickOnLargeProteins(int peptides, RandomStructure structure, bool robust)
    {
        var (fast, reversed) = AssertSameFits(new[] { Simulate(peptides, structure, robust, 1000 * peptides) }, robust);
        TestContext.Out.WriteLine($"RULE2\t{peptides}\t{structure}\t{robust}\tfast vs dense: {fast}\tdense reversed vs dense: {reversed}");
    }

    /// <summary>
    /// Rule 2 part 1: at one θ the indicator algebra gives the dense algebra's REML criterion and penalised residual sum of
    /// squares within 1e-12 relative. θ is taken at, below and above the dense fit's optimum, and at 0.
    /// </summary>
    [TestCaseSource(nameof(RequiredCases))]
    public void AtOneThetaTheIndicatorAlgebraEqualsTheDenseAlgebra(int peptides, RandomStructure structure, bool robust)
    {
        var problem = Simulate(peptides, structure, robust, 1000 * peptides);
        var dense = NestedMixedModel.Fit(new[] { problem }, Names, 1, false, RoundLimit, denseYardstick: true);
        Assert.That(dense.Status[0], Is.EqualTo(FeatureFitStatus.Fitted));
        double s2 = dense.ResidualVariance[0];
        var optimum = structure switch
        {
            RandomStructure.Sample => new[] { Math.Sqrt(dense.SampleVariance[0] / s2) },
            RandomStructure.Individual => new[] { Math.Sqrt(dense.IndividualVariance[0] / s2) },
            _ => new[] { Math.Sqrt(dense.IndividualVariance[0] / s2), Math.Sqrt(dense.SampleVariance[0] / s2) },
        };
        double largest = 0;
        foreach (double scale in new[] { 0.0, 0.5, 1.0, 2.0 })
        {
            var theta = optimum.Select(t => scale * t).ToArray();
            var a = NestedMixedModel.CriterionAt(problem, Names.Length, theta, denseYardstick: false);
            var b = NestedMixedModel.CriterionAt(problem, Names.Length, theta, denseYardstick: true);
            Assert.That(a, Is.Not.Null);
            Assert.That(b, Is.Not.Null);
            Assert.That(a!.Value.Indicator, Is.True, "the indicator algebra was not used");
            Assert.That(b!.Value.Indicator, Is.False, "the dense algebra was not used");
            double dc = Relative(a.Value.Criterion, b.Value.Criterion), dr = Relative(a.Value.R2, b.Value.R2);
            Assert.That(dc, Is.LessThanOrEqualTo(1e-12), $"criterion at theta x {scale}");
            Assert.That(dr, Is.LessThanOrEqualTo(1e-12), $"r2 at theta x {scale}");
            largest = Math.Max(largest, Math.Max(dc, dr));
        }
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
            $"THETA\t{peptides}\t{structure}\t{robust}\tlargest criterion or r2 difference {largest:E2}"));
    }

    [Test]
    public void APeptideWithEveryValueMissingIsRankDeficientOnBothPaths()
    {
        // Its column is all zero among the observed rows: the dense test refuses it, and so must the screen, without the
        // dense matrix ever being formed.
        var problems = new[] { Simulate(12, RandomStructure.Sample, false, 7, emptyPeptide: 5) };
        var fast = NestedMixedModel.Fit(problems, Names, 1, false, RoundLimit);
        var dense = NestedMixedModel.Fit(problems, Names, 1, false, RoundLimit, denseYardstick: true);
        Assert.That(dense.Status[0], Is.EqualTo(FeatureFitStatus.RankDeficient));
        Assert.That(fast.Status[0], Is.EqualTo(FeatureFitStatus.RankDeficient));
    }

    [Test]
    public void WithOnlyEstimableTermsASinglePeptideAndAPairedDesignAgreeToo()
    {
        // No nuisance column at all (one peptide), and a structure reduced to fewer random terms (ruling 16).
        var single = Simulate(1, RandomStructure.IndividualAndSample, false, 11);
        var paired = Simulate(15, RandomStructure.IndividualAndSample, false, 12);
        AssertSameFits(new[] { single, paired }, robust: false, estimableOnly: true);
        AssertSameFits(new[] { single, paired }, robust: true, estimableOnly: true);
    }

    /// <summary>PXD005035's titin, 400 of its peptides in one 3 v 3 null comparison (PROVENANCE_diffslow_titin.txt).</summary>
    private static NestedMixedModelProblem Titin()
    {
        string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "StatisticalModels", "ReferenceData",
            "pxd005035_titin400_null00.tsv");
        var rows = File.ReadAllLines(path).Skip(1).Where(l => l.Length > 0).Select(l => l.Split('\t')).ToList();
        var common = new double[rows.Count, 2];
        for (int i = 0; i < rows.Count; i++)
        {
            common[i, 0] = 1;
            common[i, 1] = rows[i][2] == "A" ? 1 : 0;
        }
        return NestedMixedModelProblem.FromNuisanceLabels(rows.Select(r => double.Parse(r[3], CultureInfo.InvariantCulture)).ToArray(),
            common, rows.Select(r => r[0]).ToArray(), rows.Select(r => r[1]).ToArray(), null);
    }

    [Test]
    public void OnTitinTheIndicatorPathEqualsTheDenseYardstick()
    {
        var (fast, reversed) = AssertSameFits(new[] { Titin() }, robust: false);
        TestContext.Out.WriteLine($"RULE2\ttitin400\tSample\tFalse\tfast vs dense: {fast}\tdense reversed vs dense: {reversed}");
    }

    /// <summary>
    /// ROBUSTSTAB's rules on the indicator path: RobustStabilityTests' 16 runner problems, fitted robustly with only
    /// estimable terms as the runner fits them, take every decision the dense yardstick takes (structure, within-level
    /// df, a term left out, reweighted, settled, degenerate, fell back): seven least-squares fits at w &lt;= 0 (six not
    /// reweighted), two slow reweightings and seven that settle on a degenerate point and fall back. Their numbers are held
    /// to ROBUSTSTAB's row-order limits, not rule 2's: on the degenerate ones the dense yardstick against itself, rows
    /// reversed, is up to 10 rounds and 9.5e-8 in σ² apart (P84089), so the two algebras cannot be held tighter. Rounds are
    /// compared only for fits that did not fall back.
    /// </summary>
    [TestCase("Q9HAD4")]
    [TestCase("Q9BSJ6")]
    [TestCase("Q92544")]
    [TestCase("Q8BPE4")]
    [TestCase("Q6L8Q7")]
    [TestCase("Q9H0H0")]
    [TestCase("Q6P566")]
    [TestCase("Q15323")]
    [TestCase("P50990")]
    [TestCase("Q9JJA4")]
    [TestCase("O88876")]
    [TestCase("Q64735")]
    [TestCase("Q3UTJ2-2")]
    [TestCase("A7RDN6")]
    [TestCase("P84089")]
    [TestCase("Q3TVA9")]
    public void OnTheRobustStabilityProblemsTheIndicatorPathEqualsTheDenseYardstick(string feature)
    {
        var (problem, common) = RobustStabilityTests.Load(feature, reverse: false);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var fast = NestedMixedModel.Fit(new[] { problem }, names, 1, true, RoundLimit, estimableRandomTermsOnly: true);
        var dense = NestedMixedModel.Fit(new[] { problem }, names, 1, true, RoundLimit, estimableRandomTermsOnly: true,
            denseYardstick: true);
        Assert.That(fast.IndicatorPathValues[0], Is.True, "the fast fit takes the indicator path");
        Assert.That(fast.Status[0], Is.EqualTo(dense.Status[0]), "status");
        Assert.That(fast.Structure[0], Is.EqualTo(dense.Structure[0]), "random structure");
        Assert.That(fast.WithinLevelDf[0], Is.EqualTo(dense.WithinLevelDf[0]), "within-level df");
        Assert.That(fast.TermLeftOutAtWithinLevelDf[0], Is.EqualTo(dense.TermLeftOutAtWithinLevelDf[0]), "term left out");
        Assert.That(fast.RobustApplied[0], Is.EqualTo(dense.RobustApplied[0]), "reweighted");
        Assert.That(fast.RobustConverged[0], Is.EqualTo(dense.RobustConverged[0]), "settled");
        Assert.That(fast.RobustDegenerate[0], Is.EqualTo(dense.RobustDegenerate[0]), "degenerate point");
        Assert.That(fast.RobustFellBack[0], Is.EqualTo(dense.RobustFellBack[0]), "fell back");
        Assert.That(fast.RobustAtNoiseFloor[0], Is.EqualTo(dense.RobustAtNoiseFloor[0]), "at its noise floor");
        var largest = Compare(fast, dense, 1, assert: false, common);
        if (dense.RobustFellBack[0] != true) Assert.That(largest.Rounds, Is.LessThanOrEqualTo(1), "robust rounds");
        Assert.That(largest.Coefficient, Is.LessThanOrEqualTo(1e-7), "coefficients");
        Assert.That(largest.Sigma2, Is.LessThanOrEqualTo(1e-4), "sigma2");
        Assert.That(largest.Unscaled, Is.LessThanOrEqualTo(1e-4), "unscaled covariance");
        Assert.That(largest.Df, Is.LessThanOrEqualTo(1e-4), "Satterthwaite df");
        TestContext.Out.WriteLine($"ROBUSTSTAB	{feature}	fast vs dense: {largest}");
    }

    /// <summary>
    /// ROBUSTSTAB's noise-floor rule (ruled 2026-12-02) on the indicator path: SIM1884 (<c>robuststab_SIM1884.tsv</c>), whose
    /// weights stall at a floor of 1e-7 to 7e-7 per round, above the 1e-8 test, settles on both paths in each of
    /// RobustStabilityTests' four row orders, with every other decision identical and its numbers within the limits above.
    /// Which test settles it is rounding's choice, between the paths as between row orders: a round that dips below 1e-8
    /// before the limit, or else the noise floor at the limit. So its rounds and <see cref="NestedMixedModelFit.RobustAtNoiseFloor"/>
    /// are not compared between the paths (in the written order the fast path settles at round 877 and the dense at its floor;
    /// reversed, the other way round); each path must be at its noise floor exactly when it reached the limit.
    /// </summary>
    [TestCase("written")]
    [TestCase("reversed")]
    [TestCase("perm1")]
    [TestCase("perm2")]
    public void OnAFitAtItsNoiseFloorTheIndicatorPathSettlesAsTheDenseYardstickDoes(string order)
    {
        var (problem, common) = RobustStabilityTests.Load("SIM1884", order);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var fast = NestedMixedModel.Fit(new[] { problem }, names, 1, true, RoundLimit, estimableRandomTermsOnly: true);
        var dense = NestedMixedModel.Fit(new[] { problem }, names, 1, true, RoundLimit, estimableRandomTermsOnly: true,
            denseYardstick: true);
        Assert.That(fast.IndicatorPathValues[0], Is.True, "the fast fit takes the indicator path");
        foreach (var (fit, path) in new[] { (fast, "fast"), (dense, "dense") })
        {
            Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted), path);
            Assert.That(fit.RobustApplied[0], Is.True, path + ": reweighted");
            Assert.That(fit.RobustConverged[0], Is.True, path + ": settled");
            Assert.That(fit.RobustFellBack[0], Is.False, path + ": fell back");
            Assert.That(fit.RobustDegenerate[0], Is.False, path + ": degenerate point");
            Assert.That(fit.RobustAtNoiseFloor[0], Is.EqualTo(fit.RobustIterations[0] == RoundLimit), path + ": at its noise floor");
        }
        Assert.That(fast.Structure[0], Is.EqualTo(dense.Structure[0]), "random structure");
        Assert.That(fast.WithinLevelDf[0], Is.EqualTo(dense.WithinLevelDf[0]), "within-level df");
        Assert.That(fast.TermLeftOutAtWithinLevelDf[0], Is.EqualTo(dense.TermLeftOutAtWithinLevelDf[0]), "term left out");
        var largest = Compare(fast, dense, 1, assert: false, common);
        Assert.That(largest.Coefficient, Is.LessThanOrEqualTo(1e-7), "coefficients");
        Assert.That(largest.Sigma2, Is.LessThanOrEqualTo(1e-4), "sigma2");
        Assert.That(largest.Unscaled, Is.LessThanOrEqualTo(1e-4), "unscaled covariance");
        Assert.That(largest.Df, Is.LessThanOrEqualTo(1e-4), "Satterthwaite df");
        TestContext.Out.WriteLine($"ROBUSTSTAB\tSIM1884 {order}\tfast {fast.RobustIterations[0]} rounds (floor {fast.RobustAtNoiseFloor[0]}), " +
            $"dense {dense.RobustIterations[0]} (floor {dense.RobustAtNoiseFloor[0]})\tfast vs dense: {largest}");
    }

    [Explicit("The robust dense yardstick on 400 peptides takes minutes; run by hand, reported in the PR.")]
    [Test]
    public void OnTitinTheRobustIndicatorPathEqualsTheDenseYardstick()
    {
        var (fast, reversed) = AssertSameFits(new[] { Titin() }, robust: true);
        TestContext.Out.WriteLine($"RULE2\ttitin400\tSample\tTrue\tfast vs dense: {fast}\tdense reversed vs dense: {reversed}");
    }

    private static IEnumerable<TestCaseData> ScreenCases()
    {
        // Full rank; one group seen only through one peptide that is seen in no other group (the group and the peptide
        // are confounded: exactly rank deficient); a covariate equal to a peptide's indicator plus noise of 1e-9 (deficient
        // by the dense test's 1e-7) or of 1e-5 (full by the dense test, but too close for the screen, which defers); and a
        // peptide with no observation.
        yield return new TestCaseData("full", true, "Full");
        yield return new TestCaseData("group seen through one peptide", false, "Unclear");
        yield return new TestCaseData("nearly deficient", false, "Unclear");
        yield return new TestCaseData("nearly full", true, "Unclear");
        yield return new TestCaseData("empty column", false, "EmptyColumn");
    }

    /// <summary>A design for the screen: 6 samples, 2 groups, 10 peptides, built to the named case.</summary>
    private static (double[,] Common, int[] Level, int Levels) ScreenDesign(string kind)
    {
        var rng = new MersenneTwister(42);
        var common = new List<double[]>();
        var level = new List<int>();
        const int levels = 9;
        for (int k = 0; k <= levels; k++)
            for (int s = 0; s < 6; s++)
            {
                int group = s % 2;
                if (kind == "group seen through one peptide" && (group == 1) != (k == 3)) continue;
                if (kind == "empty column" && k == 4) continue;
                double covariate = kind switch
                {
                    "nearly deficient" => (k == 6 ? 1 : 0) + 1e-9 * rng.NextDouble(),
                    "nearly full" => (k == 6 ? 1 : 0) + 1e-5 * rng.NextDouble(),
                    _ => rng.NextDouble(),
                };
                common.Add(new[] { 1.0, group, covariate });
                level.Add(k - 1);
            }
        var x = new double[common.Count, 3];
        for (int i = 0; i < common.Count; i++)
            for (int j = 0; j < 3; j++) x[i, j] = common[i][j];
        return (x, level.ToArray(), levels);
    }

    [TestCaseSource(nameof(ScreenCases))]
    public void TheRankScreenPassesOnlyWhatTheDenseTestPasses(string kind, bool denseFull, string expected)
    {
        var (common, level, levels) = ScreenDesign(kind);
        var dense = new double[level.Length, common.GetLength(1) + levels];
        for (int i = 0; i < level.Length; i++)
        {
            for (int j = 0; j < common.GetLength(1); j++) dense[i, j] = common[i, j];
            if (level[i] >= 0) dense[i, common.GetLength(1) + level[i]] = 1;
        }
        Assert.That(LinearModel.HasFullColumnRank(dense), Is.EqualTo(denseFull), "the case is not what it claims to be");
        Assert.That(IndicatorDesign.Screen(common, level, levels).ToString(), Is.EqualTo(expected));
    }

    [Test]
    public void ColumnsThatAreNotAnIndicatorBlockAreNotTreatedAsOne()
    {
        Assert.That(IndicatorDesign.TryLevels(new double[,] { { 1, 0 }, { 0, 1 }, { 0, 0 } }, null, out var level), Is.True);
        Assert.That(level, Is.EqualTo(new[] { 0, 1, -1 }));
        Assert.That(IndicatorDesign.TryLevels(new double[,] { { 1, 1 }, { 0, 0 } }, null, out _), Is.False, "two 1s in a row");
        Assert.That(IndicatorDesign.TryLevels(new double[,] { { 0.5, 0 }, { 0, 1 } }, null, out _), Is.False, "an entry not 0 or 1");
        Assert.That(IndicatorDesign.TryLevels(null, new[] { 0, 2 }, out level), Is.True);
        Assert.That(level, Is.EqualTo(new[] { -1, -1 }));
    }
}
