#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;

namespace TopDownSimulator.Model;

/// <summary>
/// Evaluates the top-down MS1 forward model
/// I(t, mz) = Σ_p A_p · g_p(t) · Σ_z f_p(z) · φ(b; M_p, z, σ_m)
/// for a set of proteoforms on a caller-supplied (scanTime × m/z) grid.
/// </summary>
public sealed class ForwardModel
{
    private const double EvaluationWindowInSigmas = 6.0;
    private const double MinimumContributionWeight = 1e-18;

    private readonly IReadOnlyList<(ProteoformModel Model, IsotopeEnvelopeKernel Kernel)> _species;
    private readonly int _minCharge;
    private readonly int _maxCharge;
    private readonly IPeakWidthModel _widthModel;
    private readonly ChargeStateCoalescence? _coalescence;
    private readonly IonSampling? _ionSampling;

    // Per species, per charge (index z − minCharge): the coalesced peak (μ, σ) when coalescence applies, else null.
    private readonly (double Mu, double Sigma)?[][] _coalescedPeaks;

    /// <param name="coalescence">When given, charge states whose isotopologues merge under the instrument width are
    /// rendered as one peak at the envelope mean (<see cref="ChargeStateCoalescence"/>); otherwise, and for every other
    /// charge state, the isotopologue sum is used.</param>
    /// <param name="ionSampling">When given, <see cref="Rasterize"/> draws each scan's charge states from whole ions
    /// (<see cref="IonSampling"/>); <see cref="Evaluate"/> stays the expectation.</param>
    public ForwardModel(IEnumerable<ProteoformModel> proteoforms, int minCharge, int maxCharge, IPeakWidthModel widthModel,
        ChargeStateCoalescence? coalescence = null, IonSampling? ionSampling = null)
    {
        _ionSampling = ionSampling;
        if (minCharge < 1 || maxCharge < minCharge)
            throw new ArgumentException("Charge range must satisfy 1 ≤ minCharge ≤ maxCharge.");

        _species = proteoforms
            .Select(p => (p, new IsotopeEnvelopeKernel(p.MonoisotopicMass)))
            .ToList();
        _minCharge = minCharge;
        _maxCharge = maxCharge;
        _widthModel = widthModel ?? throw new ArgumentNullException(nameof(widthModel));
        _coalescence = coalescence;
        _coalescedPeaks = _species
            .Select(sp => Enumerable.Range(minCharge, maxCharge - minCharge + 1)
                .Select(z => coalescence != null && coalescence.Applies(sp.Kernel, z, _widthModel)
                    ? coalescence.Peak(sp.Kernel, z, _widthModel, sp.Model.CoalescenceWidthFactor)
                    : ((double Mu, double Sigma)?)null)
                .ToArray())
            .ToArray();
    }

    public ForwardModel(IEnumerable<ProteoformModel> proteoforms, int minCharge, int maxCharge, double sigmaMz)
        : this(proteoforms, minCharge, maxCharge, new ConstantPeakWidth(sigmaMz))
    {
    }

    /// <summary>The width law every peak in this model is rendered under.</summary>
    public IPeakWidthModel WidthModel => _widthModel;

    /// <summary>The charge-state coalescence option, or null when every charge state is an isotopologue sum.</summary>
    public ChargeStateCoalescence? Coalescence => _coalescence;

    /// <summary>
    /// Evaluate the forward model at a single (t, mz) point.
    /// </summary>
    public double Evaluate(double t, double mz)
    {
        double total = 0;
        for (int p = 0; p < _species.Count; p++)
        {
            var (model, kernel) = _species[p];
            double rt = model.RtProfile.Evaluate(t);
            if (rt <= 0) continue;

            double chargeSum = 0;
            for (int z = _minCharge; z <= _maxCharge; z++)
            {
                double fz = model.ChargeDistribution.Evaluate(z);
                if (fz <= 0) continue;
                var peak = _coalescedPeaks[p][z - _minCharge];
                chargeSum += fz * (peak is { } c
                    ? ChargeStateCoalescence.Evaluate(mz, c.Mu, c.Sigma)
                    : kernel.Evaluate(mz, z, _widthModel));
            }
            total += model.Abundance * rt * chargeSum;
        }
        return total;
    }

    /// <summary>
    /// Rasterize the forward model onto a rectangular grid.
    /// Returns a [scan, mz] intensity array.
    /// </summary>
    /// <remarks>
    /// The envelope shape does not depend on scan time, so the kernel is evaluated once per
    /// (species, charge) across that envelope's m/z span and then scaled per scan, rather than
    /// re-evaluated for every scan. For any given output cell the (species, charge) terms are still
    /// accumulated in the same order as a scan-outer loop would, so the result is unchanged.
    /// </remarks>
    public double[,] Rasterize(double[] scanTimes, double[] mzGrid)
    {
        var result = new double[scanTimes.Length, mzGrid.Length];

        var rtScaledAbundances = new double[scanTimes.Length];
        double[] kernelValues = Array.Empty<double>();

        for (int p = 0; p < _species.Count; p++)
        {
            var (model, kernel) = _species[p];
            bool anyScanContributes = false;
            for (int s = 0; s < scanTimes.Length; s++)
            {
                double rt = model.RtProfile.Evaluate(scanTimes[s]);
                double scaled = rt > 0 ? model.Abundance * rt : 0;
                rtScaledAbundances[s] = scaled;
                anyScanContributes |= scaled > MinimumContributionWeight;
            }

            if (!anyScanContributes)
                continue;

            for (int z = _minCharge; z <= _maxCharge; z++)
            {
                double fz = model.ChargeDistribution.Evaluate(z);
                if (fz <= 0)
                    continue;

                var coalesced = _coalescedPeaks[p][z - _minCharge];
                var (minMz, maxMz) = coalesced is { } cp ? (cp.Mu, cp.Mu) : kernel.GetMzBounds(z);
                if (!double.IsFinite(minMz) || !double.IsFinite(maxMz))
                    continue;

                // Padding is per (species, charge) rather than hoisted, because under an
                // m/z-dependent width law the envelope at charge 6 and the one at charge 40 sit at
                // very different m/z and need very different tails. Taking the widest σ over the
                // envelope's own span keeps the window conservative at both ends.
                // A coalesced charge state is one peak, padded by its own σ.
                double mzPadding = EvaluationWindowInSigmas *
                    (coalesced is { } cs ? cs.Sigma : _widthModel.MaxSigmaOver(minMz, maxMz));
                int start = LowerBound(mzGrid, minMz - mzPadding);
                int endExclusive = UpperBound(mzGrid, maxMz + mzPadding);
                int span = endExclusive - start;
                if (span <= 0)
                    continue;

                if (_ionSampling is { } sampling)
                {
                    RasterizeSampled(result, sampling, p, kernel, z, fz, coalesced, rtScaledAbundances, mzGrid, start, span);
                    continue;
                }

                if (kernelValues.Length < span)
                    kernelValues = new double[span];

                for (int b = 0; b < span; b++)
                    kernelValues[b] = coalesced is { } ce
                        ? ChargeStateCoalescence.Evaluate(mzGrid[start + b], ce.Mu, ce.Sigma)
                        : kernel.Evaluate(mzGrid[start + b], z, _widthModel);

                for (int s = 0; s < scanTimes.Length; s++)
                {
                    double weight = rtScaledAbundances[s] * fz;
                    if (rtScaledAbundances[s] <= MinimumContributionWeight || weight <= MinimumContributionWeight)
                        continue;

                    for (int b = 0; b < span; b++)
                        result[s, start + b] += weight * kernelValues[b];
                }
            }
        }
        return result;
    }

    /// <summary>One (species, charge) drawn from whole ions in every scan: each isotopologue line holds
    /// n ~ Poisson(k · expected area) ions, k = c/z, and is drawn at n/k; a coalesced charge state keeps its one peak,
    /// scaled to a Poisson total.</summary>
    private void RasterizeSampled(double[,] result, IonSampling sampling, int species, IsotopeEnvelopeKernel kernel, int z,
        double fz, (double Mu, double Sigma)? coalesced, double[] rtScaledAbundances, double[] mzGrid, int start, int span)
    {
        double k = sampling.IonsPerUnitIntensity(z);
        var weights = new double[kernel.IsotopologueCount];
        for (int s = 0; s < rtScaledAbundances.Length; s++)
        {
            double weight = rtScaledAbundances[s] * fz;
            if (rtScaledAbundances[s] <= MinimumContributionWeight || weight <= MinimumContributionWeight)
                continue;
            var rng = sampling.StreamFor(species, z, s);
            if (coalesced is { } c)
            {
                double total = IonSampling.Poisson(rng, k * weight) / k;
                if (total == 0) continue;
                for (int b = 0; b < span; b++)
                    result[s, start + b] += total * ChargeStateCoalescence.Evaluate(mzGrid[start + b], c.Mu, c.Sigma);
                continue;
            }
            bool any = false;
            for (int i = 0; i < weights.Length; i++)
            {
                weights[i] = IonSampling.Poisson(rng, k * weight * kernel.Intensity(i)) / k;
                any |= weights[i] > 0;
            }
            if (!any) continue;
            for (int b = 0; b < span; b++)
                result[s, start + b] += kernel.Evaluate(mzGrid[start + b], z, _widthModel, weights);
        }
    }

    private static int LowerBound(double[] values, double target)
    {
        int lo = 0;
        int hi = values.Length;
        while (lo < hi)
        {
            int mid = lo + ((hi - lo) >> 1);
            if (values[mid] < target)
                lo = mid + 1;
            else
                hi = mid;
        }

        return lo;
    }

    private static int UpperBound(double[] values, double target)
    {
        int lo = 0;
        int hi = values.Length;
        while (lo < hi)
        {
            int mid = lo + ((hi - lo) >> 1);
            if (values[mid] <= target)
                lo = mid + 1;
            else
                hi = mid;
        }

        return lo;
    }
}
