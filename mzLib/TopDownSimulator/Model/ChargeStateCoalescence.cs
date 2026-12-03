#nullable enable
using System;
using Chemistry;

namespace TopDownSimulator.Model;

/// <summary>
/// Renders an isotopically unresolved charge state as one Gaussian peak at the isotope envelope's intensity-weighted
/// mean m/z, instead of as a sum of per-isotopologue Gaussians.
/// </summary>
/// <remarks>
/// <para>
/// Real low-resolution Orbitrap spectra of intact proteins show such charge states narrower than the averagine envelope
/// itself: on the Pierce Intact Protein Standard Mix at R 17,500 (MSV000084001, three runs), charge states whose
/// isotopologues should merge are 0.38–0.51 times as wide as the envelope combined with the instrument width. A sum of
/// isotopologue Gaussians can never be narrower than the envelope, at any resolving power. The mechanism (peak
/// coalescence, FT processing) is not modelled; the width comes from data through <see cref="WidthScale"/>.
/// </para>
/// <para>
/// The rendered peak has unit area, as the isotopologue sum does, so a charge state's total signal is unchanged.
/// σ = <see cref="WidthScale"/> · √(σ_envelope² + σ_instrument²), with σ_envelope the envelope's mass standard
/// deviation divided by z, and σ_instrument the width model's σ at the mean m/z. The option applies only where the
/// isotopologue spacing 1.00335/z is below <see cref="MergeSpacingFraction"/> times the instrument FWHM; resolved and
/// partly resolved charge states keep their isotopologues.
/// </para>
/// </remarks>
public sealed record ChargeStateCoalescence(double WidthScale, double MergeSpacingFraction = 0.5)
{
    public const double IsotopeSpacing = 1.00335483507; // 13C − 12C, Da
    private const double FwhmPerSigma = 2.354820045030949;

    public double WidthScale { get; init; } = WidthScale > 0 && double.IsFinite(WidthScale)
        ? WidthScale
        : throw new ArgumentOutOfRangeException(nameof(WidthScale), WidthScale, "The width scale must be finite and positive.");

    public double MergeSpacingFraction { get; init; } = MergeSpacingFraction > 0 && double.IsFinite(MergeSpacingFraction)
        ? MergeSpacingFraction
        : throw new ArgumentOutOfRangeException(nameof(MergeSpacingFraction), MergeSpacingFraction, "The merge fraction must be finite and positive.");

    /// <summary>True when this charge state's isotopologues merge under the instrument width, so it is coalesced.</summary>
    public bool Applies(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel)
    {
        ArgumentNullException.ThrowIfNull(kernel);
        ArgumentNullException.ThrowIfNull(widthModel);
        var (meanMz, _) = Moments(kernel, charge);
        return IsotopeSpacing / charge < MergeSpacingFraction * FwhmPerSigma * widthModel.SigmaAt(meanMz);
    }

    /// <summary>Centre and σ (both m/z) of the coalesced peak.</summary>
    /// <param name="widthFactor">The proteoform's own factor on <see cref="WidthScale"/>
    /// (<see cref="ProteoformModel.CoalescenceWidthFactor"/>); 1 for the scale alone.</param>
    public (double Mu, double Sigma) Peak(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel, double widthFactor = 1)
    {
        ArgumentNullException.ThrowIfNull(kernel);
        ArgumentNullException.ThrowIfNull(widthModel);
        if (!(widthFactor > 0) || !double.IsFinite(widthFactor))
            throw new ArgumentOutOfRangeException(nameof(widthFactor), widthFactor, "The width factor must be finite and positive.");
        var (meanMz, sigmaEnvelope) = Moments(kernel, charge);
        double sigmaInstrument = widthModel.SigmaAt(meanMz);
        return (meanMz, widthFactor * WidthScale * Math.Sqrt(sigmaEnvelope * sigmaEnvelope + sigmaInstrument * sigmaInstrument));
    }

    /// <summary>The unit-area Gaussian of the coalesced peak, evaluated at <paramref name="mz"/>.</summary>
    public static double Evaluate(double mz, double mu, double sigma)
    {
        double d = (mz - mu) / sigma;
        return Math.Exp(-0.5 * d * d) / (sigma * Math.Sqrt(2 * Math.PI));
    }

    private static (double MeanMz, double SigmaMz) Moments(IsotopeEnvelopeKernel kernel, int charge)
    {
        if (charge < 1) throw new ArgumentOutOfRangeException(nameof(charge));
        double sum = 0, mean = 0;
        for (int i = 0; i < kernel.IsotopologueCount; i++) { sum += kernel.Intensity(i); mean += kernel.Intensity(i) * kernel.NeutralMass(i); }
        mean /= sum;
        double variance = 0;
        for (int i = 0; i < kernel.IsotopologueCount; i++)
        {
            double d = kernel.NeutralMass(i) - mean;
            variance += kernel.Intensity(i) * d * d;
        }
        return (mean.ToMz(charge), Math.Sqrt(variance / sum) / charge);
    }
}
