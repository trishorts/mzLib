#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using TopDownSimulator.Model;

namespace TopDownSimulator.Simulation;

/// <summary>How <c>Simulator.WriteMzml</c> turns the model into centroids.</summary>
public enum SimulationRendering
{
    /// <summary>Evaluate the model exactly at every isotopologue's m/z (the original path).</summary>
    ExactCentroids,
    /// <summary>Render a profile and pick peaks from it, as an instrument centroider does; isotopologues closer than
    /// the peak width merge into one peak.</summary>
    ProfileCentroided,
}

public sealed record PickedSimulation(MsDataScan[] Scans, IReadOnlyList<LabeledPeak> Labels, RasterizedScanGrid Profile);

/// <summary>
/// Renders the forward model as a profile and centroids it the way an instrument does: every local maximum becomes
/// one peak, its apex placed by a Gaussian (log-parabola) fit through the maximum and its two neighbours.
/// </summary>
/// <remarks>
/// When isotopologues sit closer together than the peak width (low resolving power, high charge), they merge in the
/// profile and the centroider returns one peak per charge state near the envelope's apex: the isotopically unresolved
/// regime. Each picked peak is labelled by evaluating every (proteoform, charge) term of the model at the picked
/// m/z, so the labels say which species and charge produced it and the share of each.
/// </remarks>
public static class ProfileCentroider
{
    private const double MinimumContributionWeight = 1e-18;   // as ForwardModel
    private const double RelativePickFloor = 1e-12;           // maxima below this fraction of the scan's maximum are numerical tails

    /// <param name="coalescence">Optional: render isotopically unresolved charge states as one peak at the envelope
    /// mean, with a width scale from data (<see cref="ChargeStateCoalescence"/>). Labels use the same rendering.</param>
    /// <param name="mzWindow">Optional scan window; the profile, and so the picked peaks, stay inside it.</param>
    /// <param name="ionSampling">Optional: draw each scan's charge states from whole ions (<see cref="IonSampling"/>).
    /// Labels still give each (species, charge) its expected share at the picked m/z.</param>
    public static PickedSimulation SimulatePicked(IReadOnlyList<ProteoformModel> proteoforms, int minCharge, int maxCharge,
        IPeakWidthModel widthModel, double[] scanTimes, int pointsPerSigma = 5, ChargeStateCoalescence? coalescence = null,
        MzRange? mzWindow = null, IonSampling? ionSampling = null)
    {
        ArgumentNullException.ThrowIfNull(proteoforms);
        ArgumentNullException.ThrowIfNull(widthModel);
        if (pointsPerSigma < 3)
            throw new ArgumentOutOfRangeException(nameof(pointsPerSigma), "At least 3 profile points per sigma are needed to place an apex.");

        var profile = new GridRasterizer().Rasterize(proteoforms, minCharge, maxCharge, widthModel, scanTimes, pointsPerSigma,
            coalescence: coalescence, mzWindow: mzWindow, ionSampling: ionSampling);
        double[] mz = profile.MzGrid;
        var window = new MzRange(mz[0], mz[^1]);
        var kernels = proteoforms.Select(p => new IsotopeEnvelopeKernel(p.MonoisotopicMass)).ToArray();
        var coalesced = proteoforms.Select((p, i) => Enumerable.Range(minCharge, maxCharge - minCharge + 1)
                .Select(z => coalescence != null && coalescence.Applies(kernels[i], z, widthModel)
                    ? coalescence.Peak(kernels[i], z, widthModel, p.CoalescenceWidthFactor)
                    : ((double Mu, double Sigma)?)null)
                .ToArray())
            .ToArray();

        var scans = new MsDataScan[scanTimes.Length];
        var labels = new List<LabeledPeak>();
        for (int s = 0; s < scanTimes.Length; s++)
        {
            var (pickedMz, pickedIntensity) = Pick(profile, s);
            int scanNumber = s + 1;
            for (int i = 0; i < pickedMz.Length; i++)
                labels.Add(new LabeledPeak(scanNumber, pickedMz[i], pickedIntensity[i],
                    Contributors(proteoforms, kernels, coalesced, minCharge, maxCharge, widthModel, scanTimes[s], pickedMz[i], minShare: 0.001)));

            scans[s] = new MsDataScan(
                massSpectrum: new MzSpectrum(pickedMz, pickedIntensity, false),
                oneBasedScanNumber: scanNumber,
                msnOrder: 1,
                isCentroid: true,
                polarity: Polarity.Positive,
                retentionTime: scanTimes[s],
                scanWindowRange: window,
                scanFilter: "synthetic",
                mzAnalyzer: MZAnalyzerType.Orbitrap,
                totalIonCurrent: pickedIntensity.Sum(),
                injectionTime: 1.0,
                noiseData: null,
                nativeId: $"scan={scanNumber}");
        }

        return new PickedSimulation(scans, labels, profile);
    }

    /// <summary>Local maxima of one scan's profile, each with its apex refined by a log-parabola through three points.</summary>
    public static (double[] Mz, double[] Intensity) Pick(RasterizedScanGrid profile, int scanIndex)
    {
        double[] x = profile.MzGrid;
        int n = x.Length;
        double max = 0;
        for (int b = 0; b < n; b++) max = Math.Max(max, profile.Intensities[scanIndex, b]);
        if (max <= 0) return (Array.Empty<double>(), Array.Empty<double>());

        var outMz = new List<double>();
        var outI = new List<double>();
        for (int b = 1; b < n - 1; b++)
        {
            double y0 = profile.Intensities[scanIndex, b - 1];
            double y1 = profile.Intensities[scanIndex, b];
            double y2 = profile.Intensities[scanIndex, b + 1];
            if (!(y1 > y0 && y1 >= y2) || y1 <= RelativePickFloor * max) continue;

            double apexMz = x[b], apexI = y1;
            if (y0 > 0 && y2 > 0)
            {
                // Parabola through (x, ln y) at three possibly unequally spaced points; a Gaussian peak is exactly one.
                double x0 = x[b - 1], x1 = x[b], x2 = x[b + 1];
                double l0 = Math.Log(y0), l1 = Math.Log(y1), l2 = Math.Log(y2);
                double d = (x0 - x1) * (x0 - x2) * (x1 - x2);
                double a = (x2 * (l1 - l0) + x1 * (l0 - l2) + x0 * (l2 - l1)) / d;
                double bb = (x2 * x2 * (l0 - l1) + x1 * x1 * (l2 - l0) + x0 * x0 * (l1 - l2)) / d;
                double c = (x1 * x2 * (x1 - x2) * l0 + x2 * x0 * (x2 - x0) * l1 + x0 * x1 * (x0 - x1) * l2) / d;
                if (a < 0)
                {
                    double xv = -bb / (2 * a);
                    if (xv >= x0 && xv <= x2)
                    {
                        apexMz = xv;
                        apexI = Math.Exp(c - bb * bb / (4 * a));
                    }
                }
            }
            outMz.Add(apexMz);
            outI.Add(apexI);
        }
        return (outMz.ToArray(), outI.ToArray());
    }

    /// <summary>The (proteoform, charge) terms of the model at one m/z and time, as shares of their sum.</summary>
    private static List<PeakContributor> Contributors(IReadOnlyList<ProteoformModel> proteoforms, IsotopeEnvelopeKernel[] kernels,
        (double Mu, double Sigma)?[][] coalesced, int minCharge, int maxCharge, IPeakWidthModel widthModel, double time, double mz,
        double minShare)
    {
        var terms = new List<(int p, int z, double v)>();
        for (int p = 0; p < proteoforms.Count; p++)
        {
            double rt = proteoforms[p].RtProfile.Evaluate(time);
            double scaled = rt > 0 ? proteoforms[p].Abundance * rt : 0;
            if (scaled <= MinimumContributionWeight) continue;
            for (int z = minCharge; z <= maxCharge; z++)
            {
                double weight = scaled * proteoforms[p].ChargeDistribution.Evaluate(z);
                if (weight <= MinimumContributionWeight) continue;
                double v = weight * (coalesced[p][z - minCharge] is { } c
                    ? ChargeStateCoalescence.Evaluate(mz, c.Mu, c.Sigma)
                    : kernels[p].Evaluate(mz, z, widthModel));
                if (v > 0) terms.Add((p, z, v));
            }
        }
        double total = terms.Sum(t => t.v);
        if (total <= 0) return new List<PeakContributor>();
        return terms
            .Select(t => new PeakContributor(t.p, proteoforms[t.p].Identifier, t.z,
                PeakTruth.IsotopeIndexAt(mz, t.z, proteoforms[t.p].MonoisotopicMass), t.v / total))
            .Where(c => c.Share >= minShare)
            .OrderByDescending(c => c.Share).ThenBy(c => c.ProteoformIndex).ThenBy(c => c.Charge)
            .ToList();
    }
}
