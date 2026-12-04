#nullable enable
using System;

namespace TopDownSimulator.Model;

/// <summary>
/// Renders each scan's charge states from whole ions. Every ion is one isotopologue, and an Orbitrap's signal is
/// proportional to charge, so an isotopologue line of expected intensity I at charge z holds n ~ Poisson(c·I/z) ions in a
/// scan (c = <see cref="ChargesPerUnitIntensity"/>) and is drawn at n·z/c. Few ions make a merged charge state lumpy,
/// narrower than its envelope and different in every scan; averaging scans, or many ions, restores the envelope.
/// Independent Poisson lines are exactly a Poisson number of ions spread over the isotopologues by their abundances.
/// </summary>
/// <remarks>
/// Real single low-resolution Orbitrap scans show exactly that: merged states 0.5–0.85 times their isotope envelope,
/// lobed on 19–58% of states, widening with height and when 5 scans are averaged, on the Pierce standard (Q Exactive,
/// R 17,500) and on an Exploris 240 (R 15,000). A width scale (<see cref="ChargeStateCoalescence"/>) narrows every scan
/// alike instead. A charge state rendered coalesced keeps its one peak, with a Poisson total.
/// </remarks>
/// <param name="ChargesPerUnitIntensity">c: elementary charges per unit of the model's intensity (area).</param>
/// <param name="Seed">Each (species, charge, scan) draws from its own stream seeded from this, so results do not depend
/// on the order of evaluation.</param>
public sealed record IonSampling(double ChargesPerUnitIntensity, int Seed)
{
    public double ChargesPerUnitIntensity { get; init; } = ChargesPerUnitIntensity > 0 && double.IsFinite(ChargesPerUnitIntensity)
        ? ChargesPerUnitIntensity
        : throw new ArgumentOutOfRangeException(nameof(ChargesPerUnitIntensity), ChargesPerUnitIntensity, "Charges per unit intensity must be finite and positive.");

    /// <summary>Ions per unit intensity at charge <paramref name="z"/>: c/z.</summary>
    public double IonsPerUnitIntensity(int z) => ChargesPerUnitIntensity / z;

    internal Random StreamFor(int species, int charge, int scan) =>
        new(unchecked(Seed * 1_000_003 + species * 7_919 + charge * 104_729 + scan * 15_485_863));

    /// <summary>Poisson draw: exact (Knuth) for λ &lt; 30, normal approximation above (rounded, floored at 0).</summary>
    internal static int Poisson(Random rng, double lambda)
    {
        if (!(lambda > 0)) return 0;
        if (lambda < 30)
        {
            double limit = Math.Exp(-lambda), product = rng.NextDouble();
            int k = 0;
            while (product > limit) { k++; product *= rng.NextDouble(); }
            return k;
        }
        double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
        double normal = Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
        return (int)Math.Max(0, Math.Round(lambda + Math.Sqrt(lambda) * normal));
    }
}
