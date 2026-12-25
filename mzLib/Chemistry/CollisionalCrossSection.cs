using System;

namespace Chemistry
{
    /// <summary>
    /// Converts between an ion's collisional cross section (CCS) and its inverse reduced mobility 1/K0 by the Mason-Schamp
    /// equation. A CCS is a property of the ion and is what predictors give; 1/K0 is what a trapped ion mobility (TIMS)
    /// instrument reports. The conversion assumes nitrogen at 305 K, as Bruker's software and the published predictors do.
    /// </summary>
    public static class CollisionalCrossSection
    {
        /// <summary>The mass of N2, the gas an ion collides with, in Da</summary>
        private const double GasMass = 28.0134;

        /// <summary>The gas temperature in kelvin</summary>
        private const double Temperature = 305;

        /// <summary>
        /// CCS = Factor * charge / sqrt(reduced mass) * 1/K0, with CCS in square angstrom, the mass in Da and 1/K0 in V·s/cm²:
        /// 3/16 * e / N0 * sqrt(2 pi / (kB T)), where N0 is the density of an ideal gas at 273.15 K and 1 atm.
        /// </summary>
        private static readonly double Factor = 3.0 / 16.0 * 1.602176634e-19 / 2.686780111e25
            * Math.Sqrt(2 * Math.PI / (1.380649e-23 * Temperature * 1.66053906660e-27))
            * 1e4    // 1/K0 from V·s/cm² to V·s/m²
            * 1e20;  // CCS from m² to square angstrom

        /// <summary>
        /// The 1/K0 in V·s/cm² of an ion with this cross section.
        /// </summary>
        /// <param name="ccs">Collisional cross section in square angstrom</param>
        /// <param name="mz">The ion's m/z</param>
        /// <param name="charge">The ion's charge; its sign is ignored</param>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="charge"/> is zero</exception>
        public static double ToOneOverK0(double ccs, double mz, int charge) => ccs / CcsPerOneOverK0(mz, charge);

        /// <summary>
        /// The collisional cross section in square angstrom of an ion with this 1/K0.
        /// </summary>
        /// <param name="oneOverK0">Inverse reduced mobility in V·s/cm²</param>
        /// <param name="mz">The ion's m/z</param>
        /// <param name="charge">The ion's charge; its sign is ignored</param>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="charge"/> is zero</exception>
        public static double FromOneOverK0(double oneOverK0, double mz, int charge) => oneOverK0 * CcsPerOneOverK0(mz, charge);

        private static double CcsPerOneOverK0(double mz, int charge)
        {
            if (charge == 0) throw new ArgumentOutOfRangeException(nameof(charge), "An ion's charge cannot be zero.");
            double ionMass = mz * Math.Abs(charge);
            return Factor * Math.Abs(charge) / Math.Sqrt(ionMass * GasMass / (ionMass + GasMass));
        }
    }
}
