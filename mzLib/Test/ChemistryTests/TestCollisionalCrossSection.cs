using System;
using Chemistry;
using NUnit.Framework;

namespace Test
{
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public class TestCollisionalCrossSection
    {
        /// <summary>
        /// The factor is derived from physical constants here, and written as a number in two published tools: ionmob and
        /// IM2Deep (18509.8632163405, over the square root of the temperature) and AlphaPeptDeep (1059.62245, N2 taken as 28.0 Da).
        /// </summary>
        [TestCase(500.0, 1)]
        [TestCase(650.3, 2)]
        [TestCase(722.4, 3)]
        [TestCase(900.9, 4)]
        public static void AgreesWithPublishedTools(double mz, int charge)
        {
            const double ccs = 400;
            double Reduced(double gas) => mz * charge * gas / (mz * charge + gas);
            double ionmob = ccs * Math.Sqrt(Reduced(28.013) * 305) / (18509.8632163405 * charge);
            double alphaPeptDeep = ccs * Math.Sqrt(Reduced(28.0)) / (1059.62245 * charge);

            double oneOverK0 = CollisionalCrossSection.ToOneOverK0(ccs, mz, charge);

            Assert.That(oneOverK0, Is.EqualTo(ionmob).Within(0.05).Percent);
            Assert.That(oneOverK0, Is.EqualTo(alphaPeptDeep).Within(0.05).Percent);
            Assert.That(CollisionalCrossSection.FromOneOverK0(oneOverK0, mz, charge), Is.EqualTo(ccs).Within(1e-9));
        }

        [Test]
        public static void ChargeSignIsIgnoredAndZeroRefused()
        {
            Assert.That(CollisionalCrossSection.ToOneOverK0(400, 650.3, -2), Is.EqualTo(CollisionalCrossSection.ToOneOverK0(400, 650.3, 2)));
            Assert.Throws<ArgumentOutOfRangeException>(() => CollisionalCrossSection.ToOneOverK0(400, 650.3, 0));
        }
    }
}
