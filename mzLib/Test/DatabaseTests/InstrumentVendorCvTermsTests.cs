using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests
{
    /// <summary>
    /// The vendor of an instrument, read from the embedded PSI-MS. Offline: nothing is requested.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class InstrumentVendorCvTermsTests
    {
        /// <summary>PRIDE's 100 most common instrument labels on 2026-12-23 (/facet/projects), by vendor.</summary>
        private static readonly Dictionary<string, string[]> PrideLabels = new()
        {
            ["MS:1000483"] = new[] // Thermo Fisher Scientific instrument model
            {
                "Orbitrap Eclipse", "TSQ Quantiva", "Orbitrap Ascend", "LCQ Classic", "Orbitrap Astral Zoom",
                "Orbitrap Fusion Lumos", "Q Exactive", "LTQ Orbitrap Velos", "Orbitrap Exploris 480",
                "Orbitrap Exploris 240", "TSQ Altis", "Q Exactive HF-X", "Q Exactive HF", "Orbitrap Fusion ETD",
                "Exactive Plus", "Orbitrap Astral", "Orbitrap Fusion", "LTQ Orbitrap Velos Pro", "LTQ Velos",
                "LCQ Deca XP Plus", "LTQ Orbitrap Elite", "LTQ Orbitrap XL ETD", "LTQ Orbitrap Discovery",
                "Thermo Fisher Scientific instrument model", "LTQ", "Q Exactive Plus", "LTQ XL", "LTQ Orbitrap",
                "LTQ Orbitrap XL", "TSQ Vantage", "LTQ FT", "Thermo Scientific instrument model"
            },
            ["MS:1000122"] = new[] // Bruker Daltonics instrument model
            {
                "ultraflex", "timsTOF Ultra 2", "timsTOF fleX MALDI-2", "timsTOF Pro 2", "timsTOF SCP",
                "Bruker Daltonics esquire series", "timsTOF Ultra", "timsTOF fleX", "Bruker Daltonics flex series",
                "maXis", "Bruker Daltonics maXis series", "Bruker Daltonics micrOTOF series", "solariX",
                "Bruker Daltonics amaZon series", "amaZon Speed ETD", "timsTOF Pro",
                "Bruker Daltonics solarix series", "timsTOF", "timsTOF HT", "Bruker Daltonics timsTOF series",
                "impact HD", "Bruker Daltonics instrument model", "autoflex", "impact II",
                "Bruker Daltonics HCT Series", "amaZon ETD"
            },
            ["MS:1000121"] = new[] // SCIEX instrument model
            {
                "ZenoTOF 7600+", "TripleTOF 6600+", "TripleTOF 6600", "SCIEX instrument model", "ZenoTOF 7600",
                "4800 Plus MALDI TOF/TOF", "Q TRAP", "QSTAR", "TripleTOF 5600+", "5800 TOF/TOF", "QSTAR XL",
                "TripleTOF 5600"
            },
            ["MS:1000126"] = new[] // Waters instrument model
            {
                "Synapt G2 HDMS", "SELECT SERIES Cyclic IMS", "Xevo G2-S QTof", "Synapt MS", "SYNAPT G2-Si",
                "Q-Tof Ultima", "MALDI Synapt MS", "Synapt G2-S HDMS", "Waters instrument model", "Q-Tof Premier",
                "Xevo G2 Q-Tof", "Xevo G2-XS QTof"
            },
            ["MS:1000490"] = new[] // Agilent instrument model
            {
                "6340 Ion Trap LC/MS", "6220 Time-of-Flight LC/MS", "6550 iFunnel Q-TOF LC/MS",
                "6520A Quadrupole Time-of-Flight LC/MS", "6410 Triple Quadrupole LC/MS", "Agilent instrument model"
            },
            ["MS:1000491"] = new[] // Dionex instrument model
            {
                "Dionex instrument model"
            },
            ["MS:1000495"] = new[] // Applied Biosystems instrument model
            {
                "4800 Proteomics Analyzer", "4700 Proteomics Analyzer"
            },
        };

        /// <summary>The rest of those 100: they name no instrument model of a vendor.</summary>
        private static readonly string[] PrideLabelsWithoutVendor =
        {
            "Fourier Transform Ion Cyclotron Resonance Mass Spectrometer", "Proteome Discoverer", "time-of-flight",
            "fourier transform ion cyclotron resonance", "instrument model", "quadrupole orbitrap astral instrument",
            "nanoACQUITY UPLC", "Xcalibur", "orbitrap"
        };

        [Test]
        public void PridesHundredMostCommonLabels_EachGetTheirVendor()
        {
            Assert.That(PrideLabels.Values.Sum(l => l.Length) + PrideLabelsWithoutVendor.Length, Is.EqualTo(100));

            Assert.Multiple(() =>
            {
                foreach (var (accession, labels) in PrideLabels)
                    foreach (string label in labels)
                    {
                        Assert.That(InstrumentVendorCvTerms.TryGetVendor(label, out var vendor), Is.True, label);
                        Assert.That(vendor?.Accession, Is.EqualTo(accession), label);
                    }

                foreach (string label in PrideLabelsWithoutVendor)
                {
                    Assert.That(InstrumentVendorCvTerms.TryGetVendor(label, out var vendor), Is.False, label);
                    Assert.That(vendor, Is.Null, label);
                }
            });
        }

        [Test]
        [TestCase("  q  EXACTIVE hf ", "MS:1000483", Description = "case and spacing")]
        [TestCase("Q Exactive Plus Orbitrap", "MS:1000483", Description = "as a RAW file writes it; not in PSI-MS")]
        [TestCase("Shimadzu instrument model", "MS:1000124", Description = "a vendor's own term")]
        [TestCase("Thermo Scientific instrument model", "MS:1000483", Description = "a branch below the vendor's")]
        public void AName_GetsItsVendor(string name, string accession)
        {
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(name, out var vendor), Is.True);
            Assert.That(vendor.Accession, Is.EqualTo(accession));
        }

        [Test]
        [TestCase(null)]
        [TestCase("")]
        [TestCase("  ")]
        [TestCase("MS", Description = "a synonym of millisecond in PSI-MS")]
        [TestCase("MaxQuant")]
        [TestCase("No Such Instrument 9000")]
        public void ANameWithoutAVendor_GivesFalse(string name)
        {
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(name, out var vendor), Is.False);
            Assert.That(vendor, Is.Null);

            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", "", name, ""), out vendor), Is.False);
            Assert.That(vendor, Is.Null);
        }

        [Test]
        public void ACvParam_IsReadByItsAccession_AndByNameOnlyWithoutOne()
        {
            // The accession wins over a name that says otherwise.
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", " ms:1001911 ", "timsTOF Pro", ""), out var vendor), Is.True);
            Assert.That(vendor.Accession, Is.EqualTo("MS:1000483"));

            // A vendor's own accession.
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", " ms:1000122 ", "", ""), out vendor), Is.True);
            Assert.That(vendor.Accession, Is.EqualTo("MS:1000122"));

            // A Thermo RAW file gives a name alone.
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", " ", "Q Exactive Orbitrap", ""), out vendor), Is.True);
            Assert.That(vendor.Accession, Is.EqualTo("MS:1000483"));

            // An accession PSI-MS does not hold is not replaced by a guess from the name.
            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", "MS:9999999", "timsTOF Pro", ""), out vendor), Is.False);
            Assert.That(vendor, Is.Null);

            Assert.That(InstrumentVendorCvTerms.TryGetVendor(new CvParam("MS", "MS:1000031", "instrument model", ""), out vendor), Is.False);
            Assert.That(vendor, Is.Null);

            Assert.That(InstrumentVendorCvTerms.TryGetVendor((CvParam)null, out vendor), Is.False);
            Assert.That(vendor, Is.Null);
        }

        /// <summary>
        /// What the lookup rests on. It fails if a vocabulary update puts a model under two vendors, or puts something
        /// that is not a vendor directly under "instrument model": read the new terms before changing this test.
        /// </summary>
        [Test]
        public void EveryInstrumentModel_HasExactlyOneVendor()
        {
            var psiMs = ControlledVocabulary.PsiMs;
            Assert.That(InstrumentVendorCvTerms.Vendors.Select(v => v.Name.Replace(" instrument model", "")), Is.EquivalentTo(new[]
            {
                "SCIEX", "Bruker Daltonics", "Shimadzu", "Waters", "Thermo Fisher Scientific", "Hitachi", "Varian",
                "Agilent", "Dionex", "Applied Biosystems", "LECO", "Ionicon Analytik", "JEOL", "IONTOF",
                "PerkinElmer", "Ionoptika"
            }));
            Assert.That(InstrumentVendorCvTerms.Vendors, Is.All.Matches<CvParam>(v => v.Name.EndsWith(" instrument model")));

            var models = psiMs.Terms.Where(t => psiMs.IsA(t.Accession, "MS:1000031"))
                .Except(InstrumentVendorCvTerms.Vendors).ToList();
            Assert.That(models, Has.Count.GreaterThan(400));
            Assert.That(models, Is.All.Matches<CvParam>(m =>
                InstrumentVendorCvTerms.Vendors.Count(v => psiMs.IsA(m.Accession, v.Accession)) == 1));
        }
    }
}
