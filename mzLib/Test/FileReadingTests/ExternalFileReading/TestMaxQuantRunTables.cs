using System;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// MaxQuant's run-dependent tables: proteinGroups.txt, peptides.txt, modificationSpecificPeptides.txt and the Sites
    /// tables, from two CC0 PRIDE deposits (MAXQUANT_PROVENANCE.md): MaxQuant 2.1.0.0 (PXD064681, a TMT search) and
    /// 1.5.1.2 (PXD036532, label-free with LFQ, its protein groups renamed proteinGroups_Urea.txt). Each fixture keeps the
    /// first rows and the first decoy, contaminant and only-identified-by-site rows its head holds.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMaxQuantRunTables
    {
        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", "MaxQuant", name);

        [TestCase("MaxQuant2.1.0.0_PXD064681_proteinGroups.txt", SupportedFileType.MaxQuantProteinGroups)]
        [TestCase("MaxQuant1.5.1.2_PXD036532_proteinGroups_Urea.txt", SupportedFileType.MaxQuantProteinGroups)]
        [TestCase("MaxQuant2.1.0.0_PXD064681_peptides.txt", SupportedFileType.MaxQuantPeptides)]
        [TestCase("MaxQuant1.5.1.2_PXD036532_peptides.txt", SupportedFileType.MaxQuantPeptides)]
        [TestCase("MaxQuant2.1.0.0_PXD064681_modificationSpecificPeptides.txt", SupportedFileType.MaxQuantModificationSpecificPeptides)]
        [TestCase("MaxQuant1.5.1.2_PXD036532_modificationSpecificPeptides.txt", SupportedFileType.MaxQuantModificationSpecificPeptides)]
        [TestCase("MaxQuant2.1.0.0_PXD064681_Oxidation (M)Sites.txt", SupportedFileType.MaxQuantSites)]
        [TestCase("MaxQuant1.5.1.2_PXD036532_Oxidation (M)Sites.txt", SupportedFileType.MaxQuantSites)]
        public void EachTableIsDetectedByItsHeaderAndReadByItsReader(string name, SupportedFileType expected)
        {
            Assert.That(Fixture(name).ParseFileType(), Is.EqualTo(expected));
            var file = FileReader.ReadResultFile(Fixture(name));
            Assert.That(file.FileType, Is.EqualTo(expected));
            Assert.That(file.Software, Is.EqualTo(Software.MaxQuant));
        }

        [Test]
        public void TheFactoryBuildsEachReaderWithItsSoftware()
        {
            Assert.That(new MaxQuantProteinGroupsFile().Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(new MaxQuantPeptidesFile().Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(new MaxQuantModificationSpecificPeptidesFile().Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(new MaxQuantSitesFile().Software, Is.EqualTo(Software.MaxQuant));
        }

        [Test]
        public void ProteinGroupsReadWithTheirFlags()
        {
            var groups = new MaxQuantProteinGroupsFile(Fixture("MaxQuant2.1.0.0_PXD064681_proteinGroups.txt")).ToList();
            Assert.That(groups, Has.Count.EqualTo(6));
            var first = groups[0];
            Assert.That(first.Id, Is.EqualTo(0));
            Assert.That(first.ProteinIds, Has.Count.EqualTo(7));
            Assert.That(first.ProteinIds[0], Is.EqualTo("A0A140T8M9"));
            Assert.That(first.MajorityProteinIds[0], Is.EqualTo("A0A140T8M9"));
            Assert.That(first.GeneNames, Is.EqualTo("Igkv1-110;Igkv1-35;Igkv1-99"));
            Assert.That(first.NumberOfProteins, Is.EqualTo(7));
            Assert.That((first.Peptides, first.RazorUniquePeptides, first.UniquePeptides), Is.EqualTo((1, 1, 1)));
            Assert.That(first.SequenceCoverage, Is.EqualTo(10.9));
            Assert.That(first.QValue, Is.EqualTo(0));
            Assert.That(first.Score, Is.EqualTo(2.5282));
            Assert.That(first.Pep, Is.Null); // proteinGroups.txt has PEP only up to MaxQuant 1.4
            Assert.That(first.Intensity, Is.EqualTo(321840000));
            Assert.That(first.PeptideIds, Is.Not.Empty);
            Assert.That(first.EvidenceIds, Is.Not.Empty);
            Assert.That(groups.Select(g => g.OnlyIdentifiedBySite), Is.EqualTo(new[] { false, false, false, true, true, false }));
            Assert.That(groups.Select(g => g.IsContaminant), Is.EqualTo(new[] { false, false, false, false, true, false }));
            Assert.That(groups.Select(g => g.IsDecoy), Is.EqualTo(new[] { false, false, false, false, false, true }));
            Assert.That(first["Protein IDs"], Does.StartWith("A0A140T8M9;"));
            Assert.That(first["protein ids"], Does.StartWith("A0A140T8M9;"));
            Assert.That(first["No such column"], Is.Null);
        }

        /// <summary>MaxQuant 1.5.1.2's LFQ search: an intensity and an LFQ intensity per experiment, and Contaminant spelled Potential contaminant already.</summary>
        [Test]
        public void ProteinGroupsGiveTheirIntensitiesPerExperiment()
        {
            var groups = new MaxQuantProteinGroupsFile(Fixture("MaxQuant1.5.1.2_PXD036532_proteinGroups_Urea.txt")).ToList();
            var first = groups[0];
            Assert.That(first.ProteinIds, Is.EqualTo(new[] { "A0A075B5M7" }));
            Assert.That(first.QValue, Is.EqualTo(0.0027972));
            Assert.That(first.Intensity, Is.EqualTo(44872000));
            Assert.That(first.LfqIntensities, Has.Count.EqualTo(44));
            Assert.That(first.Intensities.Keys, Does.Contain("103").And.Contain("104"));
            Assert.That(first.Intensities.Count, Is.EqualTo(first.LfqIntensities.Count));
            Assert.That(first.IbaqByExperiment, Is.Empty);
            Assert.That(groups.Count(g => g.OnlyIdentifiedBySite), Is.EqualTo(1));
            Assert.That(groups.Count(g => g.IsContaminant), Is.EqualTo(1));
        }

        [Test]
        public void PeptidesReadWithTheirChargesAndMissingScores()
        {
            var peptides = new MaxQuantPeptidesFile(Fixture("MaxQuant2.1.0.0_PXD064681_peptides.txt")).ToList();
            var first = peptides[0];
            Assert.That(first.BaseSequence, Is.EqualTo("AAAAAAAAAAGDSDSWDADTFSMEDPVRK"));
            Assert.That(first.Proteins, Is.EqualTo(new[] { "Q3UGC7" }));
            Assert.That(first.LeadingRazorProtein, Is.EqualTo("Q3UGC7"));
            Assert.That(first.GeneNames, Is.EqualTo("Eif3j1"));
            Assert.That(first.Mass, Is.EqualTo(2867.2668));
            Assert.That(first.Charges, Is.Empty); // seen only by match between runs
            Assert.That(first.Score, Is.Null); // NaN
            Assert.That(first.Pep, Is.EqualTo(1));
            Assert.That(first.Modifications, Is.Null);
            Assert.That(first.PeptideId, Is.Null);
            Assert.That(peptides.Count(p => p.IsContaminant), Is.EqualTo(1));

            var old = new MaxQuantPeptidesFile(Fixture("MaxQuant1.5.1.2_PXD036532_peptides.txt")).First();
            Assert.That(old.Charges, Is.EqualTo(new[] { 2 }));
            Assert.That(old.Intensities.Keys, Does.Contain("103"));
            Assert.That(old.Intensities, Has.Count.GreaterThan(1));
        }

        [Test]
        public void ModificationSpecificPeptidesNameTheirPeptide()
        {
            var first = new MaxQuantModificationSpecificPeptidesFile(Fixture("MaxQuant2.1.0.0_PXD064681_modificationSpecificPeptides.txt")).First();
            Assert.That(first.BaseSequence, Is.EqualTo("AAAEVNQEYGLDPK"));
            Assert.That(first.Modifications, Is.EqualTo("Unmodified"));
            Assert.That(first.PeptideId, Is.EqualTo(1));
            Assert.That(first.Charges, Is.EqualTo(new[] { 3 }));
            Assert.That(first.Score, Is.EqualTo(115.83));
            Assert.That(first.Intensity, Is.EqualTo(402290000));
        }

        [TestCase("MaxQuant2.1.0.0_PXD064681_Oxidation (M)Sites.txt", "A0A075B5L0", 4, 72.8834)]
        [TestCase("MaxQuant1.5.1.2_PXD036532_Oxidation (M)Sites.txt", "O88990", 79, 40.4755)]
        public void SitesReadWithTheirPositionsInEachProtein(string name, string protein, int position, double scoreDifference)
        {
            var sites = new MaxQuantSitesFile(Fixture(name)).ToList();
            var first = sites[0];
            Assert.That(first.Protein, Is.EqualTo(protein));
            Assert.That(first.Position, Is.EqualTo(position));
            Assert.That(first.AminoAcid, Is.EqualTo("M"));
            Assert.That(first.LocalizationProbability, Is.EqualTo(1));
            Assert.That(first.ScoreDifference, Is.EqualTo(scoreDifference));
            Assert.That(first.Proteins, Has.Count.EqualTo(first.PositionsWithinProteins.Count));
            Assert.That(first.LeadingProteins, Is.Not.Empty);
            Assert.That(first.Pep, Is.Not.Null);
            Assert.That(first.Score, Is.Not.Null);
            Assert.That(first.SequenceWindow, Is.Not.Empty);
            Assert.That(first.EvidenceIds, Is.Not.Empty);
            Assert.That(sites.Count(s => s.IsDecoy), Is.EqualTo(1));
            Assert.That(sites.Count(s => s.IsContaminant), Is.EqualTo(1));
        }

        [Test]
        public void AnotherTableOrABadCellIsRefusedNamingTheFile()
        {
            var e = Assert.Throws<MzLibException>(() => new MaxQuantPeptidesFile(Fixture("MaxQuant2.1.0.0_PXD064681_proteinGroups.txt")).LoadResults());
            Assert.That(e!.Message, Does.Contain("is not a MaxQuant peptides.txt: its header is that of a MaxQuant proteinGroups.txt"));

            string dir = Path.Combine(TestContext.CurrentContext.TestDirectory, "MaxQuantRunTableTests");
            Directory.CreateDirectory(dir);
            try
            {
                string header = "Protein IDs\tMajority protein IDs\tPeptide IDs\tQ-value\tReverse\tPeptides\r\n";
                foreach (var (column, row) in new[] { ("number", "P1\tP1\t0\t0.0.1\t\t1"), ("whole number", "P1\tP1\t0\t0\t\t1.5"), ("flag", "P1\tP1\t0\t0\tyes\t1") })
                {
                    string path = Path.Combine(dir, $"bad_{column.Replace(' ', '_')}_proteinGroups.txt");
                    File.WriteAllText(path, header + row + "\r\n");
                    var bad = Assert.Throws<MzLibException>(() => new MaxQuantProteinGroupsFile(path).LoadResults());
                    Assert.That(bad!.Message, Does.Contain(path).And.Contain("line 2").And.Contain($"is not a {(column == "flag" ? "+ flag" : column)}"));
                }

                string empty = Path.Combine(dir, "empty_proteinGroups.txt");
                File.WriteAllText(empty, "");
                Assert.That(Assert.Throws<MzLibException>(() => new MaxQuantProteinGroupsFile(empty).LoadResults())!.Message, Does.Contain("is empty"));

                string shortRow = Path.Combine(dir, "short_proteinGroups.txt");
                File.WriteAllText(shortRow, header + "P1\tP1\r\n\r\n");
                var only = new MaxQuantProteinGroupsFile(shortRow).Single();
                Assert.That((only.QValue, only.IsDecoy, only["Peptides"]), Is.EqualTo(((double?)null, false, "")));

                // PXD024685's proteinGroups.txt writes iBAQ peptides, a count, beside iBAQ and iBAQ <experiment>
                string ibaq = Path.Combine(dir, "ibaq_proteinGroups.txt");
                File.WriteAllText(ibaq, "Protein IDs\tMajority protein IDs\tPeptide IDs\tiBAQ peptides\tiBAQ\tiBAQ sample01_CR_0\r\nP1\tP1\t0\t12\t3.5E+07\t1.2E+07\r\n");
                var withIbaq = new MaxQuantProteinGroupsFile(ibaq).Single();
                Assert.That(withIbaq.IbaqPeptides, Is.EqualTo(12));
                Assert.That(withIbaq.Ibaq, Is.EqualTo(3.5e7));
                Assert.That(withIbaq.IbaqByExperiment, Is.EqualTo(new System.Collections.Generic.Dictionary<string, double?> { ["sample01_CR_0"] = 1.2e7 }));

                string locked = Path.Combine(dir, "locked_proteinGroups.txt");
                File.WriteAllText(locked, header);
                using (new FileStream(locked, FileMode.Open, FileAccess.ReadWrite, FileShare.None))
                {
                    Assert.That(Assert.Throws<MzLibException>(() => new MaxQuantProteinGroupsFile(locked).LoadResults())!.Message,
                        Does.Contain("Could not read MaxQuant proteinGroups.txt"));
                }
            }
            finally
            {
                Directory.Delete(dir, true);
            }
        }

        [Test]
        public void AMissingFileThrowsFileNotFoundAndWritingIsNotSupported()
        {
            Assert.Throws<FileNotFoundException>(() => new MaxQuantSitesFile(Fixture("no_Sites.txt")).EnumerateRecords());
            Assert.Throws<NotSupportedException>(() => new MaxQuantSitesFile(Fixture("MaxQuant2.1.0.0_PXD064681_Oxidation (M)Sites.txt")).WriteResults("out_Sites.txt"));
        }
    }
}
