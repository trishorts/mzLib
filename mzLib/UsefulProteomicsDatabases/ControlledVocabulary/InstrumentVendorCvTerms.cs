using System;
using System.Collections.Generic;
using System.Linq;
using MzLibUtil;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// The vendor of a mass spectrometer, from the instrument's name or PSI-MS accession: "timsTOF Pro" gives
    /// MS:1000122 "Bruker Daltonics instrument model".
    ///
    /// PRIDE and MassIVE state the instrument model and have no vendor field. PSI-MS places every instrument model under
    /// one vendor, so the answer is read from the vocabulary embedded in mzLib. Nothing is requested from a server.
    ///
    /// To keep the projects of one vendor from a PRIDE search:
    /// <code>
    /// const string bruker = "MS:1000122";
    /// var hits = (await client.SearchProjectsAsync("muscle"))
    ///     .Where(p => p.Instruments.Any(i => InstrumentVendorCvTerms.TryGetVendor(i, out var vendor)
    ///                                        &amp;&amp; vendor.Accession == bruker));
    /// </code>
    /// </summary>
    /// <remarks>
    /// <para>False means the vendor is not stated, never that it is some other vendor. Repositories hold entries that name
    /// no instrument: the bare "instrument model", an analyzer ("orbitrap"), software ("Xcalibur").</para>
    /// <para>A vendor is PSI-MS's branch, not today's owner: Dionex is not under Thermo Fisher Scientific, and the
    /// "4800 Proteomics Analyzer" is Applied Biosystems while the "4800 Plus MALDI TOF/TOF" is SCIEX.</para>
    /// <para>A project's instruments are not its files' instruments. A project may list several, from more than one
    /// vendor.</para>
    /// </remarks>
    public static class InstrumentVendorCvTerms
    {
        private static readonly Lazy<IReadOnlyList<CvParam>> LazyVendors = new(() =>
            ControlledVocabulary.PsiMs.ChildrenOf(InstrumentModelCvTerms.InstrumentModelAccession).ToList().AsReadOnly());

        /// <summary>
        /// Every vendor PSI-MS has: the terms directly under MS:1000031 "instrument model". Compare them on
        /// <see cref="CvParam.Accession"/>.
        /// </summary>
        public static IReadOnlyCollection<CvParam> Vendors => LazyVendors.Value;

        /// <summary>
        /// The vendor of the instrument with this name, as PRIDE's search results and Thermo RAW files give it. Exact
        /// synonyms count; case and spacing do not matter.
        /// </summary>
        /// <param name="instrumentName">An instrument model ("Q Exactive HF"), or a vendor's own term ("Bruker Daltonics instrument model").</param>
        /// <param name="vendor">One of <see cref="Vendors"/>, or null.</param>
        /// <returns>False if the name is blank, is not in PSI-MS, or names something that has no vendor.</returns>
        public static bool TryGetVendor(string instrumentName, out CvParam vendor)
        {
            vendor = null;

            // The model lookup knows the names RAW files use. It refuses a vendor's own term, which the plain lookup finds.
            return (InstrumentModelCvTerms.TryGetByName(instrumentName, out var term)
                    || ControlledVocabulary.PsiMs.TryGetByName(instrumentName, out term))
                   && TryGetVendorOf(term.Accession, out vendor);
        }

        /// <summary>
        /// The vendor of an instrument, as PRIDE and MassIVE projects and <c>SourceFile.InstrumentModel</c> give it. The
        /// accession decides. The name is used only when there is no accession, as from a Thermo RAW file.
        /// </summary>
        /// <param name="instrument">The instrument, or null.</param>
        /// <param name="vendor">One of <see cref="Vendors"/>, or null.</param>
        /// <returns>False if the instrument is null, is not in PSI-MS, or has no vendor.</returns>
        public static bool TryGetVendor(CvParam instrument, out CvParam vendor)
        {
            vendor = null;
            if (instrument is null)
                return false;

            return string.IsNullOrWhiteSpace(instrument.Accession)
                ? TryGetVendor(instrument.Name, out vendor)
                : TryGetVendorOf(instrument.Accession.Trim(), out vendor);
        }

        private static bool TryGetVendorOf(string accession, out CvParam vendor)
        {
            vendor = LazyVendors.Value.FirstOrDefault(v =>
                string.Equals(v.Accession, accession, StringComparison.OrdinalIgnoreCase)
                || ControlledVocabulary.PsiMs.IsA(accession, v.Accession));
            return vendor is not null;
        }
    }
}
