using System.Globalization;

namespace Readers
{
    /// <summary>
    /// The header of a MaxQuant table: its names as written, matched case-insensitively (MaxQuant changes the case of its
    /// column names between versions).
    /// </summary>
    public sealed class MaxQuantColumns
    {
        private readonly Dictionary<string, int> _index = new(StringComparer.Ordinal);
        private readonly Dictionary<string, IReadOnlyList<(string Suffix, int Index)>> _prefixed = new(StringComparer.Ordinal);

        internal MaxQuantColumns(string[] header)
        {
            Header = header.Select(name => name.Trim().TrimStart('\uFEFF')).ToArray();
            for (int i = 0; i < Header.Count; i++)
                _index.TryAdd(MaxQuantTables.Normalize(Header[i]), i);
            Names = _index.Keys.ToHashSet(StringComparer.Ordinal);
        }

        /// <summary>The column names, as written.</summary>
        public IReadOnlyList<string> Header { get; }

        internal IReadOnlySet<string> Names { get; }

        internal int? IndexOf(string column) => _index.TryGetValue(MaxQuantTables.Normalize(column), out int i) ? i : null;

        /// <summary>
        /// The columns named <paramref name="prefix"/>, a space and a suffix (<c>LFQ intensity Brain_1</c>), with the suffix
        /// as written: the per-experiment and per-label blocks, whose names depend on the run.
        /// </summary>
        internal IReadOnlyList<(string Suffix, int Index)> Prefixed(string prefix)
        {
            string key = MaxQuantTables.Normalize(prefix) + " ";
            if (!_prefixed.TryGetValue(key, out var columns))
            {
                columns = Header.Select((name, i) => (Name: name, Index: i))
                    .Where(c => MaxQuantTables.Normalize(c.Name).StartsWith(key, StringComparison.Ordinal))
                    .Select(c => (c.Name[key.Length..].Trim(), c.Index)).ToList();
                _prefixed[key] = columns;
            }

            return columns;
        }
    }

    /// <summary>
    /// A row of a MaxQuant table whose columns depend on the run: proteinGroups.txt, peptides.txt,
    /// modificationSpecificPeptides.txt and the Sites tables. The known columns are read into properties as the row is
    /// read, so a cell that cannot be read fails the load; any column can also be read by name.
    /// </summary>
    public abstract class MaxQuantTableRow
    {
        private readonly MaxQuantColumns _columns;
        private readonly string[] _cells;

        protected MaxQuantTableRow(MaxQuantColumns columns, string[] cells)
        {
            _columns = columns;
            _cells = cells;
            Id = Integer("id");
            IsDecoy = Flag("Reverse");
            IsContaminant = Flag("Potential contaminant") || Flag("Contaminant");
            Intensity = Number("Intensity");
            Intensities = NumbersByPrefix("Intensity");
        }

        /// <summary>The table's columns, as written.</summary>
        public IReadOnlyList<string> Columns => _columns.Header;

        /// <summary>The cell of <paramref name="column"/>, matched case-insensitively: null when the table has no such column.</summary>
        public string? this[string column] =>
            _columns.IndexOf(column) is int i ? (i < _cells.Length ? _cells[i] : "") : null;

        /// <summary>The row's id, which the other tables' ID columns name.</summary>
        public int? Id { get; }

        /// <summary>The Reverse flag (<c>+</c>).</summary>
        public bool IsDecoy { get; }

        /// <summary>The contaminant flag (<c>+</c>): Potential contaminant, or Contaminant before MaxQuant 1.5.1.2.</summary>
        public bool IsContaminant { get; }

        /// <summary>The summed intensity; null when MaxQuant wrote none.</summary>
        public double? Intensity { get; }

        /// <summary>The <c>Intensity &lt;experiment&gt;</c> (or label, <c>Intensity L</c>) columns, by suffix.</summary>
        public IReadOnlyDictionary<string, double?> Intensities { get; }

        /// <summary>A number; null for a blank cell or one with no digit (NaN in the writer's culture).</summary>
        /// <exception cref="FormatException">The cell has a digit but is not a number.</exception>
        protected double? Number(string column) => ParseNumber(this[column], column);

        /// <exception cref="FormatException">The cell has a digit but is not a whole number.</exception>
        protected int? Integer(string column)
        {
            string? cell = this[column];
            if (MaxQuantTables.HoldsNoNumber(cell)) return null;
            return int.TryParse(cell, NumberStyles.Integer, CultureInfo.InvariantCulture, out int value)
                ? value
                : throw new FormatException($"'{cell}' in {column} is not a whole number");
        }

        /// <summary>True for <c>+</c>, false for a blank cell or a missing column.</summary>
        /// <exception cref="FormatException">The cell is neither.</exception>
        protected bool Flag(string column)
        {
            string? cell = this[column]?.Trim();
            return string.IsNullOrEmpty(cell) ? false : cell == "+" ? true : throw new FormatException($"'{cell}' in {column} is not a + flag");
        }

        /// <summary>A <c>;</c>-list (a <c>,</c>-list in the 1.2 and 1.3 Charges and Protein Groups columns).</summary>
        protected IReadOnlyList<string> List(string column, bool commasToo = false)
        {
            string? cell = this[column];
            if (string.IsNullOrWhiteSpace(cell)) return [];
            return cell.Split(commasToo ? [';', ','] : [';'], StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        }

        /// <summary>
        /// The columns named <paramref name="prefix"/> and a suffix, as numbers by suffix, leaving out the suffixes that
        /// name another column of the table rather than an experiment (<c>iBAQ peptides</c>).
        /// </summary>
        /// <exception cref="FormatException">A cell has a digit but is not a number.</exception>
        protected IReadOnlyDictionary<string, double?> NumbersByPrefix(string prefix, params string[] notExperiments)
        {
            var values = new Dictionary<string, double?>(StringComparer.Ordinal);
            foreach (var (suffix, index) in _columns.Prefixed(prefix))
                if (!notExperiments.Contains(suffix, StringComparer.OrdinalIgnoreCase))
                    values.TryAdd(suffix, ParseNumber(index < _cells.Length ? _cells[index] : "", $"{prefix} {suffix}"));
            return values;
        }

        private static double? ParseNumber(string? cell, string column)
        {
            if (MaxQuantTables.HoldsNoNumber(cell)) return null;
            return double.TryParse(cell, NumberStyles.Float, CultureInfo.InvariantCulture, out double value)
                ? value
                : throw new FormatException($"'{cell}' in {column} is not a number");
        }
    }

    /// <summary>
    /// One row of proteinGroups.txt: a protein group, with its identification counts, q-value and score, and its
    /// intensities, per experiment as well (<see cref="LfqIntensities"/>, <see cref="IbaqByExperiment"/>).
    /// </summary>
    public sealed class MaxQuantProteinGroup : MaxQuantTableRow
    {
        internal MaxQuantProteinGroup(MaxQuantColumns columns, string[] cells) : base(columns, cells)
        {
            ProteinIds = List("Protein IDs");
            MajorityProteinIds = List("Majority protein IDs");
            ProteinNames = this["Protein names"];
            GeneNames = this["Gene names"];
            NumberOfProteins = Integer("Number of proteins");
            Peptides = Integer("Peptides");
            RazorUniquePeptides = Integer("Razor + unique peptides");
            UniquePeptides = Integer("Unique peptides");
            SequenceCoverage = Number("Sequence coverage [%]");
            QValue = Number("Q-value");
            Score = Number("Score");
            Pep = Number("PEP");
            Ibaq = Number("iBAQ");
            OnlyIdentifiedBySite = Flag("Only identified by site");
            PeptideIds = List("Peptide IDs");
            EvidenceIds = List("Evidence IDs");
            LfqIntensities = NumbersByPrefix("LFQ intensity");
            IbaqByExperiment = NumbersByPrefix("iBAQ", notExperiments: "peptides");
            IbaqPeptides = Integer("iBAQ peptides");
        }

        /// <summary>Every protein of the group, leading ones first.</summary>
        public IReadOnlyList<string> ProteinIds { get; }

        /// <summary>The proteins with at least half the group's peptides.</summary>
        public IReadOnlyList<string> MajorityProteinIds { get; }

        /// <summary>Protein names, <c>;</c>-separated; not parallel to <see cref="ProteinIds"/>.</summary>
        public string? ProteinNames { get; }

        /// <summary>Gene names, <c>;</c>-separated; not parallel to <see cref="ProteinIds"/>.</summary>
        public string? GeneNames { get; }

        public int? NumberOfProteins { get; }
        public int? Peptides { get; }
        public int? RazorUniquePeptides { get; }
        public int? UniquePeptides { get; }

        /// <summary>Percent.</summary>
        public double? SequenceCoverage { get; }

        /// <summary>The group's q-value (from MaxQuant 1.4; PEP before).</summary>
        public double? QValue { get; }

        public double? Score { get; }

        /// <summary>The group's PEP, written up to MaxQuant 1.4.</summary>
        public double? Pep { get; }

        /// <summary>The intensity-based absolute quantification, when computed.</summary>
        public double? Ibaq { get; }

        /// <summary>The Only identified by site flag (<c>+</c>): the group rests only on modified peptides.</summary>
        public bool OnlyIdentifiedBySite { get; }

        public IReadOnlyList<string> PeptideIds { get; }
        public IReadOnlyList<string> EvidenceIds { get; }

        /// <summary>The <c>LFQ intensity &lt;experiment&gt;</c> columns, by experiment; empty when LFQ was not run.</summary>
        public IReadOnlyDictionary<string, double?> LfqIntensities { get; }

        /// <summary>The <c>iBAQ &lt;experiment&gt;</c> columns, by experiment (not <see cref="IbaqPeptides"/>).</summary>
        public IReadOnlyDictionary<string, double?> IbaqByExperiment { get; }

        /// <summary>The number of peptides iBAQ divides by, written beside it by some MaxQuant versions.</summary>
        public int? IbaqPeptides { get; }
    }

    /// <summary>
    /// One row of peptides.txt (one peptide sequence) or of modificationSpecificPeptides.txt (one modified form of it),
    /// with its proteins, score and intensities.
    /// </summary>
    public sealed class MaxQuantPeptide : MaxQuantTableRow
    {
        internal MaxQuantPeptide(MaxQuantColumns columns, string[] cells) : base(columns, cells)
        {
            BaseSequence = this["Sequence"] ?? "";
            Modifications = this["Modifications"];
            Proteins = List("Proteins");
            LeadingRazorProtein = this["Leading razor protein"];
            GeneNames = this["Gene names"];
            ProteinNames = this["Protein names"];
            Mass = Number("Mass");
            Charges = List("Charges", commasToo: true)
                .Select(charge => int.Parse(charge, NumberStyles.Integer, CultureInfo.InvariantCulture)).ToArray();
            Score = Number("Score");
            Pep = Number("PEP");
            PeptideId = Integer("Peptide ID");
            EvidenceIds = List("Evidence IDs");
            MsmsIds = List("MS/MS IDs");
            LfqIntensities = NumbersByPrefix("LFQ intensity");
        }

        public string BaseSequence { get; }

        /// <summary>The modifications (modificationSpecificPeptides.txt only): <c>;</c>-separated names, <c>Unmodified</c> for none.</summary>
        public string? Modifications { get; }

        public IReadOnlyList<string> Proteins { get; }
        public string? LeadingRazorProtein { get; }
        public string? GeneNames { get; }
        public string? ProteinNames { get; }

        /// <summary>The monoisotopic mass.</summary>
        public double? Mass { get; }

        /// <summary>The charges it was seen at (commas in MaxQuant 1.2 and 1.3, <c>;</c> later).</summary>
        public IReadOnlyList<int> Charges { get; }

        public double? Score { get; }
        public double? Pep { get; }

        /// <summary>The peptides.txt row of this modified form (modificationSpecificPeptides.txt only).</summary>
        public int? PeptideId { get; }

        public IReadOnlyList<string> EvidenceIds { get; }
        public IReadOnlyList<string> MsmsIds { get; }

        /// <summary>The <c>LFQ intensity &lt;experiment&gt;</c> columns, by experiment.</summary>
        public IReadOnlyDictionary<string, double?> LfqIntensities { get; }
    }

    /// <summary>
    /// One row of a Sites table (<c>Phospho (STY)Sites.txt</c>, <c>Oxidation (M)Sites.txt</c>): one modification site, with
    /// its localization and intensities. The per-multiplicity blocks (<c>Intensity___1</c>) are read by name.
    /// </summary>
    public sealed class MaxQuantSite : MaxQuantTableRow
    {
        internal MaxQuantSite(MaxQuantColumns columns, string[] cells) : base(columns, cells)
        {
            Proteins = List("Proteins");
            PositionsWithinProteins = List("Positions within proteins")
                .Select(position => int.Parse(position, NumberStyles.Integer, CultureInfo.InvariantCulture)).ToArray();
            LeadingProteins = List("Leading proteins");
            Protein = this["Protein"];
            Position = Integer("Position");
            AminoAcid = this["Amino acid"];
            LocalizationProbability = Number("Localization prob");
            ScoreDifference = Number("Score diff");
            Pep = Number("PEP");
            Score = Number("Score");
            SequenceWindow = this["Sequence window"];
            EvidenceIds = List("Evidence IDs");
        }

        /// <summary>The proteins, parallel to <see cref="PositionsWithinProteins"/> (not to Positions).</summary>
        public IReadOnlyList<string> Proteins { get; }

        /// <summary>The site's position in each of <see cref="Proteins"/>.</summary>
        public IReadOnlyList<int> PositionsWithinProteins { get; }

        public IReadOnlyList<string> LeadingProteins { get; }

        /// <summary>The protein the site is reported on.</summary>
        public string? Protein { get; }

        /// <summary>The site's position in <see cref="Protein"/>.</summary>
        public int? Position { get; }

        public string? AminoAcid { get; }
        public double? LocalizationProbability { get; }
        public double? ScoreDifference { get; }
        public double? Pep { get; }
        public double? Score { get; }
        public string? SequenceWindow { get; }
        public IReadOnlyList<string> EvidenceIds { get; }
    }
}
