using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// What the readers of MaxQuant's run-dependent tables share: each is detected by its header whatever its name
    /// (authors rename tables in deposits: <c>proteinGroups_Urea.txt</c>), read row by row with columns matched
    /// case-insensitively, and read-only.
    /// </summary>
    public abstract class MaxQuantTableFile<TRow> : ResultFile<TRow> where TRow : MaxQuantTableRow
    {
        public override Software Software { get; set; }

        protected MaxQuantTableFile(string filePath) : base(filePath, Software.MaxQuant) { }

        protected MaxQuantTableFile() : base()
        {
            Software = Software.MaxQuant;
        }

        private protected abstract MaxQuantTable Table { get; }
        private protected abstract TRow Create(MaxQuantColumns columns, string[] cells);

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">
        /// The file is empty, is another table, or holds a cell that cannot be read; the message names the file (and
        /// the line). The header sniff already requires the columns each table is known by.
        /// </exception>
        public override void LoadResults() => Results = EnumerateRecords().ToList();

        /// <summary>The rows, read one at a time as they are enumerated; nothing is kept.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">As <see cref="LoadResults"/>, thrown while enumerating.</exception>
        public IEnumerable<TRow> EnumerateRecords() => MaxQuantTables.EnumerateRows(FilePath, Table, Create);

        /// <exception cref="NotSupportedException">Always.</exception>
        public override void WriteResults(string outputPath) =>
            throw new NotSupportedException($"Writing {MaxQuantTables.Describe(Table)} is not supported; {GetType().Name} only reads it.");
    }

    /// <summary>MaxQuant's proteinGroups.txt: one protein group per row, with its LFQ and iBAQ intensities per experiment.</summary>
    public sealed class MaxQuantProteinGroupsFile : MaxQuantTableFile<MaxQuantProteinGroup>
    {
        public MaxQuantProteinGroupsFile(string filePath) : base(filePath) { }

        /// <summary>Constructor used to initialize from the factory method</summary>
        public MaxQuantProteinGroupsFile() : base() { }

        public override SupportedFileType FileType => SupportedFileType.MaxQuantProteinGroups;
        private protected override MaxQuantTable Table => MaxQuantTable.ProteinGroups;
        private protected override MaxQuantProteinGroup Create(MaxQuantColumns columns, string[] cells) => new(columns, cells);
    }

    /// <summary>MaxQuant's peptides.txt: one peptide sequence per row.</summary>
    public sealed class MaxQuantPeptidesFile : MaxQuantTableFile<MaxQuantPeptide>
    {
        public MaxQuantPeptidesFile(string filePath) : base(filePath) { }

        /// <summary>Constructor used to initialize from the factory method</summary>
        public MaxQuantPeptidesFile() : base() { }

        public override SupportedFileType FileType => SupportedFileType.MaxQuantPeptides;
        private protected override MaxQuantTable Table => MaxQuantTable.Peptides;
        private protected override MaxQuantPeptide Create(MaxQuantColumns columns, string[] cells) => new(columns, cells);
    }

    /// <summary>MaxQuant's modificationSpecificPeptides.txt: one modified form of a peptide per row.</summary>
    public sealed class MaxQuantModificationSpecificPeptidesFile : MaxQuantTableFile<MaxQuantPeptide>
    {
        public MaxQuantModificationSpecificPeptidesFile(string filePath) : base(filePath) { }

        /// <summary>Constructor used to initialize from the factory method</summary>
        public MaxQuantModificationSpecificPeptidesFile() : base() { }

        public override SupportedFileType FileType => SupportedFileType.MaxQuantModificationSpecificPeptides;
        private protected override MaxQuantTable Table => MaxQuantTable.ModificationSpecificPeptides;
        private protected override MaxQuantPeptide Create(MaxQuantColumns columns, string[] cells) => new(columns, cells);
    }

    /// <summary>
    /// A MaxQuant Sites table, named after its modification (<c>Phospho (STY)Sites.txt</c>): one modification site per row.
    /// </summary>
    public sealed class MaxQuantSitesFile : MaxQuantTableFile<MaxQuantSite>
    {
        public MaxQuantSitesFile(string filePath) : base(filePath) { }

        /// <summary>Constructor used to initialize from the factory method</summary>
        public MaxQuantSitesFile() : base() { }

        public override SupportedFileType FileType => SupportedFileType.MaxQuantSites;
        private protected override MaxQuantTable Table => MaxQuantTable.Sites;
        private protected override MaxQuantSite Create(MaxQuantColumns columns, string[] cells) => new(columns, cells);
    }
}
