using MzLibUtil;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// One file of a project that is not public yet, as <see cref="PrideReviewerClient.GetFilesAsync"/> lists it.
    /// </summary>
    /// <remarks>
    /// Not a <see cref="PrideArchiveFile"/>, whose locations are public. A private file's download link works for anyone who
    /// has it, with no login (measured 2026-09-29), so the client keeps the links and this object holds none: it is safe to
    /// print, log or serialize.
    /// </remarks>
    public sealed class PrideReviewerFile
    {
        internal PrideReviewerFile(string fileName, long fileSizeBytes, CvParam fileCategory)
        {
            FileName = fileName;
            FileSizeBytes = fileSizeBytes;
            FileCategory = fileCategory;
        }

        /// <summary>The file name (e.g. "run1.raw").</summary>
        public string FileName { get; }

        /// <summary>
        /// The size PRIDE lists, in bytes; 0 when it lists none. For a <c>.gz</c> file it may not be the size of the download:
        /// PRIDE's public list can be more than ten times too large (see <see cref="PrideFileChecksum"/>).
        /// </summary>
        public long FileSizeBytes { get; }

        /// <summary>The file category as a controlled-vocabulary term (e.g. value "RAW"); its fields are empty when PRIDE gives none.</summary>
        public CvParam FileCategory { get; }

        /// <summary>The file name.</summary>
        public override string ToString() => FileName;
    }
}
