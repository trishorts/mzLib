using System;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using Parquet;
using Parquet.Schema;

namespace UsefulProteomicsDatabases.Ensembl
{
    /// <summary>A residue to map: a position on every sequence the databases hold under an accession.</summary>
    /// <param name="Residue">The residue the caller believes is there, or null to take whatever is.</param>
    public sealed record ResidueSite(string Species, string Accession, int Position, char? Residue = null);

    /// <summary>What a write produced: the table's id and every file but the manifest itself.</summary>
    public sealed record ResidueCorrespondenceManifest(string TableId, IReadOnlyList<SnapshotFile> Files);

    /// <summary>
    /// Writes a <see cref="ResidueCorrespondenceMapper"/>'s rows to a directory of Parquet tables:
    ///
    ///   manifest.json                      format, every input with its sha256, every file with its sha256
    ///   rows/&lt;source&gt;__&lt;target&gt;.parquet    the rows from one species to another; isoform and variant rows are in
    ///                                      &lt;species&gt;__&lt;species&gt;, with any paralogs
    ///   proteins/&lt;species&gt;.parquet         which search databases hold each (accession, sequence)
    ///
    /// Rows are in order of accession, sequence sha256 and position, so a reader that wants one protein skips
    /// the row groups that cannot hold it. The rows are streamed: a whole proteome is never held in memory. The same
    /// inputs always give the same bytes, and a directory that is not empty is refused.
    /// </summary>
    public static class ResidueCorrespondenceWriter
    {
        public const string FormatName = "ensembl-residue-correspondence";
        public const int FormatVersion = 1;

        /// <summary>The rows in each row group but a file's last.</summary>
        public const int DefaultRowsPerGroup = 1_000_000;

        private const int ProteinsPerBatch = 256;

        private static readonly string[] Letters = Enumerable.Range(0, 128).Select(c => ((char)c).ToString()).ToArray();

        /// <summary>One column of the row table: its field, and the value a row gives it.</summary>
        private sealed record Column(DataField Field, Func<ResidueCorrespondence, Provenance, string> Text, Func<ResidueCorrespondence, int?> Number);

        /// <summary>The values every row of one file shares.</summary>
        private sealed record Provenance(string SnapshotId, string MsaSha256, string Method, string GeneSetSha256, string TargetGeneSetSha256);

        private static readonly IReadOnlyList<Column> Rows = new[]
        {
            Text("species", (r, _) => r.Species),
            Text("accession", (r, _) => r.Accession),
            Text("sequence_sha256", (r, _) => r.SequenceSha256),
            Number("position", r => r.Position),
            Text("residue", (r, _) => Letter(r.Residue)),
            Text("window", (r, _) => r.Window),
            Text("edge_kind", (r, _) => ResidueCorrespondence.EdgeKindName(r.EdgeKind)),
            Text("target_species", (r, _) => r.TargetSpecies),
            Text("target_accession", (r, _) => r.TargetAccession),
            Text("target_sequence_sha256", (r, _) => r.TargetSequenceSha256),
            Number("target_position", r => r.TargetPosition),
            Text("target_residue", (r, _) => Letter(r.TargetResidue)),
            Text("outcome", (r, _) => ResidueCorrespondence.OutcomeName(r.Outcome)),
            Text("resolution_outcome", (r, _) => r.ResolutionOutcome is { } o ? GeneResolutionTsv.OutcomeName(o) : null),
            Text("pair_status", (r, _) => r.PairStatus is { } s ? OrthologySnapshot.StatusName(s) : null),
            Text("gene_id", (r, _) => r.GeneId),
            Text("target_gene_id", (r, _) => r.TargetGeneId),
            Text("homology_id", (r, _) => r.HomologyId),
            Text("relationship_type", (r, _) => r.RelationshipType),
            Text("ensembl_protein", (r, _) => r.EnsemblProtein),
            Number("ensembl_position", r => r.EnsemblPosition),
            Text("target_ensembl_protein", (r, _) => r.TargetEnsemblProtein),
            Number("target_ensembl_position", r => r.TargetEnsemblPosition),
            Text("orthology_snapshot_id", (r, p) => r.EdgeKind == ResidueEdgeKind.Homolog ? p.SnapshotId : null),
            Text("msa_sha256", (r, p) => r.EdgeKind == ResidueEdgeKind.Homolog ? p.MsaSha256 : null),
            Text("aligner", (r, p) => r.EdgeKind == ResidueEdgeKind.Variant ? null : p.Method),
            Text("gene_set_sha256", (_, p) => p.GeneSetSha256),
            Text("target_gene_set_sha256", (_, p) => p.TargetGeneSetSha256),
        };

        private static readonly ParquetSchema RowSchema = new(Rows.Select(c => c.Field).ToArray<Field>());

        private static readonly ParquetSchema ProteinSchema = new(
            new DataField<string>("search_database_sha256"), new DataField<string>("accession"), new DataField<string>("sequence_sha256"));

        /// <summary>The column names of a table, in order: "rows" or "proteins".</summary>
        public static IReadOnlyList<string> Columns(string table) => (table switch
        {
            "rows" => RowSchema,
            "proteins" => ProteinSchema,
            _ => throw new ArgumentOutOfRangeException(nameof(table), table, "Not a residue-correspondence table.")
        }).GetDataFields().Select(f => f.Name).ToList();

        /// <summary>Maps and writes every residue of every database entry, or only the sites given.</summary>
        /// <param name="sites">The residues to map. When null, every residue of every entry; variant proteoforms are then left
        /// out, because their rows repeat their entry's but for the changed residues.</param>
        /// <exception cref="IOException">The directory exists and is not empty.</exception>
        /// <exception cref="ArgumentException">A site names a species with no proteome, or an accession none of its
        /// databases hold. Nothing is written.</exception>
        public static async Task<ResidueCorrespondenceManifest> WriteAsync(ResidueCorrespondenceMapper mapper, string directory,
            IEnumerable<ResidueSite> sites = null, int rowsPerGroup = DefaultRowsPerGroup, CancellationToken cancellationToken = default)
        {
            ArgumentNullException.ThrowIfNull(mapper);
            ArgumentException.ThrowIfNullOrEmpty(directory);
            ArgumentOutOfRangeException.ThrowIfNegativeOrZero(rowsPerGroup);
            if (Directory.Exists(directory) && Directory.EnumerateFileSystemEntries(directory).Any())
            {
                throw new IOException($"{directory} is not empty. A table is written once, never updated in place.");
            }

            var proteomes = mapper.Proteomes.ToList();
            var wanted = sites == null ? null : SitesByProtein(proteomes, sites);
            string residues = wanted == null ? "every residue of every entry" : $"{wanted.Values.Sum(s => s.Count)} sites, sha256 {SitesSha256(wanted)}";
            string id = TableId(mapper, residues);
            string snapshotId = OrthologySnapshotWriter.SnapshotId(mapper.Snapshot);
            var metadata = new Dictionary<string, string>
            {
                ["residue_correspondence.format"] = $"{FormatName} {FormatVersion}",
                ["residue_correspondence.table_id"] = id,
            };

            var files = new List<SnapshotFile>();
            foreach (var proteome in proteomes)
            {
                files.Add(await WriteProteins(directory, proteome, metadata, cancellationToken));

                var work = proteome.Proteins.Where(p => wanted == null ? !p.IsVariant : wanted.ContainsKey(p));
                var open = new SortedDictionary<string, RowFile>(StringComparer.Ordinal);
                try
                {
                    foreach (var batch in work.Chunk(ProteinsPerBatch))
                    {
                        cancellationToken.ThrowIfCancellationRequested();
                        var mapped = new List<ResidueCorrespondence>[batch.Length];
                        Parallel.For(0, batch.Length, i => mapped[i] = MapAll(mapper, batch[i], wanted?[batch[i]]));
                        foreach (var row in mapped.SelectMany(rows => rows))
                        {
                            if (!open.TryGetValue(row.TargetSpecies, out var file))
                            {
                                var provenance = new Provenance(snapshotId, mapper.Alignment.SourceSha256, mapper.WithinGeneMethod,
                                    proteome.GeneSet.SourceSha256, mapper.Snapshot.GeneSets[row.TargetSpecies].SourceSha256);
                                open[row.TargetSpecies] = file = await RowFile.Create(directory,
                                    $"rows/{proteome.Species}__{row.TargetSpecies}.parquet", provenance, metadata, rowsPerGroup, cancellationToken);
                            }
                            await file.Add(row, cancellationToken);
                        }
                    }
                }
                finally
                {
                    foreach (var file in open.Values)
                    {
                        await file.Close(cancellationToken);
                    }
                }
                files.AddRange(open.Values.Select(f => OrthologySnapshotWriter.Describe(directory, f.RelativePath, f.RowsWritten)));
            }

            files.Sort((x, y) => string.CompareOrdinal(x.Path, y.Path));
            WriteManifest(directory, mapper, proteomes, id, snapshotId, residues, files);
            return new ResidueCorrespondenceManifest(id, files);
        }

        private static List<ResidueCorrespondence> MapAll(ResidueCorrespondenceMapper mapper, CorrespondenceProtein protein,
            IEnumerable<(int Position, char? Residue)> sites)
        {
            var rows = new List<ResidueCorrespondence>();
            foreach (var (position, residue) in sites ?? Enumerable.Range(1, protein.Sequence.Length).Select(i => (i, (char?)null)))
            {
                rows.AddRange(mapper.Map(protein, position, residue));
            }
            return rows;
        }

        private static Dictionary<CorrespondenceProtein, SortedSet<(int Position, char? Residue)>> SitesByProtein(
            IReadOnlyList<CorrespondenceProteome> proteomes, IEnumerable<ResidueSite> sites)
        {
            var bySpecies = proteomes.ToDictionary(p => p.Species, StringComparer.Ordinal);
            var wanted = new Dictionary<CorrespondenceProtein, SortedSet<(int, char?)>>();
            foreach (var site in sites)
            {
                var found = bySpecies.TryGetValue(site.Species ?? "", out var proteome) ? proteome.WithAccession(site.Accession)
                    : throw new ArgumentException($"{site.Accession}: '{site.Species}' has no proteome here.", nameof(sites));
                if (found.Count == 0)
                {
                    throw new ArgumentException($"No {site.Species} search database holds {site.Accession}.", nameof(sites));
                }
                foreach (var protein in found)
                {
                    if (!wanted.TryGetValue(protein, out var positions))
                    {
                        wanted[protein] = positions = new SortedSet<(int, char?)>();
                    }
                    positions.Add((site.Position, site.Residue));
                }
            }
            return wanted;
        }

        private static string SitesSha256(Dictionary<CorrespondenceProtein, SortedSet<(int Position, char? Residue)>> sites) =>
            CorrespondenceProteome.Sha256(string.Join("\n", sites
                .SelectMany(s => s.Value.Select(v => $"{s.Key.Species}\t{s.Key.Accession}\t{s.Key.SequenceSha256}\t{v.Position}\t{v.Residue}"))
                .OrderBy(line => line, StringComparer.Ordinal)));

        /// <summary>A sha256 over the format and every input. Two tables with one id were built from the same bytes the same way.</summary>
        private static string TableId(ResidueCorrespondenceMapper mapper, string residues) =>
            CorrespondenceProteome.Sha256(string.Join("\n", new[]
                {
                    $"{FormatName} {FormatVersion}", OrthologySnapshotWriter.SnapshotId(mapper.Snapshot), mapper.Alignment.SourceSha256,
                    mapper.WithinGeneMethod, string.Join(",", mapper.RelationshipTypes), residues
                }
                .Concat(mapper.Proteomes.SelectMany(p => new[] { p.Species, p.Resolver.Xrefs.SourceSha256 }
                    .Concat(p.SearchDatabaseSha256s.OrderBy(s => s, StringComparer.Ordinal))))));

        private static async Task<SnapshotFile> WriteProteins(string directory, CorrespondenceProteome proteome,
            Dictionary<string, string> metadata, CancellationToken cancellationToken)
        {
            string relative = $"proteins/{proteome.Species}.parquet";
            var held = proteome.Proteins.SelectMany(p => p.SearchDatabaseSha256s.Select(d => (Database: d, Protein: p))).ToList();
            await using (var file = Open(directory, relative))
            await using (var writer = await ParquetWriter.CreateAsync(ProteinSchema, file, Options(ProteinSchema), false, cancellationToken))
            {
                writer.CustomMetadata = metadata;
                using var group = writer.CreateRowGroup();
                await OrthologySnapshotWriter.Strings(group, ProteinSchema, 0, held.Select(h => h.Database));
                await OrthologySnapshotWriter.Strings(group, ProteinSchema, 1, held.Select(h => h.Protein.Accession));
                await OrthologySnapshotWriter.Strings(group, ProteinSchema, 2, held.Select(h => h.Protein.SequenceSha256));
            }
            return OrthologySnapshotWriter.Describe(directory, relative, held.Count);
        }

        private static FileStream Open(string directory, string relative)
        {
            string path = Path.Combine(directory, relative);
            Directory.CreateDirectory(Path.GetDirectoryName(path));
            return File.Create(path);
        }

        /// <summary>
        /// Positions climb by one along a protein, which delta encoding stores in almost nothing. The compression level is
        /// Optimal because Parquet.Net's default, SmallestSize, takes about ten times as long to save about a third.
        /// </summary>
        private static ParquetOptions Options(ParquetSchema schema)
        {
            var options = new ParquetOptions { CompressionMethod = CompressionMethod.Zstd, CompressionLevel = CompressionLevel.Optimal };
            foreach (var field in schema.GetDataFields().Where(f => f.ClrType == typeof(int)))
            {
                options.ColumnEncodingHints[field.Path.ToString()] = EncodingHint.DeltaBinaryPacked;
            }
            return options;
        }

        private static Column Text(string name, Func<ResidueCorrespondence, Provenance, string> value) => new(new DataField<string>(name), value, null);

        private static Column Number(string name, Func<ResidueCorrespondence, int?> value) => new(new DataField<int?>(name), null, value);

        private static string Letter(char? residue) => residue is not char c ? null : c < Letters.Length ? Letters[c] : c.ToString();

        /// <summary>One rows file being written: rows gather until there are enough for a row group.</summary>
        private sealed class RowFile
        {
            private readonly List<ResidueCorrespondence> _pending = new();
            private readonly FileStream _file;
            private readonly ParquetWriter _writer;
            private readonly Provenance _provenance;
            private readonly int _rowsPerGroup;

            private RowFile(string relativePath, FileStream file, ParquetWriter writer, Provenance provenance, int rowsPerGroup) =>
                (RelativePath, _file, _writer, _provenance, _rowsPerGroup) = (relativePath, file, writer, provenance, rowsPerGroup);

            internal string RelativePath { get; }

            internal long RowsWritten { get; private set; }

            internal static async Task<RowFile> Create(string directory, string relative, Provenance provenance,
                Dictionary<string, string> metadata, int rowsPerGroup, CancellationToken cancellationToken)
            {
                var file = Open(directory, relative);
                var writer = await ParquetWriter.CreateAsync(RowSchema, file, Options(RowSchema), false, cancellationToken);
                writer.CustomMetadata = metadata;
                return new RowFile(relative, file, writer, provenance, rowsPerGroup);
            }

            internal async ValueTask Add(ResidueCorrespondence row, CancellationToken cancellationToken)
            {
                _pending.Add(row);
                if (_pending.Count == _rowsPerGroup)
                {
                    await Flush(cancellationToken);
                }
            }

            internal async Task Close(CancellationToken cancellationToken)
            {
                if (_pending.Count > 0)
                {
                    await Flush(cancellationToken);
                }
                await _writer.DisposeAsync();
                await _file.DisposeAsync();
            }

            private async Task Flush(CancellationToken cancellationToken)
            {
                using var group = _writer.CreateRowGroup();
                for (int i = 0; i < Rows.Count; i++)
                {
                    var column = Rows[i];
                    await (column.Text != null
                        ? OrthologySnapshotWriter.Strings(group, RowSchema, i, _pending.Select(r => column.Text(r, _provenance)))
                        : OrthologySnapshotWriter.Values(group, RowSchema, i, _pending.Select(column.Number), cancellationToken));
                }
                RowsWritten += _pending.Count;
                _pending.Clear();
            }
        }

        private static void WriteManifest(string directory, ResidueCorrespondenceMapper mapper, IReadOnlyList<CorrespondenceProteome> proteomes,
            string id, string snapshotId, string residues, IReadOnlyList<SnapshotFile> files)
        {
            using var stream = new MemoryStream();
            using (var json = new Utf8JsonWriter(stream, new JsonWriterOptions { Indented = true, NewLine = "\n" }))
            {
                json.WriteStartObject();
                json.WriteString("format", FormatName);
                json.WriteNumber("format_version", FormatVersion);
                json.WriteString("table_id", id);
                json.WriteString("residues", residues);
                json.WriteString("orthology_snapshot_id", snapshotId);
                json.WriteString("release", mapper.Snapshot.Release);
                json.WriteString("msa_file", mapper.Alignment.SourceFileName);
                json.WriteString("msa_sha256", mapper.Alignment.SourceSha256);
                json.WriteString("aligner", mapper.WithinGeneMethod);
                json.WriteStartArray("relationship_types");
                foreach (string type in mapper.RelationshipTypes) json.WriteStringValue(type);
                json.WriteEndArray();

                json.WriteStartArray("proteomes");
                foreach (var proteome in proteomes)
                {
                    json.WriteStartObject();
                    json.WriteString("species", proteome.Species);
                    json.WriteString("gene_set_file", proteome.GeneSet.SourceFileName);
                    json.WriteString("gene_set_sha256", proteome.GeneSet.SourceSha256);
                    json.WriteString("ensembl_xref_file", proteome.Resolver.Xrefs.SourceFileName);
                    json.WriteString("ensembl_xref_sha256", proteome.Resolver.Xrefs.SourceSha256);
                    json.WriteStartArray("search_database_sha256");
                    foreach (string database in proteome.SearchDatabaseSha256s) json.WriteStringValue(database);
                    json.WriteEndArray();
                    json.WriteEndObject();
                }
                json.WriteEndArray();

                json.WriteStartArray("files");
                foreach (var f in files)
                {
                    json.WriteStartObject();
                    json.WriteString("path", f.Path);
                    json.WriteNumber("rows", f.Rows.Value);
                    json.WriteNumber("bytes", f.Bytes);
                    json.WriteString("sha256", f.Sha256);
                    json.WriteEndObject();
                }
                json.WriteEndArray();
                json.WriteEndObject();
            }
            stream.WriteByte((byte)'\n');
            File.WriteAllBytes(Path.Combine(directory, "manifest.json"), stream.ToArray());
        }
    }
}
