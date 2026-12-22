using System;
using System.Collections.Generic;
using System.Net;
using System.Net.Http;
using System.Net.Http.Headers;
using System.Text;
using System.Text.RegularExpressions;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;
using Newtonsoft.Json;
using Newtonsoft.Json.Linq;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// Lists and downloads one PRIDE project that is not public yet, with the reviewer token PRIDE gives its referees.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Separate from <see cref="PrideArchiveClient"/>, which reads public projects and never holds a secret. The token opens
    /// one project, so no method takes an accession. The client logs in at its first request, and once more when PRIDE stops
    /// accepting that login. Create one per project; it may be used from several threads.
    /// </para>
    /// <para>
    /// <b>What cannot be checked.</b> PRIDE has no checksums for a project before it is public. A download is checked against
    /// the size PRIDE lists (not for a <c>.gz</c>, whose listed size can be wrong) and searched for the error text EBI's
    /// storage has written into files; nothing else shows that it is intact. There is no second file list either, so a
    /// file missing from PRIDE's list cannot be noticed.
    /// </para>
    /// <para>
    /// <b>Secrets.</b> The reviewer token, the login PRIDE returns for it and every download link each open the project. All
    /// three stay in memory in this client, and no exception message carries one.
    /// </para>
    /// </remarks>
    public sealed class PrideReviewerClient : IDisposable
    {
        /// <summary>PRIDE's private API. Requests name it in full, so a supplied client's base address cannot redirect a secret.</summary>
        private const string BaseAddress = "https://www.ebi.ac.uk/pride/private/ws/archive/v2/";

        private const int PageSize = 100;

        // What an Authorization header can carry (RFC 6750). Checked here because .NET's own complaint quotes the value.
        private static readonly Regex BearerShape = new(@"\A[A-Za-z0-9._~+/-]+=*\z", RegexOptions.CultureInvariant);

        private readonly PrideReviewerLogin _login;
        private readonly HttpClient _ownedHttpClient;
        private readonly PrideArchiveClient _archive; // its download code, for a link in place of a public location
        private readonly DownloadEngine _engine;
        private readonly SemaphoreSlim _loginGate = new(1, 1);
        private string _bearer;
        private volatile Dictionary<string, string> _links; // by file name, from the latest list

        /// <summary>Creates a client with its own <see cref="HttpClient"/>. No request is made.</summary>
        /// <param name="login">The project's accession and reviewer token. Must not be null.</param>
        public PrideReviewerClient(PrideReviewerLogin login)
            : this(login, new HttpClient { Timeout = TimeSpan.FromSeconds(100) }, ownsHttpClient: true)
        {
        }

        /// <summary>
        /// Creates a client over a supplied <see cref="HttpClient"/>, which the caller keeps: it is not disposed by
        /// <see cref="Dispose"/>. No login is ever set on it, so it can serve other clients too. If it has no
        /// <see cref="HttpClient.BaseAddress"/>, the public PRIDE Archive address is set, as <see cref="PrideArchiveClient"/> does.
        /// </summary>
        /// <param name="login">The project's accession and reviewer token. Must not be null.</param>
        /// <param name="httpClient">The HTTP client to use. Must not be null.</param>
        public PrideReviewerClient(PrideReviewerLogin login, HttpClient httpClient)
            : this(login, httpClient, ownsHttpClient: false)
        {
        }

        private PrideReviewerClient(PrideReviewerLogin login, HttpClient httpClient, bool ownsHttpClient)
        {
            _login = login ?? throw new ArgumentNullException(nameof(login));
            _archive = new PrideArchiveClient(httpClient);
            _engine = _archive.Engine;
            _engine.QuotesReason = false;
            _ownedHttpClient = ownsHttpClient ? httpClient : null;
        }

        /// <summary>How long a download may deliver nothing before it is abandoned; see <see cref="PrideArchiveClient.BodyStallTimeout"/>.</summary>
        public TimeSpan BodyStallTimeout { get => _engine.BodyStallTimeout; init => _engine.BodyStallTimeout = value; }

        /// <summary>How many times a transient failure is retried after the first attempt. Tests set 0.</summary>
        internal int MaxRetries { get => _engine.MaxRetries; init => _engine.MaxRetries = value; }

        /// <summary>Waits out a backoff. Tests replace it.</summary>
        internal Func<TimeSpan, CancellationToken, Task> RetryDelay { get => _engine.RetryDelay; init => _engine.RetryDelay = value; }

        /// <summary>Lists the project's files, in PRIDE's order.</summary>
        /// <param name="cancellationToken">Cancels the login or the listing.</param>
        /// <exception cref="MzLibException">PRIDE refused the accession and token; or its answer could not be read, or gave fewer files than it said there are.</exception>
        /// <exception cref="HttpRequestException">PRIDE answered with another failure status, did not answer in time, or the connection failed. A transient failure is thrown only after its retries are spent.</exception>
        /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
        public async Task<IReadOnlyList<PrideReviewerFile>> GetFilesAsync(CancellationToken cancellationToken = default)
        {
            var files = new List<PrideReviewerFile>();
            var sizes = new Dictionary<string, long>(StringComparer.Ordinal);
            var links = new Dictionary<string, string>(StringComparer.Ordinal);
            long received = 0;
            long? total = null;

            for (int page = 0; ; page++)
            {
                FilePage answer = ReadPage(await GetPageAsync(page, cancellationToken).ConfigureAwait(false), page);
                total = answer.Page?.TotalElements ?? total;
                List<FileEntry> entries = answer.Embedded?.Files ?? new List<FileEntry>();

                // PRIDE leaves "_embedded" out of an empty page. On the first page that is an empty project only if PRIDE
                // says so; anything else is an answer this does not understand, not a project with no files.
                if (page == 0 && entries.Count == 0 && total != 0)
                    throw new MzLibException("PRIDE's answer to the reviewer's file list holds no files, and does not say that the project has none.");

                int before = files.Count;
                foreach (FileEntry entry in entries)
                {
                    if (string.IsNullOrWhiteSpace(entry?.FileName))
                        throw new MzLibException($"PRIDE's reviewer file list names a file with no name (page {page}).");
                    if (sizes.TryGetValue(entry.FileName, out long size))
                    {
                        if (size != entry.FileSizeBytes)
                            throw new MzLibException($"PRIDE's reviewer file list has two different files named '{entry.FileName}'.");
                        continue;
                    }

                    sizes.Add(entry.FileName, entry.FileSizeBytes);
                    links.Add(entry.FileName, entry.Links?.Download?.Href);
                    files.Add(new PrideReviewerFile(entry.FileName, entry.FileSizeBytes, entry.Category()));
                }

                if (entries.Count > 0 && files.Count == before)
                    throw new MzLibException($"PRIDE's reviewer file list repeats itself at page {page}, so it cannot be read to its end.");

                received += entries.Count;
                if (total.HasValue ? received >= total || entries.Count == 0 : entries.Count < PageSize)
                    break;
            }

            if (files.Count < total)
                throw new MzLibException($"PRIDE's reviewer file list gave {files.Count} of the {total} files it says the project has.");

            _links = links;
            return files;
        }

        /// <summary>
        /// Downloads one file to <paramref name="destinationDirectory"/>. It is written beside its destination and moved
        /// into place only when it is whole.
        /// </summary>
        /// <remarks>
        /// Checked as the class remarks describe. PRIDE sends no version tag for these files, so a download that is cut off
        /// starts again from its first byte: carrying on could join two versions of the file with nothing to show it.
        /// </remarks>
        /// <param name="file">A file from <see cref="GetFilesAsync"/>.</param>
        /// <param name="destinationDirectory">The directory to write into; created if it does not exist.</param>
        /// <param name="overwrite">
        /// When true (the default) an existing file is replaced. When false, an existing file of the listed size is left
        /// untouched and not downloaded; a <c>.gz</c>, or a file with no listed size, is left whatever its size.
        /// </param>
        /// <param name="cancellationToken">Cancels the download.</param>
        /// <returns>The path of the written (or already-present) file.</returns>
        /// <exception cref="ArgumentNullException"><paramref name="file"/> is null.</exception>
        /// <exception cref="ArgumentException">The directory is blank, or the file's name is not a bare file name.</exception>
        /// <exception cref="MzLibException">PRIDE refused the accession and token, the project no longer lists the file, its link is not one a secret may be sent to, or the file failed its checks on every attempt.</exception>
        /// <exception cref="HttpRequestException">The download failed. A transient failure is thrown only after its retries are spent. The message names the file and host, never the link.</exception>
        /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
        public async Task<string> DownloadFileAsync(PrideReviewerFile file, string destinationDirectory, bool overwrite = true,
            CancellationToken cancellationToken = default)
        {
            if (file == null)
                throw new ArgumentNullException(nameof(file));
            CheckDirectory(destinationDirectory);

            if (_links == null)
                await GetFilesAsync(cancellationToken).ConfigureAwait(false);

            string bearer = _bearer;
            try
            {
                return await DownloadOnceAsync(file, destinationDirectory, overwrite, cancellationToken).ConfigureAwait(false);
            }
            catch (HttpRequestException e) when (e.StatusCode is HttpStatusCode.Unauthorized or HttpStatusCode.Forbidden)
            {
                // The link has run out. A new login gives new ones, for this file and those after it.
                await BearerAsync(bearer, cancellationToken).ConfigureAwait(false);
                await GetFilesAsync(cancellationToken).ConfigureAwait(false);
                return await DownloadOnceAsync(file, destinationDirectory, overwrite, cancellationToken).ConfigureAwait(false);
            }
        }

        /// <summary>
        /// Lists the project's files and downloads those <paramref name="filter"/> selects, one after another, each as
        /// <see cref="DownloadFileAsync"/> does. The first failure ends the call; the files before it stay. Call again with
        /// <paramref name="overwrite"/> false to fetch only what is missing.
        /// </summary>
        /// <param name="destinationDirectory">The directory to write into; created if it does not exist.</param>
        /// <param name="filter">Selects the files; null for all of them.</param>
        /// <param name="overwrite">As for <see cref="DownloadFileAsync"/>.</param>
        /// <param name="cancellationToken">Cancels the listing, or between and during downloads.</param>
        /// <returns>The paths of the files, in PRIDE's order. Empty if none was selected.</returns>
        /// <exception cref="ArgumentException">The directory is blank, or a file's name is not a bare file name.</exception>
        /// <exception cref="MzLibException">As for <see cref="GetFilesAsync"/> and <see cref="DownloadFileAsync"/>.</exception>
        /// <exception cref="HttpRequestException">As for <see cref="GetFilesAsync"/> and <see cref="DownloadFileAsync"/>.</exception>
        /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
        public async Task<IReadOnlyList<string>> DownloadFilesAsync(string destinationDirectory,
            Func<PrideReviewerFile, bool> filter = null, bool overwrite = true, CancellationToken cancellationToken = default)
        {
            CheckDirectory(destinationDirectory);

            var paths = new List<string>();
            foreach (PrideReviewerFile file in await GetFilesAsync(cancellationToken).ConfigureAwait(false))
            {
                if (filter == null || filter(file))
                    paths.Add(await DownloadFileAsync(file, destinationDirectory, overwrite, cancellationToken).ConfigureAwait(false));
            }
            return paths;
        }

        /// <summary>Forgets the login and the links, and disposes the <see cref="HttpClient"/> if this client created it.</summary>
        public void Dispose()
        {
            _bearer = null;
            _links = null;
            _archive.Dispose();
            _ownedHttpClient?.Dispose();
        }

        private static void CheckDirectory(string destinationDirectory)
        {
            if (string.IsNullOrWhiteSpace(destinationDirectory))
                throw new ArgumentException("A destination directory is required.", nameof(destinationDirectory));
        }

        private Task<string> DownloadOnceAsync(PrideReviewerFile file, string destinationDirectory, bool overwrite,
            CancellationToken cancellationToken)
        {
            if (!_links.TryGetValue(file.FileName, out string link))
                throw new MzLibException($"The PRIDE project this reviewer login opens lists no file named '{file.FileName}'.");

            // A gzip file carries its own checksum, so a damaged one is at least found when it is opened.
            bool sizeIsKnown = file.FileSizeBytes > 0 && !file.FileName.EndsWith(".gz", StringComparison.OrdinalIgnoreCase);
            PrideFileChecksum expected = sizeIsKnown
                ? new PrideFileChecksum(file.FileName, string.Empty, file.FileSizeBytes) { Source = "PRIDE's file list" }
                : null;

            return _archive.DownloadFromAsync(SafeLink(link, file.FileName), file.FileName, destinationDirectory, expected,
                overwrite, cancellationToken);
        }

        /// <summary>
        /// The link, if it leads to EBI, over HTTPS: a link is a secret, so it is never sent anywhere else or in the clear.
        /// The message says what is wrong with it and not what it is.
        /// </summary>
        private static string SafeLink(string link, string fileName)
        {
            if (!Uri.TryCreate(link, UriKind.Absolute, out Uri uri)
                || !(uri.Host.Equals("ebi.ac.uk", StringComparison.OrdinalIgnoreCase)
                     || uri.Host.EndsWith(".ebi.ac.uk", StringComparison.OrdinalIgnoreCase)))
                throw new MzLibException($"PRIDE gives no download link at EBI for '{fileName}', so it was not requested.");

            if (uri.Scheme == Uri.UriSchemeHttps)
                return link;
            if (uri.Scheme == Uri.UriSchemeHttp && uri.IsDefaultPort)
                return "https" + link.Trim()[Uri.UriSchemeHttp.Length..]; // the same address, encrypted
            throw new MzLibException($"PRIDE's download link for '{fileName}' is not an HTTPS link, so it was not requested.");
        }

        /// <summary>One page of the file list, logging in first if need be, and once more if PRIDE no longer accepts the login.</summary>
        private async Task<string> GetPageAsync(int page, CancellationToken cancellationToken)
        {
            string bearer = await BearerAsync(rejected: null, cancellationToken).ConfigureAwait(false);
            try
            {
                return await SendAsync(PageRequest, "the reviewer's file list", cancellationToken).ConfigureAwait(false);
            }
            catch (HttpRequestException e) when (e.StatusCode == HttpStatusCode.Unauthorized)
            {
                bearer = await BearerAsync(rejected: bearer, cancellationToken).ConfigureAwait(false);
                return await SendAsync(PageRequest, "the reviewer's file list", cancellationToken).ConfigureAwait(false);
            }

            HttpRequestMessage PageRequest()
            {
                var request = new HttpRequestMessage(HttpMethod.Get, $"{BaseAddress}projects/reviewer-token/files?page={page}&pageSize={PageSize}");
                request.Headers.Authorization = new AuthenticationHeaderValue("Bearer", bearer);
                request.Headers.Accept.Add(new MediaTypeWithQualityHeaderValue("application/json"));
                return request;
            }
        }

        /// <summary>
        /// The bearer token in use, logging in if there is none or if it is <paramref name="rejected"/>. A caller whose
        /// token another caller has already replaced gets the new one, with no second login.
        /// </summary>
        private async Task<string> BearerAsync(string rejected, CancellationToken cancellationToken)
        {
            await _loginGate.WaitAsync(cancellationToken).ConfigureAwait(false);
            try
            {
                if (_bearer == null || _bearer == rejected)
                    _bearer = await LogInAsync(cancellationToken).ConfigureAwait(false);
                return _bearer;
            }
            finally
            {
                _loginGate.Release();
            }
        }

        private async Task<string> LogInAsync(CancellationToken cancellationToken)
        {
            string answer;
            try
            {
                answer = await SendAsync(LoginRequest, "the reviewer login", cancellationToken).ConfigureAwait(false);
            }
            catch (HttpRequestException e) when (e.StatusCode is HttpStatusCode.BadRequest or HttpStatusCode.Unauthorized or HttpStatusCode.Forbidden)
            {
                throw new MzLibException(
                    $"PRIDE refused the reviewer login (status {(int)e.StatusCode}). Check that the accession and the token belong together, and that the token is the latest one PRIDE gave.", e);
            }

            string bearer = answer.Trim();
            if (!BearerShape.IsMatch(bearer))
                throw new MzLibException("PRIDE accepted the reviewer login but did not answer with an access token.");
            return bearer;

            // The wrapper is not in PRIDE's API description, which gives the bare object. The bare object answers 500 and
            // this one 200 (measured 2026-09-29).
            HttpRequestMessage LoginRequest()
            {
                string body = JsonConvert.SerializeObject(new { Credentials = new { username = _login.Accession, password = _login.Token } });
                var request = new HttpRequestMessage(HttpMethod.Post, BaseAddress + "reviewer_token_login")
                {
                    Content = new StringContent(body, Encoding.UTF8, "application/json")
                };
                request.Headers.Accept.Add(new MediaTypeWithQualityHeaderValue("text/plain"));
                return request;
            }
        }

        /// <summary>
        /// Sends a request, retrying a transient failure, and returns the body of a success. The message for any other status
        /// holds the number only: PRIDE's own words could repeat what was sent.
        /// </summary>
        private Task<string> SendAsync(Func<HttpRequestMessage> newRequest, string described, CancellationToken cancellationToken) =>
            _engine.WithRetryAsync(async () =>
            {
                using HttpResponseMessage response = await _engine.SendAsync(newRequest(), HttpCompletionOption.ResponseContentRead,
                    cancellationToken, described).ConfigureAwait(false);
                if (!response.IsSuccessStatusCode)
                    throw DownloadEngine.StatusFailure(response, $"PRIDE request failed with status {(int)response.StatusCode} for {described}.");
                return await response.Content.ReadAsStringAsync(cancellationToken).ConfigureAwait(false);
            }, _engine.HostOf(BaseAddress), cancellationToken);

        private static FilePage ReadPage(string json, int page)
        {
            try
            {
                if (JsonConvert.DeserializeObject<FilePage>(json) is { } answer)
                    return answer;
            }
            catch (JsonException)
            {
                // Not passed on: its message can quote the text it stopped at, which can be a link.
            }
            throw new MzLibException($"PRIDE's answer to the reviewer's file list could not be read (page {page}).");
        }

        private sealed class FilePage
        {
            [JsonProperty("_embedded")] public EmbeddedFiles Embedded { get; set; }
            [JsonProperty("page")] public PageCounts Page { get; set; }
        }

        private sealed class EmbeddedFiles
        {
            [JsonProperty("files")] public List<FileEntry> Files { get; set; }
        }

        private sealed class PageCounts
        {
            [JsonProperty("totalElements")] public long? TotalElements { get; set; }
        }

        private sealed class FileEntry
        {
            [JsonProperty("fileName")] public string FileName { get; set; }
            [JsonProperty("fileSizeBytes", NullValueHandling = NullValueHandling.Ignore)] public long FileSizeBytes { get; set; }
            [JsonProperty("fileCategory")] public JToken FileCategory { get; set; }
            [JsonProperty("_links")] public EntryLinks Links { get; set; }

            /// <summary>The category, given as a term (as the public API does) or as its bare value.</summary>
            public CvParam Category() => FileCategory switch
            {
                JObject term => new CvParam
                {
                    CvLabel = Text(term, "cvLabel"),
                    Accession = Text(term, "accession"),
                    Name = Text(term, "name"),
                    Value = Text(term, "value")
                },
                JValue { Type: JTokenType.String } value => new CvParam { Value = (string)value },
                _ => new CvParam()
            };

            private static string Text(JObject term, string field) => term[field] is JValue { Value: string text } ? text : string.Empty;
        }

        private sealed class EntryLinks
        {
            [JsonProperty("download")] public EntryLink Download { get; set; }
        }

        private sealed class EntryLink
        {
            [JsonProperty("href")] public string Href { get; set; }
        }
    }
}
