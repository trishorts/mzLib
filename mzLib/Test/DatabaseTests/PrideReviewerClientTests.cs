using MzLibUtil;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>
/// Offline only. A live test needs a reviewer token for a project that is not public, and that secret does not belong in CI;
/// the request and answer shapes come from measurements made against PRIDE on 2026-09-29. Every name here is made up.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideReviewerClientTests
{
    private const string Accession = "PXD999999";
    private const string Token = "TOKENS3CRET";
    private const string Bearer = "BEARERS3CRET.a-b_c";
    private const string LinkSecret = "LINKS3CRET";
    private const string Api = "https://www.ebi.ac.uk/pride/private/ws/archive/v2/";

    private string _directory;

    [SetUp]
    public void SetUp() => _directory = Path.Combine(TestContext.CurrentContext.TestDirectory, "PrideReviewer_" + Guid.NewGuid().ToString("N"));

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_directory))
            Directory.Delete(_directory, true);
    }

    private sealed record Sent(HttpMethod Method, string Uri, string Authorization, string Accept, string Body, string Range);

    /// <summary>A stand-in for PRIDE: it logs in, lists <see cref="Pages"/> and serves "body of NAME", unless told otherwise.</summary>
    private sealed class FakePride : HttpMessageHandler
    {
        public List<Sent> Requests { get; } = new();
        public List<string> Pages { get; } = new();
        public Func<int, HttpResponseMessage> Login = _ => Text(Bearer + "\n");
        public Func<int, HttpResponseMessage> List;
        public Func<int, string, HttpResponseMessage> File = (_, name) => Text(BodyOf(name));

        public int Logins => Requests.Count(r => r.Method == HttpMethod.Post);
        public int Lists => Requests.Count(r => r.Uri.StartsWith(Api + "projects/", StringComparison.Ordinal));
        public List<Sent> Downloads => Requests.Where(r => !r.Uri.StartsWith(Api, StringComparison.Ordinal)).ToList();

        protected override async Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
        {
            cancellationToken.ThrowIfCancellationRequested();
            string uri = request.RequestUri.AbsoluteUri;
            string body = request.Content == null ? null : await request.Content.ReadAsStringAsync(cancellationToken);
            lock (Requests)
                Requests.Add(new Sent(request.Method, uri, request.Headers.Authorization?.ToString(), request.Headers.Accept.ToString(), body, request.Headers.Range?.ToString()));

            if (uri == Api + "reviewer_token_login")
                return Login(Logins);
            if (uri.StartsWith(Api + "projects/reviewer-token/files?", StringComparison.Ordinal))
            {
                if (List != null)
                    return List(Lists);
                int page = int.Parse(uri.Split("page=")[1].Split('&')[0]);
                return Text(page < Pages.Count ? Pages[page] : "{}");
            }
            return File(Downloads.Count, Path.GetFileName(request.RequestUri.AbsolutePath));
        }
    }

    private static HttpResponseMessage Text(string text, HttpStatusCode status = HttpStatusCode.OK) =>
        new(status) { Content = new ByteArrayContent(Encoding.UTF8.GetBytes(text)) };

    // PRIDE's own words repeat every secret: none may reach a message.
    private static HttpResponseMessage Refuse(HttpStatusCode status) =>
        new(status) { ReasonPhrase = Token + Bearer, Content = new StringContent($"{Token} {Bearer} {LinkSecret}") };

    private static string BodyOf(string name) => "body of " + name;

    private static string Link(string name) => $"https://www.ebi.ac.uk/pride/private/files/{name}?token={LinkSecret}";

    private static string Entry(string name, long? size = null, string link = null, string category = """{ "accession": "PRIDE:0000404", "name": "Associated raw file URI", "value": "RAW", "cvLabel": "PRIDE" }""") =>
        $$"""{ "fileName": "{{name}}", "fileSizeBytes": {{size ?? BodyOf(name).Length}}, "fileCategory": {{category}}, "_links": { "download": { "href": "{{link ?? Link(name)}}" } } }""";

    private static string Page(IEnumerable<string> entries, long? total = null) =>
        $$"""{ "_embedded": { "files": [ {{string.Join(",", entries)}} ] }{{(total == null ? "" : $", \"page\": {{ \"totalElements\": {total} }}")}} }""";

    private static IEnumerable<string> Names(int from, int count) => Enumerable.Range(from, count).Select(i => $"f{i}.raw");

    private static PrideReviewerClient Client(FakePride pride, int maxRetries = 0) =>
        new(new PrideReviewerLogin(Accession, Token), new HttpClient(pride)) { MaxRetries = maxRetries, RetryDelay = (_, _) => Task.CompletedTask };

    private static FakePride PrideWith(params string[] entries)
    {
        var pride = new FakePride();
        pride.Pages.Add(Page(entries));
        return pride;
    }

    private static void HoldsNoSecret(string text)
    {
        Assert.That(text, Is.Not.Empty);
        Assert.That(text, Does.Not.Contain("S3CRET"));
    }

    private string[] FilesOnDisk() => Directory.Exists(_directory) ? Directory.GetFiles(_directory).Select(Path.GetFileName).Order().ToArray() : Array.Empty<string>();

    // ---- the login object ----------------------------------------------------

    [Test]
    public void Login_ShowsNoneOfItsValues()
    {
        var login = new PrideReviewerLogin(Accession, Token);

        Assert.That(login.ToString(), Is.EqualTo("a PRIDE reviewer login"));
        Assert.That(Newtonsoft.Json.JsonConvert.SerializeObject(login), Is.EqualTo("{}"));
        Assert.That(System.Text.Json.JsonSerializer.Serialize(login), Is.EqualTo("{}"));
    }

    [TestCase(null, Token, "accession")]
    [TestCase(" ", Token, "accession")]
    [TestCase(Token, Accession, "accession")] // swapped: the message must not show the token
    [TestCase(Accession, null, "token")]
    [TestCase(Accession, " ", "token")]
    [TestCase(Accession, "TOKENS3CRET\nX", "token")]
    public void Login_RefusesAValueThatCannotBeRight_WithoutRepeatingIt(string accession, string token, string parameter)
    {
        var e = Assert.Throws<ArgumentException>(() => new PrideReviewerLogin(accession, token));

        Assert.That(e.ParamName, Is.EqualTo(parameter));
        HoldsNoSecret(e.ToString());
    }

    // ---- what is sent --------------------------------------------------------

    [Test]
    public async Task GetFiles_LogsInWithTheWrappedBody_ThenListsWithTheBearer()
    {
        FakePride pride = PrideWith(Entry("a.raw", 12));
        using var client = new PrideReviewerClient(new PrideReviewerLogin(" pxd999999 ", $" {Token}\r\n"), new HttpClient(pride));

        IReadOnlyList<PrideReviewerFile> files = await client.GetFilesAsync();

        Assert.That(pride.Requests, Is.EqualTo(new[]
        {
            new Sent(HttpMethod.Post, Api + "reviewer_token_login", null, "text/plain", $$$"""{"Credentials":{"username":"{{{Accession}}}","password":"{{{Token}}}"}}""", null),
            new Sent(HttpMethod.Get, Api + "projects/reviewer-token/files?page=0&pageSize=100", "Bearer " + Bearer, "application/json", null, null)
        }));
        PrideReviewerFile file = files.Single();
        Assert.That((file.FileName, file.FileSizeBytes, file.ToString()), Is.EqualTo(("a.raw", 12L, "a.raw")));
        Assert.That((file.FileCategory.Accession, file.FileCategory.Name, file.FileCategory.Value, file.FileCategory.CvLabel),
            Is.EqualTo(("PRIDE:0000404", "Associated raw file URI", "RAW", "PRIDE")));
    }

    [Test]
    public async Task SuppliedClient_KeepsNoLogin_IsNotDisposed_AndItsBaseAddressIsNotUsed()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        using var http = new HttpClient(pride) { BaseAddress = new Uri("https://elsewhere.example.org/") };

        using (var client = new PrideReviewerClient(new PrideReviewerLogin(Accession, Token), http))
            await client.DownloadFilesAsync(_directory);

        Assert.That(http.DefaultRequestHeaders, Is.Empty);
        Assert.That(pride.Requests.Select(r => new Uri(r.Uri).Host), Is.All.EqualTo("www.ebi.ac.uk"));
        Assert.That((await http.GetAsync(Link("x"))).IsSuccessStatusCode, Is.True, "still usable");
    }

    [Test]
    public void Constructors_RefuseNull_AndTheOwnedClientIsDisposed()
    {
        var login = new PrideReviewerLogin(Accession, Token);
        Assert.Throws<ArgumentNullException>(() => new PrideReviewerClient(null));
        Assert.Throws<ArgumentNullException>(() => new PrideReviewerClient(login, null));

        var client = new PrideReviewerClient(login) { BodyStallTimeout = TimeSpan.FromSeconds(7) };
        Assert.That(client.BodyStallTimeout, Is.EqualTo(TimeSpan.FromSeconds(7)));
        Assert.That(client.MaxRetries, Is.EqualTo(3));
        Assert.That(client.RetryDelay, Is.Not.Null);
        client.Dispose();
        Assert.ThrowsAsync<ObjectDisposedException>(() => client.GetFilesAsync());
    }

    [Test]
    public async Task ListedFiles_CarryNoLink_HoweverTheyAreWrittenOut()
    {
        using PrideReviewerClient client = Client(PrideWith(Entry("a.raw")));
        IReadOnlyList<PrideReviewerFile> files = await client.GetFilesAsync();

        foreach (string text in new[] { Newtonsoft.Json.JsonConvert.SerializeObject(files), System.Text.Json.JsonSerializer.Serialize(files) })
        {
            Assert.That(text, Does.Contain("a.raw"));
            HoldsNoSecret(text);
        }
    }

    // ---- logging in ----------------------------------------------------------

    [TestCase(HttpStatusCode.BadRequest)]
    [TestCase(HttpStatusCode.Unauthorized)]
    [TestCase(HttpStatusCode.Forbidden)]
    public void RefusedLogin_IsNotAnOutage_AndIsNotRetried(HttpStatusCode status)
    {
        var pride = new FakePride { Login = _ => Refuse(status) };
        using PrideReviewerClient client = Client(pride, maxRetries: 3);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync());

        Assert.That(e.Message, Does.Contain($"refused the reviewer login (status {(int)status})"));
        Assert.That(ServiceFailure.IsTransient(e), Is.False);
        Assert.That(pride.Requests, Has.Count.EqualTo(1));
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public void LoginOutage_IsRetried_ThenThrownWithItsStatus()
    {
        var pride = new FakePride { Login = _ => Refuse(HttpStatusCode.InternalServerError) };
        using PrideReviewerClient client = Client(pride, maxRetries: 2);

        var e = Assert.ThrowsAsync<HttpRequestException>(() => client.GetFilesAsync());

        Assert.That(e.StatusCode, Is.EqualTo(HttpStatusCode.InternalServerError));
        Assert.That(e.Message, Does.Contain("failed with status 500"));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
        Assert.That(pride.Logins, Is.EqualTo(3));
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public void LoginRouteGone_IsNeitherARefusalNorAnOutage()
    {
        var pride = new FakePride { Login = _ => Refuse(HttpStatusCode.NotFound) };
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<HttpRequestException>(() => client.GetFilesAsync());

        Assert.That(e.Message, Does.Contain("failed with status 404"));
        Assert.That(ServiceFailure.IsTransient(e), Is.False);
    }

    [TestCase("")]
    [TestCase("<html>BEARERS3CRET</html>")]
    [TestCase("BEARERS3CRET\nX: y")]
    public void LoginAnswerThatIsNoBearer_IsRefused_WithoutRepeatingIt(string answer)
    {
        var pride = new FakePride { Login = _ => Text(answer) };
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync());

        Assert.That(e.Message, Does.Contain("did not answer with an access token"));
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public async Task ExpiredBearer_LogsInOnceMore_AndGoesOn()
    {
        var pride = new FakePride { Login = n => Text("login" + n) };
        pride.List = n => n == 2 ? Refuse(HttpStatusCode.Unauthorized) : Text(Page(new[] { Entry("a.raw") }));
        using PrideReviewerClient client = Client(pride);

        await client.GetFilesAsync();
        Assert.That(await client.GetFilesAsync(), Has.Count.EqualTo(1));

        Assert.That(pride.Requests.Where(r => r.Method == HttpMethod.Get).Select(r => r.Authorization),
            Is.EqualTo(new[] { "Bearer login1", "Bearer login1", "Bearer login2" }));
    }

    [Test]
    public void BearerRefusedTwice_IsAnError()
    {
        var pride = new FakePride { List = _ => Refuse(HttpStatusCode.Unauthorized) };
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<HttpRequestException>(() => client.GetFilesAsync());

        Assert.That(e.Message, Does.Contain("failed with status 401"));
        Assert.That((pride.Logins, pride.Lists), Is.EqualTo((2, 2)));
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public async Task ConcurrentCalls_ShareOneLogin()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        using PrideReviewerClient client = Client(pride);

        await Task.WhenAll(Enumerable.Range(0, 8).Select(_ => Task.Run(() => client.GetFilesAsync())));

        Assert.That((pride.Logins, pride.Lists), Is.EqualTo((1, 8)));
    }

    // ---- the list ------------------------------------------------------------

    [TestCase(null)]
    [TestCase(130L)]
    public async Task GetFiles_ReadsEveryPage(long? total)
    {
        var pride = new FakePride();
        pride.Pages.Add(Page(Names(0, 100).Select(n => Entry(n)), total));
        pride.Pages.Add(Page(Names(100, 30).Select(n => Entry(n)), total));
        using PrideReviewerClient client = Client(pride);

        Assert.That((await client.GetFilesAsync()).Select(f => f.FileName), Is.EqualTo(Names(0, 130)));
        Assert.That(pride.Lists, Is.EqualTo(2));
    }

    [Test]
    public async Task GetFiles_WithNoTotal_AFullLastPage_EndsAtTheEmptyOne()
    {
        FakePride pride = PrideWith(Names(0, 100).Select(n => Entry(n)).ToArray());
        using PrideReviewerClient client = Client(pride);

        Assert.That(await client.GetFilesAsync(), Has.Count.EqualTo(100));
        Assert.That(pride.Lists, Is.EqualTo(2));
    }

    [Test]
    public async Task GetFiles_PagesShorterThanAsked_AreReadToTheTotal()
    {
        var pride = new FakePride();
        pride.Pages.Add(Page(new[] { Entry("a.raw") }, 2));
        pride.Pages.Add(Page(new[] { Entry("b.raw") }, 2));
        using PrideReviewerClient client = Client(pride);

        Assert.That(await client.GetFilesAsync(), Has.Count.EqualTo(2));
    }

    [Test]
    public void GetFiles_FewerThanTheTotal_IsAnError()
    {
        var pride = new FakePride();
        pride.Pages.Add(Page(new[] { Entry("a.raw") }, 3));
        using PrideReviewerClient client = Client(pride);

        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("gave 1 of the 3 files"));
    }

    [Test]
    public void GetFiles_AFileListedTwice_DoesNotStandInForOneThatIsMissing()
    {
        var pride = new FakePride();
        pride.Pages.Add(Page(new[] { Entry("a.raw"), Entry("a.raw"), Entry("b.raw") }, 3));
        using PrideReviewerClient client = Client(pride);

        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("gave 2 of the 3 files"));
    }

    [TestCase(null)]
    [TestCase(200L)]
    public void GetFiles_TheSamePageAgain_IsAnError_NotAnEndlessList(long? total)
    {
        string page = Page(Names(0, 100).Select(n => Entry(n)), total);
        var pride = new FakePride { List = _ => Text(page) };
        using PrideReviewerClient client = Client(pride);

        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("repeats itself at page 1"));
        Assert.That(pride.Lists, Is.EqualTo(2));
    }

    [Test]
    public async Task GetFiles_AnEmptyProject_IsEmptyOnlyWhenPrideSaysSo()
    {
        var pride = new FakePride();
        pride.Pages.Add("""{ "page": { "totalElements": 0 } }""");
        using PrideReviewerClient client = Client(pride);
        Assert.That(await client.GetFilesAsync(), Is.Empty);

        pride.Pages[0] = """{ "somethingElse": [] }""";
        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("holds no files"));
    }

    [TestCase("LINKS3CRET")]
    [TestCase("""[ "LINKS3CRET" ]""")]
    [TestCase("""{ "_embedded": { "files": [ { "fileName": "a.raw", "fileSizeBytes": "LINKS3CRET" } ] } }""")]
    [TestCase("null")]
    public void GetFiles_AnAnswerThatCannotBeRead_IsAnError_ThatDoesNotQuoteIt(string answer)
    {
        var pride = new FakePride();
        pride.Pages.Add(answer);
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync());

        Assert.That(e.Message, Does.Contain("could not be read (page 0)"));
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public void GetFiles_AFileWithNoName_OrTwoSizesForOneName_IsAnError()
    {
        FakePride pride = PrideWith(Entry(" "));
        using PrideReviewerClient client = Client(pride);
        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("no name"));

        pride.Pages[0] = Page(new[] { Entry("a.raw", 1), Entry("a.raw", 2) });
        Assert.That(Assert.ThrowsAsync<MzLibException>(() => client.GetFilesAsync()).Message, Does.Contain("two different files named 'a.raw'"));
    }

    [TestCase("\"RAW\"", "RAW", "")]
    [TestCase("null", "", "")]
    [TestCase("""{ "value": "RAW", "accession": null }""", "RAW", "")]
    public async Task GetFiles_ReadsACategoryInAnyForm(string category, string value, string accession)
    {
        using PrideReviewerClient client = Client(PrideWith(Entry("a.raw", category: category)));

        PrideReviewerFile file = (await client.GetFilesAsync()).Single();

        Assert.That((file.FileCategory.Value, file.FileCategory.Accession), Is.EqualTo((value, accession)));
    }

    // ---- downloads -----------------------------------------------------------

    [Test]
    public async Task DownloadFiles_FetchesTheSelectedOnes_AndSendsNoLoginWithALink()
    {
        FakePride pride = PrideWith(Entry("a.raw"), Entry("b.txt"), Entry("c.raw"));
        using PrideReviewerClient client = Client(pride);

        IReadOnlyList<string> paths = await client.DownloadFilesAsync(_directory, f => f.FileName.EndsWith(".raw"));

        Assert.That(paths, Is.EqualTo(new[] { Path.Combine(_directory, "a.raw"), Path.Combine(_directory, "c.raw") }));
        Assert.That(paths.Select(File.ReadAllText), Is.EqualTo(new[] { BodyOf("a.raw"), BodyOf("c.raw") }));
        Assert.That(FilesOnDisk(), Is.EqualTo(new[] { "a.raw", "c.raw" }));
        Assert.That(pride.Downloads.Select(r => r.Uri), Is.EqualTo(new[] { Link("a.raw"), Link("c.raw") }));
        Assert.That(pride.Downloads.Select(r => r.Authorization), Is.All.Null);
    }

    [Test]
    public async Task DownloadFiles_WithoutOverwrite_FetchesOnlyWhatIsMissingOrTheWrongSize()
    {
        FakePride pride = PrideWith(Entry("a.raw"), Entry("b.raw"), Entry("c.raw"), Entry("d.gz", 999999));
        using PrideReviewerClient client = Client(pride);
        Directory.CreateDirectory(_directory);
        File.WriteAllText(Path.Combine(_directory, "a.raw"), BodyOf("X.raw")); // the right size
        File.WriteAllText(Path.Combine(_directory, "b.raw"), "short");
        File.WriteAllText(Path.Combine(_directory, "d.gz"), "kept");

        Assert.That(await client.DownloadFilesAsync(_directory, overwrite: false), Has.Count.EqualTo(4));

        Assert.That(pride.Downloads.Select(r => r.Uri), Is.EqualTo(new[] { Link("b.raw"), Link("c.raw") }));
        Assert.That(File.ReadAllText(Path.Combine(_directory, "a.raw")), Is.EqualTo(BodyOf("X.raw")));
    }

    [Test]
    public async Task DownloadFile_FromAClientThatHasNotListed_ListsFirst()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        using PrideReviewerClient first = Client(pride);
        PrideReviewerFile file = (await first.GetFilesAsync()).Single();
        using PrideReviewerClient second = Client(pride);

        Assert.That(File.ReadAllText(await second.DownloadFileAsync(file, _directory)), Is.EqualTo(BodyOf("a.raw")));
    }

    [Test]
    public async Task DownloadFile_ThatTheProjectDoesNotList_IsAnError()
    {
        using PrideReviewerClient other = Client(PrideWith(Entry("other.raw")));
        PrideReviewerFile file = (await other.GetFilesAsync()).Single();
        using PrideReviewerClient client = Client(PrideWith(Entry("a.raw")));

        var e = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(file, _directory));
        Assert.That(e.Message, Does.Contain("lists no file named 'other.raw'"));
    }

    [Test]
    public async Task CallerMistakes_AreFoundBeforeAnyRequest()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        using PrideReviewerClient client = Client(pride);
        PrideReviewerFile file = (await client.GetFilesAsync()).Single();
        int before = pride.Requests.Count;

        Assert.ThrowsAsync<ArgumentNullException>(() => client.DownloadFileAsync(null, _directory));
        Assert.ThrowsAsync<ArgumentException>(() => client.DownloadFileAsync(file, " "));
        Assert.ThrowsAsync<ArgumentException>(() => client.DownloadFilesAsync(null));

        Assert.That(pride.Requests, Has.Count.EqualTo(before));
    }

    [Test]
    public void DownloadFile_WhoseNameIsAPath_IsRefused()
    {
        FakePride pride = PrideWith(Entry("../a.raw", 5, Link("a.raw")));
        using PrideReviewerClient client = Client(pride);

        Assert.ThrowsAsync<ArgumentException>(() => client.DownloadFilesAsync(_directory));
        Assert.That(pride.Downloads, Is.Empty);
    }

    [Test]
    public void DownloadOfTheWrongSize_IsTriedAgain_ThenAnError()
    {
        FakePride pride = PrideWith(Entry("a.raw", 5));
        using PrideReviewerClient client = Client(pride, maxRetries: 2);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFilesAsync(_directory));

        Assert.That(e.Message, Does.Contain("'a.raw' from www.ebi.ac.uk came to 13 bytes where PRIDE's file list records 5"));
        Assert.That(pride.Downloads, Has.Count.EqualTo(3));
        Assert.That(FilesOnDisk(), Is.Empty);
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public void DownloadHoldingEbisErrorText_IsAnError()
    {
        const string body = "data<Error><Code>ConnectionClosedException</Code></Error>data";
        FakePride pride = PrideWith(Entry("a.raw", body.Length));
        pride.File = (_, _) => Text(body);
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFilesAsync(_directory));

        Assert.That(e.Message, Does.Contain("holds a server error response"));
        Assert.That(FilesOnDisk(), Is.Empty);
    }

    [TestCase("a.mzid.gz", 999999)]
    [TestCase("a.mzid.GZ", 999999)]
    [TestCase("a.raw", 0)]
    public async Task ListedSizeThatCannotBeTrusted_IsNotChecked(string name, long size)
    {
        using PrideReviewerClient client = Client(PrideWith(Entry(name, size)));

        Assert.That(await client.DownloadFilesAsync(_directory), Has.Count.EqualTo(1));
    }

    [Test]
    public async Task DroppedDownload_StartsAgainFromTheFirstByte()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        pride.File = (n, name) => n == 1
            ? new HttpResponseMessage(HttpStatusCode.OK) { Content = new StreamContent(new DroppingStream(Encoding.UTF8.GetBytes("body"))) }
            : Text(BodyOf(name));
        using PrideReviewerClient client = Client(pride, maxRetries: 1);

        string path = (await client.DownloadFilesAsync(_directory)).Single();

        Assert.That(File.ReadAllText(path), Is.EqualTo(BodyOf("a.raw")));
        Assert.That(pride.Downloads.Select(r => r.Range), Is.EqualTo(new string[] { null, null }));
    }

    [TestCase(HttpStatusCode.Unauthorized)]
    [TestCase(HttpStatusCode.Forbidden)]
    public async Task ExpiredLinks_AreRenewedOnce_ForThisFileAndThoseAfterIt(HttpStatusCode status)
    {
        string List(string round) => Page(new[] { "a.raw", "b.raw", "c.raw" }.Select(n => Entry(n, link: Link(n) + round)));
        var pride = new FakePride { Login = n => Text("login" + n), List = n => Text(List("-round" + n)) };
        pride.File = (n, name) => n == 2 ? Refuse(status) : Text(BodyOf(name));
        using PrideReviewerClient client = Client(pride);

        Assert.That(await client.DownloadFilesAsync(_directory), Has.Count.EqualTo(3));

        Assert.That(pride.Downloads.Select(r => r.Uri), Is.EqualTo(new[]
        {
            Link("a.raw") + "-round1", Link("b.raw") + "-round1", Link("b.raw") + "-round2", Link("c.raw") + "-round2"
        }));
        Assert.That((pride.Logins, pride.Lists), Is.EqualTo((2, 2)));
    }

    [Test]
    public void LinkRefusedAfterRenewal_IsAnError()
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        pride.File = (_, _) => Refuse(HttpStatusCode.Forbidden);
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<HttpRequestException>(() => client.DownloadFilesAsync(_directory));

        Assert.That(e.StatusCode, Is.EqualTo(HttpStatusCode.Forbidden));
        Assert.That(pride.Downloads, Has.Count.EqualTo(2));
    }

    // ---- links ---------------------------------------------------------------

    [TestCase("https://ebi.ac.uk/f?token=LINKS3CRET", "https://ebi.ac.uk/f?token=LINKS3CRET")]
    [TestCase("https://FTP.EBI.AC.UK/f?token=LINKS3CRET", "https://ftp.ebi.ac.uk/f?token=LINKS3CRET")]
    [TestCase("http://www.ebi.ac.uk/f?token=LINKS3CRET", "https://www.ebi.ac.uk/f?token=LINKS3CRET")]
    public async Task ALinkAtEbi_IsFetchedOverHttps(string link, string requested)
    {
        FakePride pride = PrideWith(Entry("a.raw", 0, link));
        using PrideReviewerClient client = Client(pride);

        await client.DownloadFilesAsync(_directory);

        Assert.That(pride.Downloads.Single().Uri, Is.EqualTo(requested));
    }

    [TestCase("https://example.org/f?token=LINKS3CRET")]
    [TestCase("https://notebi.ac.uk/f?token=LINKS3CRET")]
    [TestCase("https://ebi.ac.uk.example.org/f?token=LINKS3CRET")]
    [TestCase("https://www.ebi.ac.uk@example.org/f?token=LINKS3CRET")]
    [TestCase("ftp://ftp.ebi.ac.uk/f?token=LINKS3CRET")]
    [TestCase("http://www.ebi.ac.uk:8080/f?token=LINKS3CRET")]
    [TestCase("LINKS3CRET")]
    [TestCase("")]
    public void AnyOtherLink_IsNeverRequested_NorRepeated(string link)
    {
        FakePride pride = PrideWith(Entry("a.raw", 0, link));
        using PrideReviewerClient client = Client(pride);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFilesAsync(_directory));

        Assert.That(e.Message, Does.Contain("'a.raw'").And.Contain("not requested"));
        Assert.That(pride.Downloads, Is.Empty);
        HoldsNoSecret(e.ToString());
    }

    [Test]
    public async Task AFileWithNoLinkAtAll_IsListed_ButNotDownloaded()
    {
        FakePride pride = PrideWith("""{ "fileName": "a.raw", "fileSizeBytes": null }""");
        using PrideReviewerClient client = Client(pride);

        PrideReviewerFile file = (await client.GetFilesAsync()).Single();
        Assert.That(file.FileSizeBytes, Is.Zero);
        Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(file, _directory));
    }

    // ---- no secret in any failure ---------------------------------------------

    private static IEnumerable<TestCaseData> Failures()
    {
        static TestCaseData Case(string name, Action<FakePride> fail) => new TestCaseData(fail).SetArgDisplayNames(name);
        static HttpResponseMessage Throw() => throw new HttpRequestException("simulated connection failure");
        static HttpResponseMessage TimeOut() => throw new TaskCanceledException("simulated", new TimeoutException());
        static HttpResponseMessage Drop() => new(HttpStatusCode.OK) { Content = new StreamContent(new DroppingStream(new byte[] { 1 })) };

        foreach (HttpStatusCode status in new[] { HttpStatusCode.BadRequest, HttpStatusCode.Unauthorized, HttpStatusCode.Forbidden, HttpStatusCode.NotFound, HttpStatusCode.TooManyRequests, HttpStatusCode.InternalServerError })
        {
            yield return Case($"login {(int)status}", p => p.Login = _ => Refuse(status));
            yield return Case($"list {(int)status}", p => p.List = _ => Refuse(status));
            yield return Case($"download {(int)status}", p => p.File = (_, _) => Refuse(status));
        }
        foreach ((string name, Func<HttpResponseMessage> how) in new (string, Func<HttpResponseMessage>)[] { ("no connection", Throw), ("timeout", TimeOut), ("drop", Drop) })
        {
            yield return Case("login " + name, p => p.Login = _ => how());
            yield return Case("list " + name, p => p.List = _ => how());
            yield return Case("download " + name, p => p.File = (_, _) => how());
        }
        yield return Case("renewed login refused", p =>
        {
            p.Login = n => n == 1 ? Text(Bearer) : Refuse(HttpStatusCode.BadRequest);
            p.File = (_, _) => Refuse(HttpStatusCode.Unauthorized);
        });
    }

    [TestCaseSource(nameof(Failures))]
    public void NoFailure_CarriesASecret_RetriesIncluded(object fail)
    {
        FakePride pride = PrideWith(Entry("a.raw"));
        ((Action<FakePride>)fail)(pride);
        using PrideReviewerClient client = Client(pride, maxRetries: 2);

        Exception e = Assert.CatchAsync(() => client.DownloadFilesAsync(_directory));

        Assert.That(e, Is.InstanceOf<HttpRequestException>().Or.InstanceOf<MzLibException>());
        for (Exception inner = e; inner != null; inner = inner.InnerException)
            HoldsNoSecret(inner.ToString() + string.Join(";", inner.Data.Values.Cast<object>()));
        Assert.That(FilesOnDisk(), Is.Empty);
    }

    [Test]
    public void Cancelling_IsNotAFailure()
    {
        using PrideReviewerClient client = Client(PrideWith(Entry("a.raw")));
        using var cancelled = new CancellationTokenSource();
        cancelled.Cancel();

        Assert.CatchAsync<OperationCanceledException>(() => client.DownloadFilesAsync(_directory, cancellationToken: cancelled.Token));
    }

    /// <summary>Delivers its bytes and then fails, as a connection dropped inside a body does.</summary>
    private sealed class DroppingStream(byte[] bytes) : MemoryStream(bytes)
    {
        public override int Read(byte[] buffer, int offset, int count) =>
            base.Read(buffer, offset, count) is > 0 and int n ? n : throw new IOException("simulated drop");

        public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
        {
            int n = base.Read(buffer.Span);
            return n > 0 ? new ValueTask<int>(n) : throw new IOException("simulated drop");
        }

        public override Task CopyToAsync(Stream destination, int bufferSize, CancellationToken cancellationToken) =>
            Task.FromException(new IOException("simulated drop"));
    }
}
