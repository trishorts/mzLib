// Drives PrideDepositUploader's public API, and nothing internal, against the vsftpd of this runner.
using System.Security.Cryptography;
using UsefulProteomicsDatabases;

string served = args[0], password = Environment.GetEnvironmentVariable("DROP_PASSWORD");
string package = Path.Combine(Path.GetTempPath(), "deposit", "package");
Directory.CreateDirectory(package);
var random = new Random(1);
foreach (var (name, length) in new[] { ("run1.raw", 200_000_000), ("run2.raw", 5_000_000), ("a b%20c;d.mgf", 1000), ("größe.mgf", 0), ("analysis_results.zip.bin", 300_000) })
{
    var bytes = new byte[length];
    random.NextBytes(bytes);
    File.WriteAllBytes(Path.Combine(package, name), bytes);
}
File.WriteAllText(Path.Combine(package, "checksum.txt"), string.Concat(Directory.GetFiles(package).Where(p => Path.GetFileName(p) != "checksum.txt")
    .Select(p => Path.GetFileName(p) + "\t" + PrideSubmissionCheck.Sha1Hex(p) + "\n")));

int failed = 0;
void Check(string what, bool ok) { Console.WriteLine((ok ? "PASS  " : "FAIL  ") + what); if (!ok) failed++; }
PrideDepositUploader To(string folder, string pass = null) => new(new PrideDepositLogin("drop", pass ?? password, folder, "localhost"));
static string Sha(string path) { using var s = File.OpenRead(path); return Convert.ToHexString(SHA1.HashData(s)); }
async Task<Exception> Catch(Func<Task> act) { try { await act(); return null; } catch (Exception e) { return e; } }

Exception wrong = await Catch(() => To("/ticket-1", "not-the-password").UploadAsync(package));
Check($"a wrong password is refused: {wrong?.GetType().Name}: {wrong?.Message}", wrong is MzLibUtil.MzLibException);
Exception gone = await Catch(() => To("/ticket-2").UploadAsync(package));
Check($"a deleted ticket is named: {gone?.GetType().Name}: {gone?.Message}", gone is MzLibUtil.MzLibException);

using var stop = new CancellationTokenSource();
var half = new Sync(p => { if (p.FileName == "run1.raw" && p.FileBytes > 80_000_000) stop.Cancel(); });
Exception stopped = await Catch(() => To("/ticket-1").UploadAsync(package, half, stop.Token));
Check($"stopped part way: {stopped?.GetType().Name}", stopped is OperationCanceledException);
await Task.Delay(1000);
long held = new FileInfo(Path.Combine(served, "run1.raw")).Length;
Check($"the server keeps what it was sent: {held:N0} bytes", held is > 0 and < 200_000_000);

PrideDepositUploadResult rest = await To("/ticket-1").UploadAsync(package);
long sent = rest.Files.Single(f => f.Name == "run1.raw").BytesSent;
Check($"carried on: {sent:N0} bytes sent, {200_000_000 - held:N0} were missing", sent == 200_000_000 - held);
foreach (string path in Directory.GetFiles(package))
    Check($"{Path.GetFileName(path)} is the same on the server", File.Exists(Path.Combine(served, Path.GetFileName(path))) && Sha(path) == Sha(Path.Combine(served, Path.GetFileName(path))));
Check("no other file there", rest.OtherFiles.Count == 0);

PrideDepositUploadResult again = await To("/ticket-1").UploadAsync(package);
Check("a third call sends nothing", again.Files.All(f => f.BytesSent == 0));
Console.WriteLine(failed == 0 ? "ALL PASS" : failed + " FAILED");
return failed == 0 ? 0 : 1;

sealed class Sync(Action<PrideDepositUploadProgress> report) : IProgress<PrideDepositUploadProgress>
{
    public void Report(PrideDepositUploadProgress value) => report(value);
}
