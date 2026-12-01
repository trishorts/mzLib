using System.Globalization;
using MassSpectrometry;
using Readers;

namespace Development;

/// <summary>
/// The scan-window plotting entry point this branch had as Development's Program.cs. Master's Program.cs now
/// runs the BenchmarkDotNet switcher, so the script lives here unchanged as a method; call it from a test or
/// from Program.cs when needed.
/// Usage: <c>PlotScanWindowProgram.Run(new[] { rawFile, rtCenterMinutes, outputHtml, [windowMinutes] })</c>.
/// </summary>
public static class PlotScanWindowProgram
{
    public static void Run(string[] args)
    {
        if (args.Length < 3)
        {
            Console.WriteLine("Usage: Development <raw-file> <rt-center-minutes> <output-html> [window-minutes]");
            return;
        }

        var rawPath = args[0];
        var rtCenter = double.Parse(args[1], CultureInfo.InvariantCulture);
        var outputHtml = args[2];
        var windowMinutes = args.Length > 3 ? double.Parse(args[3], CultureInfo.InvariantCulture) : 1.0;

        var reader = MsDataFileReader.GetDataFile(rawPath);
        reader.LoadAllStaticData();

        var scans = reader.GetAllScansList()
            .Where(s => s.MsnOrder == 1 && s.RetentionTime >= rtCenter - windowMinutes && s.RetentionTime <= rtCenter + windowMinutes)
            .OrderBy(s => s.RetentionTime)
            .ToList();

        if (scans.Count == 0)
        {
            Console.WriteLine("No MS1 scans found in the requested window.");
            return;
        }

        PlotlyScanWindowWriter.WriteHtml(scans, rawPath, rtCenter, windowMinutes, outputHtml);
        Console.WriteLine($"Wrote {outputHtml}");
    }
}
