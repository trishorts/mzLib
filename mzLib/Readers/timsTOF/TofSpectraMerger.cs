using Easy.Common.Extensions;
using MassSpectrometry;
using MzLibUtil;

namespace Readers
{
    public static class TofSpectraMerger
    {
        public static readonly double DefaultPpmTolerance = 10;

        #region IndexLevelOperations
        // The following methods are used to merge and collapse index arrays and intensity arrays
        // The timsTOF data format doesn't store m/z values directly, but rather indices in a lookup table where the mz values are stored 
        // Keeping these indices as ints allows for more efficient storage and processing of the data

        /// <summary>
        /// Merges two index and intensity arrays using a two-pointer technique.
        /// The merged arrays are sorted by index, ascending
        /// </summary>
        /// <param name="indexArray1">First index array.</param>
        /// <param name="indexArray2">Second index array.</param>
        /// <param name="intensityArray1">First intensity array.</param>
        /// <param name="intensityArray2">Second intensity array.</param>
        /// <returns>A tuple containing the merged indices and intensities.</returns>
        public static (uint[] Indices, int[] Intensities) TwoPointerMerge(uint[] indexArray1, uint[] indexArray2, int[] intensityArray1, int[] intensityArray2)
        {
            int p1 = 0;
            int p2 = 0;

            uint[] mergedIndices = new uint[indexArray1.Length + indexArray2.Length];
            int[] mergedIntensities = new int[intensityArray1.Length + intensityArray2.Length];

            while (p1 < indexArray1.Length || p2 < indexArray2.Length)
            {
                if (p1 == indexArray1.Length)
                {
                    while (p2 < indexArray2.Length)
                    {
                        mergedIndices[p1 + p2] = indexArray2[p2];
                        mergedIntensities[p1 + p2] = intensityArray2[p2];
                        p2++;
                    }
                }
                else if (p2 == indexArray2.Length)
                {
                    while (p1 < indexArray1.Length)
                    {
                        mergedIndices[p1 + p2] = indexArray1[p1];
                        mergedIntensities[p1 + p2] = intensityArray1[p1];
                        p1++;
                    }
                }
                else if (indexArray1[p1] < indexArray2[p2])
                {
                    mergedIndices[p1 + p2] = indexArray1[p1];
                    mergedIntensities[p1 + p2] = intensityArray1[p1];
                    p1++;
                }
                else
                {
                    mergedIndices[p1 + p2] = indexArray2[p2];
                    mergedIntensities[p1 + p2] = intensityArray2[p2];
                    p2++;
                }
            }

            return (mergedIndices, mergedIntensities);
        }

        /// <summary>
        /// Collapses the given index and intensity arrays. 
        /// Adjacent index values (and their corresponding intensity values) are merged. 
        /// The idea here is to centroid a spectrum
        /// </summary>
        /// <param name="indexArray">The index array to collapse.</param>
        /// <param name="intensityArray">The intensity array to collapse.</param>
        /// <returns>A tuple containing the collapsed indices and intensities.</returns>
        public static (uint[] Indices, int[] Intensities) CollapseArrays(uint[] indexArray, int[] intensityArray)
        {
            // Define lists to store the collapsed indices and intensities
            List<uint> collapsedIndices = new List<uint>(indexArray.Length);
            List<int> collapsedIntensities = new List<int>(intensityArray.Length);

            // Initialize pointers to the first two elements in the index array
            int p1 = 0;
            int p2 = 1;
            while (p1 < indexArray.Length)
            {
                uint currentIdx = indexArray[p1];

                // Find clusters of indices that are close together
                // increment pointer 2 until the cluster ends and we're further than 3 indices away
                while (p2 < indexArray.Length && (2 + currentIdx) >= indexArray[p2])
                {
                    p2++;
                }
                p2--; // Move the pointer back by one
                int medianPointer = (p1 + p2) / 2;
                // Use the median index in each cluster as the collapsed index
                collapsedIndices.Add(indexArray[medianPointer]);

                // Sum the intensities in each cluster to get the collapsed intensity
                int summedIntensity = 0;
                for (int i = p1; i <= p2; i++)
                {
                    summedIntensity += intensityArray[i];
                }
                collapsedIntensities.Add(summedIntensity);

                // Move the pointers forward
                p1 = p2 + 1;
                p2 = p1 + 1;
            }

            collapsedIndices.TrimExcess();
            collapsedIntensities.TrimExcess();

            return (collapsedIndices.ToArray(), collapsedIntensities.ToArray());
        }

        #endregion
        #region MzLevelOperations

        internal static MzSpectrum CreateFilteredSpectrum(IList<double> mzs, IList<int> intensities,
            FilteringParams filteringParams = null, int msnLevel = 1)
        {
            double[] mzsArray;
            if (mzs is double[])
                mzsArray = (double[])mzs;
            else
                mzsArray = mzs.ToArray();

            // Convert the intensities to an array
            double[] intensitiesArray = intensities.Select(intensity => (double)intensity).ToArray();

            if (mzsArray.Length != intensitiesArray.Length)
                throw new Exception("Collapsed m/z and intensity arrays are not the same length.");

            if (filteringParams != null
                && mzsArray.Length > 0
                && ((filteringParams.ApplyTrimmingToMs1 && msnLevel == 1)
                    || (filteringParams.ApplyTrimmingToMsMs && msnLevel > 1)))
            {
                WindowModeHelper.Run(ref intensitiesArray,
                    ref mzsArray, filteringParams,
                    mzsArray[0], mzsArray[^1]);
            }
            // TODO: This would be more performant if we kept the intensities as ints
            return new MzSpectrum(mzsArray, intensitiesArray, shouldCopy: false);
        }

        /// <summary>
        /// Merges multiple index and intensity arrays into an MS1 spectrum.
        /// This operation is somewhere between averaging and centroiding
        /// In the TimsTofFileReader, MS1 scans and MRM scans are kept as index arrays and intensity arrays.
        /// </summary>
        /// <param name="indexArrays">List of index arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="proxyFactory">Frame proxy factory.</param>
        /// <param name="filteringParams">Filtering parameters (optional).</param>
        /// <param name="msnLevel">MSn level (default is 1). Used to determine filtering for spectrum </param>
        /// <returns>A merged MS1 spectrum.</returns>
        internal static MzSpectrum MergeArraysToSpectrum(
            List<uint[]> indexArrays, 
            List<int[]> intensityArrays, 
            FrameProxyFactory proxyFactory,
            FilteringParams filteringParams = null,
            int msnLevel = 1)
        {
            if (!indexArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != indexArrays.Count())
                return null;

            // Merge all index arrays and intensity arrays into a single array
            uint[] combinedIndices = indexArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < indexArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedIndices, indexArrays[i], combinedIntensities, intensityArrays[i]);
                combinedIndices = mergeResults.Indices;
                combinedIntensities = mergeResults.Intensities;
            }

            // Collapse the combined arrays into a single array (centroiding, more or less)
            var centroidedResults = CollapseArrays(proxyFactory.ConvertIndicesToMz(combinedIndices), combinedIntensities);

            return CreateFilteredSpectrum(
                centroidedResults.Mzs,
                centroidedResults.Intensities,
                filteringParams,
                msnLevel: 1);
        }

        /// <summary>
        /// Sums a range of one frame's mobility scans into one spectrum, centroided by <see cref="CentroidAroundApexes"/>.
        /// </summary>
        /// <param name="scanStart">First mobility scan, zero-based</param>
        /// <param name="scanEnd">Last mobility scan, exclusive</param>
        /// <returns>The spectrum, or null if the scans hold no peaks</returns>
        internal static MzSpectrum MergeFrameScansToSpectrum(FrameProxy frame, int scanStart, int scanEnd, FrameProxyFactory proxyFactory,
            FilteringParams filteringParams = null, int msnLevel = 1)
        {
            var indexList = new List<uint>();
            var intensityList = new List<int>();
            for (int scan = scanStart; scan < scanEnd; scan++)
            {
                indexList.AddRange(frame.GetScanIndices(scan));
                intensityList.AddRange(frame.GetScanIntensities(scan));
            }
            if (indexList.Count == 0)
                return null;

            uint[] indices = indexList.ToArray();
            int[] intensities = intensityList.ToArray();
            Array.Sort(indices, intensities);

            var centroided = CentroidAroundApexes(indices, intensities, proxyFactory.MzLookupArray);
            return CreateFilteredSpectrum(centroided.Mzs, centroided.Intensities, filteringParams, msnLevel);
        }

        /// <summary>
        /// How many TOF indices on each side of an apex belong to its peak. An index is 5 to 8 ppm wide.
        /// </summary>
        internal const int ApexHalfWidth = 2;

        /// <summary>
        /// Centroids a dense spectrum: from the most intense index down, each index not yet taken becomes a peak together
        /// with its untaken neighbours within <see cref="ApexHalfWidth"/>. The m/z is the intensity-weighted mean.
        /// CollapseArrays joins every run of peaks less than 10 ppm apart, which suits the few scans of a DDA precursor. A
        /// whole diaPASEF frame fills most TOF indices, so there those runs join unrelated ions over hundreds of ppm.
        /// </summary>
        /// <param name="sortedIndices">TOF indices, ascending; an index may repeat</param>
        /// <param name="intensities">The intensity at each index</param>
        /// <param name="mzLookup">The m/z of each TOF index</param>
        internal static (double[] Mzs, int[] Intensities) CentroidAroundApexes(uint[] sortedIndices, int[] intensities, double[] mzLookup)
        {
            // Sum the repeats of each index
            var indices = new List<uint>();
            var summed = new List<int>();
            for (int i = 0; i < sortedIndices.Length; i++)
            {
                if (indices.Count > 0 && indices[^1] == sortedIndices[i])
                {
                    summed[^1] += intensities[i];
                }
                else
                {
                    indices.Add(sortedIndices[i]);
                    summed.Add(intensities[i]);
                }
            }

            var mzs = new List<double>();
            var peakIntensities = new List<int>();
            foreach (var (first, last) in GroupAroundApexes(indices, summed))
            {
                int total = 0;
                double weightedMz = 0;
                for (int i = first; i <= last; i++)
                {
                    total += summed[i];
                    weightedMz += summed[i] * mzLookup[indices[i]];
                }
                mzs.Add(weightedMz / total);
                peakIntensities.Add(total);
            }

            double[] mzArray = mzs.ToArray();
            int[] intensityArray = peakIntensities.ToArray();
            Array.Sort(mzArray, intensityArray);
            return (mzArray, intensityArray);
        }

        /// <summary>
        /// The peaks of a dense spectrum, as ranges of its distinct TOF indices: the apex rule of <see cref="CentroidAroundApexes"/>.
        /// </summary>
        private static List<(int First, int Last)> GroupAroundApexes(List<uint> indices, List<int> summed)
        {
            // Most intense first; ties by index, so the result does not depend on the sort
            int[] byIntensity = Enumerable.Range(0, indices.Count).ToArray();
            Array.Sort(byIntensity, (a, b) => summed[a] != summed[b] ? summed[b].CompareTo(summed[a]) : a.CompareTo(b));

            var taken = new bool[indices.Count];
            var groups = new List<(int First, int Last)>();
            foreach (int apex in byIntensity)
            {
                if (taken[apex]) continue;

                int first = apex;
                while (first > 0 && !taken[first - 1] && indices[apex] - indices[first - 1] <= ApexHalfWidth) first--;
                int last = apex;
                while (last < indices.Count - 1 && !taken[last + 1] && indices[last + 1] - indices[apex] <= ApexHalfWidth) last++;

                for (int i = first; i <= last; i++) taken[i] = true;
                groups.Add((first, last));
            }
            return groups;
        }

        /// <summary>
        /// The standard deviation, in mobility scans, of the Gaussian that smooths a peak's mobility trace before it is split.
        /// A peptide's peak is about 13 scans wide at half height on a 100 ms ramp.
        /// </summary>
        internal const double MobilitySmoothingScans = 3;

        /// <summary>The smoothing Gaussian's reach: beyond it, a point adds nothing.</summary>
        private const int MobilitySmoothingReach = 9;

        /// <summary>
        /// Sums a range of one frame's mobility scans as <see cref="MergeFrameScansToSpectrum"/> does, but keeps ions of
        /// different mobility apart: see <see cref="CentroidByMobility"/>.
        /// </summary>
        /// <param name="scanStart">First mobility scan, zero-based</param>
        /// <param name="scanEnd">Last mobility scan, exclusive</param>
        /// <returns>The spectrum and the 1/K0 of each of its peaks, or nulls if the scans hold no peaks</returns>
        internal static (MzSpectrum Spectrum, float[] OneOverK0) MergeFrameScansByMobility(FrameProxy frame, int scanStart, int scanEnd,
            FrameProxyFactory proxyFactory)
        {
            // TOF index, then mobility scan, in one sortable key
            var keys = new List<ulong>();
            var intensityList = new List<int>();
            for (int scan = scanStart; scan < scanEnd; scan++)
            {
                foreach (uint index in frame.GetScanIndices(scan))
                    keys.Add((ulong)index << 32 | (uint)scan);
                intensityList.AddRange(frame.GetScanIntensities(scan));
            }
            if (keys.Count == 0)
                return (null, null);

            ulong[] points = keys.ToArray();
            int[] intensities = intensityList.ToArray();
            Array.Sort(points, intensities);

            var (mzs, summed, oneOverK0) = CentroidByMobility(Array.ConvertAll(points, p => (uint)(p >> 32)),
                Array.ConvertAll(points, p => (int)(uint)p), intensities, proxyFactory.MzLookupArray, proxyFactory.OneOverK0LookupArray);
            return (CreateFilteredSpectrum(mzs, summed), oneOverK0);
        }

        /// <summary>
        /// Centroids a dense spectrum by the rule of <see cref="CentroidAroundApexes"/>, then splits each peak wherever its
        /// smoothed mobility trace has a valley below half of the peaks on both sides. Splitting only divides a peak: the
        /// intensities of its parts add up to what CentroidAroundApexes gives. Each part has its own intensity-weighted mean
        /// m/z and 1/K0. Peaks are in m/z order.
        /// </summary>
        /// <param name="sortedIndices">TOF index of each point, ascending; an index may repeat</param>
        /// <param name="scans">Mobility scan of each point, zero-based</param>
        /// <param name="intensities">Intensity of each point</param>
        /// <param name="mzLookup">The m/z of each TOF index</param>
        /// <param name="oneOverK0Lookup">The 1/K0 of each mobility scan</param>
        internal static (double[] Mzs, int[] Intensities, float[] OneOverK0) CentroidByMobility(uint[] sortedIndices, int[] scans,
            int[] intensities, double[] mzLookup, double[] oneOverK0Lookup)
        {
            // The distinct indices, their summed intensities, and where each one's points start
            var indices = new List<uint>();
            var summed = new List<int>();
            var starts = new List<int>();
            for (int i = 0; i < sortedIndices.Length; i++)
            {
                if (indices.Count > 0 && indices[^1] == sortedIndices[i])
                {
                    summed[^1] += intensities[i];
                }
                else
                {
                    indices.Add(sortedIndices[i]);
                    summed.Add(intensities[i]);
                    starts.Add(i);
                }
            }
            starts.Add(sortedIndices.Length);

            var peaks = new List<(double Mz, float OneOverK0, int Intensity)>();
            foreach (var (first, last) in GroupAroundApexes(indices, summed))
            {
                int from = starts[first], count = starts[last + 1] - from;
                int[] points = Enumerable.Range(from, count).ToArray();
                Array.Sort(points, (a, b) => scans[a] != scans[b] ? scans[a].CompareTo(scans[b]) : a.CompareTo(b));

                int start = 0;
                foreach (int end in MobilityPeakEnds(points, scans, intensities))
                {
                    int total = 0;
                    double weightedMz = 0, weightedMobility = 0;
                    for (int i = start; i < end; i++)
                    {
                        int point = points[i];
                        total += intensities[point];
                        weightedMz += intensities[point] * mzLookup[sortedIndices[point]];
                        weightedMobility += intensities[point] * oneOverK0Lookup[scans[point]];
                    }
                    peaks.Add((weightedMz / total, (float)(weightedMobility / total), total));
                    start = end;
                }
            }
            peaks.Sort();
            return (peaks.Select(p => p.Mz).ToArray(), peaks.Select(p => p.Intensity).ToArray(), peaks.Select(p => p.OneOverK0).ToArray());
        }

        /// <summary>
        /// Where each mobility peak ends (exclusive) among one m/z peak's points, which are in mobility scan order.
        /// </summary>
        private static List<int> MobilityPeakEnds(int[] points, int[] scans, int[] intensities)
        {
            var ends = new List<int>();
            int start = 0;
            for (int i = 1; i <= points.Length; i++)
            {
                // Points too far apart for their smoothed traces to meet have an empty valley between them
                if (i < points.Length && scans[points[i]] - scans[points[i - 1]] <= 2 * MobilitySmoothingReach) continue;
                AddValleys(start, i);
                ends.Add(i);
                start = i;
            }
            return ends;

            void AddValleys(int first, int end)
            {
                int low = scans[points[first]], width = scans[points[end - 1]] - low + 1;
                if (width <= MobilitySmoothingReach) return; // One peak: too narrow to hold a valley

                var smooth = new double[width];
                for (int i = first; i < end; i++)
                {
                    int centre = scans[points[i]] - low;
                    for (int j = Math.Max(0, centre - MobilitySmoothingReach); j <= Math.Min(width - 1, centre + MobilitySmoothingReach); j++)
                        smooth[j] += intensities[points[i]] * SmoothingWeights[Math.Abs(j - centre)];
                }

                double peak = 0;
                int valley = -1; // Set once the trace has fallen below half of the peak before it
                int next = first;
                for (int j = 0; j < width; j++)
                {
                    if (valley < 0)
                    {
                        if (smooth[j] > peak) peak = smooth[j];
                        else if (smooth[j] < peak / 2) valley = j;
                    }
                    else if (smooth[j] < smooth[valley])
                    {
                        valley = j;
                    }
                    else if (smooth[j] > 2 * smooth[valley])
                    {
                        while (scans[points[next]] - low < valley) next++;
                        ends.Add(next);
                        peak = smooth[j];
                        valley = -1;
                    }
                }
            }
        }

        private static readonly double[] SmoothingWeights = Enumerable.Range(0, MobilitySmoothingReach + 1)
            .Select(d => Math.Exp(-0.5 * d * d / (MobilitySmoothingScans * MobilitySmoothingScans))).ToArray();

        /// <summary>
        /// Merges multiple m/z and intensity arrays into an MS2 spectrum.
        /// This operation is somewhere between averaging and centroiding.
        /// In the TimsTofFileReader, MS2 component spectrum are stored as 
        /// double[] m/z arrays and int[] intensity arrays.
        /// Each component scan 
        /// </summary>
        /// <param name="mzArrays">List of m/z arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="filteringParams">Filtering parameters (optional).</param>
        /// <param name="ppmTolerance">PPM tolerance value (default is -1).</param>
        /// <returns>A merged MS2 spectrum.</returns>
        internal static MzSpectrum MergeArraysToMs2Spectrum(
            List<double[]> mzArrays,
            List<int[]> intensityArrays,
            FilteringParams filteringParams = null,
            double ppmTolerance = -1)
        {
            if (!mzArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != mzArrays.Count())
                return null;

            // Merge all index arrays and intensity arrays into a single array
            double[] combinedMzs = mzArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < mzArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedMzs, mzArrays[i], combinedIntensities, intensityArrays[i]);
                combinedMzs = mergeResults.Mzs;
                combinedIntensities = mergeResults.Intensities;
            }

            // Collapse the combined arrays into a single array (centroiding, more or less)
            var centroidedResults = CollapseArrays(combinedMzs, combinedIntensities, ppmTolerance);

            return CreateFilteredSpectrum(
                centroidedResults.Mzs,
                centroidedResults.Intensities,
                filteringParams,
                msnLevel: 2);
        }

        /// <summary>
        /// Merges two m/z and intensity arrays using a two-pointer technique.
        /// Used when merging component spectra into one MS2 spectrum
        /// </summary>
        /// <param name="mzArray1">First m/z array.</param>
        /// <param name="mzArray2">Second m/z array.</param>
        /// <param name="intensityArray1">First intensity array.</param>
        /// <param name="intensityArray2">Second intensity array.</param>
        /// <returns>A tuple containing the merged m/z values and intensities.</returns>
        public static (double[] Mzs, int[] Intensities) TwoPointerMerge(double[] mzArray1, double[] mzArray2, int[] intensityArray1, int[] intensityArray2)
        {
            int p1 = 0;
            int p2 = 0;

            double[] mergedMzs = new double[mzArray1.Length + mzArray2.Length];
            int[] mergedIntensities = new int[intensityArray1.Length + intensityArray2.Length];

            while (p1 < mzArray1.Length || p2 < mzArray2.Length)
            {
                if (p1 == mzArray1.Length)
                {
                    while (p2 < mzArray2.Length)
                    {
                        mergedMzs[p1 + p2] = mzArray2[p2];
                        mergedIntensities[p1 + p2] = intensityArray2[p2];
                        p2++;
                    }
                }
                else if (p2 == mzArray2.Length)
                {
                    while (p1 < mzArray1.Length)
                    {
                        mergedMzs[p1 + p2] = mzArray1[p1];
                        mergedIntensities[p1 + p2] = intensityArray1[p1];
                        p1++;
                    }
                }
                else if (mzArray1[p1] < mzArray2[p2])
                {
                    mergedMzs[p1 + p2] = mzArray1[p1];
                    mergedIntensities[p1 + p2] = intensityArray1[p1];
                    p1++;
                }
                else
                {
                    mergedMzs[p1 + p2] = mzArray2[p2];
                    mergedIntensities[p1 + p2] = intensityArray2[p2];
                    p2++;
                }
            }

            return (mergedMzs, mergedIntensities);
        }

        /// <summary>
        /// Collapses the given mz and intensity arrays. 
        /// mz values within ppmTolerance (and their corresponding intensity values) are merged. 
        /// The idea here is to centroid a spectrum
        /// </summary>
        /// <param name="mzArray">The mz array to collapse.</param>
        /// <param name="intensityArray">The intensity array to collapse.</param>
        /// /// <param name="ppmTolerance">PPM tolerance value (default is 10).</param>
        /// <returns>A tuple containing the collapsed mz and intensities.</returns>
        internal static (double[] Mzs, int[] Intensities) CollapseArrays(double[] mzArray, int[] intensityArray, double ppmTolerance = 10)
        {
            // Define lists to store the collapsed indices and intensities
            List<double> collapsedMzs = new();
            List<int> collapsedIntensities = new();

            PpmTolerance tol = new(ppmTolerance < 1 ? DefaultPpmTolerance : ppmTolerance);

            // Initialize pointers to the first two elements in the index array
            int p1 = 0;
            int p2 = 1;
            while (p1 < mzArray.Length)
            {
                double currentMz = mzArray[p1];
                double upperBoundMz = tol.GetMaximumValue(currentMz);

                // Find clusters of indices that are close together
                // increment pointer 2 until the cluster ends and we're further than 3 indices away
                while (p2 < mzArray.Length && upperBoundMz >= mzArray[p2])
                {
                    upperBoundMz = tol.GetMaximumValue(mzArray[p2]);
                    p2++;
                }
                p2--; // Move the pointer back by one

                if(p1 == p2)
                {
                    collapsedIntensities.Add(intensityArray[p1]);
                    collapsedMzs.Add(mzArray[p1]);
                }
                else
                {
                    // Calculate the summed intensity in the cluster
                    int summedIntensity = 0;
                    for (int i = p1; i <= p2; i++)
                    {
                        summedIntensity += intensityArray[i];
                    }
                    collapsedIntensities.Add(summedIntensity);

                    // weighted averaging to determine the collapsed m/z of the cluster
                    double collapsedMz = 0;
                    for (int i = p1; i <= p2; i++)
                    {
                        double weight = (double)intensityArray[i] / (double)summedIntensity;
                        collapsedMz += weight * mzArray[i];
                    }
                    collapsedMzs.Add(collapsedMz);
                }

                // Move the pointers forward
                p1 = p2 + 1;
                p2 = p1 + 1;
            }

            return (collapsedMzs.ToArray(), collapsedIntensities.ToArray());
        }

        /// <summary>
        /// Merges multiple index and intensity arrays into an m/z array.
        /// Used when building the component spectra for an MS2 scan
        /// </summary>
        /// <param name="indexArrays">List of index arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="proxyFactory">Frame proxy factory.</param>
        /// <returns>A tuple containing the merged m/z values and intensities.</returns>
        internal static (double[] Mzs, int[] Intensities) MergeArraysToMzArray(List<uint[]> indexArrays, List<int[]> intensityArrays, FrameProxyFactory proxyFactory)
        {
            if (!indexArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != indexArrays.Count())
                return (new double[0], new int[0]);

            // Merge all index arrays and intensity arrays into a single array
            uint[] combinedIndices = indexArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < indexArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedIndices, indexArrays[i], combinedIntensities, intensityArrays[i]);
                combinedIndices = mergeResults.Indices;
                combinedIntensities = mergeResults.Intensities;
            }
            double[] mzsArray = proxyFactory.ConvertIndicesToMz(combinedIndices);

            // Collapse the combined arrays into a single array (centroiding, more or less)
            return CollapseArrays(mzsArray, combinedIntensities);
        }

        #endregion

    }
}