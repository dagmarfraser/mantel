function [mantelR, pValue, info] = mantelTest(D1, D2, options)
%MANTELTEST Mantel test: permutation-based correlation of two distance matrices.
%
% Tests whether two distance/dissimilarity structures on the same n
% items are correlated, using a permutation test for significance
% (since entries within a distance matrix are not independent, standard
% parametric correlation p-values are invalid -- Mantel, 1967).
%
% SYNTAX:
%   [mantelR, pValue] = mantelTest(D1, D2)
%   [mantelR, pValue] = mantelTest(D1, D2, Method="spearman")
%   [mantelR, pValue] = mantelTest(D1, D2, Tail="greater")
%   [mantelR, pValue] = mantelTest(X1, X2, InputType="observations")
%   [mantelR, pValue, info] = mantelTest(D1, D2, CompareR=true)
%
% INPUTS:
%   D1, D2 - Two n-by-n distance/dissimilarity matrices (symmetric,
%            zero diagonal) by default (InputType="distance"), OR two
%            sets of raw observations (InputType="observations") that
%            get converted to distance matrices internally. All values
%            must be finite: NaN or Inf is an error
%            (mantelTest:NonFiniteInput). Remove or impute incomplete
%            items before calling.
%   InputType - Name-value, "distance" (default) | "observations".
%            "observations": D1/D2 are treated as n-by-p matrices (n
%            items, p features) or vectors of n scalar items, converted
%            via pairwise Euclidean distance. For any other metric,
%            compute your own distance matrix and use
%            InputType="distance" -- this function does not bundle a
%            multi-metric distance library (that would need Statistics
%            and Machine Learning Toolbox's pdist).
%   Method - Name-value, "pearson" (default) | "spearman". Correlation
%            type applied to the two matrices' lower-triangle vectors.
%   Tail   - Name-value, "both" (default) | "greater" | "less". Which
%            permuted statistics count as at least as extreme as the
%            observed one: |r*| >= |r| ("both"), r* >= r ("greater") or
%            r* <= r ("less"). vegan::mantel() is one-tailed and
%            corresponds to "greater".
%   NPerm  - Name-value, default 999. Number of random permutations used
%            when exact enumeration is not used (see Exact below).
%   Exact  - Name-value, "auto" (default) | "on" | "off". "auto"
%            enumerates all n! relabellings when n <= 8 (8! = 40320),
%            and NPerm is then ignored. "on" forces enumeration (hard
%            limit n <= 10). "off" always draws NPerm random
%            permutations. vegan applies a different threshold: with its
%            default 999 permutations it enumerates only up to n = 6.
%   CompareR - Name-value logical, default false. If true, also runs R's
%            vegan::mantel() on the same data. See R DEPENDENCY POLICY.
%
% OUTPUTS:
%   mantelR - The Mantel correlation statistic (Pearson or Spearman r
%             between the two lower-triangle vectors). NaN if either
%             matrix is constant off the diagonal (to within rounding):
%             the correlation is then undefined.
%   pValue  - Permutation p-value, (nGE+1)/(nUsed+1), where nGE counts
%             permutations at least as extreme as the observed statistic
%             (see Tail) and nUsed is the number of permutations tested
%             (n!-1 if exact, NPerm if random). A permuted statistic
%             within sqrt(eps) of the observed one counts as tied, as in
%             vegan. NaN when mantelR is NaN.
%   info    - Struct with fields:
%       .n         - Number of items (matrix dimension)
%       .exact     - Logical, whether exact enumeration was used
%       .nPermUsed - Number of permutations actually tested
%       .method    - Echoed Method
%       .tail      - Echoed Tail
%       .rInfo     - Struct with fields available, statistic, pValue (for
%                    the requested Tail), pValueVeganGreater (vegan's own
%                    one-tailed p), statisticGap, nPermUsed, message.
%
% DEPENDENCY POLICY:
%   No hard dependency on Statistics and Machine Learning Toolbox.
%   Pearson correlation uses corrcoef (base MATLAB); Spearman is
%   implemented via manual average-rank tie handling followed by Pearson
%   on the ranks (avoiding tiedrank, which needs the Statistics
%   Toolbox); the "observations" input path computes Euclidean distance
%   directly (avoiding pdist/squareform, likewise Statistics Toolbox
%   functions). perms (used for exact enumeration) is base MATLAB.
%
% R DEPENDENCY POLICY:
%   CompareR defaults to false, so mantelTest has no hard R dependency.
%   If CompareR=true and R is missing, vegan is missing, or the R call
%   fails, mantelTest warns (mantelTest:NoR, NoVegan or RFailed) and
%   returns rInfo.available=false. R's p-value for the requested Tail is
%   computed from vegan's permuted statistics. The two p-values are equal
%   only when both sides enumerated all relabellings; otherwise they are
%   two Monte Carlo estimates. CompareR IS UNTESTED ON WINDOWS.
%
% VALIDATION:
%   Tested against vegan::mantel() for the statistic (Pearson and
%   Spearman) and, where both sides enumerate, for the p-value of each
%   Tail. Tied data are tested against an exact integer-arithmetic
%   reference. See validation/ and doc/WhyValidatedAgainstR.m.
%
% CHANGED IN 1.1.0:
%   Versions up to 1.0.1 gave p-values that were too small on tied data
%   with Method="pearson", returned p = 1/(NPerm+1) for NaN or Inf input,
%   and returned a number for some constant matrices.
%
% REFERENCES:
%   Mantel, N. (1967). The detection of disease clustering and a
%   generalized regression approach. Cancer Research, 27(2), 209-220.
%   Legendre, P., Fortin, M.-J., & Borcard, D. (2015). Should the Mantel
%   test be used in spatial analysis? Methods in Ecology and Evolution,
%   6(11), 1239-1247.
%   Somers, K. M., & Jackson, D. A. (2022). Putting the Mantel test back
%   together again. Ecology, 103(10), e3780.
%   Oksanen, J. et al. (2024). vegan: Community Ecology Package. R
%   package version 2.6-8. (Reference implementation for CompareR.)
%
% Toolbox: mantel
% Extracted and generalised from: src/constellationMetrics_v002.m
% (mantel_local, a private local function; generalised from a narrow
% 6-scalar-pipeline-value construction to accept arbitrary distance
% matrices or raw observations, matching the standard textbook Mantel
% test interface. R-calling logic for CompareR is original to this
% toolbox, not present in the source.)
% (PowerLawSimulationPreReg, session 52)

arguments
    D1 (:, :) double {mustBeReal}
    D2 (:, :) double {mustBeReal}
    options.InputType (1, 1) string {mustBeMember(options.InputType, ["distance", "observations"])} = "distance"
    options.Distance (1, 1) string {mustBeMember(options.Distance, "euclidean")} = "euclidean"
    options.Method (1, 1) string {mustBeMember(options.Method, ["pearson", "spearman"])} = "pearson"
    options.Tail (1, 1) string {mustBeMember(options.Tail, ["both", "greater", "less"])} = "both"
    options.NPerm (1, 1) double {mustBeInteger, mustBePositive} = 999
    options.Exact (1, 1) string {mustBeMember(options.Exact, ["auto", "on", "off"])} = "auto"
    options.CompareR (1, 1) logical = false
end

AUTO_EXACT_CAP_N = 8;
HARD_EXACT_LIMIT_N = 10;

if options.InputType == "observations"
    D1 = mantelPairwiseEuclidean(D1);
    D2 = mantelPairwiseEuclidean(D2);
end

mantelValidateDistanceMatrix(D1, "D1");
mantelValidateDistanceMatrix(D2, "D2");

if ~isequal(size(D1), size(D2))
    error("mantelTest:SizeMismatch", "D1 (%dx%d) and D2 (%dx%d) must be the same size.", ...
        size(D1, 1), size(D1, 2), size(D2, 1), size(D2, 2));
end

n = size(D1, 1);
if n < 3
    error("mantelTest:TooFewItems", "Need at least 3 items (got n=%d).", n);
end

lowerMask = tril(true(n), -1);
% The lower triangle is authoritative: mirroring it means a relabelling
% only reorders these values, even if the input is asymmetric within the
% validation tolerance.
D2 = tril(D2, -1) + tril(D2, -1).';
v1 = D1(lowerMask);
v2 = D2(lowerMask);

if mantelIsConstant(v1) || mantelIsConstant(v2)
    mantelR = NaN;
    pValue = NaN;
    info = struct("n", n, "exact", false, "nPermUsed", 0, "method", options.Method, ...
        "tail", options.Tail, ...
        "rInfo", mantelEmptyRInfo("CompareR not evaluated: degenerate input"));
    return
end

mantelR = mantelCorr(v1, v2, options.Method);

switch options.Exact
    case "on"
        if n > HARD_EXACT_LIMIT_N
            error("mantelTest:ExactTooLarge", "%s", ...
                "Exact=""on"" requested for n=" + n + " (" + n + "! = " + ...
                factorial(n) + " permutations), exceeding the hard safety " + ...
                "limit of n<=" + HARD_EXACT_LIMIT_N + " (" + HARD_EXACT_LIMIT_N + ...
                "! = " + factorial(HARD_EXACT_LIMIT_N) + "). Use Exact=""off"" " + ...
                "for larger n.");
        end
        useExact = true;
    case "off"
        useExact = false;
    otherwise % "auto"
        useExact = n <= AUTO_EXACT_CAP_N;
end

if useExact
    allPerms = perms(1:n);
    isIdentity = all(allPerms == (1:n), 2);
    testPerms = allPerms(~isIdentity, :);
else
    testPerms = zeros(options.NPerm, n);
    for k = 1:options.NPerm
        testPerms(k, :) = randperm(n);
    end
end
nUsed = size(testPerms, 1);

% PERFORMANCE NOTE (added after real usage at n in the hundreds/thousands,
% not just the original n=6 validation case): v1 (the D1 side) never
% changes across permutations -- only D2 is permuted -- so for Spearman
% it is ranked ONCE here rather than being re-ranked on every one of
% potentially thousands of permutations inside the loop. This changes
% nothing about the statistic or its distribution (mantelCorr's rank
% transform is idempotent and depends only on v1 itself), it only avoids
% redundant work. Left as a fully serial optimisation -- no parallelism
% added to this toolbox; project-specific callers needing HPC-scale
% parfor should implement that in their own calling code, not here.
if options.Method == "spearman"
    v1ForPerm = mantelRank(v1);
else
    v1ForPerm = v1;
end

% Permutations that tie with the observed statistic in exact arithmetic
% can differ from it by rounding error, so compare with a tolerance (the
% same sqrt(eps) that vegan::mantel uses).
tieTol = sqrt(eps);

nGE = 0;
for k = 1:nUsed
    idx = testPerms(k, :);
    D2perm = D2(idx, idx);
    v2perm = D2perm(lowerMask);
    if options.Method == "spearman"
        v2ForPerm = mantelRank(v2perm);
    else
        v2ForPerm = v2perm;
    end
    C = corrcoef(v1ForPerm, v2ForPerm);
    statPerm = C(1, 2);
    switch options.Tail
        case "both"
            isExtreme = abs(statPerm) >= abs(mantelR) - tieTol;
        case "greater"
            isExtreme = statPerm >= mantelR - tieTol;
        otherwise % "less"
            isExtreme = statPerm <= mantelR + tieTol;
    end
    nGE = nGE + isExtreme;
end
pValue = (nGE + 1) / (nUsed + 1);

info.n = n;
info.exact = useExact;
info.nPermUsed = nUsed;
info.method = options.Method;
info.tail = options.Tail;

if options.CompareR
    info.rInfo = mantelCompareR(D1, D2, options.Method, options.Tail, ...
        options.NPerm, mantelR, pValue, nUsed);
else
    info.rInfo = mantelEmptyRInfo("CompareR not requested");
end

end

function D = mantelPairwiseEuclidean(X)
%MANTELPAIRWISEEUCLIDEAN Pairwise Euclidean distance, no Statistics Toolbox needed.
if isvector(X)
    X = X(:);
end
n = size(X, 1);
D = zeros(n, n);
for i = 1:n
    diffs = X - X(i, :);
    D(:, i) = sqrt(sum(diffs .^ 2, 2));
end
end

function mantelValidateDistanceMatrix(D, name)
%MANTELVALIDATEDISTANCEMATRIX Fail Loud checks: square, finite, symmetric, zero diagonal.
[nRows, nCols] = size(D);
if nRows ~= nCols
    error("mantelTest:NotSquare", "%s must be square (got %dx%d).", name, nRows, nCols);
end
if ~all(isfinite(D), "all")
    error("mantelTest:NonFiniteInput", ...
        "%s contains NaN or Inf. Remove or impute incomplete items before calling mantelTest.", name);
end
if ~isequal(D, D') && max(abs(D - D'), [], "all") > 1e-9
    error("mantelTest:NotSymmetric", "%s must be symmetric (within 1e-9 tolerance).", name);
end
if max(abs(diag(D))) > 1e-9
    error("mantelTest:NonzeroDiagonal", "%s must have a zero diagonal (within 1e-9 tolerance).", name);
end
end

function rho = mantelCorr(x, y, method)
%MANTELCORR Pearson or Spearman correlation without Statistics Toolbox.
if method == "spearman"
    x = mantelRank(x);
    y = mantelRank(y);
end
C = corrcoef(x, y);
rho = C(1, 2);
end

function r = mantelRank(x)
%MANTELRANK Average-rank transform, handling ties, no Statistics Toolbox needed.
x = x(:);
n = numel(x);
[sortedX, sortIdx] = sort(x);
% Vectorized average-rank tie correction (patched 2026-07-27, Fraser D.S.):
% the previous per-unique-value loop (tiedMask = ic==k, looped once per
% unique value) is O(n^2) -- fine at small n, but at RDM lower-triangle
% scale (n ~ 9e6 for Pilot's full n=4237 trials) it never completes in
% practical time. This groups by consecutive equal sorted values and
% averages the sorted-order rank position (1:n) within each group via
% accumarray -- mathematically identical output, O(n log n) via sort.
isNewGroup = [true; diff(sortedX) ~= 0];
groupID = cumsum(isNewGroup);
positions = (1:n)';
meanRankPerGroup = accumarray(groupID, positions) ./ accumarray(groupID, 1);
r = zeros(n, 1);
r(sortIdx) = meanRankPerGroup(groupID);
end

function tf = mantelIsConstant(v)
%MANTELISCONSTANT True if the values differ by no more than rounding error.
tf = max(v) - min(v) <= 16 * eps(max(abs(v)));
end

function rInfo = mantelEmptyRInfo(message)
%MANTELEMPTYRINFO rInfo for every path on which R gave no result.
rInfo = struct("available", false, "statistic", NaN, "pValue", NaN, ...
    "pValueVeganGreater", NaN, "statisticGap", NaN, "nPermUsed", NaN, ...
    "message", message);
end

function rInfo = mantelCompareR(D1, D2, method, tail, nPerm, statMatlab, pMatlab, nUsedMatlab)
%MANTELCOMPARER Optional R (vegan::mantel) cross-validation panel.
%   Inlined here (not calling an external file) for self-containment,
%   same discipline as linCCC's CompareR.

if ispc
    warning("mantelTest:CompareRUntestedWindows", "%s", ...
        "CompareR has not been tested on Windows.");
end

if isempty(mantelWhichRscript())
    message = "Rscript not found on system path";
    warning("mantelTest:NoR", "%s", ...
        "CompareR=true requested but Rscript not found on the system " + ...
        "path. Returning rInfo.available=false. Install R from " + ...
        "https://www.r-project.org to enable this comparison.");
    rInfo = mantelEmptyRInfo(message);
    return
end

[veganStatus, ~] = system('Rscript -e "library(vegan)" 2>&1');
if veganStatus ~= 0
    warning("mantelTest:NoVegan", "%s", ...
        "CompareR=true requested and R was found, but the vegan " + ...
        "package is not installed. Returning rInfo.available=false. " + ...
        "Install it with: Rscript -e ""install.packages('vegan')""");
    rInfo = mantelEmptyRInfo("R found but vegan package not installed");
    return
end

% A fresh folder per call, so that parallel workers cannot collide.
workDir = tempname;
mkdir(workDir);
removeWorkDir = onCleanup(@() rmdir(workDir, "s"));
fileD1 = fullfile(workDir, "d1.csv");
fileD2 = fullfile(workDir, "d2.csv");
fileResults = fullfile(workDir, "results.csv");
fileScript = fullfile(workDir, "compute_mantel.R");

mantelWriteFullPrecision(fileD1, D1);
mantelWriteFullPrecision(fileD2, D2);

rPath = @(f) strrep(char(f), '\', '/');
rScript = strjoin([ ...
    "library(vegan)"
    sprintf("D1 <- as.dist(as.matrix(read.csv(""%s"", header=FALSE)))", rPath(fileD1))
    sprintf("D2 <- as.dist(as.matrix(read.csv(""%s"", header=FALSE)))", rPath(fileD2))
    sprintf("result <- mantel(D1, D2, method=""%s"", permutations=%d)", method, nPerm)
    "EPS <- sqrt(.Machine$double.eps)"
    "s <- as.numeric(result$statistic)"
    "perm <- as.numeric(result$perm)"
    sprintf("tail <- ""%s""", tail)
    "hits <- switch(tail, both = abs(perm) >= abs(s) - EPS, greater = perm >= s - EPS, less = perm <= s + EPS)"
    "p <- (sum(hits) + 1) / (length(perm) + 1)"
    "result_df <- data.frame(statistic = s, pvalue = p, pvalueVeganGreater = result$signif, nperm = length(perm))"
    sprintf("write.csv(result_df, ""%s"", row.names=FALSE)", rPath(fileResults))
    ], newline);
writelines(rScript, fileScript);

try
    [status, cmdout] = system(sprintf('Rscript "%s" 2>&1', fileScript));
    if status ~= 0
        error("mantelTest:RExit", "%s", "R exited with an error: " + strtrim(string(cmdout)));
    end
    res = readtable(fileResults);
    if ~isfinite(res.statistic(1))
        error("mantelTest:RNoStatistic", "R returned no finite statistic.");
    end
    rInfo = mantelEmptyRInfo("");
    rInfo.available = true;
    rInfo.statistic = res.statistic(1);
    rInfo.pValue = res.pvalue(1);
    rInfo.pValueVeganGreater = res.pvalueVeganGreater(1);
    rInfo.nPermUsed = res.nperm(1);
    rInfo.statisticGap = abs(statMatlab - rInfo.statistic);
    rInfo.message = sprintf( ...
        "Statistic gap %.2e. p (Tail=%s): MATLAB %.4g from %d permutations, " + ...
        "R %.4g from %d. They are equal only when both sides enumerated all " + ...
        "relabellings -- see doc/WhyValidatedAgainstR.m.", ...
        rInfo.statisticGap, tail, pMatlab, nUsedMatlab, rInfo.pValue, rInfo.nPermUsed);
catch ME
    warning("mantelTest:RFailed", "%s", "R call failed: " + string(ME.message));
    rInfo = mantelEmptyRInfo("R call failed: " + string(ME.message));
end

end

function mantelWriteFullPrecision(file, D)
%MANTELWRITEFULLPRECISION CSV with 17 significant digits, so R sees the same ties.
n = size(D, 2);
fid = fopen(file, "w");
fprintf(fid, [repmat('%.17g,', 1, n - 1) '%.17g\n'], D.');
fclose(fid);
end

function p = mantelWhichRscript()
%MANTELWHICHRSCRIPT Locate Rscript on the system path.
if ispc
    [status, out] = system('where Rscript 2>&1');
else
    [status, out] = system('which Rscript 2>&1');
end
if status == 0 && ~isempty(strtrim(out))
    p = strtrim(out);
else
    p = '';
end
end
