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
%            For Spearman, neighbouring distances (in order of size) that
%            differ by no more than rounding error, 16*eps of the largest
%            distance, count as tied, so that r does not depend on the unit
%            of measurement. If a is that close to b, and b to c, all three
%            are tied, even if a and c are further apart.
%   Tail   - Name-value, "both" (default) | "greater" | "less". Which
%            permuted statistics count as at least as extreme as the
%            observed one: |r*| >= |r| ("both"), r* >= r ("greater") or
%            r* <= r ("less"). vegan::mantel() is one-tailed and
%            corresponds to "greater".
%   NPerm  - Name-value, default 999. Number of random permutations used
%            when exact enumeration is not used (see Exact below). They are
%            drawn from MATLAB's global random stream: call rng(k) first to
%            get the same p-value again.
%   Exact  - Name-value, "auto" (default) | "on" | "off". "auto"
%            enumerates all n! relabellings when n <= 8 (8! = 40320),
%            and NPerm is then ignored. "on" forces enumeration (hard
%            limit n <= 10). "off" always draws NPerm random
%            permutations. vegan applies a different threshold: with its
%            default 999 permutations it enumerates only up to n = 6.
%            The limits of 8 and 10 are our own choice, for run time.
%            With 3 items, or NPerm below 19, p cannot be 0.05 or less
%            whatever the data: mantelTest:SmallestPTooLarge warns of this.
%   CompareR - Name-value logical, default false. If true, also runs R's
%            vegan::mantel() on the same data. See R DEPENDENCY POLICY.
%
% OUTPUTS:
%   mantelR - The Mantel correlation statistic (Pearson or Spearman r
%             between the two lower-triangle vectors). NaN if either
%             matrix is constant off the diagonal (to within rounding):
%             the correlation is then undefined.
%   pValue  - Permutation p-value, (nAsExtreme+1)/(nUsed+1). nAsExtreme counts
%             the permutations at least as extreme as the observed statistic
%             (see Tail); nUsed is the number tested (n!-1 if exact, NPerm if
%             random). The +1 counts the observed arrangement itself, as vegan
%             does, so p is never 0 (Phipson & Smyth, 2010). A permuted
%             statistic within sqrt(eps) of the observed one counts as tied,
%             as in vegan. NaN when mantelR is NaN.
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
% NEEDS:
%   MATLAB only, no other toolbox. CompareR=true also needs R with vegan. If
%   either is missing, or the call to R fails, mantelTest warns
%   (mantelTest:NoR, NoRPackage or RFailed) and returns
%   rInfo.available=false. Rscript is looked for on the path and in its
%   usual folders; the environment variable MANTEL_RSCRIPT overrides this.
%   CompareR is untested on Windows.
%
% COMPARING WITH R:
%   R's p-value for the requested Tail is computed from vegan's permuted
%   statistics. The two p-values are equal only when both sides enumerated
%   all relabellings; otherwise they are two random estimates. For Spearman,
%   R is sent the distances after near-equal ones were made equal, because
%   vegan ties only exactly equal distances. So the comparison does not test
%   vegan on the raw distances, where its answer can differ. See
%   doc/WhyValidatedAgainstR.m.
%
% WHEN NOT TO USE IT:
%   Legendre et al. (2015) advise against the Mantel test for questions about
%   the raw data behind the distances, spatial patterns in particular. Somers
%   & Jackson (2022) answer part of that criticism.
%
% REFERENCES:
%   Mantel, N. (1967). The detection of disease clustering and a
%   generalized regression approach. Cancer Research, 27(2), 209-220.
%   Legendre, P., Fortin, M.-J., & Borcard, D. (2015). Should the Mantel
%   test be used in spatial analysis? Methods in Ecology and Evolution,
%   6(11), 1239-1247.
%   Somers, K. M., & Jackson, D. A. (2022). Putting the Mantel test back
%   together again. Ecology, 103(10), e3780.
%   Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
%   zero: calculating exact p-values when permutations are randomly drawn.
%   Statistical Applications in Genetics and Molecular Biology, 9(1), 39.
%   https://doi.org/10.2202/1544-6115.1585
%   Oksanen, J. et al. (2026). vegan: Community Ecology Package. R
%   package version 2.7-5. (Reference implementation for CompareR.)
%
% Toolbox: mantel

arguments
    D1 (:, :) double {mustBeReal}
    D2 (:, :) double {mustBeReal}
    options.InputType (1, 1) string {mustBeMember(options.InputType, ["distance", "observations"])} = "distance"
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
if options.Method == "spearman"
    D1(lowerMask) = mantelJoinTies(D1(lowerMask));
    D2(lowerMask) = mantelJoinTies(D2(lowerMask));
end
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

smallestP = 1 / (nUsed + 1);
if smallestP > 0.05
    warning("mantelTest:SmallestPTooLarge", "%s", "With " + nUsed + " permutations the smallest possible " + ...
        "p-value is " + compose("%.3f", smallestP) + ", so p cannot be 0.05 or less whatever the data.");
end

% Only D2 is permuted, so for Spearman v1 is ranked once here rather than
% in every permutation. The ranks are the same either way; this only saves
% time at large n. The toolbox stays serial: callers who need parallel
% runs parallelise their own calls.
if options.Method == "spearman"
    v1ForPerm = mantelRank(v1);
else
    v1ForPerm = v1;
end

% Permutations that tie with the observed statistic in exact arithmetic
% can differ from it by rounding error, so compare with a tolerance (the
% same sqrt(eps) that vegan::mantel uses).
tieTol = sqrt(eps);

nAsExtreme = 0;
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
    nAsExtreme = nAsExtreme + isExtreme;
end
pValue = (nAsExtreme + 1) / (nUsed + 1);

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
% Rounding error grows with the distances, so what counts as equal is relative to the largest.
tolerance = 1e-9 * max(abs(D), [], "all");
if max(abs(D - D'), [], "all") > tolerance
    error("mantelTest:NotSymmetric", ...
        "%s must be symmetric (to within 1e-9 of its largest distance).", name);
end
if max(abs(diag(D))) > tolerance
    error("mantelTest:NonzeroDiagonal", ...
        "%s must have a zero diagonal (to within 1e-9 of its largest distance).", name);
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
% Tied values get the mean of their positions in sorted order. Grouping
% runs of equal sorted values keeps this O(n log n); a loop over unique
% values would be O(n^2), too slow for lower triangles of millions of values.
isNewGroup = [true; diff(sortedX) ~= 0];
groupID = cumsum(isNewGroup);
positions = (1:n)';
meanRankPerGroup = accumarray(groupID, positions) ./ accumarray(groupID, 1);
r = zeros(n, 1);
r(sortIdx) = meanRankPerGroup(groupID);
end

function joined = mantelJoinTies(v)
%MANTELJOINTIES Make values equal that differ by no more than rounding error.
% 0.3 and 0.4 - 0.1 are the same distance, but not the same number.
[sortedV, order] = sort(v);
isNewValue = [true; diff(sortedV) > mantelRoundingError(v)];
distinctValues = sortedV(isNewValue);
joined = zeros(size(v));
joined(order) = distinctValues(cumsum(isNewValue));
end

function tf = mantelIsConstant(v)
%MANTELISCONSTANT True if the values differ by no more than rounding error.
tf = max(v) - min(v) <= mantelRoundingError(v);
end

function gap = mantelRoundingError(v)
%MANTELROUNDINGERROR Largest difference between two distances that we put down to rounding.
gap = 16 * eps(max(abs(v)));
end

function rInfo = mantelEmptyRInfo(message)
%MANTELEMPTYRINFO rInfo for every path on which R gave no result.
rInfo = struct("available", false, "statistic", NaN, "pValue", NaN, ...
    "pValueVeganGreater", NaN, "statisticGap", NaN, "nPermUsed", NaN, ...
    "message", message);
end

function rInfo = mantelCompareR(D1, D2, method, tail, nPerm, statMatlab, pMatlab, nUsedMatlab)
%MANTELCOMPARER The same test by R's vegan::mantel().
rScript = [
    "library(vegan)"
    "D1 <- as.dist(as.matrix(read.csv(""d1.csv"", header=FALSE)))"
    "D2 <- as.dist(as.matrix(read.csv(""d2.csv"", header=FALSE)))"
    sprintf("result <- mantel(D1, D2, method=""%s"", permutations=%d)", method, nPerm)
    "EPS <- sqrt(.Machine$double.eps)"
    "s <- as.numeric(result$statistic)"
    "perm <- as.numeric(result$perm)"
    sprintf("tail <- ""%s""", tail)
    "hits <- switch(tail, both = abs(perm) >= abs(s) - EPS, greater = perm >= s - EPS, less = perm <= s + EPS)"
    "p <- (sum(hits) + 1) / (length(perm) + 1)"
    "result_df <- data.frame(statistic = s, pvalue = p, pvalueVeganGreater = result$signif, nperm = length(perm))"
    "write.csv(result_df, ""result.csv"", row.names=FALSE)"
    ];
[res, message] = mantel.internal.runRScript(rScript, struct("d1", D1, "d2", D2), "vegan", ...
    "mantelTest", "MANTEL_RSCRIPT");
rInfo = mantelEmptyRInfo(message);
if isempty(res)
    return
end
if ~all(isfinite([res.statistic(1) res.pvalue(1)]))
    message = "R returned a statistic or a p-value that is not a finite number.";
    warning("mantelTest:RFailed", "%s", message);
    rInfo = mantelEmptyRInfo(message);
    return
end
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
end
