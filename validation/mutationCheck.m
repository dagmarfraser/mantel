function mutationCheck(outName, only)
%MUTATIONCHECK Break mantelTest on purpose and check that the tests notice.
%   Each mutant is one text replacement in a temporary copy of the toolbox;
%   the repository is not modified. Run with matlab -batch.
arguments
    outName (1,1) string = "mutationCheck.txt"
    only (1,:) string = strings(1, 0)   % mutant names to run; empty runs all
end
here = fileparts(mfilename("fullpath"));
root = fullfile(here, "..");
src = string(fileread(fullfile(root, "toolbox", "mantelTest.m")));
hit = "isExtreme = abs(statPerm) >= abs(mantelR) - tieTol;";
pv = "pValue = (nAsExtreme + 1) / (nUsed + 1);";
% Each row: mutant name, the exact text replaced in mantelTest.m, the replacement.
mutants = {
    'one-sided under Tail=both', hit, "isExtreme = statPerm >= mantelR - tieTol;"
    'lower tail under Tail=both', hit, "isExtreme = statPerm <= mantelR + tieTol;"
    'strict > (equivalent: tolerance)', hit, "isExtreme = abs(statPerm) > abs(mantelR) - tieTol;"
    'no tie tolerance', "tieTol = sqrt(eps);", "tieTol = 0;"
    'tie tolerance 0.01', "tieTol = sqrt(eps);", "tieTol = 0.01;"
    'greater: tolerance sign', "isExtreme = statPerm >= mantelR - tieTol;", "isExtreme = statPerm >= mantelR + tieTol;"
    'less: tolerance sign', "isExtreme = statPerm <= mantelR + tieTol;", "isExtreme = statPerm <= mantelR - tieTol;"
    'greater and less swapped', "case ""greater""", "case ""less"""
    'default tail greater', ...
        "= ""both""" + newline + "    options.NPerm", ...
        "= ""greater""" + newline + "    options.NPerm"
    'p = nAsExtreme/nUsed', pv, "pValue = nAsExtreme / nUsed;"
    'p = (nAsExtreme+1)/nUsed', pv, "pValue = (nAsExtreme + 1) / nUsed;"
    'p = nAsExtreme/(nUsed+1)', pv, "pValue = nAsExtreme / (nUsed + 1);"
    'p halved', pv, "pValue = (nAsExtreme + 1) / (nUsed + 1) / 2;"
    'identity kept in exact set', "testPerms = allPerms(~isIdentity, :);", "testPerms = allPerms;"
    'random perms all identity', "testPerms(k, :) = randperm(n);", "testPerms(k, :) = 1:n;"
    'random perms half the items', ...
        "testPerms(k, :) = randperm(n);", ...
        "testPerms(k, :) = [randperm(floor(n/2)), floor(n/2)+1:n];"
    'rows only permuted', "D2perm = D2(idx, idx);", "D2perm = D2(idx, :);"
    'entries shuffled, not labels', "v2perm = D2perm(lowerMask);", "v2perm = v2(randperm(numel(v2)));"
    'diagonal in vector', ...
        "lowerMask = tril(true(n), -1);" + newline + "if options", ...
        "lowerMask = tril(true(n), 0);" + newline + "if options"
    'Spearman: D2 perms not ranked', "v2ForPerm = mantelRank(v2perm);", "v2ForPerm = v2perm;"
    'Spearman: D1 not ranked in loop', "v1ForPerm = mantelRank(v1);", "v1ForPerm = v1;"
    'Method ignored', "if method == ""spearman""" + newline + "    x", "if false" + newline + "    x"
    'ties get minimum rank', ...
        "meanRankPerGroup = accumarray(groupID, positions) ./ accumarray(groupID, 1);", ...
        "meanRankPerGroup = accumarray(groupID, positions, [], @min);"
    'ties unaveraged', "r(sortIdx) = meanRankPerGroup(groupID);", "r(sortIdx) = positions;"
    'squared Euclidean', "D(:, i) = sqrt(sum(diffs .^ 2, 2));", "D(:, i) = sum(diffs .^ 2, 2);"
    'Manhattan', "D(:, i) = sqrt(sum(diffs .^ 2, 2));", "D(:, i) = sum(abs(diffs), 2);"
    'auto cap 8 to 9', "AUTO_EXACT_CAP_N = 8;", "AUTO_EXACT_CAP_N = 9;"
    'hard limit 10 to 12', "HARD_EXACT_LIMIT_N = 10;", "HARD_EXACT_LIMIT_N = 12;"
    'NPerm ignored', ...
        "testPerms = zeros(options.NPerm, n);" + newline + "    for k = 1:options.NPerm", ...
        "testPerms = zeros(999, n);" + newline + "    for k = 1:999"
    'NPerm default 99', "{mustBeInteger, mustBePositive} = 999", "{mustBeInteger, mustBePositive} = 99"
    'symmetry check removed', "error(""mantelTest:NotSymmetric""", "fprintf(""%s%s%s"", ""mantelTest:NotSymmetric"""
    'finite check removed', "if ~all(isfinite(D), ""all"")", "if false"
    'finite check: NaN only', "if ~all(isfinite(D), ""all"")", "if any(isnan(D), ""all"")"
    'constant check on D1 only', "if mantelIsConstant(v1) || mantelIsConstant(v2)", "if mantelIsConstant(v1)"
    'constant check on D2 only', "if mantelIsConstant(v1) || mantelIsConstant(v2)", "if mantelIsConstant(v2)"
    'constant check exact only', "tf = max(v) - min(v) <= mantelRoundingError(v);", "tf = std(v) == 0;"
    'constant check too loose', ...
        "tf = max(v) - min(v) <= mantelRoundingError(v);", ...
        "tf = max(v) - min(v) <= 1e-6 * max(abs(v));"
    'near-equal distances not tied', "diff(sortedV) > mantelRoundingError(v)", "diff(sortedV) > 0"
    'rounding error not relative', "gap = 16 * eps(max(abs(v)));", "gap = 16 * eps;"
    'rounding error too large', "gap = 16 * eps(max(abs(v)));", "gap = 1e-6 * max(abs(v));"
    'ties joined in D1 only', "D2(lowerMask) = mantelJoinTies(D2(lowerMask));", ""
    'ties joined in D2 only', "D1(lowerMask) = mantelJoinTies(D1(lowerMask));", ""
    'symmetry tolerance not relative', "tolerance = 1e-9 * max(abs(D), [], ""all"");", "tolerance = 1e-9;"
    'diagonal check removed', "if max(abs(diag(D))) > tolerance", "if false"
    'small-p warning: limit 0.01', "if smallestP > 0.05", "if smallestP > 0.01"
    'small-p warning: >= 0.05', "if smallestP > 0.05", "if smallestP >= 0.05"
    'small-p warning removed', "if smallestP > 0.05", "if false"
    'R failure reported available', ...
        "if isempty(res)" + newline, ...
        "if isempty(res)" + newline + "    rInfo.available = true;" + newline
    'R answer not checked', "if ~all(isfinite([res.statistic(1) res.pvalue(1)]))", "if false"
    'R statistic only checked', "isfinite([res.statistic(1) res.pvalue(1)])", "isfinite(res.statistic(1))"
    'R p only checked', "isfinite([res.statistic(1) res.pvalue(1)])", "isfinite(res.pvalue(1))"
    'R gap forced zero', "rInfo.statisticGap = abs(statMatlab - rInfo.statistic);", "rInfo.statisticGap = 0;"
    'R ignores method', ...
        "mantel(D1, D2, method=""""%s"""", permutations=%d)"", method, nPerm)", ...
        "mantel(D1, D2, permutations=%d)"", nPerm)"
    'R p ignores tail', "rInfo.pValue = res.pvalue(1);", "rInfo.pValue = res.pvalueVeganGreater(1);"
    'R nperm not returned', "rInfo.nPermUsed = res.nperm(1);", "rInfo.nPermUsed = nUsedMatlab;"
    };
isFoundOnce = cellfun(@(original) count(src, original) == 1, mutants(:, 2));
if ~all(isFoundOnce)
    error("mutationCheck:pattern", "%s", "Pattern not found exactly once: " + ...
        join(string(mutants(~isFoundOnce, 1)), "; "));
end
if ~isempty(only)
    mutants = mutants(ismember(string(mutants(:, 1)), only), :);
end
originalPath = path;
lines = strings(0, 1);
nSurvived = 0;
for k = 1:size(mutants, 1)
    [name, original, replacement] = mutants{k, :};
    % A temporary copy of the toolbox and tests, with this one change in mantelTest.m.
    copyFolder = tempname();
    mkdir(fullfile(copyFolder, "toolbox"));
    copyfile(fullfile(root, "tests"), fullfile(copyFolder, "tests"));
    for sub = ["doc" "examples" "+mantel"]
        copyfile(fullfile(root, "toolbox", sub), fullfile(copyFolder, "toolbox", sub));
    end
    writelines(replace(src, original, replacement), fullfile(copyFolder, "toolbox", "mantelTest.m"));
    % Clear cached functions so the tests load the mutant, not the real mantelTest.
    path(originalPath);
    clear functions %#ok<CLFUNC>
    % testRHelpers does not call mantelTest, so it cannot notice.
    suite = matlab.unittest.TestSuite.fromFolder(fullfile(copyFolder, "tests"));
    suite = suite(~startsWith({suite.Name}, "testRHelpers")); %#ok<NASGU> used by evalc below
    evalc("results = run(suite);");
    nFailed = sum([results.Failed]);
    if nFailed == 0
        state = "SURVIVED";
        nSurvived = nSurvived + 1;
    else
        state = "caught";
    end
    lines(end + 1) = sprintf("%-34s %-8s failed %d, incomplete %d", name, state, nFailed, ...
        sum([results.Incomplete])); %#ok<AGROW>
    disp(lines(end));
    path(originalPath);
    rmdir(copyFolder, "s");
end
lines(end + 1) = sprintf("%d mutants, %d survived", size(mutants, 1), nSurvived);
disp(lines(end));
writelines(lines, fullfile(here, "outputs", outName));
end
