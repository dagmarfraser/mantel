function veganReference(outName)
%VEGANREFERENCE mantelTest against vegan::mantel over sizes, methods and tails.
%   Needs Rscript and vegan. p-values are comparable exactly where both
%   sides enumerate every relabelling (n <= 6 with 999 permutations).
%
%   Seed: rng(11, "twister") once, before the first data set. This is an
%   agreement check (largest gap between MATLAB and R), not an estimate, so
%   one seed is used. Changing the list of sizes changes later data sets.
arguments
    outName (1,1) string = "veganReference.txt"
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
rng(11, "twister");
lines = strings(0, 1);
statisticGaps = [];
pValueGaps = [];
for n = [5 6 7 9 15 40]
    for rho = [-0.8 0 0.8]
        [A, B] = correlatedDistances(n, rho);
        for method = ["pearson" "spearman"]
            for tail = ["both" "greater" "less"]
                [r, p, info] = mantelTest(A, B, Method=method, Tail=tail, NPerm=999, CompareR=true);
                R = info.rInfo;
                if ~R.available
                    error("veganReference:noR", "%s", R.message);
                end
                bothExact = info.exact && R.nPermUsed == factorial(n) - 1;
                statisticGaps(end + 1) = R.statisticGap; %#ok<AGROW>
                if bothExact
                    pValueGaps(end + 1) = abs(p - R.pValue); %#ok<AGROW>
                end
                lines(end + 1) = sprintf("n %2d r %+.4f %-8s %-7s p %.5f (%5d) R %.5f (%4d) " + ...
                    "vegan one-tailed %.5f%s", n, r, method, tail, p, info.nPermUsed, R.pValue, ...
                    R.nPermUsed, R.pValueVeganGreater, repmat('  both exact', 1, bothExact)); %#ok<AGROW>
            end
        end
    end
end
lines(end + 1) = sprintf("%d comparisons; max statistic gap %.2e; %d with both sides exact, max p gap %.2e", ...
    numel(statisticGaps), max(statisticGaps), numel(pValueGaps), max(pValueGaps));
disp(lines(end))
writelines(lines, fullfile(here, "outputs", outName));
end

function [A, B] = correlatedDistances(n, rho)
% Euclidean distances between n points in two 2-D layouts whose coordinates correlate by
% about |rho|. For negative rho the second matrix is reflected (largest distance minus
% each distance) so that the two matrices correlate negatively.
X = randn(n, 2);
Y = rho * X + sqrt(1 - rho^2) * randn(n, 2);
if rho < 0
    Y = -Y;
end
A = hypot(X(:, 1) - X(:, 1).', X(:, 2) - X(:, 2).');
B = hypot(Y(:, 1) - Y(:, 1).', Y(:, 2) - Y(:, 2).');
if rho < 0
    B = (max(B, [], "all") - B) .* ~eye(n);
end
end
