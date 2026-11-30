function veganReference_v001(outName)
%VEGANREFERENCE_V001 mantelTest against vegan::mantel over sizes, methods and tails.
%   Needs Rscript and vegan. Exact p-values are comparable where both sides
%   enumerate (n <= 6 with 999 permutations).
arguments
    outName (1,1) string = "veganReference_v001.txt"
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
rng(11, "twister");
lines = strings(0, 1);  gapR = [];  gapP = [];
for n = [5 6 7 9 15 40]
    for rho = [-0.8 0 0.8]
        X = randn(n, 2);  Y = rho * X + sqrt(1 - rho^2) * randn(n, 2);
        if rho < 0, Y = -Y; end
        A = hypot(X(:,1) - X(:,1).', X(:,2) - X(:,2).');
        B = hypot(Y(:,1) - Y(:,1).', Y(:,2) - Y(:,2).');
        if rho < 0, B = (max(B, [], "all") - B) .* ~eye(n); end
        for m = ["pearson" "spearman"]
            for tl = ["both" "greater" "less"]
                [r, p, info] = mantelTest(A, B, Method=m, Tail=tl, NPerm=999, CompareR=true);
                R = info.rInfo;
                if ~R.available, error("veganReference_v001:noR", "%s", R.message); end
                bothExact = info.exact && R.nPermUsed == factorial(n) - 1;
                gapR(end+1) = R.statisticGap; %#ok<AGROW>
                if bothExact, gapP(end+1) = abs(p - R.pValue); end %#ok<AGROW>
                lines(end+1) = sprintf("n %2d r %+.4f %-8s %-7s p %.5f (%5d) R %.5f (%4d) vegan one-tailed %.5f%s", ...
                    n, r, m, tl, p, info.nPermUsed, R.pValue, R.nPermUsed, R.pValueVeganGreater, ...
                    repmat('  both exact', 1, bothExact)); %#ok<AGROW>
            end
        end
    end
end
lines(end+1) = sprintf("%d comparisons; max statistic gap %.2e; %d with both sides exact, max p gap %.2e", ...
    numel(gapR), max(gapR), numel(gapP), max(gapP));
disp(lines(end))
writelines(lines, fullfile(here, "outputs", outName));
end
