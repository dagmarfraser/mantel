%[text] # Why `mantelTest` Is Validated Against R's `vegan::mantel()`
%[text] The Mantel correlation is simple to compute. The permutation p-value is where implementations differ, so this document compares both with `vegan::mantel()` (Oksanen et al., 2026) and states where the two functions differ by design.
%[text] ## Finding 1: the statistic matches
%[text] A synthetic 6-item example:
bPred = [0.28, 0.31, 0.30, 0.33, 0.29, 0.34];
bObs  = [0.27, 0.33, 0.29, 0.35, 0.28, 0.36];

[mantelR, pValue, info] = mantelTest(bObs(:), bPred(:), InputType="observations", ...
    Tail="greater", CompareR=true);

fprintf("MATLAB statistic: %.7f\n", mantelR);
if info.rInfo.available
    fprintf("R (vegan) statistic: %.7f\n", info.rInfo.statistic);
    fprintf("Gap: %.2e\n", info.rInfo.statisticGap);
else
    fprintf("R comparison unavailable: %s\n", info.rInfo.message);
end
%%
%[text] ## Finding 2: vegan is one-tailed
%[text] `vegan::mantel()` counts permuted statistics at least as large as the observed one. That is `Tail="greater"` here. With n = 6 both functions enumerate all 6! = 720 relabellings, so the p-values are equal:
fprintf("\nMATLAB p (Tail=greater): %.9f\n", pValue);
if info.rInfo.available
    fprintf("R (vegan) p:             %.9f\n", info.rInfo.pValueVeganGreater);
end
%%
%[text] The default of `mantelTest` is two-sided (`Tail="both"`). The two questions give very different answers when the association is negative:
D1 = abs((1:6)' - (1:6));
D2 = (6 - D1) .* ~eye(6);
[rNeg, pBoth, infoNeg] = mantelTest(D1, D2, CompareR=true);
fprintf("\nr = %.3f, two-sided p = %.4f\n", rNeg, pBoth);
if infoNeg.rInfo.available
    fprintf("vegan one-tailed p = %.4f\n", infoNeg.rInfo.pValueVeganGreater);
end
%%
%[text] Neither is wrong. Choose the tail from your hypothesis, before looking at the result, and report it.
%[text] ## Finding 3: the exact-enumeration thresholds differ
%[text] `mantelTest` with `Exact="auto"` enumerates all relabellings when n\<=8. `vegan`, asked for its default 999 permutations, enumerates only when there are fewer distinct relabellings than that, which is n\<=6. At n = 7 or 8 `mantelTest` gives an exact p-value and `vegan` a random-sampling one, so they differ slightly. Random sampling at small n looks like this:
rng(1);
[~, pValueRandom, infoRandom] = mantelTest(bObs(:), bPred(:), InputType="observations", ...
    Exact="off", NPerm=999);
fprintf("\nMATLAB p (Exact=off, 999 random permutations): %.9f\n", pValueRandom);
fprintf("Exact used: %d, nPermUsed: %d\n", infoRandom.exact, infoRandom.nPermUsed);
%%
%[text] ## Ties
%[text] With tied distances (integer data, group-membership matrices) many relabellings give exactly the observed statistic, but floating-point arithmetic can return it a few units in the last place lower. Both functions therefore treat a permuted statistic within sqrt(eps) of the observed one as tied.
%[text] ## Finding 4: rounding error can hide ties from Spearman
%[text] Ten items at x = 0, 1, ..., 9 have many equal distances. Written as x/10, some of those distances differ in the last binary digit: 0.3 - 0.2 is not quite 0.2 - 0.1. `mantelTest` counts such distances as tied, so the unit doesn't matter. `vegan` ties only exactly equal distances:
x = (0:9)';
y = [0.3 1.9 1.2 3.8 3.1 6.0 5.2 7.7 7.9 9.4]';
distances = @(v) abs(v - v');
rUnit = mantelTest(distances(x), distances(y), Method="spearman");
rTenth = mantelTest(distances(x/10), distances(y), Method="spearman");
fprintf("\nmantelTest, Spearman: r = %.4f with x, %.4f with x/10\n", rUnit, rTenth);

rawInVegan = [
    "library(vegan)"
    "asDistance <- function(file) as.dist(as.matrix(read.csv(file, header = FALSE)))"
    "r <- function(file) mantel(asDistance(file), asDistance('y.csv'), method = 'spearman')$statistic"
    "write.csv(data.frame(unit = r('x.csv'), tenth = r('tenth.csv')), 'result.csv', row.names = FALSE)"
    ];
inputs = struct("x", distances(x), "tenth", distances(x/10), "y", distances(y));
raw = mantel.internal.runRScript(rawInVegan, inputs, "vegan", "mantelTest", "MANTEL_RSCRIPT");
if ~isempty(raw)
    fprintf("vegan, Spearman:      r = %.4f with x, %.4f with x/10\n", raw.unit, raw.tenth);
end
%%
%[text] For this reason `CompareR=true` with `Method="spearman"` sends R the distances after near-equal ones were made equal. The comparison then tests the ranking, the correlation and the permutations, but not what `vegan` would say about the raw distances.
%[text] ## Practical advice
%[text] - At n\<=8 keep `Exact="auto"`.
%[text] - At larger n the smallest attainable p is 1/(NPerm+1). Increase `NPerm` if p-values near your threshold matter. \
%[text] ## Cross-references
%[text] - `mantelTest.m` help text
%[text] - Mantel, N. (1967). The detection of disease clustering and a generalized regression approach. Cancer Research, 27(2), 209-220.
%[text] - Oksanen, J. et al. (2026). vegan: Community Ecology Package. R package version 2.7-5. \

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
