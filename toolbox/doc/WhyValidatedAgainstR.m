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
%[text] With tied distances (integer data, group-membership matrices) many relabellings give exactly the observed statistic, but floating-point arithmetic can return it a few units in the last place lower. Both functions therefore treat a permuted statistic within sqrt(eps) of the observed one as tied. `mantelTest` up to version 1.0.1 did not, and its Pearson p-values on tied data were too small.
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
