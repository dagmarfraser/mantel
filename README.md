# mantel

You have two tables of distances between the same items: how far apart some sites are, say, and how much their species
differ. Do items that are far apart in one table tend to be far apart in the other? The Mantel test answers this with
a correlation and a p-value. An ordinary correlation test would be wrong here, because each item takes part in many
distances. The Mantel test instead shuffles the items many times and sees how often chance does as well.

**Status:** v2.0.2 (2026-12-23).

## Example

Six sites along a river, and the number of species found at each:

```matlab
km = [0 2 5 9 14 20].';
species = [30 24 29 19 23 12].';
D1 = abs(km - km.');             % distance between each two sites
D2 = abs(species - species.');   % difference in species between each two sites

[r, p, info] = mantelTest(D1, D2);
fprintf("r = %.2f, p = %.3f, from all %d other ways to match the sites\n", r, p, info.nPermUsed)
```

```
r = 0.60, p = 0.037, from all 719 other ways to match the sites
```

![Left: the 15 pairs of sites, distance against difference in species. Right: the correlations after shuffling the sites, with the observed 0.60 towards the right end.](images/readmeMantel.png)

Sites that are further apart differ more in their number of species. Of the 720 ways to match the sites up, 27 give a
correlation at least this strong (in either direction), so p = 27/720. The picture is made by
`images/makeReadmeFigure.m`.

`doc/GettingStarted.m` shows both kinds of input and the choice of tail. `examples/IsolationByDistanceWorkedExample.m`
is a classic use in population genetics, with more items.

## Installation

Needs MATLAB R2025a or later (the documents use the plain-text live code format). No other MathWorks product is
required.

```matlab
addpath('/path/to/mantel/toolbox');
```

Or download `Mantel.Test.Toolbox.mltbx` and `installRelease.m` from the
[Releases page](https://github.com/dagmarfraser/mantel/releases) into one folder, and run
`installRelease("Mantel.Test.Toolbox.mltbx")` there. It lists the earlier versions it finds and asks before it replaces
them. After a double-click, MATLAB can keep both versions and go on using the old one.
Restart MATLAB afterwards.

## What it does

One function, `mantelTest`:

- **Input:** two distance matrices, or two sets of raw observations (`InputType="observations"`), which it turns into
  Euclidean distances. NaN or Inf is an error.
- **Correlation:** Pearson, or Spearman with `Method="spearman"`. For Spearman, distances that differ only by rounding
  error count as tied.
- **p-value:** two-sided, or one-tailed with `Tail="greater"` or `Tail="less"`. With 8 items or fewer it tries every
  relabelling, so the p-value has no random part. With more it draws `NPerm` random ones (999 by default) from MATLAB's
  global random stream: call `rng(k)` first to get the same p-value again. The observed arrangement counts as one of
  the permutations, as in `vegan`, so p is never 0. A warning says when p cannot be 0.05 or less whatever the data.
- **Check against R:** `CompareR=true` runs R's `vegan::mantel()` on the same data. It needs R with the `vegan` package;
  without them you get a warning and no comparison. **`CompareR` is untested on Windows.**

The limit of 8 items is our own choice, for run time: on an M5 MacBook Air, trying every relabelling takes under 0.2 s
with 8 items and 10 to 18 s with 10, the most that `Exact="on"` allows (`validation/exactTiming.m`).

## Other implementations

MATLAB and its Statistics and Machine Learning Toolbox have no Mantel test. A search on File Exchange mostly finds the
**Mantel-Haenszel test**, a different test by the same first author, for stratified contingency tables. Enrico Glerean
shared a MATLAB Mantel test, `bramila_mantel.m`, on figshare in 2013, long before this one. `mantel` adds exact p-values
for few items, a choice of tail, checked handling of ties, and a comparison with R. In R, use `vegan::mantel()`.

## Validation

Run on macOS with MATLAB R2026a, R 4.6.0 and vegan 2.7-5. Scripts and their saved outputs are in `validation/`.

- The statistic agrees with `vegan::mantel()` (Pearson and Spearman) to rounding error. For Spearman both are given the
  same ties: `vegan` itself ties only exactly equal distances (`doc/WhyValidatedAgainstR.m`).
- Where both functions try every relabelling (6 items or fewer with vegan's defaults), the p-value of each `Tail` agrees
  with the one computed from vegan's permuted statistics; `Tail="greater"` is vegan's own p-value.
- Tied data are checked against an exact integer-arithmetic reference.
- In a seeded simulation on independent continuous data the false-positive rate at .05 is .047 to .052 (n = 6, 10, 30;
  first of three master seeds). Over all cells and levels, 108 and 104 of the 112 rejection rates of the other two seeds
  agree with the first within two standard errors; one of theirs is .044. On binary group matrices the test is
  conservative.
- The test suite is checked by breaking the code on purpose in 55 ways. The tests catch
  54; the other one makes no difference to any result (`validation/mutationCheck.m`).

Not covered: Windows, and how the Mantel test itself behaves with spatially autocorrelated data. Legendre et al. (2015)
advise against it for questions about the raw data behind the distances. Somers and Jackson (2022) answer part of that
criticism by tracing it to Euclidean distances and using signed differences instead, which `mantelTest` does not accept
because it needs symmetric distances.

> **Correction.** In versions up to 1.0.1, p-values could be wrong:
> too small on tied data with `Method="pearson"`; equal to 1/(NPerm+1),
> and so apparently significant, when the input held NaN or Inf (Spearman
> instead ranked NaN silently and returned a result); and a number rather
> than NaN for some constant matrices. The correlation statistic on finite
> data was not affected. The documentation also said the p-values
> replicated `vegan::mantel()`. They did not in general: `vegan` is
> one-tailed (`Tail="greater"` here) and the default here is two-sided.

## Testing

```matlab
results = runtests('/path/to/mantel/tests');
```

`testMantelTest.m` covers input forms, methods, the `Exact` option, validation errors and `CompareR`.
`testMantelPValues.m` covers p-values for every tail on tied and continuous data, near-equal distances, bad and constant
input, and agreement with R. `testRHelpers.m` covers finding and running R, and `testToolboxSelfContained.m` checks that
the toolbox runs with only its own folder on the path. Tests that need R are skipped when R or `vegan` is absent.

## Help and contributing

Questions, bugs and ideas are welcome. Please [open an issue](https://github.com/dagmarfraser/mantel/issues), with
a short example if you can. Pull requests are welcome too; please add a test. To go further, see
`toolbox/doc/GettingStarted.m` and `toolbox/examples/IsolationByDistanceWorkedExample.m`.

## Credits

- Mantel, N. (1967). The detection of disease clustering and a
  generalized regression approach. Cancer Research, 27(2), 209-220.
- Legendre, P., Fortin, M.-J., & Borcard, D. (2015). Should the Mantel
  test be used in spatial analysis? Methods in Ecology and Evolution,
  6(11), 1239-1247.
- Somers, K. M., & Jackson, D. A. (2022). Putting the Mantel test back
  together again. Ecology, 103(10), e3780.
- Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
  zero: calculating exact p-values when permutations are randomly drawn.
  Statistical Applications in Genetics and Molecular Biology, 9(1), 39.
  https://doi.org/10.2202/1544-6115.1585 (Why the p-value counts the observed
  arrangement.)
- Oksanen, J. et al. (2026). vegan: Community Ecology Package. R package
  version 2.7-5. (Reference implementation for `CompareR`.)

## Origin

Generalised from a private local function (`mantel_local`) in
`src/constellationMetrics_v002.m` of
[velocity-curvature-power-law-simulation](https://github.com/dagmarfraser/velocity-curvature-power-law-simulation) --
a narrow, 6-scalar-pipeline-value construction, extended here to accept
arbitrary distance matrices or raw observations, matching the standard
textbook Mantel test interface. See `CHANGELOG.md` for the full list of
extraction changes. `mantel` has no dependency back on that project.

## License

MIT. See `license.txt`.
