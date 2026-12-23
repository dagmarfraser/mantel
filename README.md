# mantel

A small, standalone MATLAB toolbox for the Mantel test -- a permutation-
based test for correlation between two distance/dissimilarity matrices
on the same set of items. Extracted and generalised from an internal
function of
[velocity-curvature-power-law-simulation](https://github.com/dagmarfraser/velocity-curvature-power-law-simulation)
(University of Birmingham, School of Psychology). `mantel` itself has no
connection to that project's power-law or kinematics work -- it's a
general-purpose statistical test, offered here as a standalone,
dependency-light utility.

**Status:** v1.1.0 (2026-11-30).

> **Correction.** In versions up to 1.0.1, p-values could be wrong:
> too small on tied data with `Method="pearson"`; equal to 1/(NPerm+1),
> and so apparently significant, when the input held NaN or Inf (Spearman
> instead ranked NaN silently and returned a result); and a number rather
> than NaN for some constant matrices. The correlation statistic on finite
> data was not affected. The documentation also said the p-values
> replicated `vegan::mantel()`. They did not in general: `vegan` is
> one-tailed (`Tail="greater"` here) and the default here is two-sided.

---

## Why this toolbox

MathWorks' Statistics and Machine Learning Toolbox has no built-in
Mantel test. File Exchange search results for "Mantel test" are mostly
the **Mantel-Haenszel test** -- a different statistic by the same first
author (Nathan Mantel), for stratified contingency tables, not distance-
matrix correlation. The actual matrix-correlation Mantel test (Mantel,
1967) exists as `bramila_mantel.m` (Glerean, 2013), but is hosted on
figshare rather than File Exchange, is single-author with no visible
independent validation, and is not widely known in the MATLAB community.
`mantel` aims to fill that gap properly: File-Exchange-hosted, clearly
disambiguated from Mantel-Haenszel, general-purpose, and tested
against R's `vegan::mantel()`.

## What's in it

One function: `mantelTest.m` -- computes the Mantel correlation
statistic (Pearson or Spearman) and its permutation-based significance,
either from two pre-computed distance matrices or from raw observations
(converted via Euclidean distance). Automatically uses exact permutation
enumeration when the sample size makes it tractable (n<=8 by default),
giving an exact p-value rather than a random-sampling approximation. The
limits are our own choice, for run time: on an M5 MacBook Air enumeration
takes under 0.2 s at n=8 and 10 to 18 s at n=10, the most that `Exact="on"`
allows (`validation/exactTiming.m`). The p-value counts the observed
arrangement as one of the permutations, as `vegan` does, so it is never 0. The
test is two-sided by default; `Tail="greater"` or `Tail="less"` selects a
one-tailed test. NaN or Inf input is an error. Optionally cross-validates
against R's `vegan::mantel()`, via `CompareR=true`.

No hard dependency on Statistics and Machine Learning Toolbox: Pearson
correlation uses `corrcoef` (base MATLAB), Spearman is implemented via a
hand-rolled average-rank tie handler, and the raw-observations input path
computes Euclidean distance directly -- none of `corr`, `pdist`,
`squareform`, or `tiedrank` are used.

`CompareR` needs R (with the `vegan` package) installed and degrades
visibly, not silently, when it isn't: a warning and a clearly-flagged
unavailable result, never an error and never a silent skip.
**`CompareR` is untested on Windows.**

## Installation

Needs MATLAB R2025a or later (the documents use the plain-text live code
format). No other MathWorks product is required.

```matlab
addpath('/path/to/mantel/toolbox');
```

## Quick example

```matlab
D1 = [0 12 8; 12 0 6; 8 6 0];   % e.g. geographic distance
D2 = [0 0.4 0.3; 0.4 0 0.2; 0.3 0.2 0];   % e.g. a dissimilarity measure

[mantelR, pValue, info] = mantelTest(D1, D2);
fprintf('Mantel r = %.3f, p = %.3f (n=%d, exact=%d)\n', ...
    mantelR, pValue, info.n, info.exact);
```

See `doc/GettingStarted.m` for the choice of tail and both input forms (distance matrix, raw
observations) and `examples/IsolationByDistanceWorkedExample.m` for a
classic population-genetics application at a larger sample size.

## Validation

Run on macOS with MATLAB R2026a, R 4.6.0 and vegan 2.7-5:

- The statistic agrees with `vegan::mantel()` (Pearson and Spearman) to
  rounding error.
- Where both functions enumerate all relabellings (n<=6 with vegan's
  defaults), the p-value of each `Tail` agrees with the one computed from
  vegan's permuted statistics; `Tail="greater"` is vegan's own p-value.
- Tied data are checked against an exact integer-arithmetic reference.
- In a seeded simulation on independent continuous data the false-positive
  rate at .05 is .047 to .052 (n = 6, 10, 30; first of three master
  seeds). Over all cells and levels, 108 and 104 of the 112 rejection rates
  of the other two seeds agree with the first within two standard errors;
  one of theirs is .044. On binary group matrices the test is conservative.
- The test suite is checked by breaking the code on purpose: 41 of 42
  changes are caught, and the other (`>` for `>=`) makes no practical
  difference given the tie tolerance.

Scripts and their saved outputs are in `validation/`. Not covered: the
behaviour of the Mantel test itself under spatial autocorrelation (see
Legendre et al., 2015), and Windows. Somers and Jackson (2022) answer part of
the criticism of the test by tracing it to Euclidean distances and using signed
differences instead, which `mantelTest` does not accept because it needs
symmetric distances.

## Testing

```matlab
results = runtests('/path/to/mantel/tests');
```

Three test classes. `testMantelTest.m` covers source equivalence, input
forms, methods, `Exact` behaviour, validation errors and `CompareR`.
`testMantelPValues.m` covers p-values for every tail on tied and
continuous data in exact and random mode, non-finite and constant input,
`CompareR` failure handling and live agreement with R, and that the
function and documents need base MATLAB only.
`testToolboxSelfContained.m` checks that the toolbox runs with only its
own folder on the path. Tests needing R are skipped when R or `vegan` is
absent.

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
