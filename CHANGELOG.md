# Changelog

`mantel` follows semantic versioning.

## v2.0.2 -- 2026-12-23

- New `installRelease.m`, attached to the release beside the toolbox file. It lists the earlier versions it finds,
  asks before it replaces them, installs the new one and checks which copy MATLAB calls. Its tests are `release/testInstallRelease.m`; they need a separate MATLAB
  setup, described there, so `runtests("tests")` does not include them.
- Corrected: v2.0.1 said that with two versions installed MATLAB goes on using the old one. It may use either.
- Nothing in `toolbox/` has changed.

## v2.0.1 -- 2026-12-23

- The package now has the ID under which MATLAB File Exchange knows this toolbox. File Exchange refused v2.0.0 because the
  ID was a different one. Nothing in `toolbox/` has changed.
- **If you installed an earlier version from GitHub, uninstall it first** (Add-On Manager). MATLAB sees the new ID as
  another toolbox: it can keep both and go on using the old one.

## v2.0.0 -- 2026-12-23

### Fixed

- **Spearman on tied data.** Distances that are equal except for rounding error were ranked as different, so r could
  change with the unit of measurement. For ten items at x = 0, 1, ..., 9, against the y values in
  `validation/oldVersusNew.m`, r was 0.8759 with x and 0.8458 with x/10; it is now 0.8743 with both. Neighbouring
  distances that differ by no more than 16*eps of the largest now count as tied, and p-values follow. **Results with
  `Method="spearman"` can change where distances are tied but not exactly equal.** Results stay the same with Pearson,
  with data that have no ties, and when the distances in both matrices are whole numbers, 0/1 included. One such matrix is
  not enough: in the example above x is whole numbers and y is not. `vegan` still ranks such distances as different, so
  `CompareR=true` sends R the distances after near-equal ones were made equal.
- A matrix must be symmetric, with a zero diagonal, to within 1e-9 of its largest distance. The limit was 1e-9 in the
  data's own unit, too strict for large distances and too loose for very small ones.

### Added

- A warning, `mantelTest:SmallestPTooLarge`, when p cannot be 0.05 or less whatever the data: with 3 items, or with
  `NPerm` below 19.
- `CompareR` finds R when MATLAB was opened from the macOS Dock. It uses three helper functions shared by our toolboxes
  (`toolbox/+mantel/+internal`). The environment variable `MANTEL_RSCRIPT` can name another Rscript.
- README: an example with its output, and a picture (`images/makeReadmeFigure.m`).

### Removed

- The option `Distance`, which had one possible value.

### Changed

- Warning names: `mantelTest:NoVegan` is now `mantelTest:NoRPackage`, and `mantelTest:CompareRUntestedWindows` is now
  `mantelTest:RUntestedWindows`.
- Help: random permutations come from MATLAB's global random stream; why Legendre et al. and Somers & Jackson are cited.
  Moved here from the help: `mantelTest` grew out of `mantel_local`, a local function of
  `src/constellationMetrics_v002.m` in PowerLawSimulationPreReg, and `CompareR` was new in this toolbox. What changed in
  1.1.0 is under v1.1.0 below.
- Files in `release/` and `validation/` have plain names, edited in place; git keeps earlier versions. Old names, as
  used up to v1.1.0: `release/buildToolbox_v001.m`, `release/installCheck_v001.m`, `validation/calibration_v001.m`,
  `mutationCheck_v001.m`, `oldVersusNew_v001.m`, `runDocs_v001.m`, `runSuite_v001.m`, `veganReference_v001.m` (now
  without `_v001`); outputs `*_v001.txt` likewise, and `documents_v110.txt`, `suite_v110.txt`, `suite_v110_noR.txt`
  are now `documents.txt`, `suite.txt`, `suiteNoR.txt`. The v1.1.0 files are at tag `v1.1.0`.
- `validation/calibration.m` follows the seed practice: one block of substreams per cell, numbered from the cell's
  identity, three master seeds (20261130, 1729, 271828), a manifest, and a check of the other seeds against the first.
  Its numbers move within Monte Carlo error: on continuous data the false-positive rate at .05 is .047 to .052 (was
  .045 to .052). 108 and 104 of 112 rejection rates of the other two seeds agree with the first within two standard
  errors, with a largest gap of 0.021; by chance about 5 of 112 would fall outside.
- Help: the `+1` in the p-value (the observed arrangement is counted, as in vegan; Phipson & Smyth, 2010) and the enumeration limits of 8 and
  10 items (our own choice, for run time) are now explained. `validation/exactTiming.m` times the enumeration. No change
  to any computed value.
- README: one sentence says how Somers & Jackson (2022) answer Legendre et al. (2015), and that their signed differences
  are not something `mantelTest` accepts.
- vegan is cited as version 2.7-5 (2026), the version the validation used; the texts said 2.6-8 (2024).

## v1.1.0 -- 2026-11-30

### Fixed

- **p-values on tied data.** Permuted statistics were compared with the
  observed one without a floating-point tolerance, so exact ties computed
  by a different order of summation could be missed and the p-value came
  out too small (seen with `Method="pearson"` on integer and
  group-membership matrices). Ties are now counted within sqrt(eps), as in
  `vegan`.
- **NaN and Inf input** now raise `mantelTest:NonFiniteInput`. Before,
  Pearson returned r = NaN with p = 1/(NPerm+1), and Spearman ranked NaN
  as a value and returned a finite result.
- **Constant matrices** are recognised to within rounding and return NaN.
  Before, some (for example all distances 0.3) returned a statistic near
  zero with an arbitrary p-value.
- **`CompareR`** reports `available = false`, with a warning, when the R
  call fails. It uses a fresh temporary folder per call and writes full
  precision.
- The worked example no longer needs Statistics and Machine Learning
  Toolbox (`lsline` removed).

### Added

- `Tail` option: `"both"` (default, unchanged behaviour), `"greater"`
  (the test `vegan::mantel()` performs), `"less"`. `info.tail` and new
  `rInfo` fields `pValueVeganGreater` and `nPermUsed`.
- Tests for p-values, tails, bad input and `CompareR`; `validation/`
  scripts and outputs.

### Changed

- `rInfo.pValue` is now R's p-value for the requested `Tail`.
- `CompareR` is marked untested on Windows.

### Corrected claims

- Statements under v1.0.0 that the p-values replicate `vegan`, and that
  `Exact="auto"` replicates vegan's enumeration threshold, were wrong:
  `vegan` is one-tailed and with 999 permutations enumerates only up to
  n = 6. The reported agreement held for a strongly positive example.

## v1.0.1 -- 2026-07-27

- **Fixed: O(n^2) tie-handling in `mantelRank` at scale.** The average-
  rank tie correction (looping once per unique value, each iteration
  doing a full-length vectorized comparison against the whole array)
  was correct but not scale-aware -- fine at the toolbox's own
  validation sizes (n=6, n=12) and the narrow originating 6-scalar use
  case, but caught during first real production use:
  `PowerLawSimulationPreReg`'s trial-by-trial RSA calls `mantelTest` on
  the lower triangle of a 4237x4237 trial dissimilarity matrix (~9
  million elements), where O(n^2) tie-handling doesn't just run
  slowly, it never completes in practical time. Manifested as a silent
  multi-day `parfor` hang with no error output, since the failure was a
  single non-terminating call rather than an exception. Diagnosed by a
  minimal probe using a simpler no-tie-correction rank (fast, 3.8s at
  NPerm=10) to isolate that ranking itself, not permutation count or
  worker allocation, was the bottleneck, then confirmed by direct
  inspection of the loop. Fixed via `sort` + group-boundary detection
  (`diff`) + `accumarray(..., @mean)`: mathematically identical
  average-rank output, O(n log n) instead of O(n^2). No interface
  change. Existing n=6/n=12 validation results were re-verified
  unaffected.
- **Docs converted to plain-text Live Code (`.m`) format.** `doc/GettingStarted`,
  `doc/WhyValidatedAgainstR`, and `examples/IsolationByDistanceWorkedExample`
  moved from binary `.mlx` to the R2025a+ plain-text Live Code (`.m`)
  format, for real git diffability. No change to `mantelTest.m` itself or
  its behaviour -- documentation format only. `MinimumMatlabRelease`
  bumped to `R2025a` accordingly (this format did not exist before).
  Old `.mlx` originals removed; `.m` versions are now the only shipped
  docs.
- **The toolbox's own "no Statistics Toolbox dependency" claim is now
  actually tested, not just true by construction.** `README.md` and this
  file both stated that `corrcoef`, a hand-rolled Euclidean distance, and
  a hand-rolled average-rank tie handler stand in for `corr`, `pdist`/
  `squareform`, and `tiedrank` respectively -- true because the
  underlying formulas match, but never verified against the real
  Statistics and Machine Learning Toolbox functions themselves. Added
  `testNoStatsToolboxDependencyClaimsAreActuallyTrue`, which does so
  directly (all three agree to at least 1e-12, `tiedrank` comparison run
  against a vector with genuine ties present, not just theoretically
  possible).

## v1.0.0 -- 2026-07-02

First release. One function, delivered from `PowerLawSimulationPreReg`
session 52:

- `mantelTest.m` -- generalised from `mantel_local` (a private local
  function in `src/constellationMetrics_v002.m`), which computed a
  narrow special case: correlating `abs(scalar_p - scalar_q)`
  "distances" derived from 6 raw pipeline values. Generalised to accept
  either arbitrary distance/dissimilarity matrices directly, or raw
  observations converted via Euclidean distance -- matching the
  standard textbook Mantel test interface (Mantel, 1967) rather than
  the narrower originating use case.

New in this extraction, not present in the source:

- **`Exact` auto-enumeration.** The source always used random-sampling
  permutation regardless of sample size. R's `vegan::mantel()` was found
  during validation to automatically switch to exact permutation
  enumeration when the sample size makes it tractable (n! small enough),
  giving an exact p-value instead of an approximation. `mantelTest`'s
  `Exact="auto"` (default) replicates this: exact enumeration triggers
  automatically at n<=8, is forceable via `Exact="on"` up to a hard
  safety limit of n<=10 (errors clearly above that rather than
  attempting an intractable allocation), and can be disabled entirely
  via `Exact="off"` to match the source's original always-random
  behaviour. Verified to reproduce `vegan`'s exact p-value precisely
  (0.001388889 on the validation dataset, not just approximately).
- **No hard Statistics and Machine Learning Toolbox dependency.**
  Checked whether `corr`/`pdist`/`squareform`/`tiedrank` (all Statistics
  Toolbox) were needed and rewrote the design to avoid them: Pearson
  correlation via `corrcoef` (base MATLAB), Spearman via a hand-rolled
  average-rank tie handler followed by Pearson-on-ranks, and the raw-
  observations input path computes Euclidean distance directly.
  `perms` (used for exact enumeration) is also base MATLAB. Matches the
  "dependency-light" ethos already established by `fractalnoise` and
  `concordance`.
- **`CompareR` opt-in feature.** Cross-validates against R's
  `vegan::mantel()` live, on request, gated behind an availability check
  (`Rscript` on path, then the `vegan` package specifically) -- same
  design pattern as `concordance`'s `linCCC`/`CompareR` and
  `fractalnoise`'s `estimateIRASA`/`CompareFieldTrip`. Requesting it
  without R + vegan installed does not error -- warns visibly and
  returns a clearly-flagged unavailable result. Both branches (available
  and degraded-mode) were genuinely verified during development: the
  success path by confirming exact agreement with R (statistic gap
  1.11e-16, p-value gap 0 once exact enumeration matched on both sides),
  and the degraded-mode path by actually stripping the `PATH`
  environment variable to simulate R's absence. The R-calling logic is
  inlined as a local function within `mantelTest.m` itself, applying
  `fractalnoise`'s self-containment lesson proactively.
- **A caught-and-fixed bug.** `isempty("")` is `false` for MATLAB
  `string` type (a 1x1 array with zero-length content, not an empty
  array) -- unlike `isempty('')` for `char`, which is `true`. This
  silently prevented `rInfo.message`'s explanatory disclaimer text from
  ever populating on the `CompareR` success path. Fixed via
  `strlength(message) == 0`. Checked `concordance`'s `linCCC.m` for the
  same bug pattern -- confirmed absent there.
- **Fail-Loud input validation added beyond source.** The source assumed
  well-formed 6-element input implicitly; `mantelTest` explicitly
  validates that distance matrices are square, symmetric (within 1e-9),
  and have a zero diagonal (within 1e-9), erroring clearly rather than
  silently proceeding with malformed input.

Plus `doc/GettingStarted.mlx`, `doc/WhyValidatedAgainstR.mlx` (the R
cross-validation story, including the exact-vs-random p-value
distinction explained, reproducible live via `CompareR`),
`examples/IsolationByDistanceWorkedExample.mlx` (a classic population-
genetics application at n=12, deliberately larger than the validation
example's n=6 to also demonstrate the random-sampling fallback when
exact enumeration is intractable), and a 12-test suite.

See `docs/README_MakingToolboxes_v002.md` (in the parent
`PowerLawSimulationPreReg` project) for the general lessons this
extraction drew on, from building `fractalnoise` and `concordance` first.
