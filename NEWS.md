# RItools 0.4-0

* **Overall test results can differ from those of 0.3-5.** The rank of the
  null covariance is now decided on the correlation scale, with a relative
  cut well above rounding error (#146). Before, the cut sat at machine
  precision on the covariance scale, where the degrees of freedom could
  differ from one platform to another. Chi-square statistics, degrees of
  freedom and p-values of `balanceTest()`'s overall tests can move. This can
  happen in three situations: two covariates are nearly collinear, the
  variance of one covariate is at least about 1e16 times that of another, or
  the formula includes a factor. With a factor, 0.3-5 sometimes returned one
  degree of freedom too many. Standardized differences and the z statistics
  of single covariates are not affected.
* New `HB08_v0.3_5()`, the inferential calculations as they stood in 0.3-5.
  Pass it to `balanceTest()` as `inferentials.calculator` to reproduce an
  overall test from 0.3-5 or earlier, on the platform that gave it. It is not
  used when `covariances` are supplied, and it takes more memory than the
  current calculation.
* `balanceTest()` is now a generic with two methods. The formula method is the
  function as before; it now makes a design (`makeDesigns()`) and hands it to
  the new method for `DesignOptions` objects, which does the calculations and
  can be called on a design directly. Both stop on an argument they do not
  recognize.
* New `covariances` argument to `balanceTest()`: a list, by stratification, of
  k by k by strata arrays of within-stratum covariances of the covariates, to
  be used in place of those calculated from the sample (#144). With `subset`
  or unit weights of zero, the units left out stay in their strata, so the
  covariances must describe rows in which their values are zero; see
  `?balanceTest.DesignOptions`.
* The omnibus test's rank, and so its degrees of freedom, no longer depends on
  the platform when the null covariance is singular, as it is whenever a
  factor is tested: `HB08()` now applies `XtX_pseudoinv_sqrt()` on the
  correlation scale with a tolerance that cuts on the matrix's own scale,
  where the default cut sat at machine precision (#146).
* `balanceTest()`'s formula method builds its model frame from the columns of
  `data` that the formula names, as intended; it had been falling back on
  every column of `data`. As in `lm()`, `unit.weights` and `subset`
  expressions are evaluated in `data` and then in the formula's environment,
  so they can use variables of the function that wrote the formula (#146).
* New `expandCovariates()` returns the expanded covariate columns that
  `balanceTest()` tests, for computing a covariance elsewhere that lines up
  with them (#144).
* Bug fix (base R plot method svg export)
* More graceful handling in balanceTest() of the edge case of balance testing for all-constant variables, with messages not errors and p-values of NA not 1

# RItools 0.3-5

* Now "Depends" on the `survival` package to bring in the `strata` and `cluster`
functions (#141).

# RItools 0.3-4

* Using `.lm.fit()` within `slm.fit.csr.fixed` given breaking changes in `SparseM::chol()` (#134)

# RItools 0.3-3

* Adjusted arguments to `xtable.xbal()` to match the generic. (#131)

# RItools 0.3-2

* Adjusted terminology on `balanceplot()` plots when using `absolute=TRUE`.
  (#129)
* Updated some **tidyverse**/**ggplot2** code to deal with deprecations.
* Using `bibentry()` in citation to address deprecation.


# RItools 0.3-1

* Skipped tests that cause problems with systems using the ATLAS linear algebra
  library.

# RItools 0.3-0

* Exporting `broom::glance()` and `broom::tidy()` methods for balance test
  objects, a work in progress (#90).
* Addressed error relating to setting of pseudo-inversion tolerances (#103).
  xBalance stops short of correcting the error, to maintain
  back-compatibility; but it gains a new argument, pseudoinversion_tol, with
  which it can readily be fixed.
* New balanceTest function extends functionality of xBalance:
  * Support for clustered designs
  * More use of formula interface
  * Multiple comparison adjustments for individual covariate tests
  * Support for unit level weighting
* Introduced ggplot2 based plotting. Optional for xBalance objects; default for
  new balanceTest objects.

# RItools 0.2

This was an internal release not placed on CRAN.

# RItools 0.1-18

This is a maintenance release.

* Ensured that the package was compatible with R 4.1.2

# RItools 0.1-17

This is a maintenance release.

* Ensured that the package was compatible with R 3.6.0

# RItools 0.1-16

This is a maintenance release.

* Fixed a problem where the test suite was calling an external package that was
  not a formal dependency of the core functionality of the package.

# RItools 0.1-15

This is a maintenance release.

* Fixed an obscure bug in which we indirectly fiddled with `data.table` related
  global options (#69)
* Disabled tests of RSVGTipsDevice-dependent functionality on Windows platforms,
  where (as of this writing) RSVGTipsDevice does not build and check reliably
  and is not distributed in binary through CRAN (#71)

# RItools 0.1-14

This version was submitted to CRAN prematurely and ultimately was not released.

# RItools 0.1-13

* With `xBalance()`, you can now specify strata "foo" and "bar" by including "+
  strata(foo) + strata(bar)" in the `fmla` argument, without need to give a
  separate `strata` argument (eg `strata=list(foo=~foo, bar=~bar)`).

# RItools 0.1-12

* Switched to base graphics instead of the lattice package for balance
  plots.
* Option to make plots on absolute, instead of signed, values.
* Added the ability to include tooltips to balance plots when using
  the RSVGTipsDevice package.
* Added a `balanceplot()` function to handle plotting matrices, not just `xbal`
  objects.
* Balance plots can be grouped into related variables. By default
  factors are automatically grouped for `xbal` objects.
* Some performance improvements when certain results are not requested.
* `post.alignment.transform` argument to `xBalance()` allows modifying the data
  after per-stratum centering.
* `subset` method for `xbal` objects.

# CHANGES in RItools v. 0.1-11

## NEW FEATURES
* the null SD of the difference in adjusted means is now reportable as
  "adj.means.diffs.sd"
* `report="all"` provides all relevant statistics
* Entering `args(xBalance)` is now useful as a reminder of report= options.

## DEPRECATED & DEFUNCT
* The default imputation method for missing data is the median. Before 0.1-9 it
  was the mean. To use the mean, use `impfn=mean.default`.
* Passing `strata=NULL` to `xBalance()` is depracated, as it can be easy to do
  inadvertently, with a misspelling of a non-null intended argument. For no
  stratification, use `list(unstrat=NULL)`, as is now the default.

##  BUG FIXES
* `display`, `align`, etc arguments to `xtable.xbal()` have been enabled.
* In `xBalance()`, when specifying a stratification using a formula with several
  variables, as in `~x+y`, the stratification you get is now interaction(x,y)
  rather than just y.
