## HB08() takes the rank of the null covariance of the adjusted differences
## as the degrees of freedom of the omnibus test. RItools 0.4 changed the
## rule for that rank (#146). HB08_v0.3_5() keeps the rule of RItools
## 0.3-5, so that a researcher can reproduce an omnibus test reported from
## that release. These tests say where the two rules agree, where they
## differ, and that the old rule still returns what 0.3-5 returned.
##
## The 0.3-5 rule counts a singular value of the covariance as zero below
## about 2.2e-16 times the largest. The current rule rescales the covariance
## to a correlation matrix and counts a singular value as zero below about
## 1.5e-8 times the largest.

## The omnibus rows must be internally consistent: the p-value is the upper
## tail of the chi-square distribution on the reported degrees of freedom.
expect_chisq_pvalue <- function(overall) {
  expect_equal(overall[, "p.value"],
               pchisq(overall[, "chisquare"], overall[, "df"], lower.tail = FALSE))
}

test_that("the two calculators agree when the null covariance has full rank", {
  ## Five continuous covariates among 32 plants: no direction of the
  ## covariance is near zero, so the choice of rank rule cannot matter.
  data(nuclearplants)
  f <- pr ~ date + t1 + t2 + cap + cum.n + strata(pt)
  current <- balanceTest(f, data = nuclearplants)
  old <- balanceTest(f, data = nuclearplants, inferentials.calculator = HB08_v0.3_5)
  expect_equal(old$overall, current$overall)
  expect_equal(old$results, current$results)
})

test_that("HB08_v0.3_5() returns the omnibus tests that RItools 0.3-5 returned", {
  ## Reference values computed with the tagged release v0.3-5.
  data(nuclearplants)
  plants <- balanceTest(pr ~ date + t1 + t2 + cap + cum.n + strata(pt), data = nuclearplants,
                        inferentials.calculator = HB08_v0.3_5)
  expect_equal(plants$overall[c("pt", "--"), "chisquare"], c(9.83161546393, 10.08485479357),
               tolerance = 1e-7)
  expect_equal(plants$overall[c("pt", "--"), "df"], c(5, 5))
  expect_chisq_pvalue(plants$overall)

  ## Patients within practices, practices within strata. This is the path
  ## through cluster() and strata() that a published analysis would use.
  data(ym_long)
  practices <- balanceTest(trt ~ assessed + hypo + lipid + aspirin +
                             strata(assess_strata) + cluster(practice),
                           data = ym_long, inferentials.calculator = HB08_v0.3_5)
  expect_equal(practices$overall[c("assess_strata", "--"), "chisquare"],
               c(2.38601983844, 2.15552674626), tolerance = 1e-7)
  expect_equal(practices$overall[c("assess_strata", "--"), "df"], c(5, 5))
  expect_chisq_pvalue(practices$overall)
})

test_that("the two calculators differ when two covariates are nearly collinear", {
  ## x2 equals x1 to about six digits. The smaller eigenvalue of their
  ## correlation matrix is about 2e-13 times the larger, which lies between
  ## the two thresholds. The 0.3-5 rule keeps both directions and reports
  ## 2 degrees of freedom. The current rule keeps one. A noise scale of
  ## 1e-6 is the middle of the range, 1e-4 to 1e-7, where the rules differ.
  set.seed(20261228)
  n <- 40
  d <- data.frame(z = rep(0:1, n / 2), x1 = rnorm(n))
  d$x2 <- d$x1 + 1e-6 * rnorm(n)
  eigenvalues <- eigen(cor(d[, c("x1", "x2")]))$values
  ratio <- min(eigenvalues) / max(eigenvalues)
  expect_gt(ratio, 2.2e-16 * 100)
  expect_lt(ratio, 1.5e-8 / 100)

  current <- balanceTest(z ~ x1 + x2, data = d)
  old <- balanceTest(z ~ x1 + x2, data = d, inferentials.calculator = HB08_v0.3_5)
  expect_equal(current$overall[["df"]], 1)
  expect_equal(old$overall[["df"]], 2)
  expect_equal(current$overall[["chisquare"]], 0.016739953311, tolerance = 1e-6)
  ## The 0.3-5 chi-square divides by a singular value near 1e-13, which
  ## magnifies rounding error: reordering the rows moves its fourth digit.
  ## So this expectation allows 1 percent.
  expect_equal(old$overall[["chisquare"]], 0.0417, tolerance = 1e-2)
  expect_chisq_pvalue(current$overall)
  expect_chisq_pvalue(old$overall)

  ## The rule changes the omnibus test alone. The adjusted differences and
  ## their z statistics do not depend on the rank.
  expect_equal(old$results, current$results)
})

test_that("only the 0.3-5 rule depends on the units of a covariate", {
  ## Two unrelated covariates. Recording b in units a billion times smaller
  ## changes nothing about balance, so the omnibus test should not change.
  ## The variances then differ by a factor of 1e18. The 0.3-5 rule looks at
  ## the covariance itself, reads the smaller variance as zero and loses a
  ## degree of freedom. The current rule looks at the correlation matrix.
  set.seed(20261228)
  n <- 40
  d <- data.frame(z = rep(0:1, n / 2), a = rnorm(n), b = rnorm(n))
  d$b_rescaled <- d$b * 1e9

  current <- balanceTest(z ~ a + b, data = d)
  current_rescaled <- balanceTest(z ~ a + b_rescaled, data = d)
  expect_equal(current_rescaled$overall[["df"]], 2)
  expect_equal(current_rescaled$overall[["chisquare"]], current$overall[["chisquare"]])

  old <- balanceTest(z ~ a + b, data = d, inferentials.calculator = HB08_v0.3_5)
  old_rescaled <- balanceTest(z ~ a + b_rescaled, data = d, inferentials.calculator = HB08_v0.3_5)
  expect_equal(old$overall[["df"]], 2)
  expect_equal(old_rescaled$overall[["df"]], 1)
})

test_that("with a factor the current rule removes the one redundant direction", {
  ## The indicator columns of a three-level factor sum to one, so their
  ## covariance has rank 2. With one continuous covariate the omnibus test
  ## has 3 degrees of freedom. Under the 0.3-5 rule the redundant direction
  ## has a singular value near the threshold. In 800 such examples run on a
  ## Mac and on a Linux server, the 0.3-5 rule kept that direction in about
  ## a third of them, and the two computers disagreed in 60. Keeping it
  ## adds a degree of freedom and leaves the chi-square statistic where it
  ## was. So this test expects 3 or 4 degrees of freedom from the 0.3-5
  ## rule, whichever this computer gives, and the same chi-square.
  set.seed(20261228)
  n <- 60
  d <- data.frame(z = sample(rep(0:1, n / 2)),
                  g = factor(rep(c("a", "b", "c"), each = n / 3)), x = rnorm(n))
  current <- balanceTest(z ~ g + x, data = d)
  old <- balanceTest(z ~ g + x, data = d, inferentials.calculator = HB08_v0.3_5)
  expect_equal(current$overall[["df"]], 3)
  expect_chisq_pvalue(current$overall)
  expect_true(old$overall[["df"]] %in% c(3, 4))
  expect_equal(old$overall[["chisquare"]], current$overall[["chisquare"]])
  expect_chisq_pvalue(old$overall)
  expect_equal(old$results, current$results)
})

test_that("a user can reach HB08_v0.3_5() without the triple colon", {
  expect_true("HB08_v0.3_5" %in% getNamespaceExports("RItools"))
})
