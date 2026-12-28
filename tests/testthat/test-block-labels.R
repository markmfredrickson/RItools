# Rows 1 and 3 form one pair, rows 2 and 4 the other. Under an independent
# fair coin per pair the treated sums are 3, 6, 7 and 10, each with chance
# 1/4. With a single covariate the omnibus statistic is the squared
# departure of the observed sum from its mean divided by its variance.
label_balance_data <- function(b) {
  data.frame(z = c(0, 0, 1, 1), x = c(1, 2, 4, 6), b = b)
}

expect_balance_statistic <- function(overall, expected) {
  expect_equal(overall$chisquare, expected)
  expect_equal(overall$df, 1)
  # Both balance tests use a chi-square approximation here.
  expect_equal(overall$p.value, stats::pchisq(expected, 1, lower.tail = FALSE))
}

check_pair_labels <- function(d) {
  sums <- c(3, 6, 7, 10)
  variance <- mean((sums - mean(sums))^2)
  expected <- (10 - mean(sums))^2 / variance
  fit <- balanceTest(z ~ x + strata(b) - 1, data = d)
  expect_balance_statistic(fit$overall, expected)
  old <- xBalance(z ~ x, data = d, strata = list(pair = ~ b), report = "chisquare.test")
  expect_balance_statistic(old$overall, expected)
  # xBalance accepts a data frame of factors or a factor directly.
  if (is.factor(d$b)) {
    frame <- xBalance(z ~ x, data = d, strata = data.frame(pair = d$b),
                      report = "chisquare.test")
    expect_balance_statistic(frame$overall, expected)
    direct <- xBalance(z ~ x, data = d, strata = d$b, report = "chisquare.test")
    expect_balance_statistic(direct$overall, expected)
  }
}

test_that("distinct numeric stratum IDs keep the two pairs separate", {
  # R stores both IDs exactly but prints the same text for them.
  ids <- c(1e15, 1e15 + 1)
  check_pair_labels(label_balance_data(rep(ids, 2)))
})

test_that("ordinary names and reversed factor levels give the paired test", {
  check_pair_labels(label_balance_data(rep(c("1000000000000000", "1000000000000001"), 2)))
  check_pair_labels(label_balance_data(factor(rep(c("A", "B"), 2), levels = c("B", "A"))))
})

test_that("an explicit NA level identifies a pair", {
  check_pair_labels(label_balance_data(addNA(rep(c(1, NA), 2))))
})

test_that("rows with genuinely missing strata contribute to neither pair", {
  d <- label_balance_data(rep(1:2, 2))
  extra <- data.frame(z = 0:1, x = c(20, 1), b = NA_real_)
  check_pair_labels(rbind(d, extra))
})

test_that("distinct combinations of two variables define different strata", {
  # Each variable separately groups two pairs together. Only the
  # combination identifies all four. The first two combinations both
  # print as 'a, b, c' if joined by a comma and space.
  pair <- rep(1:4, 2)
  d <- data.frame(z = rep(0:1, each = 4), x = c(1, 2, 3, 4, 5, 8, 11, 13),
                  a = c("a, b", "a", "a, b", "a")[pair],
                  b = c("c", "b, c", "b, c", "c")[pair],
                  stringsAsFactors = FALSE)
  # In each pair the treated sum departs from its mean by plus or
  # minus half the difference. We observed all four positive signs.
  half <- c(4, 6, 8, 9) / 2
  expected <- sum(half)^2 / sum(half^2)
  fit <- balanceTest(z ~ x + strata(a, b) - 1, data = d)
  expect_balance_statistic(fit$overall, expected)

  # The analogous ambiguity for interaction() in xBalance uses a dot.
  d$a <- c("a.b", "a", "a.b", "a")[pair]
  d$b <- c("c", "b.c", "b.c", "c")[pair]
  old <- xBalance(z ~ x, data = d, strata = list(pair = ~ a + b),
                  report = "chisquare.test")
  expect_balance_statistic(old$overall, expected)
})

test_that("two control schools remain distinct when their IDs print alike", {
  # The schools have unequal sizes. Pooling two controls changes the
  # randomized units without creating a school with mixed treatment.
  school <- rep(1:6, times = 2:7)
  d <- data.frame(z = c(0, 0, 1, 1, 0, 1)[school],
                  x = c(1, 2, 4, 6, 5, 9)[school] + seq_along(school) / 100,
                  g = school)
  reference <- balanceTest(z ~ x + cluster(g), data = d)
  d$g <- c(1e15, 1e15 + 1, 3:6)[school]
  fit <- balanceTest(z ~ x + cluster(g), data = d)
  expect_equal(fit$overall, reference$overall)

  # Verify actual membership as well as the resulting balance test.
  d[["(weights)"]] <- 1
  design <- RItools:::makeDesigns(z ~ x + cluster(g), d)
  expect_equal(match(design@Cluster, unique(design@Cluster)), school)
})

test_that("numeric district IDs preserve balance within districts of unequal schools", {
  school <- rep(1:8, times = 2:9)
  d <- data.frame(z = rep(0:1, 4)[school], g = school,
                  x = c(1, 2, 4, 6, 5, 9, 3, 7)[school] + seq_along(school) / 100,
                  b = rep(1:2, each = 4)[school])
  reference <- balanceTest(z ~ x + cluster(g) + strata(b) - 1, data = d)
  d$b <- c(1e15, 1e15 + 1)[d$b]
  fit <- balanceTest(z ~ x + cluster(g) + strata(b) - 1, data = d)
  expect_equal(fit$overall, reference$overall)
})

test_that("the same school cannot belong to two distinct numeric strata", {
  d <- data.frame(g = rep(1:4, each = 2), z = rep(0:1, each = 2, times = 2),
                  x = 1:8, b = rep(c(1e15, 1e15 + 1), each = 4))
  d$b[1] <- d$b[8]
  expect_error(balanceTest(z ~ x + cluster(g) + strata(b) - 1, data = d),
               "nest")
})

test_that("a formula without an environment gives the same balance test", {
  # A formula built by a program can have a NULL environment. Every
  # variable in these formulas is a column of the data, so the balance
  # test needs nothing from the caller.

  # The two pairs again: treated sums 3, 6, 7 and 10, observed 10.
  d <- label_balance_data(rep(1:2, 2))
  sums <- c(3, 6, 7, 10)
  expected <- (10 - mean(sums))^2 / mean((sums - mean(sums))^2)
  paired <- z ~ x + strata(b) - 1
  environment(paired) <- NULL
  expect_balance_statistic(balanceTest(paired, data = d)$overall, expected)

  # Eight schools of unequal sizes in two districts. The reference is
  # the identical formula with its usual environment.
  school <- rep(1:8, times = 2:9)
  schools <- data.frame(z = rep(0:1, 4)[school], g = school,
                        x = c(1, 2, 4, 6, 5, 9, 3, 7)[school] + seq_along(school) / 100,
                        b = rep(1:2, each = 4)[school])
  formulas <- list(z ~ x, z ~ x + cluster(g), z ~ x + strata(b),
                   z ~ x + cluster(g) + strata(b) - 1)
  for (f in formulas) {
    reference <- balanceTest(f, data = schools)
    environment(f) <- NULL
    expect_equal(balanceTest(f, data = schools)$overall, reference$overall)
  }
})

test_that("a function named cluster or strata in the caller's workspace is not used", {
  # The balance test must depend on the data and the design alone. A
  # user's own cluster() that pairs up the schools, or strata() that
  # pools the districts, would otherwise change the randomized units.
  school <- rep(1:8, times = 2:9)
  schools <- data.frame(z = rep(0:1, 4)[school], g = school,
                        x = c(1, 2, 4, 6, 5, 9, 3, 7)[school] + seq_along(school) / 100,
                        b = rep(1:2, each = 4)[school])
  reference <- balanceTest(z ~ x + cluster(g) + strata(b) - 1, data = schools)
  masked <- local({
    cluster <- function(x) { ceiling(x / 2) * 2 }
    strata <- function(x) { rep(1, length(x)) }
    balanceTest(z ~ x + cluster(g) + strata(b) - 1, data = schools)
  })
  expect_equal(masked$overall, reference$overall)
})
