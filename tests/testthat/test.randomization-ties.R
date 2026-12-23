# For x = 1,...,n the centered linear and quadratic scores a and b are
# orthogonal. Multiply Q by a common positive factor to compare integers
# exactly, independently of the covariance decomposition in RItools.
quadratic_key <- function(x, treated) {
    a <- 2*x - (length(x) + 1)
    b <- length(x)*a^2 - sum(a^2)
    drop(crossprod(a, treated))^2 * sum(b^2) +
        drop(crossprod(b, treated))^2 * sum(a^2)
}

test_that("omnibus tails include all assignments tied by reflection", {
    check <- function(x, y, m) {
        sets <- combn(length(x), m)
        Z <- apply(sets, 2, function(i) seq_along(x) %in% i)
        key <- quadratic_key(x, Z)
        expected <- vapply(key, function(k) mean(key >= k), numeric(1))
        actual <- apply(Z, 2, function(z) {
            fit <- balanceTest(z ~ x + y, data.frame(z, x, y), inference = "exact")
            fit$overall$p.value
        })
        expect_equal(actual, expected)
    }
    x <- 1:8
    check(x, x^2 + 10*x, 2)
    check(x, x^2, 2)
    # Reordering rows and changing basis leave the same centered span.
    x <- c(8, 2, 6, 4, 5, 3, 7, 1)
    check(x, x + 1e-5*x^2, 2)
    check(1:26, (1:26)^2, 1)
})

test_that("close but distinct omnibus values remain ordered", {
    x <- 1:8
    y <- (2*x - 9)^2 - 21
    # Perturb the second score. The two maxima are now approximately
    # 5.777777777781615 and 5.777777777778439, respectively.
    y[2] <- y[2] + 1e-10
    tail <- function(z) {
        balanceTest(z ~ x + y, data.frame(z, x, y), inference = "exact")$overall$p.value
    }
    expect_equal(tail(x <= 2), 1/28)
    expect_equal(tail(x >= 7), 2/28)
})

test_that("a saturated contrast space has a constant omnibus statistic", {
    x <- 1:6
    d <- data.frame(z = x <= 3, x, y = 10*x + x^2, diag(6)[, 1:3])
    # The projection spans all five contrasts. Every assignment has Q=5.
    expect_warning(fit <- balanceTest(z ~ ., d, inference = "exact"),
                   "degenerate statistic")
    expect_equal(fit$overall$df, 5)
    expect_equal(fit$overall$p.value, 1)
})

test_that("Monte Carlo includes reflected ties across batches", {
    skip_if_not_installed("fastRI", minimum_version = "0.2.2")
    x <- 1:8
    d <- data.frame(z = x <= 2, x, y = x^2 + 10*x)
    B <- 2051L
    set.seed(400)
    invisible(balanceTest(z ~ x + y, d))
    draw <- fastRI::blocked_randomization_batches(
        as.integer(d$z), rep(1L, 8), B, batch_size = 1024, sampler = "cpp_grouped")
    Z <- cbind(draw(), draw(), draw())
    after <- .Random.seed
    hits <- sum(quadratic_key(x, Z) >= quadratic_key(x, d$z))
    set.seed(400)
    fit <- balanceTest(z ~ x + y, d, inference = "monte.carlo", nresample = B)
    expect_identical(.Random.seed, after)
    expect_equal(fit$overall$p.value, (hits + 1)/(B + 1))
})

test_that("long blocks preserve both reflected tails with a small minority arm", {
    # For one treated unit (or one control) the quadratic key increases
    # toward either endpoint in the upper tail. Count both ends.
    for (n in c(144L, 1100L)) {
        first <- if (n == 144L) 4L else 1L
        x <- c(first, setdiff(seq_len(n), first))
        expected <- 2 * first / n
        for (j in c(first, n + 1L - first)) {
            z <- if (n == 144L) x == j else x != j
            d <- data.frame(z, x, y = x^2)
            fit <- balanceTest(z ~ x + y, d, inference = "exact")
            expect_equal(fit$overall$p.value, expected)
        }
    }
})

test_that("identical rows and balanced binary scores keep their ties", {
    i <- 1:900
    x <- pmin(pmax(i, 27), 874)
    d <- data.frame(z = i == 1, x, y = x^2)
    # Both endpoints have 27 copies and share the maximum distance.
    expect_equal(balanceTest(z ~ x + y, d, inference = "exact")$overall$p.value,
                 54/900)

    d <- data.frame(z = 1:2000 == 1, x = rep(0:1, each = 1000))
    fit <- balanceTest(z ~ x, d, inference = "exact")
    expect_equal(unname(fit$results["x", "p", ]), 1)
    expect_equal(fit$overall$p.value, 1)
})

test_that("the omnibus comparison accounts for accumulated rounding error", {
    # There are 33 identical copies of each of the two reflected maxima.
    i <- 1:1100
    x <- pmin(pmax(i, 33), 1068)
    for (j in c(1, 1100)) {
        d <- data.frame(z = i == j, x, y = x^2)
        fit <- balanceTest(z ~ x + y, d, inference = "exact")
        expect_equal(fit$overall$p.value, 66/1100)
    }
})
