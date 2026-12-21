weight_example <- function() {
    data.frame(z = rep(c(1, 0, 0, 0), 2), x = c(4, 1, 2, 1, 6, 1, 2, 3),
               b = rep(c("A", "B"), each = 4), stringsAsFactors = FALSE)
}

test_that("custom weights enter both the HB08 contrast and its variance", {
    d <- weight_example()
    f <- z ~ x + strata(b) - 1
    inspect <- function(a) {
        # Each block has one treated of four, so h = 3/4.
        expect_equal(unname(a@StrataWeightRatio), rep(c(1/3, 1), each = 4))
        stat <- RItools:::HB08(a)
        expect_equal(unname(stat$adj.diff.of.totals["x"]), 11/3)
        stat
    }
    fit <- balanceTest(f, d, stratum.weights = function(data) c(A = 1, B = 3),
                       inferentials.calculator = inspect)
    # Centered treated scores are 2 and 3, block sums of squares 6 and 14.
    # Var = (6/9 + 14)/4 = 11/3, so Q = (11/3)^2 / (11/3).
    expect_equal(attr(fit$overall, "tcov")$b["x", "x"], 11/3)
    expect_equal(unname(fit$results["x", "z", ]), sqrt(11/3))
    expect_equal(fit$overall$chisquare, 11/3)
    p <- pchisq(11/3, 1, lower.tail = FALSE)
    expect_equal(fit$overall$p.value, p)
    expect_equal(unname(fit$results["x", "p", ]), p)
    default <- balanceTest(f, d)
    expect_equal(default$overall$chisquare, 5)
    desc <- c("Control", "Treatment", "adj.diff", "std.diff", "pooled.sd")
    expect_equal(fit$results[, desc, ], default$results[, desc, ])
})

test_that("weight names determine the full covariance independently of order", {
    d <- weight_example()
    d$y <- c(1, 2, 4, 5, 3, 0, 1, 4)
    # Enumerate all 16 pairs of treated units to compute the covariance
    # of weighted differences in means, including the off-diagonal entry.
    diffs <- function(rows) {
        X <- as.matrix(d[rows, c("x", "y")])
        4/3 * sweep(X, 2, colMeans(X))
    }
    pair <- expand.grid(a = 1:4, b = 1:4)
    D <- (diffs(1:4)[pair$a, ] + 3 * diffs(5:8)[pair$b, ])/4
    V <- crossprod(D)/16
    Q <- drop(crossprod(D[1, ], solve(V, D[1, ])))
    check <- function(dat, w) {
        fit <- balanceTest(z ~ x + y + strata(b) - 1, dat,
                           stratum.weights = function(data) w)
        expect_equal(attr(fit$overall, "tcov")$b, V)
        expect_equal(fit$overall$chisquare, Q)
    }
    check(d, c(B = 3, A = 1))
    d$b <- factor(d$b, levels = c("B", "A"))
    check(d[c(5, 1, 6, 2, 7, 3, 8, 4), ], c(A = 1, B = 3))
})

test_that("zero weights and strata without assignment variation contribute nothing", {
    d <- weight_example()
    f <- z ~ x + strata(b) - 1
    one <- balanceTest(f, d, stratum.weights = function(data) c(A = 0, B = 1))
    expect_equal(one$overall$chisquare, 9/(14/4))
    fixed <- rbind(d, data.frame(z = 1, x = 100, b = "C"))
    expect_warning(fit <- balanceTest(f, fixed,
        stratum.weights = function(data) c(A = 1, B = 3, C = 0)), "did not include both")
    expect_equal(fit$overall$chisquare, 11/3)
    expect_equal(attr(fit$overall, "tcov")$b["x", "x"], 11/3)
})

test_that("a single stratum still accepts a scalar weight", {
    d <- weight_example()
    fit <- balanceTest(z ~ x, d, stratum.weights = function(data) 1)
    expect_equal(fit$overall, balanceTest(z ~ x, d)$overall)
})

test_that("ambiguous custom weights fail before alignment", {
    d <- weight_example()
    check <- function(w) balanceTest(z ~ x + strata(b) - 1, d,
                                     stratum.weights = function(data) w)
    expect_error(check(c(A = 1, A = 3)), "stratum")
    expect_error(check(c(A = 1, C = 3)), "stratum")
    expect_error(check(c(A = 0, B = 0)), "positive")
})

test_that("custom weights use each block's treatment fraction and cluster mass", {
    d <- weight_example()
    d$g <- seq_len(nrow(d))
    d$z[6] <- 1
    # Four singletons in A and four pairs in B, with one and two treated
    # clusters respectively. The harmonic factors are 3/4 and 1.
    d <- d[rep(d$g, rep(1:2, each = 4)), ]
    fit <- balanceTest(z ~ x + cluster(g) + strata(b) - 1, d,
                       stratum.weights = function(data) c(B = 3, A = 1))
    # Multipliers 1/3 and 3/8 act on centered cluster totals. Their
    # treated sums are 2 and 2, with variances 6/4 and 4*14/3.
    contrast <- 2/3 + 2*3/8
    variance <- (1/3)^2 * 6/4 + (3/8)^2 * 4*14/3
    expect_equal(attr(fit$overall, "tcov")$b["x", "x"], variance)
    expect_equal(unname(fit$results["x", "z", ]), contrast/sqrt(variance))
    expect_equal(fit$overall$chisquare, contrast^2/variance)
})
