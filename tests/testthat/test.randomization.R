# Ten villages with 10, 20, ..., 100 residents. In each block the
# village means agree, but the village totals vary with village size.
villages <- function() {
    village <- rep(1:10, 10 * (1:10))
    data.frame(village, block = 1 + (village > 5),
               z = as.integer(village %in% 4:7), x = 1 + (village > 5))
}

test_that("exact cluster tests retain village size in the omnibus", {
    d <- villages()
    f <- z ~ x + cluster(village) + strata(block) - 1
    set.seed(421)
    usual <- balanceTest(f, d)
    # Some versions of SparseM use the RNG during ordinary fitting.
    # Enumeration itself should require no additional random numbers.
    before <- .Random.seed
    set.seed(421)
    exact <- balanceTest(f, d, inference = "exact")
    expect_identical(.Random.seed, before)
    expect_identical(exact$overall$chisquare, usual$overall$chisquare)
    expect_identical(exact$overall$df, usual$overall$df)
    expect_identical(exact$results[, "z", ], usual$results[, "z", ])

    # a,b are centered sums of treated sizes in tens in each block.
    # Each ranges from -3 to 3 with frequencies 1,1,2,2,2,1,1.
    # Observed (3,-3). |a+2b| >= 3 occurs 56 times. The omnibus
    # (a^2+b^2)/3 reaches 6 at all four corners, including ties.
    expect_equal(exact$overall$chisquare, 6)
    expect_equal(exact$overall$p.value, 4/100)
    expect_equal(unname(exact$results["x", "p", ]), 56/100)
    expect_equal(unname(attr(exact, "randomization")$assignments), 100)
    expect_match(paste(capture.output(print(exact)), collapse = " "), "Exact")

    # The same continuous covariate translated by a constant changes
    # the scalar numerator to (b-a)/2. The joint test retains size.
    d$x <- d$x - 1.5
    shifted <- balanceTest(f, d, inference = "exact")
    expect_equal(unname(shifted$results["x", "p", ]), 2/100)
    expect_equal(shifted$overall$p.value, 4/100)
})

test_that("the complete and stratified comparisons use their own designs", {
    d <- villages()
    d$z <- as.integer(d$village <= 5)
    fit <- balanceTest(z ~ x + cluster(village), d, inference = "exact")
    expect_equal(unname(fit$results["x", "p", ]), 2/252)

    d <- villages()
    both <- balanceTest(z ~ x + cluster(village) + strata(block), d,
                        inference = "exact")
    expect_equal(attr(both, "randomization")$assignments,
                 c(block = 100, "--" = 210))
    expect_equal(both$overall["block", "p.value"], 4/100)
    expect_equal(both$overall["--", "p.value"],
                 balanceTest(z ~ x + cluster(village), d,
                             inference = "exact")$overall$p.value)
})

test_that("Monte Carlo uses shared cluster assignments and counts the observation once more", {
    skip_if_not_installed("fastRI", minimum_version = "0.2.1")
    d <- villages()
    B <- 2051L
    set.seed(507)
    # Replay any RNG use by the same sparse operations in ordinary fitting.
    invisible(balanceTest(z ~ x + cluster(village) + strata(block) - 1, d))
    draw <- fastRI::blocked_randomization_batches(
        as.integer(1:10 %in% 4:7), rep(1:2, each = 5), B, sampler = "cpp_grouped")
    Z <- draw()
    a <- drop(1:5 %*% Z[1:5, ]) - 6
    b <- drop(6:10 %*% Z[6:10, ]) - 16
    set.seed(507)
    fit <- balanceTest(z ~ x + cluster(village) + strata(block) - 1, d,
                       inference = "monte.carlo", nresample = B)
    expect_equal(fit$overall$p.value, (1 + sum(a^2 + b^2 >= 18))/(B + 1))
    expect_equal(unname(fit$results["x", "p", ]),
                 (1 + sum(abs(a + 2*b) >= 3))/(B + 1))
    expect_match(paste(capture.output(print(fit)), collapse = " "), "Monte Carlo")
})

test_that("weighted, incomplete records and unequal fractions match direct refits", {
    # Use the existing HB08 statistics for every legal assignment as
    # a separate reference. One of three and three of five are treated.
    d <- data.frame(b = rep(1:2, c(3,5)), z = c(1,0,0,1,1,1,0,0),
                    x = c(2,7,4,1,0,8,NA,1), y = c(4,1,5,6,2,7,8,3),
                    w = c(1,1.5,2,1,2,3,1,2))
    f <- z ~ x + y + strata(b) - 1
    refit <- function(z) {
        d$z <- z
        s <- balanceTest(f, d, unit.weights = w)
        c(s$overall$chisquare, abs(s$results[, "z", ]))
    }
    Z <- t(as.matrix(expand.grid(rep(list(0:1), 8))))
    Z <- Z[, colSums(Z[1:3, ]) == 1 & colSums(Z[4:8, ]) == 3]
    values <- apply(Z, 2, refit)
    p <- rowMeans(values >= refit(d$z) - 1e-10)
    fit <- balanceTest(f, d, unit.weights = w, inference = "exact")
    expect_equal(fit$overall$p.value, unname(p[1]))
    expect_equal(unname(fit$results[, "p", ]), unname(p.adjust(p[-1], "holm")))
    raw <- balanceTest(f, d, unit.weights = w, inference = "exact",
                       p.adjust.method = "none")
    expect_equal(unname(raw$results[, "p", ]), unname(p[-1]))
})

test_that("asymptotic results remain the default and undefined statistics stay NA", {
    d <- data.frame(x = 1:6, z = c(1,1,0,0,0,0), constant = 1)
    f <- z ~ x + constant
    expect_identical(balanceTest(f, d), balanceTest(f, d, inference = "asymptotic"))
    exact <- balanceTest(f, d, inference = "exact")
    expect_true(is.na(exact$results["constant","p", ]))
    expect_equal(exact$overall$p.value, 2/15)
    undefined <- suppressMessages(balanceTest(z ~ constant, d, inference = "exact"))
    expect_true(is.na(undefined$overall$p.value))
    expect_true(is.na(undefined$results["constant","p", ]))
})

test_that("unsupported randomization requests fail explicitly", {
    d <- data.frame(z = rep(0:1, 10), x = 1:20)
    expect_error(balanceTest(z ~ x, d, inference = "exact"), "monte.carlo")
    expect_error(balanceTest(z ~ x, d, inference = "monte.carlo", nresample = 0),
                 "nresample")
    expect_error(balanceTest(z ~ x, d, inference = "exact",
                             stratum.weights = function(data) 1), "stratum.weights")
    expect_error(balanceTest(z ~ x, d, inference = "exact",
                             inferentials.calculator = identity), "HB08")
})

test_that("enumeration crosses batch boundaries and retains fixed blocks", {
    # Eleven pairs with all differences in the same direction. Only the
    # observation and its complement within the pairs attain the maximum.
    d <- data.frame(pair = rep(1:11, each = 2), z = rep(0:1, 11), x = 1:22)
    f <- z ~ x + strata(pair) - 1
    fit <- balanceTest(f, d, inference = "exact")
    expect_equal(fit$overall$p.value, 2/2048)
    expect_equal(unname(fit$results["x","p", ]), 2/2048)
    fixed <- rbind(d, data.frame(pair = 12, z = 1, x = c(33, 44)))
    expect_warning(extended <- balanceTest(f, fixed, inference = "exact"),
                   "did not include both")
    expect_equal(extended$overall$p.value, 2/2048)
})

test_that("whole-cluster results agree with mass-weighted village rows", {
    people <- villages()
    d <- people[!duplicated(people$village), ]
    d$mass <- 10 * d$village
    fit <- balanceTest(z ~ x + strata(block), d, unit.weights = mass, inference = "exact")
    expect_equal(fit$overall["block", "p.value"], 4/100)
    expect_equal(unname(fit$results["x", "p", "block"]), 56/100)
    expect_equal(attr(subset(fit, strata = "block"), "randomization")$assignments,
                 c(block = 100))
})
