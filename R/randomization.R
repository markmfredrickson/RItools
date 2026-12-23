# The analysis supplies one aligned row per assignment unit (possibly a
# whole cluster). Treatment counts, scores and covariance stay fixed.
check_randomization <- function(inference, nresample, calculator, weights) {
    if (!identical(calculator, HB08))
        stop("Randomization inference requires the HB08 calculator.")
    if (!identical(weights, harmonic_times_mean_weight))
        stop("Randomization inference requires the default stratum.weights.")
    if (inference == "monte.carlo") {
        if (!is.numeric(nresample) || length(nresample) != 1L ||
            !is.finite(nresample) || nresample < 1 ||
            nresample > .Machine$integer.max || nresample != floor(nresample))
            stop("nresample must be a positive integer up to .Machine$integer.max.")
        if (!requireNamespace("fastRI", quietly = TRUE) ||
            utils::packageVersion("fastRI") < "0.2.2")
            stop("Monte Carlo inference requires fastRI >= 0.2.2. ",
                 "See ?balanceTest for installation instructions.")
    }
}

# Walk the Cartesian product of within-block subsets in batches. The
# design may have more assignments than can be represented by an integer,
# so check the size before constructing even the first subset matrix.
exact_balance_draws <- function(z, block, batch_size) {
    rows <- split(seq_along(z), block)
    treated <- vapply(rows, function(i) sum(z[i]), numeric(1))
    choices <- round(choose(lengths(rows), treated))
    total <- prod(choices)
    if (total > 1e5 || total * length(z) > 5e7)
        stop("Too many assignments or labels for exact inference. ",
             "Use inference = 'monte.carlo'. For only a blocked comparison, ",
             "remove the unstratified comparison with -1 in the formula.")

    varying <- which(choices > 1)
    sets <- lapply(varying, function(h) {
        # Store the smaller arm and use its complement for treated majorities.
        k <- min(treated[h], length(rows[[h]]) - treated[h])
        utils::combn(rows[[h]], k)
    })
    done <- 0
    function() {
        if (done == total) return(NULL)
        size <- min(batch_size, total - done)
        index <- done + seq_len(size) - 1
        Z <- matrix(z, nrow = length(z), ncol = size)
        for (i in seq_along(varying)) {
            h <- varying[i]
            majority <- 2 * treated[h] > length(rows[[h]])
            Z[rows[[h]], ] <- as.numeric(majority)
            # Each assignment number selects one subset per block.
            selected <- sets[[i]][, 1 + index %% choices[h], drop = FALSE]
            offsets <- rep((seq_len(size) - 1) * length(z), each = nrow(selected))
            Z[as.vector(selected) + offsets] <- as.numeric(!majority)
            index <- index %/% choices[h]
        }
        done <<- done + size
        Z
    }
}

# For a block of size n with m treated, let w^2 = m(n-m)/(n(n-1)).
# HB08's covariance is crossprod(w * scores). If w * scores = U D V',
# then Q = ||(Z - p)' scores V / D||^2 on the retained directions.
# Decompose the scores directly to avoid squaring the condition number.
balance_projection <- function(scores, sd, sizes, block, rank) {
    varying <- sizes$n1 > 0 & sizes$n0 > 0
    dimension <- sum(sizes$n[varying] - 1)
    w <- numeric(nrow(sizes))
    w[varying] <- with(sizes[varying, ], sqrt(n1 * n0 / (n * (n - 1))))
    # Column scaling preserves the full span. For truncated fits retain
    # the leading directions in the original units used by HB08.
    if (rank == ncol(scores)) scores <- sweep(scores, 2, sd, "/")
    fit <- svd(scores * w[block], nu = 0)
    if (rank > dimension || fit$d[rank] <= sqrt(.Machine$double.eps) * fit$d[1])
        stop("Unstable HB08 rank. Check for redundant or poorly scaled covariates.")
    # At full contrast rank every assignment projects onto itself.
    if (rank == dimension)
        return(list(basis = NULL, condition = 1))
    # Apply the same transformation to every row. Directly extracting U
    # can introduce different rounding errors for identical score rows.
    keep <- seq_len(rank)
    basis <- sweep(scores %*% fit$v[, keep, drop = FALSE], 2, fit$d[keep], "/")
    list(basis = basis, condition = fit$d[1] / fit$d[rank])
}

balance_tails <- function(z, strata, sizes, scores, sd, rank, inference, nresample) {
    # SparseMMFromFactor retains one nonzero per aligned row. Its column
    # indices identify the blocks without materializing a dense matrix.
    block <- strata@ja
    batch_size <- min(1024, max(1, floor(1e6 / max(length(z), ncol(scores)))))
    sampled <- inference == "monte.carlo"
    if (sampled) {
        draw <- fastRI::blocked_randomization_batches(
            z, block, nresample, batch_size = batch_size, sampler = "cpp_grouped")
    } else {
        draw <- exact_balance_draws(z, block, batch_size)
    }

    # Enumeration visits the observation once. Independent draws can
    # repeat it by chance and need one additional observed assignment.
    n <- 0
    hits <- numeric(ncol(scores) + 1L)
    if (ncol(scores)) {
        # Remove residual block means once. Then (Z - p)' X = Z' X
        # = -(1 - Z)' X within each block. Sum only the smaller arm to
        # avoid accumulating cancellation error in large unbalanced blocks.
        means <- rowsum(scores, block) / sizes$n[sizes$n > 0]
        scores <- scores - means[match(block, which(sizes$n > 0)), , drop = FALSE]
        majority <- (sizes$n1 > sizes$n0)[block]
        projection <- balance_projection(scores, sd, sizes, block, rank)
        # Use the same representation for the observation and every draw.
        statistics <- function(Z) {
            signed <- Z - majority
            marginal <- abs(sweep(crossprod(signed, scores), 2, sd, "/"))
            omnibus <- if (is.null(projection$basis)) rank else
                rowSums(crossprod(signed, projection$basis)^2)
            cbind(marginal, omnibus)
        }
        observed <- drop(statistics(matrix(z, ncol = 1)))
        # A numerical tie rule, not an error bound. Accumulation in sums
        # and the decomposition can grow with the number of units. The
        # projection is also sensitive to the retained condition number.
        base <- max(64, length(z))
        allowance <- c(rep(base, ncol(scores)), max(base, 8 * projection$condition))
        cutoff <- observed - allowance * .Machine$double.eps * pmax(1, observed)
    }
    repeat {
        Z <- draw()
        if (is.null(Z)) break
        n <- n + ncol(Z)
        if (!ncol(scores)) next
        hits <- hits + colSums(sweep(statistics(Z), 2, cutoff, ">="))
    }
    list(p = (hits + sampled) / (n + sampled), assignments = n)
}
