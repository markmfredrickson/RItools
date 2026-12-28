## HB08() as it stood on the main branch at 794ebcc, kept so that a user
## can reproduce an omnibus test computed with RItools 0.3-5 or earlier.
## The body is that function's, unchanged except for braces. It differs
## from the current HB08() in two ways. It decides the rank of the null
## covariance by the 0.3-5 rule, which is the reason it exists. And it
## computes that covariance through an n by p^2 matrix, as 0.3-5 did, so
## it needs far more memory than HB08() when there are many covariates.

##' Hansen & Bowers (2008) inferentials with the rank rule of RItools 0.3-5
##'
##' \code{\link{HB08}} takes the rank of the null covariance of the adjusted
##' differences as the degrees of freedom of the omnibus test. Since RItools
##' 0.4 it rescales that covariance to a correlation matrix and counts a
##' singular value as zero when it is below about 1.5e-8 times the largest.
##' RItools 0.3-5 and earlier applied a threshold of about 2.2e-16 times the
##' largest to the covariance itself. This function keeps that earlier rule.
##' Pass it to \code{\link{balanceTest}} as \code{inferentials.calculator} to
##' reproduce an omnibus test computed with RItools 0.3-5 or earlier.
##'
##' The two rules give the same chi-square statistic, degrees of freedom and
##' p-value when the covariance has full rank. They can differ in three
##' situations. Two covariates are nearly collinear. The variance of one
##' covariate is about 1e16 times that of another or more, as when one is
##' recorded in very small units. Or the covariance is exactly singular, as
##' with the indicator columns of a factor, and the earlier rule then
##' returned different degrees of freedom on different computers. The
##' adjusted differences and their z statistics are the same under both
##' rules.
##'
##' The function is \code{HB08()} as it stood after release 0.3-5, with one
##' difference from that release: when every covariate is constant it
##' returns \code{NA} for the chi-square statistic, where 0.3-5 stopped with
##' an error. \code{balanceTest()} does not call an
##' \code{inferentials.calculator} for a stratification that has supplied
##' \code{covariances}.
##'
##' @param alignedcovs A CovsAlignedToADesign object
##' @return list, as in \code{\link{HB08}}
##' @seealso \code{\link{HB08}}, \code{\link{balanceTest}}
##' @export
##' @examples
##' data(nuclearplants)
##' balanceTest(pr ~ date + t1 + t2 + cap + strata(pt), data = nuclearplants,
##'             inferentials.calculator = HB08_v0.3_5)
HB08_v0.3_5 <- function(alignedcovs) {
    zz <- as.numeric(alignedcovs@Z)
    S <- alignedcovs@StrataMatrix
    s_ <- ncol(S)

    Covs <- alignedcovs@Covariates
    n_  <- nrow(Covs)
    p_  <- ncol(Covs)

    ## by-stratum treatment and control counts
    n <- t(S) %*% S
    n.inv <- 1 / n
    n1 <- t(S) %*% zz
###    n0 <- t(S) %*% (1 - zz)
    n1_over_n <- S %*% n.inv %*% n1

    x_tilde <- Covs *#the sum statistic we're about to compute averages within-
        alignedcovs@StrataWeightRatio # stratum differences using stratum
    ## weights proportional to harmonic means of n_t's and n_c's.  If a different
    ## stratum weighting was indicated, it's shoehorned in here.  Whether
    ## or not that's so, weight normalization is also being factored in.
    ## In the default harmonic weighting, this weight ratio equals
    ## the reciprocal of the sum across strata of those harmonic weights.
    ## With another weighting, the weight ratios are all divided through
    ## by the sum of those other weights. 

    ssn <- sparseToVec(t(matrix(zz, ncol = 1) - n1_over_n) %*% x_tilde, column = FALSE)
    names(ssn) <- colnames(Covs)

    stratsizes <-  data.frame(n=diag(n), n1=sparseToVec(n1))
    stratsizes$n0  <- stratsizes[['n']] - stratsizes[['n1']]

    ## this next block first creates the n_ * p_^2 matrix
    ## of 2nd-order monomials in columns of x-tilde, then
    ## immediately sums each of these within each of s_ strata,
    ## resulting in a n_ * p_^2 matrix.
    xt_df  <- as.data.frame(x_tilde) # to get rep() to treat as a list
    xt_covar_stratwise  <- t(S) %*%
        ( as.matrix( as.data.frame(rep(xt_df, each=p_)) ) *
          as.matrix( as.data.frame(rep(xt_df, times=p_)) )
            )
    xt_covar_stratwise  <- as.matrix(xt_covar_stratwise) # s_ * (p_^2)
    xt_covar_stratwise  <- array(xt_covar_stratwise,
                                 dim=c(s_, p_, p_) # s_ * p_ * p_
                                 )
    xt_covar_stratwise  <-
        ifelse(stratsizes$n==1, 0, (stratsizes$n -1)^(-1) ) *
        xt_covar_stratwise # still s_ * p_ * p_
    ## now we have sample covariances, by stratum.

    ## Combine with factors equal to half the harmonic means of n1 and n0. 
    xt_c_s_scaled  <- xt_covar_stratwise *
        with(stratsizes, (1/n0 + 1/n1)^(-1) )
    tcov  <- apply(xt_c_s_scaled, 2:3, sum)

    ssvar <- diag(tcov)

    zero_variance  <- (ssvar <= .Machine$double.eps)
    zstat <- ifelse(zero_variance, NA_real_, ssn/sqrt(ssvar))
    p <- 2 * pnorm(abs(zstat), lower.tail = FALSE)


    ## The 0.3-5 rank rule. XtX_pseudoinv_sqrt() compares square roots of
    ## the singular values of tcov with its default tolerance, about
    ## 1.5e-8. A singular value of tcov therefore counts as zero only
    ## below about 2e-16 times the largest. HB08() rescales tcov to a
    ## correlation matrix first and uses about 1.5e-8 times the largest.
    cov_minus_.5 <-
        XtX_pseudoinv_sqrt(mat=tcov[!zero_variance, !zero_variance, drop=FALSE],
                           mat.is.XtX = TRUE)

    check_for_degenerate(cov_minus_.5, n_, s_)

    if (!all(zero_variance)) {
        mvz <- drop(crossprod(ssn[!zero_variance], cov_minus_.5))
        csq <- drop(crossprod(mvz))
    } else {
        csq <- NA_real_
    }
    DF <- ncol(cov_minus_.5)

    list(z = zstat, p = p, Msq = csq , DF = DF,
         adj.diff.of.totals=ssn, tcov = tcov)
}
