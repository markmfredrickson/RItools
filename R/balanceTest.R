##' Covariate balance, with treatment/covariate association tests
##'
##' Given a grouping variable (treatment assignment, exposure status, etc)
##' and variables on which to compare the groups, compare averages across groups
##' and test hypothesis of no selection into groups on the basis of that variable.
##' The multivariate test is the method of combined differences discussed by
##' Hansen and Bowers (2008, Statist. Sci.), a variant of Hotelling's T-squared
##' test; the univariate tests are presented with multiplicity adjustments, the
##' details of which can be controlled by the user. Clustering, weighting and/or
##' stratification variables can be provided, and are addressed by the tests.
##'
##' The function assembles various univariate descriptive statistics
##' for the groups to be compared: (weighted) means of treatment and
##' control groups; differences of these (adjusted differences); and
##' adjusted differences as multiples of a pooled s.d. of the variable
##' in the treatment and control groups (standard differences). Pooled
##' s.d.s are calculated with weights but without attention to clustering,
##' and ordinarily without attention to stratification.  (If the user does
##' not request unstratified comparisons, overriding the default setting,
##' then pooled s.d.s are calculated with weights corresponding to the first
##' stratification for which comparison is requested.  In this case as
##' in the default setting, the same pooled s.d.s are used for standardization
##' under each stratification considered. This facilitates comparison of
##' standard differences across stratification schemes.)  Means
##' are contrasted separately for each provided stratifying factor and, by
##' default, for the unstratified comparison, in each case with weights
##' reflecting a standardization appropriate to the designated (post-)
##' stratification of the sample.  In the case without stratification
##' or clustering, the only weighting used to calculate treatment and
##' control group means is that provided by the user as
##' \code{unit.weights}; in the absence of such an argument, these
##' means are unweighted.  When there are strata, within-stratum means
##' of treatment or of control observations are calculated using
##' \code{unit.weights}, if provided, and then these are combined
##' across strata according to a \sQuote{effect of treatment on
##' treated}-type weighting scheme. (The function's
##' \code{stratum.weights} argument figures in the function's
##' inferential calculations but not these descriptive calculations.)
##' To figure a stratum's effect of treatment on treated weight, the
##' sum of all \code{unit.weights} associated with treatment or
##' control group observations within the stratum is multiplied by the
##' fraction of clusters in that stratum that are associated with the
##' treatment rather than the control condition.  (Unless this
##' fraction is 0 or 1, in which case the stratum is downweighted to
##' 0.)
##'
##' The function also calculates univariate and multivariate inferential
##' statistics, targeting the hypothesis that assignment was random within strata. These
##' calculations also pool \code{unit.weights}-weighted, within-stratum group means across strata,
##' but the default weighting of strata differs from that of the descriptive calculations.
##' With \code{stratum.weights=harmonic_times_mean_weight} (the default), each stratum
##' is weighted in proportion to the product of the stratum mean of \code{unit.weights}
##' and the harmonic mean \eqn{1/[(1/a + 1/b)/2]=2*a*b/(a+b)} of the number of
##' treated units (a) and control units (b) in the stratum; this weighting is optimal
##' under certain modeling assumptions (discussed in Kalton 1968 and Hansen and
##' Bowers 2008, Sections 3.2 and 5).  The multivariate assessment is based on a Mahalanobis-type
##' distance that combines each of the univariate mean differences while accounting
##' for correlations among them. It's similar to the Hotelling's T-squared statistic,
##' except standardized using a permutation covariance.  See Hansen and Bowers (2008).
##'
##' In contrast to the earlier function \code{xBalance} that it is intended to replace,
##' \code{balanceTest} accepts only binary assignment variables (for now).
##'
##' \code{balanceTest()} calls the \code{stratum.weights} function once
##' for each requested stratification, including the unstratified comparison
##' if requested. Its single argument, \code{data}, is a data frame with
##' the covariates, treatment indicator (\code{Tx.grp}), stratum labels
##' (\code{stratum.code}) and unit weights (\code{unit.weights}).
##' The function returns a named numeric vector with one non-negative weight
##' for each level of \code{data$stratum.code}. \code{balanceTest()} matches
##' weights to strata by name, so the order of the weights does not matter.
##' At least one stratum with both treated and control units must have
##' positive weight.
##'
##' If the stratifying factor has NAs, these cases are dropped.  On the other
##' hand, if NAs in a covariate are found then those observations are dropped for descriptive
##' calculations and "imputed" to the stratum mean of the variable for inferential calculations.
##' When covariate values are dropped due to missingness, proportions of observations not missing on
##' that variable are recorded and returned.  The printed output presents non-missing proportions alongside of
##' the variables themselves, distinguishing the former by placing them at the bottom of the list and enclosing the
##' variable's name in parentheses.  If a variable shares a missingness pattern with other another variable,
##' its missingness information may be labeled with the name of the other variable in the output.
##'
##'
##' @title Standardized Differences for Stratified Comparisons
##' @param fmla A formula containing an indicator of treatment
##'   assignment on the left hand side and covariates at right.
##' @param data A data frame in which \code{fmla} and \code{strata}
##'   are to be evaluated.
##' @param strata A list of right-hand-side-only formulas containing
##'   the factor(s) identifying the strata, with \code{NULL} entries
##'   interpreted as no stratification; or a factor with length equal
##'   to the number of rows in data; or a data frame of such
##'   factors. See below for examples.
##' @param p.adjust.method Method of p-value adjustment for the univariate tests. See the \code{\link{p.adjust}} function for available methods. By default the "holm" method is used.
##' @param unit.weights Per-unit weight, or 0 if unit does not meet condition specified by subset argument. If there are clusters, the cluster weight is the sum of unit weights of elements within the cluster.  Within each stratum, unit weights will be normalized to sum to the number of clusters in the stratum.
##' @param stratum.weights A function that returns a named vector of stratum
##'   weights for the balance tests. See Details and Examples.
##' @param subset Optional: condition or vector specifying a subset of observations to be permitted to have positive unit weights.
##' @param covariate.scales covariate dispersion estimates to use
##' as denominators of\code{std.diffs} (optional).
##' @param include.NA.flags Present item missingness comparisons as well as covariates themselves?
##' @param inferentials.calculator Function; calculates \sQuote{inferential} statistics. (Not currently intended for use by end-users.)
##' @param post.alignment.transform Optional transformation applied to
##'   covariates just after their stratum means are subtracted off.
##'   Should accept a vector of weights as its second argument.
##' @param inference How to calculate marginal and omnibus p-values.
##'   The default \code{"asymptotic"} uses the usual normal and chi-square
##'   approximations. Use \code{"exact"} to enumerate all assignments or
##'   \code{"monte.carlo"} to sample assignments using \pkg{fastRI} (>= 0.2.3).
##'   Both randomization methods require the default \code{stratum.weights}
##'   and \code{inferentials.calculator}. Supply fixed unit weights and
##'   transformations that do not depend on treatment assignment.
##' @param nresample Number of independent draws per comparison for
##'   \code{"monte.carlo"} (default 9999). Use \code{set.seed()} before
##'   calling \code{balanceTest()} for reproducibility.
##' @return An object of class \code{c("balancetest", "xbal", "list")}. Several
##'   methods are inherited from the "xbal" class returned by
##'   \code{\link{xBalance}} function. With randomization inference the
##'   \code{randomization} attribute gives the method and number of
##'   assignments enumerated or sampled for each comparison.
##' @note Evidence pertaining to the hypothesis that a treatment
##'   variable is not associated with differences in covariate values
##'   is assessed by comparing the differences of means, without standardization, to their distributions
##'   under hypothetical shuffles of the treatment variable, a
##'   permutation or randomization distribution.  For the unstratified
##'   comparison, this reference distribution consists of differences
##'   as the treatment
##'   assignments of clusters are freely permuted.  For
##'   stratified comparisons, the reference distributions describe re-randomizations of
##'   this type performed separately in each stratum. Each comparison
##'   uses its own assignment design. In a blocked trial, use
##'   \code{+ strata(block) - 1} to request only that design. With
##'   \code{cluster(id)}, the number of treated clusters is fixed within
##'   each block and the number of treated people may vary.
##'
##'   Randomization inference keeps the observed statistics and covariance
##'   unchanged. Each assignment is shared across covariates and the
##'   omnibus test. Count absolute z statistics and squared Mahalanobis
##'   distances at least as large as observed, including ties. Exact
##'   refers to exhaustive enumeration with floating-point statistics.
##'   For numerical stability, the omnibus comparison uses a singular
##'   value decomposition of the weighted scores at the rank reported by
##'   HB08. If the scores cannot support that rank, inference stops.
##'   When the scores span all possible within-block contrasts, every
##'   assignment has the same omnibus distance and its p-value is one.
##'
##'   Comparisons allow for rounding error. The tolerance is machine
##'   epsilon times the larger of one and the observed magnitude, multiplied
##'   by the larger of 64 and the number of assignment units. For the
##'   omnibus test the multiplier is also at least eight times the
##'   ratio of the largest to the smallest
##'   retained singular value of the weighted scores (column-standardized
##'   at full column rank). Very close values may be counted as tied,
##'   especially with nearly collinear covariates.
##'   Marginal p-values are adjusted after
##'   counting using \code{p.adjust.method}.
##'
##'   Enumeration includes the observed assignment once. Use Monte Carlo
##'   for comparisons exceeding 100,000 assignments or 50 million assignment
##'   labels (number of assignment units times number of assignments).
##'   Monte Carlo adds one to both the number of extreme draws and
##'   \code{nresample}, retaining any chance repeats of the observation.
##'   It uses the default rejection sampling kind in R. Install the optional
##'   dependency with \code{remotes::install_github("bowers-illinois-edu/fastRI@v0.2.3")}.
##' @seealso \code{\link{HB08}}
##' @export
##' @references Hansen, B.B. and Bowers, J. (2008), ``Covariate
##'   Balance in Simple, Stratified and Clustered Comparative
##'   Studies,'' \emph{Statistical Science} \bold{23}.
##'
##'   Kalton, G. (1968), ``Standardization: A technique to control for
##'   extraneous variables,'' \emph{Applied Statistics} \bold{17},
##'   118--136.
##' @author Ben Hansen and Jake Bowers and Mark Fredrickson
##' @keywords design nonparametric
##' @import svd stats abind
##' @examples
##' data(nuclearplants)
##' ## No strata
##' balanceTest(pr ~ date + t1 + t2 + cap + ne + ct + bw + cum.n,
##'          data=nuclearplants)
##'
##' ## Stratified
##' ## Note use of the `. - cost` to use all columns except `cost`
##' balanceTest(pr ~ . - cost + strata(pt),
##'          data=nuclearplants)
##'
##' ## Give stratum B three times the weight of A in the balance tests.
##' ## The -1 omits the unstratified comparison.
##' trial <- data.frame(z = rep(c(1, 0, 0, 0), 2),
##'                     x = c(4, 1, 2, 1, 6, 1, 2, 3),
##'                     block = rep(c("A", "B"), each = 4))
##' balanceTest(z ~ x + strata(block) - 1, data = trial,
##'             stratum.weights = function(data) { c(B = 3, A = 1) })
##'
##' ##Missing data handling.
##' testdata <- nuclearplants
##' testdata$date[testdata$date < 68] <- NA
##' balanceTest(pr ~ . - cost + strata(pt),
##'             data = testdata)
##'
##' ## Variable-by-variable Wilcoxon rank sum tests, with an omnibus test
##' ## of multivariate differences on rank scale.
##' balanceTest(pr ~ date + t1 + t2 + cap + ne + ct + bw + cum.n,
##'          data = nuclearplants,
##' 	       post.alignment.transform = function(x, weights) rank(x))
##'
##' ## (Note that the post alignment transform is expected to be a function
##' ## accepting a second argument, even if the argument is not used.
##' ## The unit weights vector will be provided as this second argument,
##' ## enabling use of e.g. `post.alignment.transform=Hmisc::wtd.rank`
##' ## to furnish a version of the Wilcoxon test even when there are clusters and/or weights.)
##'
##' ## An experiment where clusters of individuals are assigned to treatment within strata
##' ## assessing balance of cluster level treatment on both cluster
##' ## and individual level baseline attributes
##' data(ym_long)
##' ## Look at balance on teriles of cluster size as well as other variables
##' teriles <- quantile(ym_long$n_practice, seq(1/3,1,by=1/3))
##' teriles <- c(0, teriles)
##'
##' balanceTest(trt ~ cut(n_practice, teriles)+assessed+hypo+lipid+
##'             aspirin+strata(assess_strata)+cluster(practice),
##'             data=ym_long)
##'
##' ## Hold the treated practice count fixed in each stratum.
##' ## Enumerate all 50,400 assignments or sample 9,999 with fastRI.
##' blocked <- trt ~ assessed + hypo + lipid + aspirin +
##'     strata(assess_strata) + cluster(practice) - 1
##' balanceTest(blocked, ym_long, inference = "exact")
##' if (requireNamespace("fastRI", quietly = TRUE) &&
##'     utils::packageVersion("fastRI") >= "0.2.3") {
##'   set.seed(419)
##'   balanceTest(blocked, ym_long, inference = "monte.carlo")
##' }

balanceTest <- function(fmla,
                        data,
                        strata = NULL,
                        unit.weights,
                        stratum.weights = harmonic_times_mean_weight,
                        subset,
                        include.NA.flags = TRUE,
                        covariate.scales = setNames(numeric(0), character(0)),
                        post.alignment.transform = NULL,
                        inferentials.calculator = HB08,
                        p.adjust.method = "holm",
                        inference = c("asymptotic", "exact", "monte.carlo"),
                        nresample = 9999L) {
  inference <- match.arg(inference)
  if (inference != "asymptotic")
    check_randomization(inference, nresample, inferentials.calculator, stratum.weights)

### API Assumptions:
### - no ... in the xBal formula
### (if this assumption ceases to be met then we have to add an explicit check that
### the user hasn't tried to specify an offset, given that we're repurposing that
### model.frame option)

  if (!is.null(strata)) {
    stop("The strata argument has been deprecated. Use 'z ~ x1 + x2 + strata(s)' instead. See ?balanceTest, examples.")
  }

  if (is.null(p.adjust.method)) {
    p.adjust.method <- "none"
  }

  stopifnot(is.null(post.alignment.transform) || is.function(post.alignment.transform))

  if (missing(data))
     data <- environment(formula)
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "unit.weights"), names(mf), 0L)
  mf <- mf[c(1L, m)]
  if (cwpos <- match("unit.weights", names(mf), nomatch=0L))
      names(mf)[cwpos] <- "weights"
  ## Here's where we rely on assumption of no ... in the xBal formula
  ## it helps us avoid adding a second offset argument to the model frame call
  if (sspos <- match("subset", names(mf), nomatch=0L))
      names(mf)[sspos] <- "offset"
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf$na.action <- quote(stats::na.pass)
  data <- eval(mf, parent.frame())
  if (!cwpos)
      data$'(weights)' <- 1
  if (cwpos && !is.numeric(data$'(weights)'))
      data$'(weights)' <- as.numeric(data$'(weights)')
  if (sspos)
      {
          ss <- data$'(offset)'
          ss <- as.logical(ss)
          if (any(is.na(ss)))
              {
                  ss[is.na(ss)] <- FALSE
                  warning("subset specification gave NAs; interpreting these as FALSE")
              }
          data$'(weights)' <- ifelse(ss, data$'(weights)', 0)
          data$'(offset)' <- NULL
      }

    if (any(NAwts <- is.na(data$'(weights)')))
    {
        data[NAwts, '(weights)'] <- 0
        warning("NA unit.weights detected; treating as 0s")
        }

  # Using charmatch instead of pmatch to distinguish between no match and ambiguous match. It reports
  # -1 for no match, and 0 for ambiguous (multiple) matches.


  ## we used to allow select report options, not any more.
  report <- c("adj.means","adj.mean.diffs","chisquare.test", "std.diffs","z.scores","p.values")

  design          <- makeDesigns(fmla, data)
  ## Which of the NM cols to look at for a given variable's NM info
  NMpatterns <-   c("_any Xs recorded_", colnames(design@NotMissing))[1L+design@NM.Covariates]
  NMpatterns <- paste0("(",NMpatterns,")")

  aggDesign       <- aggregateDesigns(design)
  ## (Creation of stratum weightings for use in
  ##  descriptives calculations would go here, if
  ## we wanted to allow departures from the ETT default.
  ## Something like `design@Sweights <- DesignWeights(aggDesign, <...>)`.)
  descriptives    <- designToDescriptives(design, covariate.scales)
  ## The notmissing indicators can't themselves be missing, so no role for
  ## another notmissing indicator to record where its missingness pattern.
  ## Instead we just record a blank for them:
  NMpatterns <- c(NMpatterns, rep("", dim(descriptives)[1]-length(NMpatterns)))

  # these weights govern inferential but not descriptive calculations

  aggDesign <- as(aggDesign, "StratumWeightedDesignOptions")
  aggDesign@Sweights <-
      DesignWeights(aggDesign, stratum.weights)

  strataAligned <- sapply(colnames(aggDesign@StrataFrame),
                          alignDesignsByStrata,
                          design=aggDesign,
                          post.align.transform=post.alignment.transform,
                          simplify = FALSE, USE.NAMES = TRUE)

  origvars <- strataAligned[[1]]@OriginalVariables #to include NotMissing columns

  tmp <- if (inference == "asymptotic") {
    lapply(strataAligned, inferentials.calculator)
  } else {
    lapply(strataAligned, hb08_statistics, inference = inference, nresample = nresample)
  }
  names(tmp) <- colnames(aggDesign@StrataFrame)

  ans <- list()

  # append the z and p to the "descriptives" array (making it somewhat misnamed)
  tmp.z <- as.data.frame(lapply(tmp, function(tt) { tt$z }))
  tmp.p <- as.data.frame(lapply(tmp, function(tt) { tt$p }))
  nstats.previous <- dim(descriptives)[2]
  descriptives <- abind(descriptives, along = 2, tmp.z, tmp.p, use.first.dimnames = TRUE)
  names(dimnames(descriptives)) <- c("vars", "stat", "strata")

  dimnames(descriptives)[[2]][nstats.previous + 1:2] <- c("z", "p")

  inferentials <- do.call(rbind, lapply(tmp, function(s) {
    p <- if (inference == "asymptotic") {
      pchisq(s$Msq, df = s$DF, lower.tail = FALSE)
    } else s$omnibus.p
    data.frame(s$Msq, s$DF, p)
  }))
  colnames(inferentials) <- c("chisquare", "df", "p.value")

  tcovs <- lapply(tmp, function(r) {
    tcov <- r$tcov
    dimnames(tcov) <-
      rep(list(dimnames(descriptives)[["vars"]]),2)
    tcov
  })

  # Deal with summaries of not-missing indicators that only ever take the value T
  nmvars <- identify_NM_vars(dimnames(descriptives)[["vars"]])
  # next line assumes every "stat" not in the given list is a mean
  # over a group assigned to some treatment condition.
  group_mean_labs <- setdiff(dimnames(descriptives)[["stat"]],
                             c("std.diff", "adj.diff", "pooled.sd", "z", "p"))
  if (length(nmvars) & length(group_mean_labs)) #cf #111
  {
	  groupmeans <- descriptives[nmvars, group_mean_labs,,drop=FALSE]
	  bad <- apply(abs(groupmeans - 1) < sqrt(.Machine$double.eps), 1, all)
	  toremove <- match(nmvars[bad], dimnames(descriptives)[["vars"]])
	  if(length(toremove)>0){ ## if toremove=integer(0) then it drops all vars from descriptives
		  descriptives <- descriptives[-toremove,,,drop=FALSE]
	    tcovs <- lapply(tcovs,
        function(mat){mat[-toremove, -toremove, drop=FALSE]}
        )
      origvars <- origvars[-toremove]

      ## also trim covars to NM patterns lookup table:
      NMpatterns <- NMpatterns[-toremove]
      ## If the NM pattern var that a covar got mapped to
      ## was removed, we take the covar to have no missings
      ## anywhere, and report "" as the name of its nonmissing
      ## indicator variable:
      strings_to_remove <- dimnames(descriptives)[["vars"]][toremove]
      NMpatterns[ NMpatterns%in% strings_to_remove] <- ""
	  }
  }

  for (s in 1L:dim(descriptives)[3]) {
  descriptives[, "p", s] <- 
    p.adjust(descriptives[, "p", s], method = p.adjust.method)
  }
  attr(descriptives, "NMpatterns") <- NMpatterns
  attr(descriptives, "originals") <- origvars
  attr(descriptives, "term.labels") <- design@TermLabels
# Now `attr(d, "term.labels")[attr(d, "originals")]`
# associates variables to terms of fmla
  attr(descriptives, "include.NA.flags") <- 
    include.NA.flags # hint to print and plot methods

# the meat of our xbal object
  ans$overall <- inferentials
  attr(ans$overall, "tcov") <- tcovs
  ans$results <- descriptives
  if (inference != "asymptotic") {
    attr(ans, "randomization") <- list(method = inference,
        assignments = vapply(tmp, function(s) s$assignments, numeric(1)))
  }

  attr(ans, "fmla") <- formula(fmla)
  attr(ans, "report") <- report # hinting to our summary method later
  class(ans) <- c("balancetest", "xbal", "list")
  ans
}
