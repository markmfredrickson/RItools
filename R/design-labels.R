design_factor <- function(x) {
  # RItools uses levels as row names and refactors subsets. Give
  # an explicit NA level its own unique name before either operation.
  # A missing code still denotes a row with unknown membership.
  if (is.factor(x) && anyNA(levels(x))) {
    labels <- levels(x)
    existing <- labels[!is.na(labels)]
    labels[is.na(labels)] <- make.unique(c(existing, "<NA>"))[length(labels)]
    levels(x) <- labels
  }
  # An integer64 vector uses double storage for integer bits. Reading
  # those bits as doubles can turn valid IDs into NaNs.
  if (inherits(x, "integer64") || (!is.double(x) && !is.complex(x))) {
    return(as.factor(x))
  }

  # factor() can print distinct values such as 1e15 and 1e15 + 1
  # identically. Match the stored values first, in numeric order, so
  # grouping never depends on the text used to display the IDs.
  values <- unclass(x)
  ids <- sort(unique(values[!is.na(x)]))
  codes <- match(values, ids)
  names(codes) <- names(x)
  labels <- as.character(x[match(ids, values)])
  if (anyDuplicated(labels)) {
    # Keep ordinary labels. Use enough digits to distinguish the
    # ambiguous ones, then disambiguate any remaining display names.
    repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    if (is.double(x) && !is.object(x)) {
      labels[repeated] <- sprintf("%.17g", ids[repeated])
    }
    labels <- make.unique(labels)
  }
  factor(codes, levels = seq_along(ids), labels = labels)
}

# R's interaction() and survival::strata() can combine distinct tuples
# when an ID contains the separator. Form groups from integer codes.
# Only then assign names to the observed groups, in the order the
# corresponding interface uses for stratum weights.
design_interaction <- function(parts, sep = ".", lex.order = FALSE) {
  if (length(parts) == 1L) {
    return(factor(parts[[1L]]))
  }
  codes <- lapply(parts, as.integer)
  groups <- interaction(codes, drop = TRUE, lex.order = lex.order)
  first <- match(seq_len(nlevels(groups)), as.integer(groups))
  labels <- lapply(parts, function(x) { as.character(x[first]) })
  levels(groups) <- make.unique(do.call(paste, c(unname(labels), list(sep = sep))))
  groups
}

# Evaluate strata() only in the design formula. Preserve the conventions
# of survival::strata() for short names, named arguments and level order.
design_strata <- function(..., na.group = FALSE, shortlabel, sep = ", ") {
  parts <- list(...)
  if (length(parts) == 1L && is.list(unclass(parts[[1L]]))) {
    parts <- unclass(parts[[1L]])
  }
  if (length(unique(lengths(parts))) != 1L || !all(vapply(parts, is.atomic, logical(1)))) {
    stop("Stratum variables must be atomic vectors of the same length.")
  }
  if (missing(shortlabel)) {
    shortlabel <- is.null(names(parts)) && all(vapply(parts, function(x) {
      is.character(x) || is.factor(x)
    }, logical(1)))
  }
  argnames <- names(parts)
  if (is.null(argnames)) {
    argnames <- rep("", length(parts))
  }
  words <- as.character(match.call()[-1L])
  unnamed <- which(argnames == "")
  argnames[unnamed] <- words[unnamed]

  for (j in seq_along(parts)) {
    x <- design_factor(parts[[j]])
    if (na.group && anyNA(x)) {
      # Do not combine a missing code with an existing literal "NA".
      labels <- make.unique(c(levels(x), "NA"))
      levels(x) <- labels
      x[is.na(x)] <- labels[length(labels)]
    }
    if (!shortlabel) {
      labels <- paste(argnames[j], levels(x), sep = "=")
      if (j > 1L) {
        # Keep the usual padding only when it leaves names distinct.
        # For example, "x" and "x " must still denote different groups.
        padded <- format(labels)
        if (!anyDuplicated(padded)) {
          labels <- padded
        }
      }
      levels(x) <- labels
    }
    parts[[j]] <- x
  }
  design_interaction(parts, sep = sep, lex.order = TRUE)
}
