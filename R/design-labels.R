riposte_design_factor <- function(x) {
  # Direct calls to the score, moment and draw functions bypass the
  # formula checks. With an explicit NA level, droplevels() can assign
  # a row with a missing code to that level.
  if (anyNA(x)) {
    stop("block or cluster labels contain missing values.", call. = FALSE)
  }
  if (is.factor(x)) {
    # Subsetting can leave blocks with no rows. Keep the order of the
    # observed levels because it determines which block we sample first.
    # Avoid rebuilding the factor on every draw of an adjusted test.
    if (any(tabulate(x, nbins = nlevels(x)) == 0L)) {
      return(droplevels(x))
    }
    return(x)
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
