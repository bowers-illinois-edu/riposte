## exact-outcomes.R --- the outcomes as exact fractions.
##
## THE POINT. riposte compares treated sums across assignments exactly, with no
## tie tolerance (Jake's decision of 2026-12-14, PLAN_exact_ties_2026-12-14.md).
## R stores most decimals inexactly: 0.1 + 0.2 is 0.30000000000000004 and 0.3
## is 0.29999999999999998890. Adding R's stored numbers exactly would therefore
## split sums that are equal in the data as the researcher recorded them. So
## riposte first reads each outcome as a decimal, and all later arithmetic is
## on those decimals as exact fractions (gmp).

#' Each outcome as an exact fraction
#'
#' By default each outcome is read as the decimal R prints at 15 significant
#' digits. A decimal of up to 15 digits survives being stored in R and printed
#' again, so this recovers what was recorded, one value at a time. Two kinds of
#' outcome are not recovered: a difference of close numbers, which R computes
#' with fewer correct digits (`9.9 - 9.8` prints as `0.0999999999999996`), and a
#' number with no finite decimal, such as a count divided by 3. For those the
#' user states the decimal places and riposte rounds each outcome to them.
#'
#' @param y numeric vector of outcomes, all finite.
#' @param decimals `NULL` (default) for the 15-digit reading, or the number of
#'   decimal places the outcomes were recorded with.
#' @return a list with `value`, the outcomes as a gmp `bigq` vector, `stored`,
#'   the same decimals as R stores them (outcomes that are the same decimal are
#'   the same number there), and
#'   `reading`, one sentence saying how the outcomes were read, for the printed
#'   result.
#' @keywords internal
#' @noRd
riposte_exact_outcomes <- function(y, decimals = NULL) {
  y <- as.numeric(y)
  if (!all(is.finite(y))) {
    stop("the outcomes must be finite numbers.", call. = FALSE)
  }
  ten <- gmp::as.bigz(10)
  if (is.null(decimals)) {
    ## formatC() prints one digit, the point, and 14 more: 15 significant
    ## digits, correctly rounded, with the power of ten after "e"
    printed <- formatC(y, digits = 14, format = "e")
    mantissa <- sub("e.*$", "", printed)
    power <- as.integer(sub("^.*e", "", printed)) - 14L
    whole <- gmp::as.bigz(sub(".", "", mantissa, fixed = TRUE))
    value <- gmp::as.bigq(whole * ten^pmax(power, 0L), ten^pmax(-power, 0L))
    stored <- as.numeric(printed)
    reading <- "each outcome read as the decimal R prints at 15 significant digits"
  } else {
    if (length(decimals) != 1L || !is.finite(decimals) || decimals < 0 ||
        decimals != round(decimals)) {
      stop("`decimals` must be NULL or a whole number of decimal places.", call. = FALSE)
    }
    ## the outcome times 10^decimals is within rounding of a whole number when
    ## the user is right about the places, and round() finds that whole number
    whole <- round(y * 10^decimals)
    value <- gmp::as.bigq(gmp::as.bigz(whole), ten^decimals)
    ## from the same whole number, so that an outcome halfway between two
    ## decimals is the same decimal in both; adding 0 turns -0 into 0
    stored <- whole / 10^decimals + 0
    reading <- sprintf("each outcome rounded to %d decimal place%s", as.integer(decimals),
                       if (decimals == 1) "" else "s")
  }
  list(value = value, stored = stored, reading = reading)
}
