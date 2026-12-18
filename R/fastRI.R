# Only check the optional dependency when the caller requests it.
riposte_require_fastRI <- function(option = 'engine = "saddlepoint"') {
  if (!requireNamespace("fastRI", quietly = TRUE) ||
      package_version(getNamespaceVersion("fastRI")) < "0.0.0.9007") {
    stop(option, ' requires fastRI 0.0.0.9007 or later. Install it with\n',
         '  remotes::install_github("bowers-illinois-edu/fastRI@b3fba6da2dac429761b731db021bbe87dc6872e9")',
         call. = FALSE)
  }
}

# Check eligibility before changing the random seed or loading fastRI.
# Switching samplers can change the draws for a published seed.
riposte_check_sampler <- function(sampler, engine, statistic, adjust, gamma) {
  if (identical(sampler, "riposte")) { return(invisible(NULL)) }
  if (!identical(sampler, "fastRI")) {
    stop('sampler must be "riposte" or "fastRI".', call. = FALSE)
  }
  if (engine != "permute" || statistic != "minp" ||
      !is.null(adjust) || !is.null(gamma)) {
    stop('sampler = "fastRI" requires engine = "permute", statistic = "minp", ',
         'adjust = NULL and gamma = NULL.', call. = FALSE)
  }
  riposte_require_fastRI('sampler = "fastRI"')
}
