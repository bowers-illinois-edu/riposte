# Only check the optional dependency when the caller requests it.
riposte_require_fastRI <- function(option = 'engine = "saddlepoint"') {
  if (!requireNamespace("fastRI", quietly = TRUE) ||
      package_version(getNamespaceVersion("fastRI")) < "0.1.0") {
    stop(option, ' requires fastRI 0.1.0 or later. Install it with\n',
         '  remotes::install_github("bowers-illinois-edu/fastRI@v0.1.2")',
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
  # All six unadjusted combinations score the same assignment batches.
  # The adaptive test and sensitivity analyses use paired sign patterns.
  if (engine != "permute" || statistic == "adaptive" ||
      !is.null(adjust) || !is.null(gamma)) {
    stop('sampler = "fastRI" requires engine = "permute", adjust = NULL ',
         'and gamma = NULL. It cannot be used with statistic = "adaptive".',
         call. = FALSE)
  }
  riposte_require_fastRI('sampler = "fastRI"')
}
