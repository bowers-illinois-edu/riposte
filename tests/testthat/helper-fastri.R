# Reproduce the draws separately from the public call. A seed alone
# does not identify the same assignments in the two packages.
sampler_study <- function() {
  # Interleaved blocks with a pair, unequal fractions, two fixed blocks
  # and tied outcomes. Keep both fixed blocks out of the randomization.
  data.frame(
    y = c(.1,.2,.3,.4,.4,.6,.8,.9,1.2,2,2,3,4,7,5,5),
    z = c(1,1,0,0,1,0,0,1,1,0,1,0,0,1,1,1),
    b = factor(c(1,2,5,1,2,3,5,2,3,4,4,2,3,3,6,6))
  )
}

sampler_columns <- function(d, B, seed) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  draw <- fastRI::blocked_randomization_batches(
    d$z, d$b, B, batch_size = B, sampler = "cpp_smaller"
  )
  cbind(d$z, draw(), deparse.level = 0)
}

# Observe the actual matrices at the point of scoring. Reordering
# the random columns could leave p-values and the RNG state unchanged.
sampler_record_batches <- function() {
  observed <- new.env(parent = emptyenv())
  observed$batches <- list()
  original <- riposte_over_draws
  record <- function(z, block, nresample, fun, ...) {
    original(z, block, nresample, function(batch) {
      observed$batches[[length(observed$batches) + 1L]] <- batch
      fun(batch)
    }, ...)
  }
  testthat::local_mocked_bindings(riposte_over_draws = record, .package = "riposte",
                                  .env = parent.frame())
  observed
}
