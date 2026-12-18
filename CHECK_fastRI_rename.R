# Compare riposte c6199d6 with fastperm cd8a2dc to the rename with
# fastRI b3fba6da2dac429761b731db021bbe87dc6872e9.
# Use one clean library per run. Include riposte and its required
# dependencies in each. Install fastRI from the pinned GitHub revision
# in new. Use fastRI 0.0.0.9006 from ca7752a for outdated.
# R_LIBS=/path/to/old Rscript --vanilla CHECK_fastRI_rename.R old reference.rds
# R_LIBS=/path/to/new Rscript --vanilla CHECK_fastRI_rename.R new reference.rds
# R_LIBS=/path/without/fastRI Rscript --vanilla CHECK_fastRI_rename.R absent reference.rds
# R_LIBS=/path/to/older/fastRI Rscript --vanilla CHECK_fastRI_rename.R outdated reference.rds
# A system library may contain fastperm. Verify which namespace riposte loads.
args <- commandArgs(TRUE)
mode <- match.arg(args[1], c("old", "new", "absent", "outdated"))
lib <- normalizePath(Sys.getenv("R_LIBS"), mustWork = TRUE)
local_install <- function(pkg) {
  stopifnot(identical(normalizePath(find.package(pkg)), file.path(lib, pkg)))
  message(pkg, " ", packageVersion(pkg), " from ", find.package(pkg))
}
local_install("riposte")
if (mode == "absent") {
  stopifnot(!nzchar(system.file(package = "fastRI")))
} else {
  pkg <- if (mode == "old") { "fastperm" } else { "fastRI" }
  local_install(pkg)
  if (mode == "new") {
    stopifnot(identical(packageDescription(pkg)$RemoteSha,
                        "b3fba6da2dac429761b731db021bbe87dc6872e9"))
  }
  if (mode == "outdated") {
    stopifnot(packageVersion(pkg) < "0.0.0.9007")
  }
}
library(riposte)

# Hold outcomes and assignments fixed. Interleave pairs, triples and
# larger blocks so treating a single pooled sample would change the law.
d <- data.frame(y = rep(c(1, 4, 0, 3, 8, -3, 2, 4, 9), 4),
                z = c(rep(c(0, 1, 0, 1, 1, 1, 0, 0, 1), 3),
                      c(1, 0, 1, 1, 0, 0, 1, 1, 0)),
                b = rep(1:12, rep(2:4, 4)))
d <- d[order(ave(d$b, d$b, FUN = seq_along)), ]
reps <- list(raw = identity, square = function(y) { y^2 })
run <- function(statistic, side = "two.sided", scores = reps,
                screen = riposte_screen_control()) {
  fit <- riposte_test(y ~ z | b, d, statistic = statistic,
                      engine = "saddlepoint", representations = scores,
                      alternative = side, screen = screen)
  stopifnot(fit$engine == "saddlepoint", fit$nblocks == 12,
            is.finite(fit$p.value), fit$p.value > 0, fit$p.value < 1)
  fit[c("statistic", "p.value", "combination", "component_p", "df",
        "kept", "dropped", "alternative")]
}

# Installing the optional package must never change ordinary seeded draws.
perm <- riposte_test(y ~ z | b, d, nresample = 199, seed = 719)
stopifnot(perm$engine == "permute",
          !any(c("fastperm", "fastRI") %in% loadedNamespaces()))
result <- list(permute = perm[c("statistic", "p.value", "component_p")])
if (mode %in% c("absent", "outdated")) {
  # The ordinary seeded test above works without fastRI. An explicit
  # request must name the missing sampler and explain how to install it.
  msg <- tryCatch(riposte_test(y ~ z | b, d, sampler = "fastRI",
                               nresample = 19, seed = 719), error = conditionMessage)
  stopifnot(is.character(msg), grepl("sampler", msg, fixed = TRUE),
            grepl("0.0.0.9007", msg, fixed = TRUE),
            grepl("bowers-illinois-edu/fastRI@", msg, fixed = TRUE))
  for (stat in c("cauchy", "quadratic")) {
    msg <- tryCatch(run(stat), error = conditionMessage)
    stopifnot(is.character(msg), grepl("bowers-illinois-edu/fastRI@", msg, fixed = TRUE))
    stopifnot(!("fastperm" %in% loadedNamespaces()))
    if (mode == "outdated") {
      stopifnot(grepl("0.0.0.9007", msg, fixed = TRUE),
                requireNamespace("fastRI", quietly = TRUE))
    }
  }
} else {
  set.seed(171)
  before <- .Random.seed
  result$cauchy <- run("cauchy", scores = riposte_reps_default())
  result$greater <- run("cauchy", "greater")
  result$less <- run("cauchy", "less")
  result$quadratic <- run("quadratic")
  result$screen <- run("screen")
  result$fallback <- run("screen", scores = list(raw = identity, copy = identity),
                         screen = riposte_screen_control("threshold"))
  stopifnot(identical(intersect(loadedNamespaces(), c("fastperm", "fastRI")), pkg),
            all(c("fastperm_spa_linear", "fastperm_spa_quadratic") %in%
                  getNamespaceExports(pkg)))
  stopifnot(identical(before, .Random.seed), result$screen$combination == "quadratic",
            result$fallback$combination == "cauchy",
            length(result$cauchy$component_p) == 6,
            result$greater$component_p["raw"] < result$less$component_p["raw"])
}

if (mode == "old") {
  saveRDS(result, args[2])
} else {
  reference <- readRDS(args[2])
  if (mode %in% c("absent", "outdated")) { reference <- reference["permute"] }
  stopifnot(identical(reference$permute, result$permute))
  for (name in setdiff(names(reference), "permute")) {
    for (field in c("p.value", "component_p")) {
      old <- reference[[name]][[field]]
      new <- result[[name]][[field]]
      # A quadratic test has one joint p-value and no marginal p-values.
      if (field == "component_p" && reference[[name]]$combination == "quadratic") {
        stopifnot(is.null(old), is.null(new))
        next
      }
      stopifnot(is.numeric(old), is.numeric(new), length(old) > 0)
      stopifnot(identical(names(old), names(new)), length(old) == length(new))
      if (any(abs(new - old) > 1e-9 * abs(old))) {
        stop("Changed probability in ", name, " for ", field)
      }
    }
  }
  comparison <- all.equal(reference, result, tolerance = 1e-9)
  if (!isTRUE(comparison)) { stop(paste(comparison, collapse = "\n")) }
}
print(vapply(result, function(fit) { fit$p.value }, numeric(1)), digits = 12)
