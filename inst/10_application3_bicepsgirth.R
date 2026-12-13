# ============================================================
# APPLICATION 3: BICEPS GIRTH
# Run from the repository root. Archived results are read-only.
# ============================================================

# 1. Configuration -------------------------------------------
library(glnorm)
force_recompute <- FALSE
run_id <- "run_001"
workers <- 4L
B <- 1000L

archive_dir <- "results/applications/application_3_biceps"
if (!is.logical(force_recompute) || length(force_recompute) != 1L ||
    is.na(force_recompute)) stop("Invalid force_recompute.")
if (force_recompute) {
  if (!is.character(run_id) || length(run_id) != 1L || is.na(run_id) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", run_id)) stop("Invalid run_id.")
  out_dir <- file.path("results_new/applications/application_3_biceps", run_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
} else {
  out_dir <- archive_dir
}
gof_file <- file.path(out_dir, "GLN_gof.rds")
cmp_file <- file.path(out_dir, "comparison.rds")
manifest_file <- file.path(out_dir, "GLN_gof", "manifest.rds")
if (!force_recompute && !all(file.exists(c(gof_file, manifest_file))))
  stop("Archived bootstrap results are missing; use the complete repository.")

# 2. Data ----------------------------------------------------
if (!requireNamespace("openintro", quietly = TRUE)) stop("Install openintro first.")
data("bdims", package = "openintro")
x <- as.numeric(na.omit(bdims$bic_gi))
print(summary(x))
cat("Sample size:", length(x), "\n")
cat("Standard deviation:", sd(x), "\n")
cat("Unique observations:", length(unique(x)), "\n")
cat("Duplicated observations:", sum(duplicated(x)), "\n")
cat("Maximum rounding difference:", max(abs(x - round(x, 1))), "\n")

# 3. Model fitting and comparison ----------------------------
# The original archive contains GOF results but no comparison object.
# New runs save the comparison to allow a consistent bootstrap restart.
fit_settings <- list(models = "all", sort_by = "AIC", seed = 2026L,
                     n_screen = 24L, n_final = 8L)
provenance <- list(x = x, fit_settings = fit_settings, B = B,
                   round_digits = 1L, workers = workers,
                   package_version = as.character(packageVersion("glnorm")),
                   openintro_version = as.character(packageVersion("openintro")),
                   R = R.version.string)
if (force_recompute) {
  provenance_file <- file.path(out_dir, "provenance.rds")
  if (file.exists(provenance_file)) {
    if (!identical(readRDS(provenance_file)$configuration, provenance))
      stop("Run configuration differs; choose a new run_id.")
  } else {
    if (length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
      stop("Existing run without provenance; choose a new run_id.")
    saveRDS(list(configuration = provenance, session = sessionInfo()), provenance_file)
  }
}
if (file.exists(manifest_file)) {
  manifest <- readRDS(manifest_file)
  if (!identical(as.numeric(manifest$x), x))
    stop("Data differ from the bootstrap manifest.")
}
if (force_recompute && file.exists(cmp_file)) {
  cmp <- readRDS(cmp_file)
} else {
  if (force_recompute && (file.exists(manifest_file) || file.exists(gof_file)))
    stop("Comparison object missing in existing run; choose a new run_id.")
  cmp <- do.call(compareGLNmodels, c(list(x = x), fit_settings, list(verbose = FALSE)))
  if (force_recompute) saveRDS(cmp, cmp_file)
}
if (!inherits(cmp, "compareGLNmodels") || !identical(as.numeric(cmp$x), x) ||
    !isTRUE(cmp$fits$GLN$accepted)) stop("Invalid model comparison or GLN fit.")
print(cmp$estimates)
print(cmp$comparison)

# 4. GLN goodness of fit -------------------------------------
# Never associate archived p-values with a materially different GLN fit.
par_names <- c("mu", "sigma", "alpha", "beta")
check_fit <- function(g) {
  if (!inherits(g, "gofGLN") || !isTRUE(g$fit$accepted) ||
      !isTRUE(g$n == length(x)) || !isTRUE(g$diagnostics$requested == B) ||
      !isTRUE(g$diagnostics$round_digits == 1L) ||
      !isTRUE(nrow(g$bootstrap) == B)) stop("Invalid bootstrap result.")
  a <- cmp$fits$GLN$coefficients[par_names]
  b <- g$fit$coefficients[par_names]
  if (!all(is.finite(c(a,b))) ||
      !isTRUE(all.equal(a, b, tolerance = 1e-6)) ||
      !isTRUE(abs(cmp$fits$GLN$logLik - g$fit$logLik) <= 1e-5))
    stop("GLN fit differs from archived bootstrap fit; use a new run_id with force_recompute = TRUE.")
  if (file.exists(manifest_file)) {
    m <- readRDS(manifest_file)
    if (!identical(as.numeric(m$x), x) ||
        !isTRUE(all.equal(m$theta[par_names], b, tolerance = 1e-6)))
      stop("Bootstrap result differs from its manifest.")
  }
  invisible(TRUE)
}
if (file.exists(gof_file)) {
  gof <- readRDS(gof_file)
  check_fit(gof)
  cat("\nStored bootstrap results loaded.\n")
} else {
  if (!force_recompute) stop("Archived bootstrap results missing.")
  gof <- gofGLN(x, fit = cmp$fits$GLN, B = B, round_digits = 1L,
                workers = workers, checkpoint_dir = file.path(out_dir, "GLN_gof"))
  check_fit(gof)
  saveRDS(gof, gof_file)
}
print(gof, time = TRUE, timing_workers = workers)

# 5. Fitted functions ----------------------------------------
# By default show all fitted models; edit this vector to select curves.
density_models <- as.character(cmp$comparison$Model[cmp$comparison$Accepted %in% TRUE])
plot(cmp, breaks = 12, models = c("GLN", "ABSN","ABPN","MN"), xlab = "Biceps girth (cm)")
plot(cmp, type = "cdf", xlab = "Biceps girth (cm)", legend = FALSE)

cat("\nResults directory:", out_dir, "\n")
if (!force_recompute)
  cat("Reproduction mode: models refitted; archived bootstrap read without writing results.\n")
