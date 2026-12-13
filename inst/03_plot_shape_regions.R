# ============================================================
# GL-NORMAL: MODALITY AND CURVATURE REGIONS
# ============================================================

# Run from the root of the full source repository.
# Manuscript results are read-only inputs in reproduction mode.
# New computations are written to a separate run directory.

# 1. Package -------------------------------------------------

library(glnorm)


# 2. Configuration -------------------------------------------

alpha_limits <- c(-0.9, 30)
beta_limits  <- c(-20, 60)
z_limits     <- c(-16, 16)

da <- 0.5                      # Initial alpha cell width (upper bound)
db <- 1.0                      # Initial beta cell height
max_depth <- 5L                # Maximum number of cell subdivisions
n_z <- 6401L                   # Initial fine grid for root counting
n_audit <- c(12801L, 25601L, 51201L, 102401L, 204801L)

# FALSE: reproduce the manuscript using archived results (read only).
# TRUE: compute a new study and save it in a fresh results_new directory.
force_recompute <- FALSE

archive_file <- file.path("results", "shape_regions", "shape_results.rds")
new_root <- file.path("results_new", "shape_regions")

# Change algorithm_version when the numerical algorithm changes.
# Graphic settings are deliberately excluded from this signature.
configuration <- list(
  algorithm_version = 1L,
  alpha_limits = alpha_limits, beta_limits = beta_limits,
  z_limits = z_limits, da = da, db = db,
  max_depth = max_depth, n_z = n_z, n_audit = n_audit
)

# Integer lattice

# Integer coordinates give adjacent cells identical cache keys.
na <- ceiling(diff(alpha_limits) / da)
nb <- ceiling(diff(beta_limits) / db)
unit <- 2L^(max_depth + 1L)
step_a <- diff(alpha_limits) / (na * unit)
step_b <- diff(beta_limits) / (nb * unit)

alpha_at <- function(ix) alpha_limits[1] + ix * step_a
beta_at  <- function(iy) beta_limits[1] + iy * step_b

# 3. Numerical functions -------------------------------------

compute_shape_regions <- function() {

  z_grid <- seq(z_limits[1], z_limits[2], length.out = n_z)

  # Classification by sign changes

  classify <- function(alpha, beta, z = z_grid) {
    p <- gln_shape_profiles(z, alpha = alpha, beta = beta)

    if (any(!is.finite(p$s)) || any(!is.finite(p$t))) {
      return("Unresolved")
    }

    count <- function(s, t) {
      ds <- diff(sign(s[s != 0]))
      dt <- diff(sign(t[t != 0]))
      c(maxima = sum(ds == -2), minima = sum(ds == 2),
        inflections = sum(abs(dt) == 2))
    }

    n <- length(z)
    coarse <- seq.int(1L, n, by = 2L)
    fine <- count(p$s, p$t)
    rough <- count(p$s[coarse], p$t[coarse])

    # Require the expected tail signs and agreement on nested grids.
    valid <- p$s[1] > 0 && p$s[n] < 0 &&
      p$t[1] > 0 && p$t[n] > 0 &&
      all(fine == rough) && fine[1] >= 1L &&
      fine[1] == fine[2] + 1L && fine[3] %% 2L == 0L &&
      fine[3] >= 2L * fine[1]

    if (!valid) return("Unresolved")

    prefix <- if (fine[1] == 1L) "U" else if (fine[1] == 2L) "B" else
      paste0("M", fine[1], "_")
    paste0(prefix, fine[3])
  }

  # Verify the configurations used in the density figure.
  known <- data.frame(alpha = c(1, 15, 2, 5, 15),
                      beta = c(0, 8, 8, 25, 15))
  stopifnot(identical(mapply(classify, known$alpha, known$beta,
                            USE.NAMES = FALSE),
                      c("U2", "U4", "U4", "B4", "B4")))

  cache <- new.env(hash = TRUE, parent = emptyenv())
  n_eval <- 0L

  class_at <- function(ix, iy) {
    key <- paste(ix, iy, sep = ":")
    if (!exists(key, envir = cache, inherits = FALSE)) {
      label <- classify(alpha_at(ix), beta_at(iy))
      assign(key, label, envir = cache)
      n_eval <<- n_eval + 1L
    }
    get(key, envir = cache, inherits = FALSE)
  }

  active <- expand.grid(ix = (seq_len(na) - 1L) * unit,
                        iy = (seq_len(nb) - 1L) * unit)
  active$size <- unit
  leaves <- vector("list", max_depth + 1L)
  start <- proc.time()[3]

  for (depth in 0:max_depth) {
    if (is.null(active) || nrow(active) == 0L) break

    N <- nrow(active)
    keep <- children <- vector("list", N)
    cat(sprintf("\nLevel %d/%d: %d cells\n", depth, max_depth, N))

    for (i in seq_len(N)) {
      x <- active$ix[i]
      y <- active$iy[i]
      w <- active$size[i]
      h <- w / 2

      # Sample four corners, four edge midpoints and the center.
      points <- expand.grid(ix = x + c(0, h, w), iy = y + c(0, h, w))
      labels <- mapply(class_at, points$ix, points$iy, USE.NAMES = FALSE)
      mixed <- length(unique(labels)) > 1L || any(labels == "Unresolved")

      if (mixed && depth < max_depth) {
        children[[i]] <- data.frame(ix = x + c(0, h, 0, h),
                                    iy = y + c(0, 0, h, h), size = h)
      } else {
        # Represent a terminal cell by its evaluated center, not its neighbors.
        keep[[i]] <- data.frame(ix = x, iy = y, size = w, depth = depth,
                                mixed = mixed, region = labels[5L])
      }

      if (i %% 500L == 0L || i == N) {
        cat(sprintf("  %d/%d | %.1f%% | evaluations: %d | %.1f s\n",
                    i, N, 100 * i / N, n_eval, proc.time()[3] - start))
        flush.console()
      }
    }

    leaves[[depth + 1L]] <- do.call(rbind, keep)
    active <- do.call(rbind, children)
  }

  shape_results <- do.call(rbind, leaves)
  rownames(shape_results) <- NULL
  shape_results$alpha <- alpha_at(shape_results$ix + shape_results$size / 2)
  shape_results$beta  <- beta_at(shape_results$iy + shape_results$size / 2)
  shape_results$area  <- shape_results$size^2 * step_a * step_b

  stopifnot(all(shape_results$size > 0),
            all(shape_results$ix >= 0), all(shape_results$iy >= 0),
            all(shape_results$ix + shape_results$size <= na * unit),
            all(shape_results$iy + shape_results$size <= nb * unit),
            abs(sum(shape_results$area) -
                  diff(alpha_limits) * diff(beta_limits)) < 1e-7)

  # Selective audit of unresolved centers

  failed <- which(shape_results$region == "Unresolved")
  shape_results$initial_region <- shape_results$region
  shape_results$audit_grid <- NA_integer_

  for (i in failed) {
    for (ng in n_audit) {
      z <- seq(z_limits[1], z_limits[2], length.out = ng)
      label <- classify(shape_results$alpha[i], shape_results$beta[i], z)
      shape_results$audit_grid[i] <- ng
      if (label != "Unresolved") {
        shape_results$region[i] <- label
        break
      }
    }
  }

  list(shape_results = shape_results, n_eval = n_eval,
       elapsed = unname(proc.time()[3] - start))
}

# 4. Shape regions -------------------------------------------

stopifnot(is.logical(force_recompute), length(force_recompute) == 1L,
          !is.na(force_recompute))
recompute <- force_recompute

if (recompute) {

  saved <- compute_shape_regions()
  saved$configuration <- configuration
  # Record the installed implementation, not unrelated local source files.
  saved$package_version <- as.character(packageVersion("glnorm"))
  saved$session_info <- sessionInfo()

} else {

  start <- proc.time()[3L]

  if (!file.exists(archive_file)) {
    stop("Archived results not found: ", archive_file,
         "\nRun from the full repository root. ",
         "For a new study, explicitly set force_recompute <- TRUE.")
  }
  if (file.info(archive_file)$size == 0) {
    stop("Stored results file is empty: ", archive_file)
  }

  saved <- readRDS(archive_file)

  # Older results may contain provenance inside configuration.
  stopifnot(
    is.list(saved),
    is.list(saved$configuration),
    identical(saved$configuration[names(configuration)], configuration)
  )

}


# Validate computed or stored results

shape_results <- saved$shape_results

required_columns <- c(
  "ix", "iy", "size", "depth", "mixed", "region", "alpha", "beta",
  "area", "initial_region", "audit_grid"
)

stopifnot(
  is.data.frame(shape_results),
  nrow(shape_results) > 0L,
  all(required_columns %in% names(shape_results)),
  all(is.finite(as.matrix(shape_results[c(
    "ix", "iy", "size", "depth", "alpha", "beta", "area"
  )]))),
  all(shape_results$depth %in% 0:max_depth),
  all(shape_results$size == unit / 2^shape_results$depth),
  all(shape_results$ix %% shape_results$size == 0),
  all(shape_results$iy %% shape_results$size == 0),
  all(shape_results$ix >= 0),
  all(shape_results$iy >= 0),
  all(shape_results$ix + shape_results$size <= na * unit),
  all(shape_results$iy + shape_results$size <= nb * unit),
  all(shape_results$area > 0),
  all(abs(shape_results$area - shape_results$size^2 * step_a * step_b) < 1e-12),
  all(abs(shape_results$alpha - alpha_at(shape_results$ix + shape_results$size / 2)) < 1e-12),
  all(abs(shape_results$beta - beta_at(shape_results$iy + shape_results$size / 2)) < 1e-12),
  abs(sum(shape_results$area) - diff(alpha_limits) * diff(beta_limits)) < 1e-7,
  is.logical(shape_results$mixed),
  !anyNA(shape_results$mixed),
  is.character(shape_results$region),
  !anyNA(shape_results$region),
  all(nzchar(shape_results$region)),
  all(is.na(shape_results$audit_grid) | shape_results$audit_grid %in% n_audit)
)

if (!recompute) {
  old_md5 <- saved$source_md5
  if (is.null(old_md5)) old_md5 <- saved$configuration$source_md5
  # Historical source hashes are retained for provenance. Reproduction
  # uses the archived mesh and does not evaluate the installed algorithm.
  if (!is.null(old_md5)) {
    cat("Original source MD5 checksums (archived provenance):\n")
    print(old_md5)
  }
  cat("\nShape results loaded from file.\n")
  cat(sprintf("Loading and initial validation time: %.2f seconds\n",
              proc.time()[3L] - start))
}


# 5. Numerical summaries -------------------------------------

areas <- tapply(shape_results$area, shape_results$region, sum)

shape_summary <- data.frame(
  region = names(areas),
  area = as.numeric(areas),
  percentage = 100 * as.numeric(areas) / sum(areas)
)

cat("\nUnique mesh evaluations:", saved$n_eval, "\n")
cat("Final cells:", nrow(shape_results), "\n")
cat("Unresolved before audit:", sum(shape_results$initial_region == "Unresolved"), "\n")
cat("Unresolved after audit:", sum(shape_results$region == "Unresolved"), "\n")
cat("Mixed area (%):", 100 * sum(shape_results$area[shape_results$mixed]) /
      sum(shape_results$area), "\n")
cat(sprintf("Computation time: %.2f seconds (%.2f minutes)\n",
            saved$elapsed, saved$elapsed / 60))
print(shape_summary, row.names = FALSE)


# 6. Plotting matrix -----------------------------------------

# Monochromatic palette

palette <- c(
  U2 = "#E2EAF1",
  U4 = "#C4D6E2",
  B4 = "#94B2C7",
  Unresolved = "#EEEEEE"
)

# Preserve any additional observed classes rather than forcing U2/U4/B4.
extra <- sort(setdiff(unique(shape_results$region), names(palette)))
if (length(extra)) {
  palette <- c(palette, setNames(hcl.colors(length(extra), "Dark 3"), extra))
}
observed <- intersect(names(palette), unique(shape_results$region))

# Convert adaptive cells to a regular plotting lattice, without new evaluations.
u <- min(shape_results$size)
nx <- as.integer(na * unit / u)
ny <- as.integer(nb * unit / u)
alpha_edges <- seq(alpha_limits[1], alpha_limits[2], length.out = nx + 1L)
beta_edges  <- seq(beta_limits[1], beta_limits[2], length.out = ny + 1L)
Z <- matrix(NA_integer_, nx, ny)
ids <- match(shape_results$region, observed)

for (i in seq_len(nrow(shape_results))) {
  x <- as.integer(shape_results$ix[i] / u)
  y <- as.integer(shape_results$iy[i] / u)
  w <- as.integer(shape_results$size[i] / u)
  rows <- seq.int(x + 1L, x + w)
  cols <- seq.int(y + 1L, y + w)
  stopifnot(all(is.na(Z[rows, cols, drop = FALSE])))
  Z[rows, cols] <- ids[i]
}
stopifnot(!anyNA(Z))


# Save results only after checking the entire plotting lattice

if (recompute) {
  # A fresh directory for each run prevents overwriting earlier studies.
  dir.create(new_root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(new_root)) stop("Cannot create directory: ", new_root)
  out_dir <- tempfile(pattern = "run_", tmpdir = new_root)
  if (!dir.create(out_dir)) stop("Cannot create run directory: ", out_dir)
  results_file <- file.path(out_dir, "shape_results.rds")
  saveRDS(saved, results_file)
  stopifnot(
    file.info(results_file)$size > 0,
    identical(readRDS(results_file), saved)
  )
  write.csv(shape_results, file.path(out_dir, "shape_results.csv"), row.names = FALSE)
  write.csv(shape_summary, file.path(out_dir, "shape_summary.csv"), row.names = FALSE)
  cat("\nShape results saved successfully in: ", out_dir, "\n", sep = "")
} else {
  cat("\nReproduction mode: original result files were not modified.\n")
}

# 7. Figure --------------------------------------------------

# Preferred label positions

label_positions <- data.frame(
  region = c("U2", "U4", "B4"),
  alpha = c(17, 19, 18),
  beta = c(-9, 8, 34)
)

label_cex <- 1.25

plot_GLN_shape_regions <- function() {

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))

  par(
    mfrow = c(1, 1),
    mar = c(3.5, 3.8, 0.5, 0.5),
    oma = c(0, 0, 0, 0),
    mgp = c(2.5, 0.7, 0),
    tcl = -0.3,
    las = 1,
    cex.axis = 0.9,
    cex.lab = 1,
    xaxs = "i",
    yaxs = "i",
    xpd = FALSE
  )

  # Region map: no hatching, internal borders or interpolation

  image(
    x = alpha_edges,
    y = beta_edges,
    z = Z,
    col = unname(palette[observed]),
    breaks = seq(0.5, length(observed) + 0.5, by = 1),
    xlim = alpha_limits,
    ylim = beta_limits,
    xlab = expression(alpha),
    ylab = expression(beta),
    useRaster = TRUE
  )

  box()

  # Region labels

  for (region in observed) {

    pos <- label_positions[
      label_positions$region == region, , drop = FALSE
    ]

    valid <- FALSE

    if (nrow(pos) == 1L) {
      ix <- findInterval(pos$alpha, alpha_edges)
      iy <- findInterval(pos$beta, beta_edges)

      valid <- ix >= 1L && ix <= nx &&
        iy >= 1L && iy <= ny &&
        Z[ix, iy] == match(region, observed)
    }

    # Fall back to the center of the largest cell in the region.

    if (!valid) {
      candidates <- which(shape_results$region == region)
      k <- candidates[which.max(shape_results$area[candidates])]
      pos <- shape_results[k, c("alpha", "beta"), drop = FALSE]
    }

    lab <- switch(
      region,
      U2 = expression(italic(U)[2]),
      U4 = expression(italic(U)[4]),
      B4 = expression(italic(B)[4]),
      region
    )

    text(
      pos$alpha,
      pos$beta,
      labels = lab,
      cex = label_cex,
      col = "#263746"
    )

  }

  invisible(NULL)

}

plot_GLN_shape_regions()

