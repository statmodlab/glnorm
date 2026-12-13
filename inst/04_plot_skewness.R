# ============================================================
# GL-NORMAL: SKEWNESS MAP
# ============================================================

# Run from the root of the full source repository.
# Archived manuscript results are read-only inputs.
# New computations are saved in a separate run directory.

# 1. Package -------------------------------------------------

library(glnorm)


# 2. Configuration -------------------------------------------

alpha_limits <- c(-0.9, 30)
beta_limits  <- c(-20, 60)

da <- 0.10
db <- 0.25

z_limits <- c(-16, 16)

n_grids <- c(1601L, 3201L, 6401L, 12801L)

mass_tol     <- 1e-7
moment_tol   <- 1e-7
skewness_tol <- 1e-6

# FALSE: reproduce the manuscript from archived results.
# TRUE: compute a new study in a fresh results_new directory.
force_recompute <- FALSE

archive_file <- file.path("results", "skewness", "skewness_results.rds")
new_root <- file.path("results_new", "skewness")

stopifnot(is.logical(force_recompute), length(force_recompute) == 1L,
          !is.na(force_recompute))


# Parameter grids

alpha_grid <- seq(
  alpha_limits[1L],
  alpha_limits[2L],
  length.out = ceiling(diff(alpha_limits) / da) + 1L
)

beta_grid <- seq(
  beta_limits[1L],
  beta_limits[2L],
  length.out = ceiling(diff(beta_limits) / db) + 1L
)

na <- length(alpha_grid)
nb <- length(beta_grid)

parameter_grid <- expand.grid(
  alpha = alpha_grid,
  beta = beta_grid
)


# Computational configuration

configuration <- list(
  algorithm_version = 1L,
  alpha_limits = alpha_limits,
  beta_limits = beta_limits,
  da = da,
  db = db,
  z_limits = z_limits,
  n_grids = n_grids,
  mass_tol = mass_tol,
  moment_tol = moment_tol,
  skewness_tol = skewness_tol
)


# 3. Numerical functions -------------------------------------


# 3.1. Reference moments by adaptive integration

reference_moments <- function(alpha, beta) {

  cuts <- c(-Inf, seq(-16, 16, by = 2), Inf)

  integrate_reference <- function(fun) {

    sum(vapply(

      seq_len(length(cuts) - 1L),

      function(i) {

        integrate(
          fun,
          lower = cuts[i],
          upper = cuts[i + 1L],
          subdivisions = 1000L,
          rel.tol = 1e-10,
          abs.tol = 1e-12
        )$value

      },

      numeric(1L)

    ))

  }

  density <- function(z) {

    dGLN(
      z,
      mu = 0,
      sigma = 1,
      alpha = alpha,
      beta = beta
    )

  }

  mass <- integrate_reference(density)

  stopifnot(
    is.finite(mass),
    abs(mass - 1) <= mass_tol
  )

  m1 <- integrate_reference(
    function(z) z * density(z)
  ) / mass

  m2 <- integrate_reference(
    function(z) z^2 * density(z)
  ) / mass

  m3 <- integrate_reference(
    function(z) z^3 * density(z)
  ) / mass

  variance <- integrate_reference(
    function(z) (z - m1)^2 * density(z)
  ) / mass

  central_m3 <- integrate_reference(
    function(z) (z - m1)^3 * density(z)
  ) / mass

  skewness <- central_m3 / variance^(3 / 2)

  c(
    mass = mass,
    m1 = m1,
    m2 = m2,
    m3 = m3,
    variance = variance,
    skewness = skewness
  )

}


# 3.2. Moments and skewness by Simpson quadrature

compute_skewness <- function(alpha, beta, grids) {

  previous <- NULL

  for (k in seq_along(grids)) {

    current <- tryCatch(

      momentsGLN(
        alpha = alpha,
        beta = beta,
        grid = grids[[k]],
        mass_tol = mass_tol
      ),

      error = function(e) NULL

    )

    if (is.null(current)) {

      previous <- NULL
      next

    }

    if (!is.null(previous)) {

      moment_names <- c(
        "m1", "m2", "m3", "variance"
      )

      current_moments <- unlist(
        current[moment_names],
        use.names = FALSE
      )

      previous_moments <- unlist(
        previous[moment_names],
        use.names = FALSE
      )

      moment_error <- max(
        abs(current_moments - previous_moments) /
          pmax(1, abs(current_moments))
      )

      skewness_error <- abs(
        current$skewness - previous$skewness
      )

      if (
        moment_error <= moment_tol &&
        skewness_error <= skewness_tol
      ) {

        return(c(
          mass = current$mass,
          mass_error = current$mass_error,
          m1 = current$m1,
          m2 = current$m2,
          m3 = current$m3,
          variance = current$variance,
          skewness = current$skewness,
          moment_error = moment_error,
          skewness_error = skewness_error,
          n_grid = n_grids[k]
        ))

      }

    }

    previous <- current

  }

  stop(sprintf(
    paste0(
      "Numerical accuracy could not be established ",
      "for alpha = %.6f and beta = %.6f."
    ),
    alpha,
    beta
  ))

}


# 3.3. Numerical validation

validate_moments <- function(grids) {

  cases <- data.frame(

    alpha = c(
      1, 15, 2, 5, 15,
      -0.9, -0.9, 30, 30
    ),

    beta = c(
      0, 8, 8, 25, 15,
      -20, 60, -20, 60
    ),

    configuration = c(
      "Normal",
      "U4",
      "U4",
      "B4",
      "B4",
      "Lower-left corner",
      "Upper-left corner",
      "Lower-right corner",
      "Upper-right corner"
    )

  )

  cases$mass_error     <- NA_real_
  cases$moment_error   <- NA_real_
  cases$skewness_error <- NA_real_
  cases$skewness       <- NA_real_

  moment_names <- c(
    "m1", "m2", "m3", "variance"
  )

  cat("\nNumerical validation\n\n")

  for (i in seq_len(nrow(cases))) {

    a <- cases$alpha[i]
    b <- cases$beta[i]

    numerical <- compute_skewness(a, b, grids)

    reference <- reference_moments(a, b)

    cases$mass_error[i] <- numerical["mass_error"]

    cases$moment_error[i] <- max(
      abs(
        numerical[moment_names] -
          reference[moment_names]
      ) /
        pmax(1, abs(reference[moment_names]))
    )

    cases$skewness_error[i] <- abs(
      numerical["skewness"] -
        reference["skewness"]
    )

    cases$skewness[i] <- numerical["skewness"]

  }

  stopifnot(
    all(cases$mass_error <= mass_tol),
    all(cases$moment_error <= moment_tol),
    all(cases$skewness_error <= skewness_tol)
  )


  # Standard normal case

  normal <- compute_skewness(1, 0, grids)

  stopifnot(
    abs(normal["m1"]) < 1e-8,
    abs(normal["m2"] - 1) < 1e-8,
    abs(normal["m3"]) < 1e-8,
    abs(normal["variance"] - 1) < 1e-8,
    abs(normal["skewness"]) < 1e-8
  )

  print(
    cases,
    row.names = FALSE,
    digits = 8
  )

  cat("\nAll numerical validation checks passed.\n")

  cases

}


# 4. Skewness map --------------------------------------------

saved <- NULL

if (!force_recompute) {

  if (!file.exists(archive_file)) {
    stop("Archived results not found: ", archive_file,
         "\nRun from the full repository root. ",
         "For a new study, explicitly set force_recompute <- TRUE.")
  }
  if (file.info(archive_file)$size == 0) {
    stop("Stored results file is empty: ", archive_file)
  }

  # Load stored results

  start <- proc.time()[3L]

  saved <- readRDS(archive_file)

  stopifnot(
    is.list(saved),
    identical(saved$configuration, configuration),
    identical(saved$alpha_grid, alpha_grid),
    identical(saved$beta_grid, beta_grid)
  )

  cat("\nSkewness results loaded from file.\n")

  cat(sprintf(
    "Loading time: %.2f seconds\n",
    proc.time()[3L] - start
  ))

} else {

  # Construct integration grids

  grids <- lapply(
    n_grids,
    function(n) {

      glnorm:::gln_moment_grid(
        zlim = z_limits,
        n_grid = n
      )

    }
  )


  # Numerical validation

  validation <- validate_moments(grids)


  # Compute skewness map

  N <- nrow(parameter_grid)

  output_names <- c(
    "mass",
    "mass_error",
    "m1",
    "m2",
    "m3",
    "variance",
    "skewness",
    "moment_error",
    "skewness_error",
    "n_grid"
  )

  out <- matrix(
    NA_real_,
    nrow = N,
    ncol = length(output_names),
    dimnames = list(NULL, output_names)
  )

  cat("\nComputing GLN skewness map...\n\n")

  cat("Alpha values:", na, "\n")
  cat("Beta values :", nb, "\n")
  cat("Total configurations:", N, "\n\n")

  start <- proc.time()[3L]

  for (i in seq_len(N)) {

    out[i, ] <- compute_skewness(
      alpha = parameter_grid$alpha[i],
      beta = parameter_grid$beta[i],
      grids = grids
    )

    if (i %% 500L == 0L || i == N) {

      cat(sprintf(
        "%d/%d processed (%.1f%%) | %.1f s\n",
        i,
        N,
        100 * i / N,
        proc.time()[3L] - start
      ))

      flush.console()

    }

  }

  elapsed <- unname(proc.time()[3L] - start)

  saved <- list(
    skewness_results = cbind(
      parameter_grid,
      as.data.frame(out)
    ),
    validation = validation,
    alpha_grid = alpha_grid,
    beta_grid = beta_grid,
    configuration = configuration,
    elapsed = elapsed,
    package_version = as.character(packageVersion("glnorm")),
    session_info = sessionInfo()
  )

}


# Validate numerical results

skewness_results <- saved$skewness_results

required_columns <- c(
  "alpha",
  "beta",
  "mass",
  "mass_error",
  "m1",
  "m2",
  "m3",
  "variance",
  "skewness",
  "moment_error",
  "skewness_error",
  "n_grid"
)

stopifnot(
  is.data.frame(skewness_results),
  nrow(skewness_results) == na * nb,
  all(required_columns %in% names(skewness_results)),
  all(vapply(
    skewness_results[required_columns],
    is.numeric,
    logical(1L)
  )),
  all(is.finite(
    as.matrix(skewness_results[required_columns])
  )),
  identical(
    skewness_results$alpha,
    parameter_grid$alpha
  ),
  identical(
    skewness_results$beta,
    parameter_grid$beta
  ),
  all(skewness_results$variance > 0),
  all(abs(skewness_results$mass - 1) <= mass_tol),
  all(skewness_results$mass_error >= 0),
  all(skewness_results$mass_error <= mass_tol),
  all(skewness_results$moment_error >= 0),
  all(skewness_results$moment_error <= moment_tol),
  all(skewness_results$skewness_error >= 0),
  all(skewness_results$skewness_error <= skewness_tol),
  all(skewness_results$n_grid %in% n_grids)
)


# 5. Numerical summaries -------------------------------------

cat("\nSkewness summary\n\n")

print(summary(skewness_results$skewness))

cat(
  "\nMaximum mass error:",
  max(skewness_results$mass_error),
  "\n"
)

cat(
  "Maximum moment error:",
  max(skewness_results$moment_error),
  "\n"
)

cat(
  "Maximum skewness error:",
  max(skewness_results$skewness_error),
  "\n"
)

cat("\nIntegration grid sizes:\n")

print(table(skewness_results$n_grid))


# Extreme values

extreme_values <- rbind(

  minimum = skewness_results[
    which.min(skewness_results$skewness),
    c("alpha", "beta", "skewness")
  ],

  maximum = skewness_results[
    which.max(skewness_results$skewness),
    c("alpha", "beta", "skewness")
  ]

)

cat("\nExtreme values on the evaluated grid:\n\n")

print(extreme_values)


# Computational time

cat(sprintf(
  "\nComputation time: %.2f seconds (%.2f minutes)\n",
  saved$elapsed,
  saved$elapsed / 60
))


# Save results only for a new study

if (force_recompute) {

  dir.create(new_root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(new_root)) stop("Cannot create directory: ", new_root)
  out_dir <- tempfile(pattern = "run_", tmpdir = new_root)
  if (!dir.create(out_dir)) stop("Cannot create run directory: ", out_dir)
  results_file <- file.path(out_dir, "skewness_results.rds")
  saveRDS(saved, results_file)
  stopifnot(file.info(results_file)$size > 0,
            identical(readRDS(results_file), saved))

  write.csv(
    skewness_results,
    file.path(out_dir, "skewness_results.csv"),
    row.names = FALSE
  )

  write.csv(
    saved$validation,
    file.path(out_dir, "validation_results.csv"),
    row.names = FALSE
  )

  write.csv(
    extreme_values,
    file.path(out_dir, "skewness_extremes.csv")
  )

  cat("\nSkewness results saved successfully in: ", out_dir, "\n", sep = "")

} else {

  if (!is.null(saved$source_md5)) {
    cat("\nOriginal source MD5 checksums (archived provenance):\n")
    print(saved$source_md5)
  }
  cat("\nReproduction mode: original result files were not modified.\n")

}


# 6. Figure --------------------------------------------------


# Plotting matrix

S <- matrix(
  skewness_results$skewness,
  nrow = na,
  ncol = nb
)


# Graphical configuration

n_colors <- 201L

color_limits <- c(-1, 1)

palette <- colorRampPalette(c(
  "#235C86",
  "#F7F7F7",
  "#B86B2B"
))(n_colors)

color_breaks <- seq(
  color_limits[1L],
  color_limits[2L],
  length.out = n_colors + 1L
)

stopifnot(
  all(is.finite(S)),
  min(S) >= color_limits[1L],
  max(S) <= color_limits[2L]
)


# Skewness map

plot_skewness <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  par(
    mfrow = c(1, 1),
    mar = c(4.2, 5.3, 1, 6),
    oma = c(0, 0, 0, 0),
    mgp = c(3.2, 0.7, 0),
    tcl = -0.3,
    las = 1,
    cex.axis = 0.9,
    cex.lab = 1,
    xaxs = "i",
    yaxs = "i"
  )

  image(
    x = alpha_grid,
    y = beta_grid,
    z = S,
    col = palette,
    breaks = color_breaks,
    xlim = alpha_limits,
    ylim = beta_limits,
    xlab = expression(alpha),
    ylab = expression(beta),
    useRaster = TRUE
  )

  box()


  # Color scale

  usr <- par("usr")

  dx <- diff(usr[1:2])
  dy <- diff(usr[3:4])

  x_left  <- usr[2] + 0.05 * dx
  x_right <- usr[2] + 0.09 * dx

  map_y <- function(v) {

    usr[3] +
      (v - color_limits[1L]) /
      diff(color_limits) * dy

  }

  par(xpd = NA)

  rect(
    xleft = x_left,
    ybottom = map_y(color_breaks[-length(color_breaks)]),
    xright = x_right,
    ytop = map_y(color_breaks[-1L]),
    col = palette,
    border = NA
  )

  rect(
    xleft = x_left,
    ybottom = usr[3],
    xright = x_right,
    ytop = usr[4],
    border = "black",
    col = NA
  )

  ticks <- seq(-1, 1, by = 0.25)

  segments(
    x0 = x_right,
    y0 = map_y(ticks),
    x1 = x_right + 0.012 * dx,
    y1 = map_y(ticks),
    lwd = 0.8
  )

  text(
    x = x_right + 0.025 * dx,
    y = map_y(ticks),
    labels = format(
      ticks,
      trim = TRUE,
      nsmall = 2
    ),
    adj = c(0, 0.5),
    cex = 0.85
  )

  text(
    x = x_right + 0.16 * dx,
    y = mean(usr[3:4]),
    labels = expression(gamma[1]),
    srt = 90,
    cex = 1
  )

  invisible(NULL)

}

plot_skewness()

