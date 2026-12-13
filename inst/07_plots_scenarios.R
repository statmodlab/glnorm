# ============================================================
# GL-NORMAL: MONTE CARLO COMPARISON -- SCENARIOS A AND B
# ============================================================

# 1. Configuration -------------------------------------------

# NULL selects archived results. Set a run ID (e.g. "run_001")
# to read a completed new study instead. Run from the repository root.
# This script is read-only and never starts a Monte Carlo simulation.
run_id_A <- NULL
run_id_B <- NULL

result_directory <- function(scenario, run_id = NULL) {
  if (is.null(run_id)) {
    return(file.path("results", "simulations", scenario))
  }
  stopifnot(
    is.character(run_id), length(run_id) == 1L,
    !is.na(run_id), grepl("^run_[A-Za-z0-9_-]+$", run_id)
  )
  file.path("results_new", "simulations", scenario, run_id)
}

dir_A <- result_directory("scenario_A", run_id_A)
dir_B <- result_directory("scenario_B", run_id_B)

truth_A <- c(mu = 0, sigma = 1, alpha = 15, beta = 15)
truth_B <- c(mu = 2, sigma = 1.5, alpha = 20, beta = 25)

sample_sizes <- seq.int(100L, 1000L, by = 25L)

B_replicates <- 1000L

confidence <- 0.95

params <- c("mu", "sigma", "alpha", "beta")

panel_titles <- list(
  expression(Parameter ~ mu),
  expression(Parameter ~ sigma),
  expression(Parameter ~ alpha),
  expression(Parameter ~ beta)
)

metrics <- c(
  "bias",
  "sd",
  "meanSE",
  "rmse",
  "WaldCP"
)


# 2. Load and validate results -------------------------------

load_results <- function(directory, truth) {

  config_file <- file.path(
    directory,
    "configuracion.rds"
  )

  summary_file <- file.path(
    directory,
    "resumen.rds"
  )

  if (!all(file.exists(c(config_file, summary_file)))) {
    stop("Missing results in: ", directory)
  }

  config <- readRDS(config_file)

  stopifnot(
    identical(config$truth, truth),
    identical(config$sample_sizes, sample_sizes),
    config$B == B_replicates,
    config$confidence == confidence
  )

  s <- readRDS(summary_file)

  required_columns <- c(
    "n",
    "B_planned",
    "B_completed",
    "accepted",
    unlist(lapply(params, function(p) {
      paste0(p, "_", metrics)
    }))
  )

  stopifnot(
    is.data.frame(s),
    all(required_columns %in% names(s))
  )

  s <- s[order(s$n), , drop = FALSE]

  stopifnot(
    identical(as.integer(s$n), sample_sizes),
    all(s$B_planned == B_replicates),
    all(s$B_completed == B_replicates),
    all(s$accepted > 1L),
    all(s$accepted <= s$B_completed),
    all(is.finite(as.matrix(s[, required_columns])))
  )


  # Validate summaries against stored replicates

  zcrit <- qnorm(1 - (1 - confidence) / 2)

  for (i in seq_along(sample_sizes)) {

    n <- sample_sizes[i]

    checkpoint_file <- file.path(
      directory,
      sprintf("detalle_n%04d.rds", n)
    )

    d <- readRDS(checkpoint_file)

    stopifnot(
      is.data.frame(d),
      nrow(d) == B_replicates,
      all(d$n == n),
      identical(
        as.integer(d$replicate),
        seq_len(B_replicates)
      ),
      is.logical(d$accepted),
      !anyNA(d$accepted),
      sum(d$accepted) == s$accepted[i]
    )

    d <- d[d$accepted, , drop = FALSE]

    for (p in params) {

      est <- d[[paste0(p, "_hat")]]

      se <- d[[paste0("se_", p)]]

      stopifnot(
        length(est) == nrow(d),
        length(se) == nrow(d),
        all(is.finite(est)),
        all(is.finite(se)),
        all(se > 0)
      )

      error <- est - truth[[p]]

      covered <- abs(error) <= zcrit * se

      expected <- c(
        bias = mean(error),
        sd = sd(est),
        meanSE = mean(se),
        rmse = sqrt(mean(error^2)),
        WaldCP = mean(covered)
      )

      stored <- vapply(
        metrics,
        function(m) {
          s[[paste0(p, "_", m)]][i]
        },
        numeric(1L)
      )

      if (!isTRUE(all.equal(
        unname(expected[metrics]),
        unname(stored),
        tolerance = 1e-10
      ))) {

        stop(
          "Summary does not match checkpoints: ",
          directory,
          " | n = ", n,
          " | parameter = ", p
        )

      }

    }

  }

  rownames(s) <- NULL

  s

}


cat("Scenario A results directory:", dir_A, "\n")
cat("Scenario B results directory:", dir_B, "\n")

A <- load_results(dir_A, truth_A)

B <- load_results(dir_B, truth_B)

stopifnot(
  identical(A$n, B$n)
)

cat(
  "\nSimulation results successfully loaded and validated.\n"
)

print(
  data.frame(
    Scenario = c("A", "B"),
    Sample_sizes = c(nrow(A), nrow(B)),
    Replicates = c(
      sum(A$B_completed),
      sum(B$B_completed)
    ),
    Accepted = c(
      sum(A$accepted),
      sum(B$accepted)
    )
  ),
  row.names = FALSE
)


# 3. Graphical configuration ----------------------------------

cols <- c(
  A = "#235C86",
  B = "#B86B2B"
)

scenario_lty <- c(
  A = 1,
  B = 2
)

scenario_pch <- c(
  A = 16,
  B = 1
)

metric_lty <- c(
  sd = 1,
  meanSE = 2,
  rmse = 3
)

metric_pch <- c(
  sd = 16,
  meanSE = 1,
  rmse = 17
)

line_width <- 2

point_size <- 0.52

grid_color <- "gray85"

reference_color <- "gray45"

label_size <- 1.00

axis_size <- 0.90

legend_size <- 0.90


# Common panel configuration

figure_settings <- function() {

  par(
    mfrow = c(2, 2),
    mar = c(4.2, 5.3, 2.5, 1.0),
    oma = c(4.0, 0, 0, 0),
    mgp = c(3.2, 0.7, 0),
    tcl = -0.3,
    las = 1,
    cex.axis = axis_size,
    cex.lab = label_size,
    cex.main = 1.10,
    font.main = 1,
    xaxs = "r",
    yaxs = "r",
    pty = "m",
    xpd = FALSE
  )

}


# Reference grid

add_grid <- function() {

  abline(
    v = axTicks(1),
    h = axTicks(2),
    col = grid_color,
    lty = 3,
    lwd = 0.7
  )

}


# Panel identifier

add_panel_label <- function(i) {

  mtext(
    paste0("(", letters[i], ")"),
    side = 3,
    line = 0.35,
    adj = 0,
    cex = 0.90
  )

}


# Draw one scenario

draw_scenario <- function(n, y, scenario) {

  lines(
    n,
    y,
    col = cols[scenario],
    lty = scenario_lty[scenario],
    lwd = line_width
  )

  points(
    n,
    y,
    col = cols[scenario],
    pch = scenario_pch[scenario],
    cex = point_size
  )

}


# Common legend in the outer bottom margin

bottom_legend <- function(
    labels,
    colors,
    line_types,
    symbols,
    widths = line_width,
    y = 0.035
) {

  old_xpd <- par("xpd")

  on.exit(par(xpd = old_xpd))

  par(xpd = NA)

  xleg <- grconvertX(
    0.50,
    from = "ndc",
    to = "user"
  )

  yleg <- grconvertY(
    y,
    from = "ndc",
    to = "user"
  )

  legend(
    xleg,
    yleg,
    legend = labels,
    col = colors,
    lty = line_types,
    pch = symbols,
    lwd = widths,
    pt.cex = 0.80,
    ncol = length(labels),
    bty = "n",
    cex = legend_size,
    xjust = 0.5,
    yjust = 0.5,
    x.intersp = 0.9,
    seg.len = 2.5
  )

}


# 4. Bias ----------------------------------------------------

fig_bias <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  figure_settings()

  for (i in seq_along(params)) {

    p <- params[i]

    a <- A[[paste0(p, "_bias")]]

    b <- B[[paste0(p, "_bias")]]

    rg <- range(c(0, a, b))

    pad <- 0.06 * max(diff(rg), 0.01)

    ylim <- rg + c(-pad, pad)


    # Empty panel

    plot(
      A$n,
      a,
      type = "n",
      main = panel_titles[[i]],
      xlab = "Sample size",
      ylab = "Bias",
      ylim = ylim
    )

    add_grid()


    # Zero-bias reference

    abline(
      h = 0,
      col = reference_color,
      lty = 3,
      lwd = 1
    )


    # Simulation scenarios

    draw_scenario(A$n, a, "A")

    draw_scenario(B$n, b, "B")

    box()

    add_panel_label(i)

  }


  # Common legend

  bottom_legend(
    labels = c("Scenario A", "Scenario B"),
    colors = cols,
    line_types = scenario_lty,
    symbols = scenario_pch
  )

  invisible(NULL)

}


# 5. Precision -----------------------------------------------

fig_precision <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  figure_settings()

  met <- c("sd", "meanSE", "rmse")

  for (i in seq_along(params)) {

    p <- params[i]

    aa <- lapply(
      met,
      function(m) {
        A[[paste0(p, "_", m)]]
      }
    )

    bb <- lapply(
      met,
      function(m) {
        B[[paste0(p, "_", m)]]
      }
    )

    ymax <- max(unlist(c(aa, bb)))


    # Empty panel

    plot(
      A$n,
      aa[[1]],
      type = "n",
      main = panel_titles[[i]],
      xlab = "Sample size",
      ylab = "SD / SE / RMSE",
      ylim = c(0, 1.08 * ymax)
    )

    add_grid()


    # Precision measures

    for (k in seq_along(met)) {

      m <- met[k]

      lines(
        A$n,
        aa[[k]],
        col = cols["A"],
        lty = metric_lty[m],
        lwd = line_width
      )

      points(
        A$n,
        aa[[k]],
        col = cols["A"],
        pch = metric_pch[m],
        cex = point_size
      )

      lines(
        B$n,
        bb[[k]],
        col = cols["B"],
        lty = metric_lty[m],
        lwd = line_width
      )

      points(
        B$n,
        bb[[k]],
        col = cols["B"],
        pch = metric_pch[m],
        cex = point_size
      )

    }

    box()

    add_panel_label(i)

  }


  # Common scenario legend

  bottom_legend(
    labels = c("Scenario A", "Scenario B"),
    colors = cols,
    line_types = c(1, 1),
    symbols = c(NA, NA),
    y = 0.065
  )


  # Common precision-measure legend

  bottom_legend(
    labels = c("SD", "Mean SE", "RMSE"),
    colors = rep("black", 3),
    line_types = metric_lty[met],
    symbols = metric_pch[met],
    y = 0.025
  )

  invisible(NULL)

}


# 6. Coverage probability -------------------------------------

fig_cp <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  figure_settings()


  # Common vertical scale for the four parameters

  cp_values <- unlist(
    lapply(params, function(p) {

      c(
        A[[paste0(p, "_WaldCP")]],
        B[[paste0(p, "_WaldCP")]]
      )

    })
  )

  cp_limits <- c(
    min(0.85, cp_values),
    1.00
  )


  for (i in seq_along(params)) {

    p <- params[i]

    a <- A[[paste0(p, "_WaldCP")]]

    b <- B[[paste0(p, "_WaldCP")]]


    # Empty panel

    plot(
      A$n,
      a,
      type = "n",
      main = panel_titles[[i]],
      xlab = "Sample size",
      ylab = "Coverage probability",
      ylim = cp_limits
    )

    add_grid()


    # Nominal coverage probability

    abline(
      h = confidence,
      col = "black",
      lty = 3,
      lwd = 1
    )


    # Simulation scenarios

    draw_scenario(A$n, a, "A")

    draw_scenario(B$n, b, "B")

    box()

    add_panel_label(i)

  }


  # Common legend

  bottom_legend(
    labels = c(
      "Scenario A",
      "Scenario B",
      "Nominal 95%"
    ),
    colors = c(cols, "black"),
    line_types = c(1, 2, 3),
    symbols = c(16, 1, NA),
    widths = c(line_width, line_width, 1)
  )

  invisible(NULL)

}


# 7. Figures -------------------------------------------------

fig_bias()

fig_precision()

fig_cp()

