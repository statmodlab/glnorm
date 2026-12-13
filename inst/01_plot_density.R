# =============================================================================
# GL-NORMAL | REPRESENTATIVE DENSITY SHAPES
# Base R graphics. Requires the installed glnorm package.
# Displays the figure only; no manuscript results are read or modified.
# =============================================================================

library(glnorm)


# --- PARAMETER CONFIGURATIONS ------------------------------------------------

mu <- 0
sigma <- 1

configs <- data.frame(
  alpha = c(1, 15, 2, 5, 15),
  beta  = c(0, 8, 8, 25, 15)
)

x <- seq(-7, 5, length.out = 5001L)


# --- DENSITY EVALUATION ------------------------------------------------------

Y <- vapply(seq_len(nrow(configs)), function(i) {

  dGLN(
    x,
    mu = mu,
    sigma = sigma,
    alpha = configs$alpha[i],
    beta = configs$beta[i]
  )

}, numeric(length(x)))

stopifnot(all(is.finite(Y)), all(Y >= 0))


# --- GRAPHICAL SETTINGS ------------------------------------------------------

cols <- c(
  "black",
  "#235C86",
  "#B86B2B",
  "#477D68",
  "#835B89"
)

ltys <- c(1, 2, 3, 4, 5)

labels <- as.expression(
  lapply(seq_len(nrow(configs)), function(i) {
    bquote(
      alpha == .(configs$alpha[i]) * "," ~
      beta == .(configs$beta[i])
    )
  })
)


# --- DENSITY PLOT ------------------------------------------------------------

plot_GLN_density_shapes <- function() {

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)

  par(
    mfrow = c(1, 1),
    mar = c(4.2, 5.3, 1.0, 1.0),
    oma = c(0, 0, 0, 0),
    mgp = c(3.2, 0.7, 0),
    tcl = -0.3,
    las = 1,
    cex.axis = 0.90,
    cex.lab = 1.00,
    cex.main = 1.15,
    font.main = 2,
    xaxs = "r",
    yaxs = "r",
    pty = "m",
    bty = "o"
  )

  plot(
    x, Y[, 1],
    type = "n",
    xlab = "x",
    ylab = "",
    ylim = c(0, 1.04 * max(Y))
  )

  abline(
    v = axTicks(1),
    h = axTicks(2),
    col = "gray85",
    lty = 3,
    lwd = 0.7
  )

  box()

  for (i in seq_len(ncol(Y))) {
    lines(
      x, Y[, i],
      col = cols[i],
      lty = ltys[i],
      lwd = 2
    )
  }

  mtext(
    "Density function",
    side = 2,
    line = 3.5,
    las = 0
  )

  legend(
    "topleft",
    legend = labels,
    col = cols,
    lty = ltys,
    lwd = 2,
    bty = "n",
    cex = 0.80
  )

  invisible(NULL)
}


plot_GLN_density_shapes()

