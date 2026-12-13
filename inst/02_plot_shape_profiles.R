# ============================================================
# GL-NORMAL: DENSITY AND SHAPE PROFILES
# ============================================================

# 1. Load package --------------------------------------------
# Requires the installed glnorm package.
# Displays the figure only; no manuscript results are read or modified.

library(glnorm)


# 2. Configuration -------------------------------------------

configs <- data.frame(
  alpha = c(1, 15, 5),
  beta = c(0, 8, 25),
  region = c("U2", "U4", "B4"),
  n_max = c(1L, 1L, 2L),
  n_min = c(0L, 0L, 1L),
  n_infl = c(2L, 4L, 4L)
)


# Evaluation grid

zlim <- c(-8, 4)

z <- seq(
  zlim[1],
  zlim[2],
  length.out = 5001L
)


# Root-finding configuration

root_zlim <- c(-16, 16)
root_n <- 12801L


# Vertical limits

s_ylim <- c(-2, 2)
t_ylim <- c(-4, 5)


# Graphical configuration

col_curve      <- "#235C86"
col_stationary <- "#B86B2B"
col_infl       <- "#477D68"
col_zero       <- "#A0A0A0"

curve_lwd <- 2

grid_col <- "gray85"
grid_lty <- 3
grid_lwd <- 0.7

point_cex <- 1.5
point_lwd <- 1.3

pch_max  <- 16
pch_min  <- 21
pch_infl <- 15


# 3. Numerical evaluation ------------------------------------

profiles <- vector("list", nrow(configs))
shapes   <- vector("list", nrow(configs))

for (i in seq_len(nrow(configs))) {

  a <- configs$alpha[i]
  b <- configs$beta[i]


  # Density and shape profiles

  p <- gln_shape_profiles(
    z,
    alpha = a,
    beta = b
  )

  p$density <- dGLN(
    z,
    mu = 0,
    sigma = 1,
    alpha = a,
    beta = b
  )


  # Characteristic points

  h <- shapeGLN(
    alpha = a,
    beta = b,
    zlim = root_zlim,
    n_grid = root_n
  )


  # Numerical validation

  stopifnot(
    all(is.finite(p$density)),
    all(p$density >= 0),
    all(is.finite(p$s)),
    all(is.finite(p$t)),
    isTRUE(h$tail_ok),
    h$n_max == configs$n_max[i],
    h$n_min == configs$n_min[i],
    h$n_infl == configs$n_infl[i]
  )

  profiles[[i]] <- p
  shapes[[i]] <- h

}

print(configs, row.names = FALSE)


# 4. Graphical functions -------------------------------------


# Characteristic points

mark <- function(x, y, kind) {

  if (length(x) == 0L) {
    return(invisible(NULL))
  }

  pch <- switch(
    kind,
    maximum = pch_max,
    minimum = pch_min,
    inflection = pch_infl
  )

  col <- if (kind == "inflection") {
    col_infl
  } else {
    col_stationary
  }

  points(
    x,
    y,
    pch = pch,
    col = col,
    bg = "white",
    cex = point_cex,
    lwd = point_lwd
  )

}


# Panel labels

panel_tag <- function(i) {

  usr <- par("usr")

  text(
    x = usr[1] + 0.035 * diff(usr[1:2]),
    y = usr[4] - 0.05 * diff(usr[3:4]),
    labels = paste0("(", letters[i], ")"),
    adj = c(0, 1),
    cex = 0.9,
    font = 2
  )

}


# Background grid

draw_grid <- function() {

  abline(
    v = axTicks(1),
    h = axTicks(2),
    col = grid_col,
    lty = grid_lty,
    lwd = grid_lwd
  )

}


# 5. Figure --------------------------------------------------

plot_GLN_shape_profiles <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))


  # Panel configuration

  par(
    mfrow = c(3, 3),
    mar = c(2.8, 3.6, 0.65, 0.65),
    oma = c(3.1, 0, 0, 0),
    mgp = c(2.05, 0.7, 0),
    tcl = -0.3,
    las = 1,
    cex.axis = 0.90,
    cex.lab = 1,
    xaxs = "r",
    yaxs = "r",
    pty = "m",
    bty = "o"
  )


  for (i in seq_len(nrow(configs))) {

    a <- configs$alpha[i]
    b <- configs$beta[i]

    p <- profiles[[i]]
    h <- shapes[[i]]


    # Local maxima, minima and inflection points

    zm <- h$stationary$z[
      h$stationary$direction < 0
    ]

    zn <- h$stationary$z[
      h$stationary$direction > 0
    ]

    zi <- h$inflections$z


    # Density at characteristic points

    den <- function(x) {

      if (length(x) == 0L) {
        return(numeric(0))
      }

      dGLN(
        x,
        mu = 0,
        sigma = 1,
        alpha = a,
        beta = b
      )

    }


    # Column 1: Density function

    plot(
      z,
      p$density,
      type = "n",
      xlim = zlim,
      ylim = c(0, 1.3 * max(p$density)),
      xlab = expression(z),
      ylab = "Density function"
    )

    draw_grid()

    lines(
      z,
      p$density,
      col = col_curve,
      lwd = curve_lwd
    )

    mark(zm, den(zm), "maximum")
    mark(zn, den(zn), "minimum")
    mark(zi, den(zi), "inflection")

    legend(
      "topright",
      legend = bquote(alpha == .(a) * "," ~~ beta == .(b)),
      bty = "n",
      cex = 0.83,
      inset = 0.02
    )

    panel_tag(3 * i - 2L)

    box()


    # Column 2: Stationary profile

    plot(
      z,
      p$s,
      type = "n",
      xlim = zlim,
      ylim = s_ylim,
      xlab = expression(z),
      ylab = expression(s(z))
    )

    draw_grid()

    abline(
      h = 0,
      col = col_zero,
      lty = 2,
      lwd = 0.8
    )

    lines(
      z,
      p$s,
      col = col_curve,
      lwd = curve_lwd
    )

    mark(zm, rep(0, length(zm)), "maximum")
    mark(zn, rep(0, length(zn)), "minimum")

    panel_tag(3 * i - 1L)

    box()


    # Column 3: Inflection profile

    plot(
      z,
      p$t,
      type = "n",
      xlim = zlim,
      ylim = t_ylim,
      xlab = expression(z),
      ylab = expression(t(z))
    )

    draw_grid()

    abline(
      h = 0,
      col = col_zero,
      lty = 2,
      lwd = 0.8
    )

    lines(
      z,
      p$t,
      col = col_curve,
      lwd = curve_lwd
    )

    mark(zi, rep(0, length(zi)), "inflection")

    panel_tag(3 * i)

    box()

  }


  # Shared legend

  par(xpd = NA)

  legend(
    x = grconvertX(0.5, from = "ndc", to = "user"),
    y = grconvertY(0.035, from = "ndc", to = "user"),
    legend = c(
      "Local maximum",
      "Local minimum",
      "Inflection point"
    ),
    pch = c(
      pch_max,
      pch_min,
      pch_infl
    ),
    col = c(
      col_stationary,
      col_stationary,
      col_infl
    ),
    pt.bg = c(
      col_stationary,
      "white",
      col_infl
    ),
    pt.cex = 1,
    pt.lwd = point_lwd,
    cex = 0.9,
    horiz = TRUE,
    bty = "n",
    xjust = 0.5,
    yjust = 0.5,
    x.intersp = 0.7
  )

  invisible(NULL)

}

plot_GLN_shape_profiles()

