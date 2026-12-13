# GLN | Analytic shape derivatives, standardized scale.
# Requires R/utils_gln.R. Same interior domain as dGLN.
# z must contain finite standardized observations.

#' Standardized GLN density derivative profiles
#' @param z Numeric vector of finite standardized coordinates.
#' @param alpha Finite scalar shape parameter greater than -1.
#' @param beta Finite scalar shape parameter.
#' @return A data frame with z, s (log-density derivative), sp (its
#'   derivative), and t (second density derivative divided by density).
#' @details Derivatives are with respect to the standardized coordinate.
#' @importFrom stats dnorm pnorm
#' @export
gln_shape_profiles <- function(z, alpha = 1, beta = 0) {
  gln_check_params(0, 1, alpha, beta)
  stopifnot(is.numeric(z), all(is.finite(z)))
  lu <- pnorm(z, log.p = TRUE)
  u <- exp(lu)
  lp <- dnorm(z, log = TRUE)
  ph <- exp(lp)
  M <- exp(lp - lu)
  lw <- gln_logWexp(lu + alpha * u + beta)
  w <- exp(lw)
  q <- 1 / (1 + w)
  r <- w * q
  # A = 1 + alpha*u; use survival probability near alpha=-1.
  A <- if (alpha < 0) (1 + alpha) - alpha * pnorm(z, lower.tail = FALSE) else 1 + alpha*u
  B <- alpha * ph / A
  C <- alpha * ph * q^2
  D <- r * (1 + q) # 1-q^2 without cancellation
  wz <- r * (M + alpha * ph)
  s <- -z + B + C - M * D
  sp <- -1 - z*B - B^2 - z*C - 2*C*q*wz +
    M*(z + M)*D - 2*M*q^3*wz
  data.frame(z = z, s = s, sp = sp, t = s^2 + sp)
}

# Locate sign-changing roots only. Exact zeros on the grid are handled
# by comparing their nonzero neighbors. Tangencies are not counted.
.gln_crossings <- function(x, y, fun, tol = 1e-10) {
  stopifnot(all(is.finite(y)))
  k <- which(y != 0)
  if (length(k) < 2L) return(data.frame(z=numeric(), direction=integer()))
  a <- head(k, -1L); b <- tail(k, -1L)
  keep <- sign(y[a]) != sign(y[b])
  a <- a[keep]; b <- b[keep]
  roots <- vapply(seq_along(a), function(i) {
    uniroot(fun, c(x[a[i]], x[b[i]]), tol = tol)$root
  }, numeric(1))
  data.frame(z = roots, direction = as.integer(sign(y[b])))
}

#' Geometric properties of the GLN density
#'
#' Numerically locates sign-changing roots of the standardized density
#' derivative profiles and classifies local extrema and inflection points.
#' @name GLN_shape
#' @param alpha Finite scalar shape parameter greater than -1.
#' @param beta Finite scalar shape parameter.
#' @param mu Finite scalar location parameter.
#' @param sigma Finite positive scalar scale parameter.
#' @param zlim Increasing finite pair defining the standardized search interval.
#' @param n_grid Integer number of grid points, at least three.
#' @param tol Positive root-finding tolerance on the standardized scale.
#' @details If g is the standardized density, s = g'/g and
#'   t = g''/g = s^2 + s'. Sign changes of s locate local maxima and
#'   minima; sign changes of t locate inflection points. Coordinates x
#'   are obtained as mu + sigma*z. The grid search and root refinement
#'   can miss closely spaced roots and do not detect tangencies without
#'   sign changes. Endpoint signs are a diagnostic, not a proof of
#'   completeness. Region labels U2, U4 and B4 describe the detected
#'   geometry only; other patterns are labelled Unclassified.
#' @return shapeGLN returns a list of class gln_shape, containing counts
#'   n_max, n_min, n_infl, tables stationary and inflections, search
#'   settings zlim and n_grid, tail_ok, parameters, tol and region.
#'   stationaryGLN and inflectionGLN return the respective data frames
#'   (standardized z, sign to the right direction, original coordinate x,
#'   and type for stationary points). modesGLN returns the original-scale
#'   coordinates of all detected local maxima, not necessarily global modes.
#' @seealso [gln_shape_profiles()], [dGLN()]
#' @examples
#' h <- shapeGLN(alpha = 5, beta = 25)
#' print(h)
#' summary(h)
#' plot(h)
#' modesGLN(alpha = 5, beta = 25)
#' @importFrom stats uniroot
#' @importFrom utils head tail
#' @export
shapeGLN <- function(alpha = 1, beta = 0, mu = 0, sigma = 1,
                     zlim = c(-12, 12), n_grid = 12001L,
                     tol = 1e-10) {
  gln_check_params(mu, sigma, alpha, beta)
  stopifnot(length(zlim)==2L, all(is.finite(zlim)), diff(zlim)>0,
            length(n_grid)==1L, is.finite(n_grid), n_grid>=3,
            n_grid==floor(n_grid), is.finite(tol), tol>0)
  z <- seq(zlim[1], zlim[2], length.out = n_grid)
  p <- gln_shape_profiles(z, alpha, beta)
  st <- .gln_crossings(z, p$s, function(x) gln_shape_profiles(x, alpha, beta)$s, tol)
  inf <- .gln_crossings(z, p$t, function(x) gln_shape_profiles(x, alpha, beta)$t, tol)
  st$type <- as.character(ifelse(st$direction < 0, 'maximum', 'minimum'))
  st$x <- mu + sigma*st$z
  inf$x <- mu + sigma*inf$z
  nm <- sum(st$direction < 0); nn <- sum(st$direction > 0)
  tail_ok <- p$s[1]>0 && tail(p$s,1)<0 && p$t[1]>0 && tail(p$t,1)>0
  if (!tail_ok) warning('Endpoint signs not as expected; expand zlim.')
  region <- "Unclassified"
  if (tail_ok && nm == nn + 1L) {
    if (nm == 1L && nrow(inf) == 2L) region <- "U2"
    if (nm == 1L && nrow(inf) == 4L) region <- "U4"
    if (nm == 2L && nrow(inf) == 4L) region <- "B4"
  }
  structure(list(n_max=nm, n_min=nn, n_infl=nrow(inf), stationary=st,
       inflections=inf, zlim=zlim, n_grid=n_grid, tail_ok=tail_ok,
       parameters=c(mu=mu, sigma=sigma, alpha=alpha, beta=beta),
       tol=tol, region=region), class="gln_shape")
}

#' @rdname GLN_shape
#' @export
stationaryGLN <- function(alpha = 1, beta = 0, mu = 0, sigma = 1,
                         zlim = c(-12, 12), n_grid = 12001L, tol = 1e-10) {
  h <- shapeGLN(alpha, beta, mu, sigma, zlim, n_grid, tol)
  h$stationary
}

#' @rdname GLN_shape
#' @export
inflectionGLN <- function(alpha = 1, beta = 0, mu = 0, sigma = 1,
                         zlim = c(-12, 12), n_grid = 12001L, tol = 1e-10) {
  h <- shapeGLN(alpha, beta, mu, sigma, zlim, n_grid, tol)
  h$inflections
}

#' @rdname GLN_shape
#' @export
modesGLN <- function(alpha = 1, beta = 0, mu = 0, sigma = 1,
                         zlim = c(-12, 12), n_grid = 12001L, tol = 1e-10) {
  h <- shapeGLN(alpha, beta, mu, sigma, zlim, n_grid, tol)
  h$stationary$x[h$stationary$type == "maximum"]
}

#' Methods for GLN geometric analysis
#'
#' Display geometric classification and diagnostics, summarize detected
#' stationary and inflection points, or plot the fitted density geometry.
#' @rdname GLN_shape_methods
#' @param x An object returned by shapeGLN, or its summary for the
#'   summary print method.
#' @param object An object returned by shapeGLN.
#' @param digits Significant digits for printed coordinates.
#' @param xlim Optional increasing finite pair on the original scale.
#' @param n Integer number of plotting points, at least two.
#' @param xlab,ylab Axis labels.
#' @param legend Logical; display the point-type legend.
#' @param ... Additional arguments passed to graphics::plot by the plot
#'   method; unused by the other methods.
#' @return The summary method returns an object of class summary.gln_shape
#'   containing the original analysis. Print and plot methods invisibly
#'   return their input.
#' @seealso \code{\link{GLN_shape}}
#' @export
print.gln_shape <- function(x, digits = 6L, ...) {
  show <- function(v) {
    cat(paste0("  ", format(names(v), justify = "left"), "  ",
               format(v, digits = digits, trim = TRUE)), sep = "\n")
  }
  cat("Generalized Lambert-Normal Distribution\nGeometric Shape Analysis\n\n")
  cat("Parameters:\n")
  show(x$parameters)
  cat("\nDetected geometry:\n")
  show(c("Region" = x$region, "Local maxima" = x$n_max,
         "Local minima" = x$n_min, "Inflection points" = x$n_infl))
  cat("\nNumerical diagnostics:\n")
  show(c("Search interval (z)" = paste(format(x$zlim), collapse = " to "),
         "Grid points" = x$n_grid,
         "Endpoint signs" = if (x$tail_ok) "Satisfied" else "Not satisfied"))
  invisible(x)
}

#' @rdname GLN_shape_methods
#' @export
summary.gln_shape <- function(object, ...) {
  structure(object, class = c("summary.gln_shape", "gln_shape"))
}

#' @rdname GLN_shape_methods
#' @export
print.summary.gln_shape <- function(x, digits = 6L, ...) {
  print.gln_shape(x, digits = digits)
  cat("\nStationary points:\n")
  print(x$stationary[, c("type", "z", "x"), drop = FALSE],
        digits = digits, row.names = FALSE)
  cat("\nInflection points:\n")
  print(x$inflections[, c("z", "x"), drop = FALSE],
        digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname GLN_shape_methods
#' @export
plot.gln_shape <- function(x, xlim = NULL, n = 2001L,
                           xlab = "x", ylab = "Density", legend = TRUE, ...) {
  p <- as.list(x$parameters)
  density <- function(v) do.call(dGLN, c(list(x = v), p))
  if (is.null(xlim)) {
    q <- do.call(qGLN, c(list(p = c(0.001, 0.999)), p))
    xlim <- range(c(q, x$stationary$x, x$inflections$x))
  }
  stopifnot(length(xlim) == 2L, all(is.finite(xlim)), diff(xlim) > 0,
            length(n) == 1L, is.finite(n), n >= 2, n == floor(n))
  xx <- seq(xlim[1], xlim[2], length.out = n)
  yy <- density(xx)
  st <- x$stationary
  ip <- x$inflections
  st <- st[st$x >= xlim[1] & st$x <= xlim[2], , drop = FALSE]
  ip <- ip[ip$x >= xlim[1] & ip$x <= xlim[2], , drop = FALSE]
  ymax <- max(c(yy, if (nrow(st)) density(st$x), if (nrow(ip)) density(ip$x)))
  graphics::plot(xx, yy, type = "n", xlim = xlim, ylim = c(0, 1.08*ymax),
                 xlab = xlab, ylab = ylab, ...)
  graphics::abline(v = graphics::axTicks(1), h = graphics::axTicks(2),
                   col = "gray85", lty = 3, lwd = 0.7)
  graphics::lines(xx, yy, col = "#235C86", lwd = 2)
  for (kind in c("maximum", "minimum")) {
    v <- st$x[st$type == kind]
    if (length(v)) graphics::points(v, density(v),
      pch = if (kind == "maximum") 16 else 21,
      col = "#B86B2B", bg = "white", cex = 1.1)
  }
  if (nrow(ip)) graphics::points(ip$x, density(ip$x),
                                 pch = 15, col = "#477D68", cex = 1.0)
  if (legend) graphics::legend("topright",
    legend = c("Local maximum", "Local minimum", "Inflection point"),
    pch = c(16, 21, 15), col = c("#B86B2B", "#B86B2B", "#477D68"),
    pt.bg = "white", bty = "n", cex = 0.85)
  graphics::box()
  invisible(x)
}
