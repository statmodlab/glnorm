# GLN moments | Composite Simpson quadrature (base R)
# Requires utils_gln.R and gln.R. Standardized moments unless stated otherwise.
gln_moment_grid <- function(zlim = c(-16, 16), n_grid = 1601L) {
  stopifnot(is.numeric(zlim), length(zlim) == 2L, all(is.finite(zlim)),
            zlim[1L] < zlim[2L], is.numeric(n_grid), length(n_grid) == 1L,
            is.finite(n_grid), n_grid >= 3, n_grid == floor(n_grid), n_grid %% 2 == 1)
  z <- seq(zlim[1L], zlim[2L], length.out = n_grid)
  weights <- rep(2, n_grid)
  weights[seq.int(2L, n_grid - 1L, by = 2L)] <- 4
  weights[c(1L, n_grid)] <- 1
  list(z = z, weights = weights * (z[2L] - z[1L]) / 3,
       n_grid = as.integer(n_grid), zlim = zlim)
}

#' Distributional moments of the generalized Lambert-normal distribution
#'
#' Compute raw moments, mean, variance, skewness and Pearson kurtosis.
#' @name GLN_moments
#' @inheritParams GLN
#' @param r Numeric vector of non-negative integer moment orders.
#' @param order Alternative name for r; supply only one of them.
#' @param grid Optional Simpson grid returned by the internal grid constructor.
#' @param zlim Two finite increasing standardized integration limits.
#' @param n_grid Odd integer number of Simpson grid points, at least three.
#' @param mass_tol Positive tolerance for the Simpson probability mass check.
#' @param method Integration method for momentGLN: adaptive or simpson.
#' @param rel.tol Positive relative tolerance for adaptive integration.
#' @param abs.tol Positive absolute tolerance per integration subinterval.
#' @param subdivisions Maximum subdivisions per adaptive integration subinterval.
#' @param ... Grid controls passed to momentsGLN.
#' @details
#' For X = mu + sigma Z, raw moments are expectations of powers of X.
#' Skewness and Pearson kurtosis are invariant under location and positive
#' scale transformations. Kurtosis is not excess kurtosis.
#' momentsGLN uses composite Simpson quadrature on a finite standardized
#' interval and normalizes by the computed mass. A mass check is not a
#' guarantee of accuracy for higher moments; refine or expand the grid
#' when necessary. Its default arguments preserve the standardized moments
#' used in the manuscript's skewness map.
#' momentGLN uses adaptive integration over the real line by default.
#' If grid controls are supplied and method is omitted, Simpson quadrature
#' is used for backward compatibility. Explicit adaptive integration cannot
#' be combined with grid controls. High orders or extreme parameters may
#' exceed floating-point range or numerical integration accuracy.
#' @return momentGLN returns a numeric vector in the requested order.
#' meanGLN, varGLN and skewnessGLN return numeric scalars.
#' momentsGLN returns a list of class gln_moments with raw moments m1 to m4,
#' mean, variance, sd, central_m3, skewness, kurtosis, parameters, mass,
#' mass_error and n_grid. Mass and grid diagnostics refer to standardized Z.
#' @seealso \code{\link{GLN}}
#' @examples
#' momentGLN(1:4)
#' momentsGLN(alpha = 5, beta = 25)
#' meanGLN(mu = 2, sigma = 1.5, alpha = 5, beta = 25)
#' skewnessGLN(alpha = 5, beta = 25)
NULL

#' @rdname GLN_moments
#' @export
momentsGLN <- function(alpha = 1, beta = 0, grid = NULL,
                       zlim = c(-16, 16), n_grid = 1601L, mass_tol = 1e-7,
                       mu = 0, sigma = 1) {
  gln_check_params(mu, sigma, alpha, beta)
  if (is.null(grid)) grid <- gln_moment_grid(zlim, n_grid)
  z <- grid$z
  stopifnot(length(z) >= 3L, length(z) == length(grid$weights),
            all(is.finite(z)), all(is.finite(grid$weights)), all(grid$weights > 0),
            length(mass_tol) == 1L, is.finite(mass_tol), mass_tol > 0)
  f <- dGLN(z, mu = 0, sigma = 1, alpha = alpha, beta = beta)
  stopifnot(all(is.finite(f)), all(f >= 0))
  weights <- grid$weights * f
  mass <- sum(weights)
  mass_error <- abs(mass - 1)
  if (!is.finite(mass) || mass <= 0 || mass_error > mass_tol)
    stop("Quadrature mass check failed; refine or expand the integration grid.")
  weights <- weights / mass
  m1 <- sum(weights * z)
  m2 <- sum(weights * z^2)
  m3 <- sum(weights * z^3)
  variance <- sum(weights * (z - m1)^2)
  central_m3 <- sum(weights * (z - m1)^3)
  skewness <- central_m3 / variance^(3/2)
  stopifnot(is.finite(variance), variance > 0, all(is.finite(c(m1,m2,m3,skewness))))
  # Keep the original standardized calculations unchanged.
  m4 <- sum(weights * z^4)
  kurtosis <- sum(weights * (z - m1)^4) / variance^2
  if (mu != 0 || sigma != 1) {
    x <- mu + sigma * z
    m1 <- sum(weights * x)
    m2 <- sum(weights * x^2)
    m3 <- sum(weights * x^3)
    m4 <- sum(weights * x^4)
    variance <- sigma^2 * variance
    central_m3 <- sigma^3 * central_m3
  }
  stopifnot(all(is.finite(c(m1, m2, m3, m4, variance, central_m3,
                           kurtosis))), variance > 0)
  structure(list(mass = mass, mass_error = mass_error,
       m1 = m1, m2 = m2, m3 = m3, mean = m1,
       variance = variance, central_m3 = central_m3,
       skewness = skewness, n_grid = length(z), m4 = m4,
       sd = sqrt(variance), kurtosis = kurtosis,
       parameters = c(mu = mu, sigma = sigma, alpha = alpha, beta = beta)),
       class = "gln_moments")
}


# Adaptive integration on standardized coordinates. Split at the zero of X
# to avoid cancellation within individual integration subintervals.
.gln_adaptive_moment <- function(r, mu, sigma, alpha, beta,
                                 rel.tol, abs.tol, subdivisions) {
  if (r == 0) return(1)
  zero <- -mu / sigma
  cuts <- sort(unique(c(-Inf, seq(-16, 16, by = 2), zero, Inf)))
  integrand <- function(z) {
    x <- mu + sigma * z
    val <- numeric(length(z))
    i <- is.finite(z) & x != 0
    val[i] <- exp(r * log(abs(x[i])) +
                    dGLN(z[i], alpha = alpha, beta = beta, log = TRUE))
    if (r %% 2 == 1) val[i] <- sign(x[i]) * val[i]
    if (any(!is.finite(val))) stop("Non-finite moment integrand.")
    val
  }
  pieces <- vapply(seq_len(length(cuts) - 1L), function(i) {
    stats::integrate(integrand, cuts[i], cuts[i + 1L],
                     rel.tol = rel.tol, abs.tol = abs.tol,
                     subdivisions = subdivisions, stop.on.error = TRUE)$value
  }, numeric(1L))
  ans <- sum(pieces)
  if (!is.finite(ans)) stop("Non-finite moment estimate.")
  ans
}

#' @rdname GLN_moments
#' @export
momentGLN <- function(r, mu = 0, sigma = 1, alpha = 1, beta = 0,
                      grid = NULL, zlim = c(-16, 16), n_grid = 1601L,
                      mass_tol = 1e-7, method = c("adaptive", "simpson"),
                      rel.tol = 1e-9, abs.tol = 1e-11,
                      subdivisions = 1000L, order = NULL) {
  gln_check_params(mu, sigma, alpha, beta)
  if (!is.null(order)) {
    if (!missing(r)) stop("Supply only one of r and order.")
    r <- order
  }
  if (missing(r)) stop("A moment order is required.")
  stopifnot(is.numeric(r), all(is.finite(r)), all(r >= 0), all(r == floor(r)))
  grid_controls <- !is.null(grid) || !missing(zlim) || !missing(n_grid) ||
    !missing(mass_tol)
  if (missing(method) && grid_controls) method <- "simpson"
  method <- match.arg(method)
  if (!length(r)) return(numeric(0))
  if (method == "adaptive") {
    if (grid_controls) stop("Grid controls require method = 'simpson'.")
    stopifnot(is.numeric(rel.tol), length(rel.tol) == 1L,
              is.finite(rel.tol), rel.tol > 0,
              is.numeric(abs.tol), length(abs.tol) == 1L,
              is.finite(abs.tol), abs.tol > 0,
              is.numeric(subdivisions), length(subdivisions) == 1L,
              is.finite(subdivisions), subdivisions >= 1,
              subdivisions == floor(subdivisions))
    return(vapply(r, .gln_adaptive_moment, numeric(1L),
                  mu = mu, sigma = sigma, alpha = alpha, beta = beta,
                  rel.tol = rel.tol, abs.tol = abs.tol,
                  subdivisions = subdivisions, USE.NAMES = FALSE))
  }
  if (is.null(grid)) grid <- gln_moment_grid(zlim, n_grid)
  m <- momentsGLN(alpha, beta, grid = grid, mass_tol = mass_tol)
  w <- grid$weights * dGLN(grid$z, alpha = alpha, beta = beta) / m$mass
  ans <- vapply(r, function(k) {
    if (k == 0) return(1)
    if (k <= 3) {
      raw <- c(1, m$m1, m$m2, m$m3)
      j <- 0:k
      return(sum(choose(k, j) * mu^(k-j) * sigma^j * raw[j+1L]))
    }
    sum(w * (mu + sigma * grid$z)^k)
  }, numeric(1L), USE.NAMES = FALSE)
  if (any(!is.finite(ans))) stop("Non-finite moment estimate.")
  ans
}

#' @rdname GLN_moments
#' @export
meanGLN <- function(mu = 0, sigma = 1, alpha = 1, beta = 0, ...) {
  gln_check_params(mu, sigma, alpha, beta)
  mu + sigma * momentsGLN(alpha, beta, ...)$m1
}

#' @rdname GLN_moments
#' @export
varGLN <- function(mu = 0, sigma = 1, alpha = 1, beta = 0, ...) {
  gln_check_params(mu, sigma, alpha, beta)
  sigma^2 * momentsGLN(alpha, beta, ...)$variance
}

#' @rdname GLN_moments
#' @export
skewnessGLN <- function(alpha = 1, beta = 0, ...) {
  momentsGLN(alpha, beta, ...)$skewness
}

#' Print GLN distributional moments
#' @rdname GLN_moments_methods
#' @param x Object returned by momentsGLN.
#' @param digits Number of significant digits for display.
#' @param ... Unused additional arguments.
#' @return Invisibly returns x.
#' @seealso \code{\link{GLN_moments}}
#' @export
print.gln_moments <- function(x, digits = 6L, ...) {
  fmt <- function(v) format(signif(v, digits), trim = TRUE)
  show_values <- function(v) {
    print(data.frame(Value = fmt(v), row.names = names(v)),
          right = TRUE, quote = FALSE)
  }
  cat("Generalized Lambert-Normal Distribution\nDistributional moments\n\n")
  cat("Parameters:\n")
  show_values(x$parameters)
  cat("\nRaw moments:\n")
  show_values(c("Order 1" = x$m1, "Order 2" = x$m2,
                "Order 3" = x$m3, "Order 4" = x$m4))
  cat("\nDistributional properties:\n")
  show_values(c(Mean = x$mean, Variance = x$variance, "Std. dev." = x$sd,
                Skewness = x$skewness, Kurtosis = x$kurtosis))
  cat("\nNumerical integration: composite Simpson quadrature\n")
  cat("Grid points:", x$n_grid, " | Mass error:",
      format(x$mass_error, digits = digits, scientific = TRUE), "\n")
  invisible(x)
}
