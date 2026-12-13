# GL-Normal | Herramientas independientes (solo base R)
# logWexp(s) = log(W_0(exp(s))) sin formar exp(s).
# Valido para s real, +/-Inf y NA. W_0 es la rama principal.

gln_logWexp <- function(s, tol = 1e-13, maxit = 100L) {
  if (!is.numeric(s)) stop("s debe ser numerico.")
  ans <- rep(NA_real_, length(s))
  ans[is.infinite(s) & s < 0] <- -Inf
  ans[is.infinite(s) & s > 0] <- Inf
  good <- which(is.finite(s))
  if (!length(good)) return(ans)
  ss <- s[good]
  t <- ifelse(ss <= -1, ss, ifelse(ss >= 1, log(pmax(ss, 1)), -1))
  # Newton para t + exp(t) = s; derivada 1 + exp(t) > 0.
  for (iter in seq_len(maxit)) {
    e <- exp(t)
    step <- (t + e - ss) / (1 + e)
    # Evitar pasos excesivos en regiones extremas.
    step <- pmax(pmin(step, 20), -20)
    t_new <- t - step
    if (all(abs(step) <= tol * (1 + abs(t_new)))) {
      t <- t_new
      break
    }
    t <- t_new
  }
  residual <- abs(t + exp(t) - ss) / (1 + abs(ss))
  if (any(!is.finite(residual) | residual > 1e-10))
    warning("gln_logWexp: alguna evaluacion no alcanzo la precision esperada.")
  ans[good] <- t
  ans
}

gln_check_params <- function(mu, sigma, alpha, beta) {
  scal <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z)
  if (!all(vapply(list(mu, sigma, alpha, beta), scal, logical(1L))))
    stop("mu, sigma, alpha y beta deben ser escalares reales finitos.")
  if (sigma <= 0) stop("sigma debe ser > 0.")
  if (alpha <= -1) stop("alpha debe ser > -1 (dominio interior).")
  invisible(TRUE)
}
