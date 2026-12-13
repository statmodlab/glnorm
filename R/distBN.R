# Internal comparator module for glnorm.
# Beta-normal (BN). Real mu; positive sigma, a and b.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# BETA-NORMAL DISTRIBUTION
# Distribution functions and multistart maximum likelihood
# ============================================================

.bn_check <- function(mu, sigma, a, b) {
  p <- c(mu, sigma, a, b)
  if (length(p) != 4L || any(!is.finite(p)) ||
      sigma <= 0 || a <= 0 || b <= 0) {
    stop("Require finite scalar mu and positive sigma, a, b.")
  }
}

# Density ----------------------------------------------------

dBN <- function(x, mu = 0, sigma = 1, a = 1, b = 1,
                log = FALSE) {
  .bn_check(mu, sigma, a, b)
  z <- (x - mu)/sigma
  out <- z
  ok <- is.finite(z)
  zz <- z[ok]
  out[ok] <- dnorm(zz, log = TRUE) - log(sigma) - lbeta(a,b) +
    (a-1)*pnorm(zz, log.p = TRUE) +
    (b-1)*pnorm(zz, lower.tail = FALSE, log.p = TRUE)
  out[is.infinite(z)] <- -Inf
  if (log) out else exp(out)
}

# CDF --------------------------------------------------------

pBN <- function(q, mu = 0, sigma = 1, a = 1, b = 1,
                lower.tail = TRUE, log.p = FALSE) {
  .bn_check(mu, sigma, a, b)
  z <- (q-mu)/sigma
  out <- z
  lo <- which(z <= 0)
  hi <- which(z > 0)
  out[lo] <- pbeta(pnorm(z[lo]), a, b,
                   lower.tail = lower.tail, log.p = log.p)
  out[hi] <- pbeta(pnorm(z[hi], lower.tail = FALSE), b, a,
                   lower.tail = !lower.tail, log.p = log.p)
  out
}

# Quantile ---------------------------------------------------

qBN <- function(p, mu = 0, sigma = 1, a = 1, b = 1,
                lower.tail = TRUE, log.p = FALSE) {
  .bn_check(mu, sigma, a, b)
  # Evaluate both beta tails; use the smaller normal probability.
  u <- qbeta(p, a, b, lower.tail = lower.tail, log.p = log.p)
  v <- qbeta(p, b, a, lower.tail = !lower.tail, log.p = log.p)
  z <- u
  lo <- which(u <= 0.5)
  hi <- which(u > 0.5)
  z[lo] <- qnorm(u[lo])
  z[hi] <- qnorm(v[hi], lower.tail = FALSE)
  mu + sigma*z
}

rBN <- function(n, mu = 0, sigma = 1, a = 1, b = 1) {
  .bn_check(mu, sigma, a, b)
  qBN(runif(n), mu, sigma, a, b)
}

# Mean negative log-likelihood and analytic gradient ----------
# eta = (mu, log(sigma), log(a), log(b))

.bn_objective <- function(eta, x) {
  p <- c(eta[1], exp(eta[2:4]))
  -mean(dBN(x, p[1], p[2], p[3], p[4], log = TRUE))
}

.bn_gradient <- function(eta, x) {
  mu <- eta[1]; sigma <- exp(eta[2])
  a <- exp(eta[3]); b <- exp(eta[4])
  z <- (x-mu)/sigma
  lf <- dnorm(z, log = TRUE)
  lF <- pnorm(z, log.p = TRUE)
  lS <- pnorm(z, lower.tail = FALSE, log.p = TRUE)
  s <- -z + (a-1)*exp(lf-lF) - (b-1)*exp(lf-lS)
  c(mean(s)/sigma,
    1 + mean(z*s),
    -a*(mean(lF) + digamma(a+b)-digamma(a)),
    -b*(mean(lS) + digamma(a+b)-digamma(b)))
}

# Maximum likelihood -----------------------------------------
# Computational bounds apply to internally standardized data.
# The selected solution is an interior local maximum, not a
# certified global maximum.

fitBN_mle <- function(x, seed = 2026L, n_screen = 24L,
                      n_final = 8L, gradient_tol = 1e-5,
                      original_gradient_tol = 1e-5,
                      verbose = FALSE) {
  if (!is.numeric(x) || length(x) <= 4L || any(!is.finite(x)))
    stop("x must contain at least five finite numeric observations.")
  if (!requireNamespace("numDeriv", quietly = TRUE))
    stop("Install the numDeriv package.")
  stopifnot(length(n_screen)==1L, is.finite(n_screen), n_screen>=1,
            n_screen==as.integer(n_screen), length(n_final)==1L,
            is.finite(n_final), n_final>=1, n_final==as.integer(n_final),
            is.finite(gradient_tol), gradient_tol>0,
            is.finite(original_gradient_tol), original_gradient_tol>0)
  n <- length(x)
  center <- mean(x); scale <- sd(x)
  if (!is.finite(scale) || scale <= 0) stop("Nonconstant data required.")
  y <- (x-center)/scale
  nm <- c("mu","sigma","a","b")
  lower <- c(min(y)-10, log(0.02), log(0.001), log(0.001))
  upper <- c(max(y)+10, log(50), log(1000), log(1000))
  objective <- function(e) .bn_objective(e, y)
  gradient <- function(e) .bn_gradient(e, y)
  clip <- function(e) pmax(lower+1e-6, pmin(upper-1e-6,e))
  # Preserve caller's RNG state.
  had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir=.GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
      rm(".Random.seed", envir=.GlobalEnv)
  }, add=TRUE)
  set.seed(seed)
  starts <- matrix(0, nrow=n_screen, ncol=4L)
  fixed <- rbind(c(0,0,0,0), c(0,0,log(.3),log(.3)),
                 c(0,0,log(2),log(.3)), c(0,0,log(.3),log(2)),
                 c(0,0,log(5),log(5)))
  k <- min(n_screen,nrow(fixed))
  starts[seq_len(k),] <- fixed[seq_len(k),,drop=FALSE]
  if (n_screen > k) for (i in seq.int(k+1L,n_screen)) {
    starts[i,] <- c(runif(1,-2,2), runif(1,log(.5),log(3)),
                    runif(2,log(.05),log(30)))
  }
  optimize <- function(e, maxit) tryCatch(
    optim(clip(e), objective, gradient, method="L-BFGS-B",
          lower=lower, upper=upper,
          control=list(maxit=maxit, factr=1e4, pgtol=1e-8)),
    error=function(e) NULL)
  screened <- lapply(seq_len(n_screen), function(i) {
    f <- optimize(starts[i,], 200L)
    if (verbose && (i %% 10L == 0L || i == n_screen))
      cat(sprintf("BN screen: %d/%d\n",i,n_screen))
    f
  })
  screened <- Filter(function(f) !is.null(f) && is.finite(f$value), screened)
  screened <- screened[order(vapply(screened, function(f) f$value, numeric(1)))]
  # Keep distinct basins rather than duplicate converged starts.
  distinct <- list()
  for (f in screened) {
    if (!length(distinct) || all(vapply(distinct, function(g)
      max(abs(f$par-g$par)) > 1e-3, logical(1))))
      distinct[[length(distinct)+1L]] <- f
  }
  candidates <- list()
  for (i in seq_len(min(n_final,length(distinct)))) {
    f <- optimize(distinct[[i]]$par, 2000L)
    if (is.null(f) || !is.finite(f$value)) next
    candidates[[paste0("bounded_",i)]] <- f
    # BFGS polish only for interior starting values. The guard
    # keeps the polish within the same computational domain.
    if (all(f$par > lower+1e-4 & f$par < upper-1e-4)) {
      obj_guard <- function(e) {
        if (any(!is.finite(e)) || any(e < lower | e > upper)) return(Inf)
        objective(e)
      }
      gr_guard <- function(e) {
        if (any(!is.finite(e)) || any(e < lower | e > upper))
          return(rep(NA_real_,4))
        gradient(e)
      }
      g <- tryCatch(optim(f$par,obj_guard,gr_guard,method="BFGS",
                         control=list(maxit=1500L,reltol=1e-13)),
                    error=function(e) NULL)
      if (!is.null(g) && is.finite(g$value))
        candidates[[paste0("polish_",i)]] <- g
    }
  }
  validate <- function(f, source) {
    e <- f$par
    p <- setNames(c(center+scale*e[1],scale*exp(e[2]),exp(e[3:4])),nm)
    g <- gradient(e)
    # Gradient in original parameters and data units.
    jac <- c(scale,p[2:4])
    g_orig <- g/jac
    ll <- -n*objective(e)-n*log(scale)
    out <- list(source=source, coefficients=p, logLik=ll,
                se=setNames(rep(NA_real_,4),nm), vcov=NULL,
                gradient_mean_max=max(abs(g)),
                gradient_original_mean_max=max(abs(g_orig)),
                near_computational_limit=any(e<=lower+1e-4 | e>=upper-1e-4),
                lambda_min=NA_real_, hessian_condition_number=NA_real_,
                convergence=f$convergence, valid=FALSE)
    if (out$near_computational_limit || !is.finite(ll) ||
        any(!is.finite(g)) || any(!is.finite(g_orig)) ||
        out$gradient_mean_max >= gradient_tol ||
        out$gradient_original_mean_max >= original_gradient_tol) return(out)
    H <- tryCatch(n*numDeriv::jacobian(gradient,e),error=function(e) NULL)
    if (is.null(H) || any(!is.finite(H))) return(out)
    H <- (H+t(H))/2
    ev <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
    out$lambda_min <- min(ev)
    if (min(ev)<=1e-8) return(out)
    out$hessian_condition_number <- max(ev)/min(ev)
    V <- tryCatch(diag(jac)%*%solve(H)%*%diag(jac),error=function(e) NULL)
    if (is.null(V) || any(!is.finite(V)) || any(diag(V)<=0)) return(out)
    dimnames(V) <- list(nm,nm)
    out$vcov <- V
    out$se <- setNames(sqrt(diag(V)),nm)
    out$valid <- TRUE
    out
  }
  checked <- Map(validate,candidates,names(candidates))
  attempts <- if (length(checked)) do.call(rbind,lapply(checked,function(f)
    data.frame(source=f$source,logLik=f$logLik,
      mu=unname(f$coefficients[1]),sigma=unname(f$coefficients[2]),
      a=unname(f$coefficients[3]),b=unname(f$coefficients[4]),
      gradient_mean_max=f$gradient_mean_max,
      gradient_original_mean_max=f$gradient_original_mean_max,
      lambda_min=f$lambda_min,hessian_condition_number=f$hessian_condition_number,
      near_computational_limit=f$near_computational_limit,
      convergence=f$convergence,valid=f$valid))) else data.frame()
  if (nrow(attempts)) {
    attempts <- attempts[order(-attempts$logLik),,drop=FALSE]
    rownames(attempts) <- NULL
  }
  viable <- which(vapply(checked,function(f) f$valid,logical(1)))
  if (!length(viable)) return(structure(list(accepted=FALSE,
    reason="No validated interior maximum",coefficients=setNames(rep(NA_real_,4),nm),
    se=setNames(rep(NA_real_,4),nm),vcov=NULL,logLik=NA_real_,n=n,
    attempts=attempts),class="fitBN_mle"))
  logLik_valid <- vapply(checked[viable], function(f) f$logLik, numeric(1))
  best_index <- viable[which.max(logLik_valid)]
  best <- checked[[best_index]]
  best$accepted <- TRUE
  best$reason <- "Interior stationary solution with positive definite information"
  best$n <- n
  best$attempts <- attempts
  best$higher_unvalidated <- any(!attempts$valid & attempts$logLik > best$logLik+1e-6)
  best$standardization <- c(center=center,scale=scale)
  best$bounds <- rbind(lower=lower,upper=upper)
  if (best$higher_unvalidated) warning("A higher likelihood candidate was not validated.")
  structure(best,class="fitBN_mle")
}

#' @importFrom stats dnorm pnorm qnorm pbeta qbeta runif sd optim optimize setNames
#' @export
#' @noRd
print.fitBN_mle <- function(x, ...) {
  cat("Beta-normal | ML multistart\n")
  cat("Status:",if (isTRUE(x$accepted)) "accepted" else "not accepted","\n")
  if (!isTRUE(x$accepted)) {
    cat("Reason:",x$reason,"\n")
    return(invisible(x))
  }
  print(data.frame(estimate=x$coefficients,se=x$se),digits=7)
  cat(sprintf("logLik = %.8f | n = %d\n",x$logLik,x$n))
  cat(sprintf("Maximum mean gradient (eta) = %.3g\n",x$gradient_mean_max))
  cat(sprintf("Maximum mean gradient (original) = %.3g\n",x$gradient_original_mean_max))
  cat(sprintf("Hessian condition number = %.4g\n",x$hessian_condition_number))
  invisible(x)
}
