# Internal comparator module for glnorm.
# Kumaraswamy-normal (KwN). Positive scale and shapes; unrestricted location.
# Optional comparator, not included in the manuscript default model set.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# KUMARASWAMY-NORMAL DISTRIBUTION
# Distribution functions and multistart maximum likelihood
# ============================================================

.kwn_check <- function(mu, sigma, a, b) {
  p <- c(mu, sigma, a, b)
  if (length(p) != 4L || any(!is.finite(p)) ||
      sigma <= 0 || a <= 0 || b <= 0)
    stop("Require finite scalar mu and positive sigma, a, b.")
}

# log(1-exp(l)), for l <= 0.
.kwn_log1mexp <- function(l) {
  out <- l
  lo <- which(l < -log(2))
  hi <- which(l >= -log(2))
  out[lo] <- log1p(-exp(l[lo]))
  out[hi] <- log(-expm1(l[hi]))
  out
}

# log(-log(1-exp(l))). The asymptotic branch avoids underflow.
.kwn_log_neglog_complement <- function(l) {
  out <- l
  i <- which(l >= -36)
  out[i] <- log(-.kwn_log1mexp(l[i]))
  out
}

# log(1-exp(-exp(t))), where t is log cumulative hazard.
.kwn_log_from_hazard <- function(t) {
  out <- t
  i <- which(t >= -36)
  out[i] <- .kwn_log1mexp(-exp(t[i]))
  out
}

# Stable normal and Kumaraswamy tail terms for finite z.
.kwn_terms <- function(z, a) {
  lF <- pnorm(z, log.p = TRUE)
  lS <- pnorm(z, lower.tail = FALSE, log.p = TRUE)
  # log(-log(Phi(z))) calculated from the upper normal tail.
  logL <- .kwn_log_neglog_complement(lS)
  # For z <= 0, use log(Phi(z)) directly: lS may round to zero.
  i <- which(z <= 0)
  logL[i] <- log(-lF[i])
  t <- log(a) + logL
  logT <- .kwn_log_from_hazard(t) # log(1-u^a)
  # log(-log(1-u^a)): stable even when logT rounds to zero.
  logH <- .kwn_log_neglog_complement(-exp(t))
  j <- which(t < -36)
  logH[j] <- log(-t[j])
  list(lF=lF, logL=logL, t=t, logT=logT, logH=logH)
}

# Density ----------------------------------------------------

dKwN <- function(x, mu = 0, sigma = 1, a = 1, b = 1,
                 log = FALSE) {
  .kwn_check(mu, sigma, a, b)
  z <- (x-mu)/sigma
  out <- z
  ok <- is.finite(z)
  zz <- z[ok]
  k <- .kwn_terms(zz,a)
  out[ok] <- dnorm(zz, log=TRUE) + log(a) + log(b) - log(sigma) +
    (if (a == 1) 0 else (a-1)*k$lF) +
    (if (b == 1) 0 else (b-1)*k$logT)
  out[is.infinite(z)] <- -Inf
  if (log) out else exp(out)
}

# CDF --------------------------------------------------------

pKwN <- function(q, mu = 0, sigma = 1, a = 1, b = 1,
                 lower.tail = TRUE, log.p = FALSE) {
  .kwn_check(mu, sigma, a, b)
  z <- (q-mu)/sigma
  out <- z
  ok <- is.finite(z)
  k <- .kwn_terms(z[ok],a)
  t <- log(b)+k$logH
  out[ok] <- if (lower.tail) .kwn_log_from_hazard(t) else -exp(t)
  out[which(z == -Inf)] <- if (lower.tail) -Inf else 0
  out[which(z == Inf)] <- if (lower.tail) 0 else -Inf
  if (log.p) out else exp(out)
}

# Quantile ---------------------------------------------------

qKwN <- function(p, mu = 0, sigma = 1, a = 1, b = 1,
                 lower.tail = TRUE, log.p = FALSE) {
  .kwn_check(mu, sigma, a, b)
  # Work with both log probability tails, without subtracting
  # a rounded probability from one.
  lp <- if (log.p) p else suppressWarnings(log(p))
  ls <- if (log.p) .kwn_log1mexp(lp) else suppressWarnings(log1p(-p))
  invalid <- if (log.p) which(p > 0) else which(p < 0 | p > 1)
  if (length(invalid)) { lp[invalid] <- NaN; ls[invalid] <- NaN }
  if (!lower.tail) { tmp <- lp; lp <- ls; ls <- tmp }
  # log((-log(S))/b); use lower probability
  # when log(S) is too close to zero to be represented.
  t <- .kwn_log_neglog_complement(lp)-log(b)
  j <- which(ls < -log(2))
  t[j] <- log(-ls[j])-log(b)
  # T = S^(1/b); U = (1-T)^(1/a).
  # log(-log(U)) from log(T), with small-T asymptotics.
  logT <- -exp(t)
  logL <- .kwn_log_neglog_complement(logT)-log(a)
  # If T rounds to one, recover log(1-T) from t directly.
  i <- which(t < -36)
  logL[i] <- log(-t[i])-log(a)
  lu <- -exp(logL)
  lv <- .kwn_log_from_hazard(logL)
  z <- lu
  lo <- which(lu <= -log(2))
  hi <- which(lu > -log(2))
  z[lo] <- qnorm(lu[lo],log.p=TRUE)
  z[hi] <- qnorm(lv[hi],lower.tail=FALSE,log.p=TRUE)
  z[which(lp == -Inf)] <- -Inf
  z[which(ls == -Inf)] <- Inf
  mu+sigma*z
}

rKwN <- function(n, mu = 0, sigma = 1, a = 1, b = 1) {
  .kwn_check(mu,sigma,a,b)
  qKwN(runif(n),mu,sigma,a,b)
}

# Mean negative log-likelihood and analytic gradient ----------

.kwn_objective <- function(eta,x) {
  p <- c(eta[1],exp(eta[2:4]))
  -mean(dKwN(x,p[1],p[2],p[3],p[4],log=TRUE))
}

.kwn_gradient <- function(eta,x) {
  mu <- eta[1]; sigma <- exp(eta[2])
  a <- exp(eta[3]); b <- exp(eta[4])
  z <- (x-mu)/sigma
  lf <- dnorm(z,log=TRUE)
  k <- .kwn_terms(z,a)
  # R = a*(-log(u))*u^a/(1-u^a).
  logR <- k$t-exp(k$t)-k$logT
  logR[which(k$t < -36)] <- 0
  R <- exp(logR)
  M <- exp(lf-k$lF)
  # a*u^a*M/(1-u^a) = R*M/(-log(u)).
  D <- exp(logR+lf-k$lF-k$logL)
  s <- -z+(a-1)*M-(b-1)*D
  c(mean(s)/sigma,
    1+mean(z*s),
    -(1+a*mean(k$lF)+(b-1)*mean(R)),
    -(1+b*mean(k$logT)))
}

# Maximum likelihood -----------------------------------------
# Computational bounds apply to internally standardized data.
# The selected solution is an interior local maximum, not a
# certified global maximum.

fitKwN_mle <- function(x, seed = 2026L, n_screen = 24L,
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
  objective <- function(e) .kwn_objective(e, y)
  gradient <- function(e) .kwn_gradient(e, y)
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
      cat(sprintf("KwN screen: %d/%d\n",i,n_screen))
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
    attempts=attempts),class="fitKwN_mle"))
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
  structure(best,class="fitKwN_mle")
}

#' @importFrom stats dnorm pnorm qnorm runif sd optim optimize setNames
#' @export
#' @noRd
print.fitKwN_mle <- function(x, ...) {
  cat("Kumaraswamy-normal | ML multistart\n")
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
