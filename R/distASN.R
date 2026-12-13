# Internal comparator module for glnorm.
# Alpha-skew-normal (ASN). Unrestricted location and shape; positive scale.
# Required by ABSN for its nested-likelihood audit.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# ALPHA-SKEW-NORMAL DISTRIBUTION (Elal-Olivero, 2010)
# Distribution functions and multistart maximum likelihood
# ============================================================
.asn_check <- function(mu, sigma, alpha) {
  if (any(lengths(list(mu,sigma,alpha)) != 1L) ||
      any(!is.finite(c(mu,sigma,alpha))) || sigma <= 0)
    stop("Require finite scalar mu, alpha and positive sigma.")
}

dASN <- function(x, mu=0, sigma=1, alpha=0, log=FALSE) {
  .asn_check(mu,sigma,alpha)
  z <- (x-mu)/sigma
  out <- z
  ok <- is.finite(z)
  # Rescale polynomial to avoid overflow for large alpha.
  m <- max(1,abs(alpha)); A <- alpha/m; B <- 1/m
  zz <- z[ok]
  h <- B-A*zz
  t <- pmax(abs(h),B)
  out[ok] <- dnorm(zz,log=TRUE)-log(sigma) + 2*log(t) +
    log((h/t)^2+(B/t)^2)-log(2*B^2+A^2)
  out[is.infinite(z)] <- -Inf
  if (log) out else exp(out)
}

# Log lower tail for z <= 0. Reflection gives the upper tail.
.asn_logleft <- function(z, alpha) {
  m <- max(1,abs(alpha)); A <- alpha/m; B <- 1/m
  lp <- pnorm(z,log.p=TRUE)
  out <- lp
  ok <- is.finite(z) & is.finite(lp)
  zz <- z[ok]
  correction <- (2*A*B-A^2*zz)/(2*B^2+A^2) *
    exp(dnorm(zz,log=TRUE)-lp[ok])
  out[ok] <- pmin(0,lp[ok]+log1p(correction))
  out
}

pASN <- function(q, mu=0, sigma=1, alpha=0,
                 lower.tail=TRUE, log.p=FALSE) {
  .asn_check(mu,sigma,alpha)
  z <- (q-mu)/sigma
  if (!lower.tail) { z <- -z; alpha <- -alpha }
  out <- z
  lo <- which(z<=0); hi <- which(z>0)
  out[lo] <- .asn_logleft(z[lo],alpha)
  out[hi] <- log(-expm1(.asn_logleft(-z[hi],-alpha)))
  if (log.p) out else exp(out)
}

qASN <- function(p, mu=0, sigma=1, alpha=0,
                 lower.tail=TRUE, log.p=FALSE) {
  .asn_check(mu,sigma,alpha)
  if (alpha==0) return(qnorm(p,mu,sigma,lower.tail,log.p))
  lp <- if(log.p) p else suppressWarnings(log(p))
  invalid <- !is.na(p) & (if(log.p) p>0 else p<0 | p>1)
  lp[invalid] <- NaN
  if(any(invalid)) warning("NaNs produced")
  # Invert the smaller probability in log scale, using reflection.
  out <- vapply(lp,function(v) {
    if(is.na(v)) return(v)
    if(v == -Inf) return(if(lower.tail) -Inf else Inf)
    if(v == 0) return(if(lower.tail) Inf else -Inf)
    reflect <- !lower.tail
    if(v > log(.5)) { v <- log(-expm1(v)); reflect <- !reflect }
    a <- if(reflect) -alpha else alpha
    fn <- function(z) pASN(z,alpha=a,log.p=TRUE)-v
    L <- -8; U <- 8
    while(fn(L)>0) L <- 2*L
    while(fn(U)<0) U <- 2*U
    z <- uniroot(fn,c(L,U),tol=1e-12)$root
    if(reflect) -z else z
  },numeric(1))
  mu+sigma*out
}

rASN <- function(n, mu=0, sigma=1, alpha=0) {
  .asn_check(mu,sigma,alpha)
  if(length(n)!=1L || !is.finite(n) || n<0 || n!=as.integer(n))
    stop("n must be a nonnegative integer.")
  if(alpha==0) return(rnorm(n,mu,sigma))
  # Rejection envelope: ((1-alpha*z)^2+1) <= 3+2*alpha^2*z^2.
  m <- max(1,abs(alpha)); A <- alpha/m; B <- 1/m
  out <- numeric(n); filled <- 0L
  while(filled<n) {
    k <- max(32L,ceiling(1.6*(n-filled)))
    mix <- runif(k)<3*B^2/(3*B^2+2*A^2)
    z <- rnorm(k)
    j <- sum(!mix)
    z[!mix] <- sqrt(rchisq(j,3))*sample(c(-1,1),j,replace=TRUE)
    ratio <- ((B-A*z)^2+B^2)/(3*B^2+2*A^2*z^2)
    z <- z[runif(k)<=ratio]
    take <- min(length(z),n-filled)
    if(take>0L) { out[filled+seq_len(take)] <- z[seq_len(take)]; filled <- filled+take }
  }
  mu+sigma*out
}

# eta = (mu, log(sigma), alpha); mean negative log-likelihood.
.asn_objective <- function(eta,x) {
  -mean(dASN(x,eta[1],exp(eta[2]),eta[3],log=TRUE))
}
.asn_gradient <- function(eta,x) {
  sigma <- exp(eta[2]); a <- eta[3]; z <- (x-eta[1])/sigma
  h <- 1-a*z; D <- h^2+1
  s <- -z-2*a*h/D
  c(mean(s)/sigma,1+mean(z*s),mean(2*z*h/D)+2*a/(2+a^2))
}

# Maximum likelihood -----------------------------------------
# Computational bounds apply to internally standardized data.
# The selected solution is an interior local maximum, not a
# certified global maximum.

fitASN_mle <- function(x, seed = 2026L, n_screen = 24L,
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
  nm <- c("mu","sigma","alpha")
  lower <- c(min(y)-10, log(0.02), -50)
  upper <- c(max(y)+10, log(50), 50)
  objective <- function(e) .asn_objective(e, y)
  gradient <- function(e) .asn_gradient(e, y)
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
  starts <- matrix(0, nrow=n_screen, ncol=3L)
  fixed <- rbind(c(0,0,0), c(0,0,-1),c(0,0,1),
                 c(0,log(.6),-3),c(0,log(.6),3),
                 c(0,log(.6),-10),c(0,log(.6),10),
                 c(-1,0,-.3),c(1,0,.3))
  k <- min(n_screen,nrow(fixed))
  starts[seq_len(k),] <- fixed[seq_len(k),,drop=FALSE]
  if (n_screen > k) for (i in seq.int(k+1L,n_screen)) {
    starts[i,] <- c(runif(1,-2,2), runif(1,log(.5),log(3)),
                    sample(c(-1,1),1)*exp(runif(1,log(.1),log(30))))
  }
  optimize <- function(e, maxit) tryCatch(
    optim(clip(e), objective, gradient, method="L-BFGS-B",
          lower=lower, upper=upper,
          control=list(maxit=maxit, factr=1e4, pgtol=1e-8)),
    error=function(e) NULL)
  screened <- lapply(seq_len(n_screen), function(i) {
    f <- optimize(starts[i,], 200L)
    if (verbose && (i %% 10L == 0L || i == n_screen))
      cat(sprintf("ASN screen: %d/%d\n",i,n_screen))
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
          return(rep(NA_real_,3))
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
    p <- setNames(c(center+scale*e[1],scale*exp(e[2]),e[3]),nm)
    g <- gradient(e)
    # Gradient in original parameters and data units.
    jac <- c(scale,p[2],1)
    g_orig <- g/jac
    ll <- -n*objective(e)-n*log(scale)
    out <- list(source=source, coefficients=p, logLik=ll,
                se=setNames(rep(NA_real_,3),nm), vcov=NULL,
                gradient_mean_max=max(abs(g)),
                gradient_original_mean_max=max(abs(g_orig)),
                near_computational_limit=any(e<=lower+1e-4 | e>=upper-1e-4),
                lambda_min=NA_real_, hessian_condition_number=NA_real_,
                convergence=f$convergence, valid=FALSE)
    if (out$near_computational_limit || abs(e[3]) < 1e-8 || !is.finite(ll) ||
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
      alpha=unname(f$coefficients[3]),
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
    reason="No validated interior maximum",coefficients=setNames(rep(NA_real_,3),nm),
    se=setNames(rep(NA_real_,3),nm),vcov=NULL,logLik=NA_real_,n=n,
    attempts=attempts),class="fitASN_mle"))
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
  structure(best,class="fitASN_mle")
}

#' @importFrom stats dnorm pnorm qnorm rnorm rchisq runif sd optim optimize uniroot setNames
#' @export
#' @noRd
print.fitASN_mle <- function(x, ...) {
  cat("Alpha-skew-normal | ML multistart\n")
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
