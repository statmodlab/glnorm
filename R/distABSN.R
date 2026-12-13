# Internal comparator module for glnorm.
# Alpha-beta-skew-normal (ABSN). Unrestricted location and shapes; positive scale.
# ASN is recovered at beta = 0; the estimator audits the nested ASN fit.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# ALPHA-BETA-SKEW-NORMAL (Shafiei et al., 2016)
# Location-scale family; scalar parameters, vector observations.
# Source distASN.R before using fitABSN_mle().
# ============================================================
.absn_check <- function(mu,sigma,alpha,beta) {
  stopifnot(length(mu)==1L,length(sigma)==1L,length(alpha)==1L,
    length(beta)==1L,all(is.finite(c(mu,sigma,alpha,beta))),sigma>0)
}
dABSN <- function(x,mu=0,sigma=1,alpha=0,beta=0,log=FALSE) {
  .absn_check(mu,sigma,alpha,beta)
  z <- (x-mu)/sigma
  # Rescale polynomial coefficients to avoid squaring large shapes.
  m <- max(1,abs(alpha),abs(beta)); a <- alpha/m; b <- beta/m; c0 <- 1/m
  C <- 2*c0^2+(a+3*b)^2+6*b^2
  out <- z
  i <- is.finite(z); t <- z[i]
  h <- c0-t*(a+b*t^2)
  out[i] <- dnorm(t,log=TRUE)+log(h^2+c0^2)-log(C)-log(sigma)
  out[is.infinite(z)] <- -Inf
  if(log) out else exp(out)
}
# Lower tail for z <= 0. Polynomial normal integrals; adaptive
# quadrature fallback for extreme tails or cancellation.
.absn_logleft <- function(z,a,b) {
  if(is.na(z)) return(z)
  if(z == -Inf) return(-Inf)
  if(a==0 && b==0) return(pnorm(z,log.p=TRUE))
  m <- max(1,abs(a),abs(b)); A <- a/m; B <- b/m; c0 <- 1/m
  C <- 2*c0^2+(A+3*B)^2+6*B^2
  P <- -2*c0*A + A^2*z -2*c0*B*(z^2+2) +
    2*A*B*(z^3+3*z)+B^2*(z^5+5*z^3+15*z)
  lp <- pnorm(z,log.p=TRUE)
  r <- 1-exp(dnorm(z,log=TRUE)-lp)*P/C
  if(z >= -8 && is.finite(r) && r>1e-5 && lp+log(r)<0) return(lp+log(r))
  # x = z - t/s, t >= 0, scaled by normal log density at z.
  s <- max(1,abs(z))
  fun <- function(t) {
    u <- t/s; w <- z-u
    h <- c0-w*(A+B*w^2)
    exp(z*u-u^2/2)*(h^2+c0^2)/C
  }
  val <- integrate(fun,0,Inf,rel.tol=1e-10,abs.tol=0,subdivisions=1000L)$value
  dnorm(z,log=TRUE)+log(val)-log(s)
}
pABSN <- function(q,mu=0,sigma=1,alpha=0,beta=0,lower.tail=TRUE,log.p=FALSE) {
  .absn_check(mu,sigma,alpha,beta)
  z <- (q-mu)/sigma
  if(!lower.tail) {z <- -z; alpha <- -alpha; beta <- -beta}
  out <- vapply(z,function(t) {
    if(is.na(t)) return(t)
    if(t<=0) .absn_logleft(t,alpha,beta) else {
      lp <- .absn_logleft(-t,-alpha,-beta)
      log(-expm1(lp))
    }
  },numeric(1))
  if(log.p) out else exp(out)
}
qABSN <- function(p,mu=0,sigma=1,alpha=0,beta=0,lower.tail=TRUE,log.p=FALSE) {
  .absn_check(mu,sigma,alpha,beta)
  if(alpha==0 && beta==0) return(qnorm(p,mu,sigma,lower.tail,log.p))
  lp <- if(log.p) p else suppressWarnings(log(p))
  invalid <- !is.na(p)&(if(log.p) p>0 else p<0|p>1)
  lp[invalid] <- NaN
  if(any(invalid)) warning("NaNs produced")
  out <- vapply(lp,function(v) {
    if(is.na(v)) return(v)
    if(v == -Inf) return(if(lower.tail) -Inf else Inf)
    if(v == 0) return(if(lower.tail) Inf else -Inf)
    reflect <- !lower.tail
    if(v>log(.5)) {v <- log(-expm1(v)); reflect <- !reflect}
    a <- if(reflect) -alpha else alpha; b <- if(reflect) -beta else beta
    fn <- function(z) pABSN(z,alpha=a,beta=b,log.p=TRUE)-v
    L <- -8; U <- 8
    while(fn(L)>0) L <- 2*L
    while(fn(U)<0) U <- 2*U
    z <- uniroot(fn,c(L,U),tol=1e-12)$root
    if(reflect) -z else z
  },numeric(1))
  mu+sigma*out
}
rABSN <- function(n,mu=0,sigma=1,alpha=0,beta=0) {
  .absn_check(mu,sigma,alpha,beta)
  stopifnot(length(n)==1L,is.finite(n),n>=0,n==as.integer(n))
  if(alpha==0 && beta==0) return(rnorm(n,mu,sigma))
  m <- max(1,abs(alpha),abs(beta)); a <- alpha/m; b <- beta/m; c0 <- 1/m
  # Envelope: (c0-a*z-b*z^3)^2+c0^2 <= 4*c0^2+3*a^2*z^2+3*b^2*z^6.
  w <- c(4*c0^2,3*a^2,45*b^2)
  out <- numeric(n); filled <- 0L
  while(filled<n) {
    k <- max(32L,ceiling(2*(n-filled)))
    j <- sample.int(3L,k,replace=TRUE,prob=w)
    z <- sqrt(rchisq(k,df=c(1,3,7)[j]))*sample(c(-1,1),k,replace=TRUE)
    ratio <- ((c0-a*z-b*z^3)^2+c0^2)/(4*c0^2+3*a^2*z^2+3*b^2*z^6)
    z <- z[runif(k)<=ratio]
    take <- min(length(z),n-filled)
    if(take>0L) {out[filled+seq_len(take)] <- z[seq_len(take)]; filled <- filled+take}
  }
  mu+sigma*out
}
.absn_objective <- function(eta,x) {
  -mean(dABSN(x,eta[1],exp(eta[2]),eta[3],eta[4],log=TRUE))
}
.absn_gradient <- function(eta,x) {
  sigma <- exp(eta[2]); a <- eta[3]; b <- eta[4]; z <- (x-eta[1])/sigma
  h <- 1-a*z-b*z^3; D <- h^2+1; C <- 2+(a+3*b)^2+6*b^2
  s <- -z-2*h*(a+3*b*z^2)/D
  c(mean(s)/sigma,1+mean(z*s),mean(2*z*h/D)+(2*a+6*b)/C,
    mean(2*z^3*h/D)+(6*a+30*b)/C)
}
# Interior local maximum selection; no global optimum guarantee.
fitABSN_mle <- function(x, seed = 2026L, n_screen = 24L,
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
  nm <- c("mu","sigma","alpha","beta")
  lower <- c(min(y)-10, log(0.02), -50, -50)
  upper <- c(max(y)+10, log(50), 50, 50)
  objective <- function(e) .absn_objective(e, y)
  gradient <- function(e) .absn_gradient(e, y)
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
  fixed <- rbind(c(0,0,0,0), c(0,0,-1,0), c(0,0,1,0),
    c(0,log(.6),-3,0), c(0,log(.6),3,0),
    c(0,log(.6),0,-3), c(0,log(.6),0,3),
    c(0,log(.6),3,-1), c(0,log(.6),-3,1),
    c(0,log(.6),-3,-1), c(0,log(.6),3,1),
    c(0,log(.6),6,-2), c(0,log(.6),-6,2))
  k <- min(n_screen,nrow(fixed))
  starts[seq_len(k),] <- fixed[seq_len(k),,drop=FALSE]
  if(n_screen>k) for(i in seq.int(k+1L,n_screen)) {
    starts[i,] <- c(runif(1,-2,2),runif(1,log(.4),log(2)),
      sample(c(-1,1),2,replace=TRUE)*exp(runif(2,log(.1),log(30))))
  }
  # Audit against the nested ASN using its existing validated estimator.
  if(!exists("fitASN_mle",mode="function")) stop("Source R/distASN.R first.")
  nested <- fitASN_mle(x,seed=seed,n_screen=n_screen,n_final=n_final,verbose=FALSE)
  nested_ll <- sum(dnorm(x,mean(x),sqrt(mean((x-mean(x))^2)),log=TRUE))
  if(isTRUE(nested$accepted)) {
    p <- nested$coefficients
    e <- c((p[1]-center)/scale,log(p[2]/scale),p[3],0)
    nested_ll <- max(nested_ll,nested$logLik)
    starts <- rbind(starts,e,e+c(0,0,0,.1),e+c(0,0,0,-.1))
  }
  if(nrow(nested$attempts) && all(c("mu","sigma","alpha","logLik") %in% names(nested$attempts))) {
    aa <- nested$attempts
    aa <- aa[is.finite(aa$logLik)&is.finite(aa$mu)&is.finite(aa$sigma)&aa$sigma>0&is.finite(aa$alpha),,drop=FALSE]
    if(nrow(aa)) {
      nested_ll <- max(nested_ll,aa$logLik)
      starts <- rbind(starts,cbind((aa$mu-center)/scale,log(aa$sigma/scale),aa$alpha,0))
    }
  }
  starts <- unique(starts)
  ns <- nrow(starts)
  optimize <- function(e, maxit) tryCatch(
    optim(clip(e), objective, gradient, method="L-BFGS-B",
          lower=lower, upper=upper,
          control=list(maxit=maxit, factr=1e4, pgtol=1e-8)),
    error=function(e) NULL)
  screened <- lapply(seq_len(ns), function(i) {
    f <- optimize(starts[i,], 200L)
    if (verbose && (i %% 10L == 0L || i == ns))
      cat(sprintf("ABSN screen: %d/%d\n",i,ns))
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
    p <- setNames(c(center+scale*e[1],scale*exp(e[2]),e[3],e[4]),nm)
    g <- gradient(e)
    # Gradient in original parameters and data units.
    jac <- c(scale,p[2],1,1)
    g_orig <- g/jac
    ll <- -n*objective(e)-n*log(scale)
    out <- list(source=source, coefficients=p, logLik=ll,
                se=setNames(rep(NA_real_,4),nm), vcov=NULL,
                gradient_mean_max=max(abs(g)),
                gradient_original_mean_max=max(abs(g_orig)),
                near_computational_limit=any(e<=lower+1e-4 | e>=upper-1e-4),
                lambda_min=NA_real_, hessian_condition_number=NA_real_,
                convergence=f$convergence, valid=FALSE)
    if (out$near_computational_limit || max(abs(e[3:4])) < 1e-8 || !is.finite(ll) ||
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
      alpha=unname(f$coefficients[3]),beta=unname(f$coefficients[4]),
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
    attempts=attempts),class="fitABSN_mle"))
  logLik_valid <- vapply(checked[viable], function(f) f$logLik, numeric(1))
  best_index <- viable[which.max(logLik_valid)]
  best <- checked[[best_index]]
  best$accepted <- best$logLik >= nested_ll-1e-6
  best$reason <- "Interior stationary solution with positive definite information"
  if(!best$accepted) best$reason <- "Nested likelihood audit failed"
  best$nested_ASN_logLik <- nested_ll
  best$nested_ASN_fit <- nested
  best$n <- n
  best$attempts <- attempts
  best$higher_unvalidated <- any(!attempts$valid & attempts$logLik > best$logLik+1e-6)
  best$standardization <- c(center=center,scale=scale)
  best$bounds <- rbind(lower=lower,upper=upper)
  if (best$higher_unvalidated) warning("A higher likelihood candidate was not validated.")
  structure(best,class="fitABSN_mle")
}

#' @importFrom stats dnorm pnorm qnorm rnorm rchisq runif sd optim optimize uniroot integrate setNames
#' @export
#' @noRd
print.fitABSN_mle <- function(x, ...) {
  cat("Alpha-beta-skew-normal | ML multistart\n")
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
