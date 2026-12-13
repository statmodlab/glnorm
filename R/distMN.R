# Internal comparator module for glnorm.
# Two-component normal mixtures (HMN and MN). Positive scales and 0 < pi1 < 1.
# Fits use ordered means and computational constraints on weights and scales.
# mclust is an optional source of starting values.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# TWO-COMPONENT NORMAL MIXTURES (HMN AND MN)
# Distribution functions and constrained multistart EM/ML
# ============================================================

.mn_check <- function(pi1, mu1, mu2, sigma1, sigma2) {
  p <- c(pi1, mu1, mu2, sigma1, sigma2)
  if (length(p) != 5L || any(!is.finite(p)) ||
      pi1 <= 0 || pi1 >= 1 || sigma1 <= 0 || sigma2 <= 0)
    stop("Require 0 < pi1 < 1, finite means and positive scales.")
}

.mn_logadd <- function(a, b) {
  m <- pmax(a, b)
  out <- m
  i <- which(is.finite(m))
  out[i] <- m[i] + log1p(exp(pmin(a[i], b[i])-m[i]))
  out
}

dMN <- function(x, pi1, mu1, mu2, sigma1, sigma2, log=FALSE) {
  .mn_check(pi1, mu1, mu2, sigma1, sigma2)
  v <- .mn_logadd(log(pi1)+dnorm(x,mu1,sigma1,log=TRUE),
                  log1p(-pi1)+dnorm(x,mu2,sigma2,log=TRUE))
  if (log) v else exp(v)
}

dHMN <- function(x, pi1, mu1, mu2, sigma, log=FALSE) {
  dMN(x,pi1,mu1,mu2,sigma,sigma,log=log)
}

pMN <- function(q, pi1, mu1, mu2, sigma1, sigma2,
                lower.tail=TRUE, log.p=FALSE) {
  .mn_check(pi1,mu1,mu2,sigma1,sigma2)
  v <- .mn_logadd(
    log(pi1)+pnorm(q,mu1,sigma1,lower.tail=lower.tail,log.p=TRUE),
    log1p(-pi1)+pnorm(q,mu2,sigma2,lower.tail=lower.tail,log.p=TRUE))
  v <- pmin(v,0)
  if (log.p) v else exp(v)
}

pHMN <- function(q, pi1, mu1, mu2, sigma,
                 lower.tail=TRUE, log.p=FALSE) {
  pMN(q,pi1,mu1,mu2,sigma,sigma,lower.tail,log.p)
}

# Quantile bracket: the mixture quantile lies between the
# component quantiles at the same probability.
qMN <- function(p, pi1, mu1, mu2, sigma1, sigma2,
                lower.tail=TRUE, log.p=FALSE, tol=1e-10) {
  .mn_check(pi1,mu1,mu2,sigma1,sigma2)
  vapply(p,function(pr) {
    if (is.na(pr)) return(pr)
    if ((log.p && pr>0) || (!log.p && (pr<0 || pr>1)))
      return(NaN)
    lp <- if (log.p) pr else log(pr)
    if (lp == -Inf) return(if (lower.tail) -Inf else Inf)
    if (lp == 0) return(if (lower.tail) Inf else -Inf)
    # Use the smaller tail to avoid cancellation near 1.
    lt <- lower.tail
    if (lp > -log(2)) {
      lp <- log(-expm1(lp))
      lt <- !lt
    }
    b <- sort(c(qnorm(lp,mu1,sigma1,lower.tail=lt,log.p=TRUE),
                qnorm(lp,mu2,sigma2,lower.tail=lt,log.p=TRUE)))
    if (b[1]==b[2]) return(b[1])
    fun <- function(q) pMN(q,pi1,mu1,mu2,sigma1,sigma2,
                           lower.tail=lt,log.p=TRUE)-lp
    f <- vapply(b,fun,numeric(1))
    if (any(f==0)) return(b[which(f==0)[1]])
    if (sign(f[1])==sign(f[2])) return(b[which.min(abs(f))])
    uniroot(fun,b,f.lower=f[1],f.upper=f[2],tol=tol)$root
  },numeric(1))
}

qHMN <- function(p, pi1, mu1, mu2, sigma,
                 lower.tail=TRUE, log.p=FALSE, tol=1e-10) {
  qMN(p,pi1,mu1,mu2,sigma,sigma,lower.tail,log.p,tol)
}

rMN <- function(n, pi1, mu1, mu2, sigma1, sigma2) {
  .mn_check(pi1,mu1,mu2,sigma1,sigma2)
  j <- runif(n)<pi1
  rnorm(n,ifelse(j,mu1,mu2),ifelse(j,sigma1,sigma2))
}

rHMN <- function(n, pi1, mu1, mu2, sigma) {
  rMN(n,pi1,mu1,mu2,sigma,sigma)
}

# Internal representation: (pi1, mu1, mu2, sigma1, sigma2).
# Optimization: (logit(pi1), mu1, mu2, log(sigma1), [log(sigma2)]).
.mn_order <- function(p) {
  p <- unname(p)
  if (p[2]>p[3]) p <- c(1-p[1],p[3],p[2],p[5],p[4])
  p
}
.mn_encode <- function(p, equal) {
  c(qlogis(p[1]),p[2:3],log(p[4:(if (equal) 4L else 5L)]))
}
.mn_decode <- function(e, equal) {
  c(plogis(e[1]),e[2:3],exp(e[4]),exp(e[if (equal) 4L else 5L]))
}
.mn_parts <- function(e, x, equal) {
  p <- .mn_decode(e,equal)
  z1 <- (x-p[2])/p[4]
  z2 <- (x-p[3])/p[5]
  l1 <- log(p[1])+dnorm(z1,log=TRUE)-log(p[4])
  l2 <- log1p(-p[1])+dnorm(z2,log=TRUE)-log(p[5])
  ll <- .mn_logadd(l1,l2)
  list(p=p,z1=z1,z2=z2,ll=ll,w1=exp(l1-ll),w2=exp(l2-ll))
}
.mn_objective <- function(e, x, equal=FALSE) {
  -mean(.mn_parts(e,x,equal)$ll)
}
.mn_gradient <- function(e, x, equal=FALSE) {
  k <- .mn_parts(e,x,equal)
  g1 <- mean(k$w1*(k$z1^2-1))
  g2 <- mean(k$w2*(k$z2^2-1))
  -c(mean(k$w1)-k$p[1],mean(k$w1*k$z1)/k$p[4],
     mean(k$w2*k$z2)/k$p[5],if (equal) g1+g2 else c(g1,g2))
}

# Exact constrained M-step for a common scale floor and
# mixing proportions bounded away from zero and one.
.mn_mstep <- function(x,w1,w2,equal,sd_floor,pi_floor) {
  n1 <- sum(w1); n2 <- sum(w2)
  if (min(n1,n2)<=0 || any(!is.finite(c(n1,n2)))) return(NULL)
  p <- min(1-pi_floor,max(pi_floor,n1/length(x)))
  m1 <- sum(w1*x)/n1; m2 <- sum(w2*x)/n2
  v1 <- sum(w1*(x-m1)^2); v2 <- sum(w2*(x-m2)^2)
  s <- if (equal) rep(max(sd_floor,sqrt((v1+v2)/length(x))),2L) else
    pmax(sd_floor,sqrt(c(v1/n1,v2/n2)))
  .mn_order(c(p,m1,m2,s))
}

.mn_em <- function(p,x,equal,sd_floor,pi_floor,maxit,tol) {
  e <- .mn_encode(p,equal)
  old <- .mn_objective(e,x,equal)
  if (!is.finite(old)) return(NULL)
  conv <- 1L
  for (i in seq_len(maxit)) {
    k <- .mn_parts(e,x,equal)
    q <- .mn_mstep(x,k$w1,k$w2,equal,sd_floor,pi_floor)
    if (is.null(q)) break
    en <- .mn_encode(q,equal)
    new <- .mn_objective(en,x,equal)
    if (!is.finite(new) || new>old+1e-10) break
    delta <- abs(new-old)
    e <- en; old <- new
    if (delta<tol) {conv <- 0L; break}
  }
  list(par=e,value=old,convergence=conv)
}

.mn_fit <- function(x,equal,seed,n_screen,n_final,verbose,
                    sd_floor,pi_floor,gradient_tol,original_gradient_tol,
                    fit_HMN=NULL) {
  if (!requireNamespace("numDeriv",quietly=TRUE)) stop("Install numDeriv.")
  if (!is.numeric(x) || length(x)<6L || any(!is.finite(x)))
    stop("Supply at least six finite numeric observations.")
  if (length(unique(x))<3L || !is.finite(sd(x)) || sd(x)<=0)
    stop("Need at least three distinct observations and positive sample SD.")
  if (!is.finite(sd_floor) || sd_floor<=0 || sd_floor>=1 ||
      !is.finite(pi_floor) || pi_floor<=0 || pi_floor>=0.5)
    stop("Require 0 < sd_floor < 1 and 0 < pi_floor < 0.5.")
  if (length(n_screen)!=1L || !is.finite(n_screen) || n_screen<1 ||
      length(n_final)!=1L || !is.finite(n_final) || n_final<1)
    stop("Positive n_screen and n_final required.")
  n <- length(x); center <- mean(x); scale <- sd(x); y <- (x-center)/scale
  nm <- c("pi1","mu1","mu2",if (equal) "sigma" else c("sigma1","sigma2"))
  cls <- if (equal) "fitHMN_mle" else "fitMN_mle"
  model <- if (equal) "HMN" else "MN"
  kpar <- length(nm)
  if (!is.null(seed)) set.seed(seed)
  objective <- function(e) .mn_objective(e,y,equal)
  gradient <- function(e) .mn_gradient(e,y,equal)
  lower <- c(qlogis(pi_floor),-Inf,-Inf,rep(log(sd_floor),kpar-3L))
  upper <- c(qlogis(1-pi_floor),rep(Inf,kpar-1L))
  starts <- list()
  add <- function(p) {
    p <- .mn_order(p)
    p[1] <- min(1-pi_floor,max(pi_floor,p[1]))
    p[4:5] <- pmax(sd_floor,p[4:5])
    if (equal) p[5] <- p[4]
    if (all(is.finite(p))) starts[[length(starts)+1L]] <<- p
  }
  # Always preserve the feasible HMN fit as a reference for MN.
  nested <- NULL; nested_ll <- NA_real_
  if (!equal && !is.null(fit_HMN)) {
    if (!isTRUE(fit_HMN$accepted) || fit_HMN$n!=n)
      stop("Supply an accepted HMN fit to the same observations.")
    if (!isTRUE(all.equal(fit_HMN$sd_floor_relative,sd_floor)) ||
        !isTRUE(all.equal(fit_HMN$pi_floor,pi_floor)))
      stop("HMN and MN must use identical constraints.")
    th <- fit_HMN$coefficients
    nested_ll <- sum(dHMN(x,th[1],th[2],th[3],th[4],log=TRUE))
    if (abs(nested_ll-fit_HMN$logLik)>1e-6)
      stop("HMN fit is not consistent with the supplied data.")
    nested <- .mn_order(c(th[1],(th[2:3]-center)/scale,rep(th[4]/scale,2L)))
    add(nested)
  }
  # Existing mclust solution is used as a starting point when available.
  if (requireNamespace("mclust",quietly=TRUE)) {
    mc <- tryCatch(mclust::Mclust(y,G=2,modelNames=if (equal) "E" else "V",
                                  verbose=FALSE),error=function(e) NULL)
    if (!is.null(mc) && is.finite(mc$loglik)) {
      pp <- mc$parameters
      ss <- sqrt(pp$variance$sigmasq)
      add(c(pp$pro[1],pp$mean,rep(ss,length.out=2L)))
    }
  }
  # Deterministic quantile-split starts, followed by random soft partitions.
  for (prob in c(.2,.35,.5,.65,.8)) {
    cut <- unname(quantile(y,prob))
    w <- plogis((cut-y)/.15)
    p <- .mn_mstep(y,w,1-w,equal,sd_floor,pi_floor)
    if (!is.null(p)) add(p)
  }
  while (length(starts)<n_screen) {
    m <- sort(sample(y,2L,replace=FALSE))
    s <- exp(runif(2L,log(.15),log(1.5)))
    if (equal) s[2] <- s[1]
    add(c(runif(1,.1,.9),m,s))
  }
  # n_screen is a minimum: deterministic and nested starts are retained.
  screen <- lapply(seq_along(starts),function(i) {
    f <- .mn_em(starts[[i]],y,equal,sd_floor,pi_floor,150L,1e-9)
    if (verbose && (i%%10L==0L || i==length(starts)))
      cat(sprintf("%s screen: %d/%d\n",model,i,length(starts)))
    f
  })
  ok <- which(vapply(screen,function(f) !is.null(f)&&is.finite(f$value),logical(1)))
  ranked <- ok[order(vapply(screen[ok],function(f) f$value,numeric(1)))]
  # Remove nearly identical starts before refinement.
  chosen <- integer(0)
  for (i in ranked) {
    distinct <- !length(chosen) || all(vapply(screen[chosen],function(f)
      max(abs(f$par-screen[[i]]$par))>1e-3,logical(1)))
    if (distinct) chosen <- c(chosen,i)
    if (length(chosen)>=n_final) break
  }
  if (!is.null(nested) && 1L %in% ok) chosen <- unique(c(chosen,1L))
  candidates <- list()
  for (i in chosen) {
    p <- .mn_decode(screen[[i]]$par,equal)
    f <- .mn_em(p,y,equal,sd_floor,pi_floor,2000L,1e-12)
    if (is.null(f)) f <- screen[[i]]
    candidates[[paste0("EM_",i)]] <- f
    g <- tryCatch(optim(f$par,objective,gradient,method="L-BFGS-B",
                       lower=lower,upper=upper,
                       control=list(maxit=2000L,factr=1e3,pgtol=1e-10)),
                  error=function(e) NULL)
    if (!is.null(g) && is.finite(g$value)) candidates[[paste0("polish_",i)]] <- g
  }
  if (!is.null(nested)) {
    en <- .mn_encode(nested,equal)
    candidates[["HMN_reference"]] <- list(par=en,value=objective(en),convergence=NA_integer_)
  }
  validate <- function(f,source) {
    p <- .mn_order(.mn_decode(f$par,equal))
    e <- .mn_encode(p,equal)
    th <- setNames(c(p[1],center+scale*p[2:3],scale*p[4:(if (equal) 4L else 5L)]),nm)
    jac <- c(p[1]*(1-p[1]),scale,scale,th[4:kpar])
    g <- gradient(e); go <- g/jac
    ll <- -n*objective(e)-n*log(scale)
    out <- list(source=source,coefficients=th,logLik=ll,
                se=setNames(rep(NA_real_,kpar),nm),vcov=NULL,
                gradient_mean_max=max(abs(g)),gradient_original_mean_max=max(abs(go)),
                near_computational_limit=any(e<=lower+1e-5 | e>=upper-1e-5),
                lambda_min=NA_real_,hessian_condition_number=NA_real_,
                convergence=f$convergence,valid=FALSE)
    if (out$near_computational_limit || !is.finite(ll) ||
        any(!is.finite(g)) || any(!is.finite(go)) ||
        p[3]-p[2]<=1e-6 || max(abs(g))>=gradient_tol ||
        max(abs(go))>=original_gradient_tol) return(out)
    H <- tryCatch(n*numDeriv::jacobian(gradient,e),error=function(e) NULL)
    if (is.null(H)||any(!is.finite(H))) return(out)
    H <- (H+t(H))/2
    ev <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
    out$lambda_min <- min(ev)
    if (min(ev)<=1e-8) return(out)
    out$hessian_condition_number <- max(ev)/min(ev)
    V <- tryCatch(diag(jac)%*%solve(H)%*%diag(jac),error=function(e) NULL)
    if (is.null(V)||any(!is.finite(V))||any(diag(V)<=0)) return(out)
    dimnames(V) <- list(nm,nm)
    out$vcov <- V; out$se <- setNames(sqrt(diag(V)),nm); out$valid <- TRUE
    out
  }
  checked <- Map(validate,candidates,names(candidates))
  attempts <- if(length(checked)) do.call(rbind,lapply(checked,function(f) {
    data.frame(source=f$source,logLik=f$logLik,as.list(f$coefficients),
      gradient_mean_max=f$gradient_mean_max,
      gradient_original_mean_max=f$gradient_original_mean_max,
      lambda_min=f$lambda_min,hessian_condition_number=f$hessian_condition_number,
      near_computational_limit=f$near_computational_limit,
      convergence=f$convergence,valid=f$valid,check.names=FALSE)
  })) else data.frame()
  if(nrow(attempts)) {attempts <- attempts[order(-attempts$logLik),,drop=FALSE];rownames(attempts)<-NULL}
  viable <- which(vapply(checked,function(f) f$valid,logical(1)))
  best_feasible <- if(nrow(attempts)) attempts$logLik[1] else NA_real_
  meta <- list(n=n,attempts=attempts,sd_floor_relative=sd_floor,
               sd_floor_absolute=sd_floor*scale,pi_floor=pi_floor,
               standardization=c(center=center,scale=scale),
               nested_reference_logLik=nested_ll,best_candidate_logLik=best_feasible)
  reject <- function(reason) structure(c(list(accepted=FALSE,reason=reason,
    coefficients=setNames(rep(NA_real_,kpar),nm),se=setNames(rep(NA_real_,kpar),nm),
    vcov=NULL,logLik=NA_real_),meta),class=cls)
  if (!length(viable)) return(reject("No validated interior maximum"))
  ll_valid <- vapply(checked[viable],function(f) f$logLik,numeric(1))
  best <- checked[[viable[which.max(ll_valid)]]]
  if (is.finite(nested_ll) && best$logLik<nested_ll-1e-6)
    return(reject("No validated MN maximum matching the feasible HMN likelihood"))
  best$accepted <- TRUE
  best$reason <- "Interior stationary solution with positive definite information"
  best$higher_unvalidated <- any(!attempts$valid & attempts$logLik>best$logLik+1e-6)
  if (best$higher_unvalidated) warning(model,": a higher likelihood candidate was not validated.")
  structure(c(best,meta),class=cls)
}

fitHMN_mle <- function(x,seed=2026L,n_screen=24L,n_final=8L,verbose=FALSE,
                       sd_floor=.05,pi_floor=1e-4,gradient_tol=1e-5,
                       original_gradient_tol=1e-5) {
  .mn_fit(x,TRUE,seed,n_screen,n_final,verbose,sd_floor,pi_floor,
          gradient_tol,original_gradient_tol)
}

fitMN_mle <- function(x,seed=2026L,n_screen=24L,n_final=8L,verbose=FALSE,
                      sd_floor=.05,pi_floor=1e-4,gradient_tol=1e-5,
                      original_gradient_tol=1e-5,fit_HMN=NULL) {
  if (is.null(fit_HMN)) fit_HMN <- fitHMN_mle(x,seed,n_screen,n_final,verbose,
                          sd_floor,pi_floor,gradient_tol,original_gradient_tol)
  if (!isTRUE(fit_HMN$accepted)) {
    warning("HMN not accepted; MN will be fitted without nested audit.")
    fit_HMN <- NULL
  }
  .mn_fit(x,FALSE,seed,n_screen,n_final,verbose,sd_floor,pi_floor,
          gradient_tol,original_gradient_tol,fit_HMN)
}

.mn_print <- function(x,label) {
  cat(label,"| constrained ML multistart\n")
  cat("Status:",if(isTRUE(x$accepted)) "accepted" else "not accepted","\n")
  if (!isTRUE(x$accepted)) {cat("Reason:",x$reason,"\n");return(invisible(x))}
  print(data.frame(estimate=x$coefficients,se=x$se),digits=7)
  cat(sprintf("logLik = %.8f | n = %d\n",x$logLik,x$n))
  cat(sprintf("Maximum mean gradient (eta) = %.3g\n",x$gradient_mean_max))
  cat(sprintf("Maximum mean gradient (original) = %.3g\n",x$gradient_original_mean_max))
  cat(sprintf("Hessian condition number = %.4g\n",x$hessian_condition_number))
  cat(sprintf("SD floor = %.6g | mixing weight floor = %.6g\n",x$sd_floor_absolute,x$pi_floor))
  if(isTRUE(x$higher_unvalidated)) cat("Higher unvalidated candidate exists.\n")
  invisible(x)
}
#' @importFrom stats dnorm pnorm qnorm rnorm runif sd optim uniroot quantile plogis qlogis setNames
#' @export
#' @noRd
print.fitHMN_mle <- function(x,...) .mn_print(x,"Homoscedastic normal mixture")
#' @export
#' @noRd
print.fitMN_mle <- function(x,...) .mn_print(x,"Heteroscedastic normal mixture")
