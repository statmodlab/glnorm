# Internal comparator module for glnorm.
# Asymmetric bimodal power-normal (ABPN). Positive scale and alpha; real mu and beta.
# A location cusp can make ordinary Wald standard errors unavailable.
# Distribution functions and fitting routines are not exported.
# Public access to fitted comparators is via compareGLNmodels().

# ============================================================
# ASYMMETRIC BIMODAL POWER-NORMAL (Bolfarine et al., 2017)
# Equation (19), with the location-scale Jacobian 1/sigma.
# Scalar parameters; vector x, q, p. No external dependencies.
# ============================================================
.abpn_check <- function(mu,sigma,alpha,beta) {
  stopifnot(all(lengths(list(mu,sigma,alpha,beta))==1L),
    all(is.finite(c(mu,sigma,alpha,beta))),sigma>0,alpha>0)
}
.abpn_logden <- function(a) log(-expm1(-a*log(2)))
dABPN <- function(x,mu=0,sigma=1,alpha=1,beta=0,log=FALSE) {
  .abpn_check(mu,sigma,alpha,beta)
  z <- (x-mu)/sigma; out <- z; i <- is.finite(z); t <- z[i]
  out[i] <- log(alpha)-.abpn_logden(alpha)-log(sigma)+
    dnorm(t,log=TRUE)+(alpha-1)*pnorm(abs(t),log.p=TRUE)+
    pnorm(beta*t,log.p=TRUE)
  out[is.infinite(z)] <- -Inf
  if(log) out else exp(out)
}
# R=|Z| has survival (1-Phi(r)^alpha)/(1-2^(-alpha)).
.abpn_radial_logS <- function(r,a) {
  ln <- pnorm(r,lower.tail=FALSE,log.p=TRUE)
  lp <- pnorm(r,log.p=TRUE)
  out <- log(-expm1(a*lp))-.abpn_logden(a)
  tiny <- (log(a)+ln < -32) & (ln < -32)
  out[tiny] <- log(a)+ln[tiny]-.abpn_logden(a)
  out[r==0] <- 0
  pmin(0,out)
}
# Invert radial survival in log-probability units.
.abpn_radial_qS <- function(ls,a) {
  ld <- .abpn_logden(a); lt <- ls+ld
  lp <- log1p(-exp(lt))/a
  lq <- log(-expm1(lp))
  tiny <- lt < -32 & lt-log(a) < -32
  lq[tiny] <- lt[tiny]-log(a)
  out <- pmax(0,qnorm(lq,lower.tail=FALSE,log.p=TRUE))
  out[ls==0] <- 0; out
}
# Stable log-integrals on either half-line. The radial signed
# density is strictly log-concave for every alpha>0 on r>=0.
# Center quadrature at its constrained mode; use a rational map
# for long or infinite integration intervals.
.abpn_logadd <- function(x,y) {
  m <- max(x,y); if(m == -Inf) return(m)
  m+log(exp(x-m)+exp(y-m))
}
.abpn_log_integral <- function(lo,hi,a,b) {
  if(lo>=hi) return(-Inf)
  ld <- function(r) dABPN(r,alpha=a,beta=b,log=TRUE)
  deriv <- function(r) {
    w <- exp(dnorm(r,log=TRUE)-pnorm(r,log.p=TRUE))
    v <- exp(dnorm(b*r,log=TRUE)-pnorm(b*r,log.p=TRUE))
    -r+(a-1)*w+b*v
  }
  if(deriv(lo)<=0) m <- lo else if(is.finite(hi)&&deriv(hi)>=0) m <- hi else {
    up <- if(is.finite(hi)) hi else max(lo+1,2)
    for(i in seq_len(100L)) {if(deriv(up)<=0) break; up <- up*2}
    m <- uniroot(deriv,c(lo,up),tol=1e-10)$root
  }
  lm <- ld(m)
  w <- exp(dnorm(m,log=TRUE)-pnorm(m,log.p=TRUE))
  v <- exp(dnorm(b*m,log=TRUE)-pnorm(b*m,log.p=TRUE))
  curvature <- 1+(a-1)*w*(m+w)+b^2*v*(b*m+v)
  sc <- max(1,sqrt(max(0,curvature)),abs(deriv(m)))
  side <- function(sign,dist) {
    if(dist<=0) return(0)
    lim <- sc*dist
    if(lim<=1) return(integrate(function(t) exp(ld(m+sign*t/sc)-lm),
      0,lim,rel.tol=1e-9,abs.tol=0,subdivisions=1000L)$value)
    up <- if(is.infinite(lim)) 1 else 1-1/(1+lim)
    fun <- function(u) {
      t <- u/(1-u)
      exp(ld(m+sign*t/sc)-lm-2*log1p(-u))
    }
    integrate(fun,0,up,rel.tol=1e-9,abs.tol=0,subdivisions=1000L)$value
  }
  lm+log(side(-1,m-lo)+side(1,hi-m))-log(sc)
}
.abpn_logtail <- function(r,a,b) {
  if(r==Inf) return(-Inf)
  if(b==0) return(.abpn_radial_logS(r,a)-log(2))
  .abpn_log_integral(r,Inf,a,b)
}
.abpn_logsegment <- function(r,a,b) .abpn_log_integral(0,r,a,b)
pABPN <- function(q,mu=0,sigma=1,alpha=1,beta=0,
                  lower.tail=TRUE,log.p=FALSE) {
  .abpn_check(mu,sigma,alpha,beta)
  if(alpha==1 && beta==0) return(pnorm(q,mu,sigma,lower.tail,log.p))
  z <- (q-mu)/sigma
  if(!lower.tail) {z <- -z; beta <- -beta}
  out <- vapply(z,function(t) {
    if(is.na(t)) return(t)
    if(t==-Inf) return(-Inf)
    if(t==Inf) return(0)
    if(t<=0) return(min(0,.abpn_logtail(-t,alpha,-beta)))
    lr <- .abpn_logtail(t,alpha,beta)
    if(lr < -log(2)) return(log1p(-exp(lr)))
    # Avoid cancellation when the desired lower tail is tiny.
    min(0,.abpn_logadd(.abpn_logtail(0,alpha,-beta),
                       .abpn_logsegment(t,alpha,beta)))
  },numeric(1))
  if(log.p) out else exp(out)
}
qABPN <- function(p,mu=0,sigma=1,alpha=1,beta=0,
                  lower.tail=TRUE,log.p=FALSE) {
  .abpn_check(mu,sigma,alpha,beta)
  if(alpha==1 && beta==0) return(qnorm(p,mu,sigma,lower.tail,log.p))
  lp <- if(log.p) p else suppressWarnings(log(p))
  bad <- !is.na(p)&(if(log.p) p>0 else p<0|p>1)
  lp[bad] <- NaN; if(any(bad)) warning('NaNs produced')
  if(!lower.tail) beta <- -beta
  zz <- vapply(lp,function(l) {
    if(is.na(l)) return(l)
    if(l==-Inf) return(-Inf)
    if(l==0) return(Inf)
    # Always solve using the smaller probability.
    bb <- beta; reflect <- l > -log(2)
    if(reflect) {l <- log(-expm1(l)); bb <- -bb}
    fn <- function(z) pABPN(z,alpha=alpha,beta=bb,log.p=TRUE)-l
    lo <- -8; hi <- 8
    for(i in seq_len(100L)) {if(fn(lo)<=0) break; lo <- lo*2}
    for(i in seq_len(100L)) {if(fn(hi)>=0) break; hi <- hi*2}
    z <- uniroot(fn,c(lo,hi),tol=1e-10)$root
    if(reflect) -z else z
  },numeric(1))
  mu+sigma*(if(lower.tail) zz else -zz)
}
rABPN <- function(n,mu=0,sigma=1,alpha=1,beta=0) {
  .abpn_check(mu,sigma,alpha,beta)
  stopifnot(length(n)==1L,is.finite(n),n>=0,n==as.integer(n))
  r <- .abpn_radial_qS(log(runif(n)),alpha)
  mu+sigma*r*ifelse(runif(n)<pnorm(beta*r),1,-1)
}
# Negative mean log-likelihood, eta=(mu,log(sigma),log(alpha),beta).
.abpn_objective <- function(eta,x) {
  -mean(dABPN(x,eta[1],exp(eta[2]),exp(eta[3]),eta[4],log=TRUE))
}
.abpn_terms <- function(eta,x) {
  s <- exp(eta[2]); a <- exp(eta[3]); b <- eta[4]
  z <- (x-eta[1])/s; r <- abs(z)
  w <- exp(dnorm(r,log=TRUE)-pnorm(r,log.p=TRUE))
  v <- exp(dnorm(b*z,log=TRUE)-pnorm(b*z,log.p=TRUE))
  Lz <- -z+(a-1)*sign(z)*w+b*v
  La <- 1/a-log(2)*exp(-a*log(2))/(-expm1(-a*log(2)))+
    pnorm(r,log.p=TRUE)
  list(s=s,a=a,b=b,z=z,r=r,w=w,v=v,Lz=Lz,La=La)
}
.abpn_gradient <- function(eta,x) {
  with(.abpn_terms(eta,x),-colMeans(cbind(-Lz/s,-1-z*Lz,a*La,z*v)))
}
# Analytic negative TOTAL Hessian on smooth pieces. At a knot the
# location row/column is not valid; the tangent block (2:4) is.
.abpn_hessian <- function(eta,x) {
  with(.abpn_terms(eta,x),{
    vp <- -v*(b*z+v); wp <- -w*(r+w)
    Lzz <- -1+(a-1)*wp+b^2*vp
    Lzb <- v+b*z*vp
    Laa <- -1/a^2+log(2)^2*exp(-a*log(2))/(-expm1(-a*log(2)))^2
    H <- matrix(0,4,4)
    H[1,1] <- sum(Lzz/s^2)
    H[1,2] <- sum((z*Lzz+Lz)/s)
    H[2,2] <- sum(z^2*Lzz+z*Lz)
    H[1,3] <- sum(-a*sign(z)*w/s)
    H[2,3] <- sum(-a*r*w)
    H[1,4] <- sum(-Lzb/s)
    H[2,4] <- sum(-z*Lzb)
    H[3,3] <- sum(a*La+a^2*Laa)
    H[4,4] <- sum(z^2*vp)
    - (H+t(H)-diag(diag(H)))
  })
}
# One-sided derivatives of negative MEAN log-likelihood in mu.
.abpn_sides <- function(eta,x) {
  g <- .abpn_gradient(eta,x)[1]
  k <- sum(x==eta[1]); a <- exp(eta[3]); s <- exp(eta[2])
  jump <- (a-1)*sqrt(2/pi)*k/(length(x)*s)
  c(left=g+jump,right=g-jump)
}
fitABPN_mle <- function(x,seed=2026L,n_screen=24L,n_final=8L,
                        gradient_tol=1e-5,original_gradient_tol=1e-5,
                        verbose=FALSE) {
  stopifnot(is.numeric(x),is.null(dim(x)),length(x)>=5L,all(is.finite(x)),
    sd(x)>0,n_screen>=1,n_final>=1,gradient_tol>0,original_gradient_tol>0)
  x <- as.numeric(x); n <- length(x); center <- mean(x); scale <- sd(x)
  y <- (x-center)/scale; knots <- sort(unique(y))
  nm <- c('mu','sigma','alpha','beta')
  lower <- c(min(y)-10,log(.02),log(.001),-50)
  upper <- c(max(y)+10,log(50),log(10000),50)
  had <- exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if(had) old <- get('.Random.seed',envir=.GlobalEnv)
  on.exit(if(had) assign('.Random.seed',old,envir=.GlobalEnv) else
    if(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
      rm('.Random.seed',envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  objective <- function(e) .abpn_objective(e,y)
  gradient <- function(e) .abpn_gradient(e,y)
  clip <- function(e,lo=lower,hi=upper) pmax(lo,pmin(hi,e))
  opt <- function(e,lo=lower,hi=upper,maxit=1000L) tryCatch(
    optim(clip(e,lo,hi),objective,gradient,method='L-BFGS-B',lower=lo,
      upper=hi,control=list(maxit=maxit,factr=1e3,pgtol=1e-9)),
    error=function(e) NULL)
  # Deterministic starts plus random starts, including unimodal cases.
  starts <- rbind(c(0,0,0,0),as.matrix(expand.grid(mu=0,ls=c(-.6,0),
    la=log(c(.2,2,10)),b=c(-2,0,2))),
    cbind(runif(n_screen,-1,1),runif(n_screen,-1,.5),
      sample(log(c(.05,.2,.5,1,2,5,10,30,100)),n_screen,TRUE),
      sample(c(-10,-3,-1,0,1,3,10),n_screen,TRUE)))
  fits <- lapply(seq_len(nrow(starts)),function(i) opt(starts[i,],maxit=250L))
  good <- function(f) !is.null(f)&&is.finite(f$value)&&all(is.finite(f$par))
  fits <- Filter(good,fits)
  fits <- fits[order(vapply(fits,function(f) f$value,numeric(1)))]
  distinct <- list()
  for(f in fits) if(!length(distinct)||all(vapply(distinct,function(g)
    max(abs(f$par-g$par))>1e-3,logical(1)))) distinct[[length(distinct)+1L]] <- f
  candidates <- list()
  for(i in seq_len(min(n_final,length(distinct)))) {
    e <- distinct[[i]]$par
    f <- opt(e); if(good(f)) candidates[[paste0('smooth_',i)]] <- f
    # Polish inside the adjacent smooth interval(s), not across knots.
    e <- if(good(f)) f$par else e
    j <- findInterval(e[1],knots)
    for(k in unique(pmax(0L,pmin(length(knots),j+c(-1L,0L,1L))))){
      lo <- lower; hi <- upper
      if(k>0) lo[1] <- knots[k]+1e-10
      if(k<length(knots)) hi[1] <- knots[k+1L]-1e-10
      if(lo[1]>=hi[1]) next
      f <- opt(e,lo,hi)
      if(good(f)) candidates[[paste0('interval_',i,'_',k)]] <- f
    }
  }
  # At alpha>1 each data knot is an upward kink of log-likelihood,
  # so it cannot be a local maximum. For alpha<1 audit every knot.
  # Two conditional starts per knot: baseline and best screened fit.
  best_e <- if(length(fits)) fits[[1]]$par else c(0,0,0,0)
  for(j in seq_along(knots)) {
    m <- knots[j]; lo <- lower[2:4]; hi <- upper[2:4]; hi[2] <- 0
    fn <- function(t) objective(c(m,t)); gr <- function(t) gradient(c(m,t))[2:4]
    init <- rbind(c(0,log(.5),0),best_e[2:4])
    for(k in seq_len(nrow(init))) {
      f <- tryCatch(optim(clip(init[k,],lo,hi),fn,gr,method='L-BFGS-B',
        lower=lo,upper=hi,control=list(maxit=500L,factr=1e3,pgtol=1e-9)),
        error=function(e) NULL)
      if(good(f)) {f$par <- c(m,f$par); candidates[[paste0('knot_',j,'_',k)]] <- f}
    }
    if(verbose && (j%%50L==0L||j==length(knots)))
      cat(sprintf('ABPN knot audit: %d/%d\n',j,length(knots)))
  }
  # Preserve every screening candidate in the higher-likelihood audit.
  for(i in seq_along(fits)) candidates[[paste0('screen_',i)]] <- fits[[i]]
  validate <- function(f,source) {
    e <- f$par; th <- setNames(c(center+scale*e[1],scale*exp(e[2]),exp(e[3]),e[4]),nm)
    jac <- c(scale,th[2],th[3],1); g <- gradient(e); orig <- g/jac
    knot <- any(y==e[1]); sides <- .abpn_sides(e,y)
    # Use exact original observation at a knot, avoiding roundoff.
    if(knot) th[1] <- x[which(y==e[1])[1]]
    ll <- sum(dABPN(x,th[1],th[2],th[3],th[4],log=TRUE))
    out <- list(source=source,coefficients=th,logLik=ll,
      se=setNames(rep(NA_real_,4),nm),vcov=NULL,valid=FALSE,
      inference_status='unvalidated',knot=knot,
      left_derivative=unname(sides[1]),right_derivative=unname(sides[2]),
      gradient_mean_max=max(abs(g)),gradient_original_mean_max=max(abs(orig)),
      lambda_min=NA_real_,hessian_condition_number=NA_real_,
      near_computational_limit=any(e<=lower+1e-4|e>=upper-1e-4),
      convergence=f$convergence)
    if(out$near_computational_limit||!is.finite(ll)||any(!is.finite(g))) return(out)
    if(knot) {
      if(abs(e[3])<=1e-10) return(out) # joint second derivatives at knot not certified
      if(e[3]>=0||max(abs(g[2:4]))>=gradient_tol||
         max(abs(orig[2:4]))>=original_gradient_tol||
         sides[1]>= -gradient_tol||sides[2]<=gradient_tol||
         sides[1]/scale>= -original_gradient_tol||
         sides[2]/scale<=original_gradient_tol) return(out)
      H <- .abpn_hessian(e,y)[2:4,2:4,drop=FALSE]
      status <- 'nonregular_cusp'
    } else {
      # Do not mistake a nearly coincident knot for a smooth solution.
      if(min(abs(y-e[1]))<1e-8 && abs(e[3])>1e-10) return(out)
      if(max(abs(g))>=gradient_tol||max(abs(orig))>=original_gradient_tol) return(out)
      if(max(abs(e[3:4]))<1e-7) return(out) # normal singularity
      H <- .abpn_hessian(e,y); status <- 'smooth'
    }
    if(any(!is.finite(H))) return(out)
    ev <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
    out$lambda_min <- min(ev)
    if(min(ev)<=1e-8) return(out)
    out$hessian_condition_number <- max(ev)/min(ev)
    if(status=='smooth') {
      V <- tryCatch(diag(jac)%*%solve(H)%*%diag(jac),error=function(e) NULL)
      if(is.null(V)||any(!is.finite(V))||any(diag(V)<=0)) return(out)
      dimnames(V) <- list(nm,nm); out$vcov <- V
      out$se <- setNames(sqrt(diag(V)),nm)
    } else {
      out$gradient_mean_max <- max(abs(g[2:4]))
      out$gradient_original_mean_max <- max(abs(orig[2:4]))
    }
    out$valid <- TRUE; out$inference_status <- status; out
  }
  checked <- Map(validate,candidates,names(candidates))
  attempts <- if(length(checked)) do.call(rbind,lapply(checked,function(f)
    data.frame(source=f$source,logLik=f$logLik,mu=f$coefficients[1],
      sigma=f$coefficients[2],alpha=f$coefficients[3],beta=f$coefficients[4],
      gradient_mean_max=f$gradient_mean_max,
      gradient_original_mean_max=f$gradient_original_mean_max,
      left_derivative=f$left_derivative,right_derivative=f$right_derivative,
      lambda_min=f$lambda_min,hessian_condition_number=f$hessian_condition_number,
      near_computational_limit=f$near_computational_limit,
      convergence=f$convergence,inference_status=f$inference_status,
      valid=f$valid))) else data.frame()
  if(nrow(attempts)) {attempts <- attempts[order(-attempts$logLik),,drop=FALSE]; rownames(attempts)<-NULL}
  normal_ll <- sum(dnorm(x,mean(x),sqrt(mean((x-mean(x))^2)),log=TRUE))
  viable <- which(vapply(checked,function(f) f$valid,logical(1)))
  if(!length(viable)) return(structure(list(accepted=FALSE,
    reason='No validated local maximum',coefficients=setNames(rep(NA_real_,4),nm),
    se=setNames(rep(NA_real_,4),nm),logLik=NA_real_,n=n,attempts=attempts,
    nested_normal_logLik=normal_ll),class='fitABPN_mle'))
  best <- checked[[viable[which.max(vapply(checked[viable],function(f) f$logLik,numeric(1)))]]]
  best$accepted <- best$logLik>=normal_ll-1e-6
  best$reason <- if(!best$accepted) 'Nested normal likelihood audit failed' else
    if(best$inference_status=='smooth') 'Validated smooth local maximum' else
      'Validated cusp local maximum; ordinary Wald SE unavailable'
  best$nested_normal_logLik <- normal_ll; best$n <- n; best$attempts <- attempts
  best$higher_unvalidated <- any(!attempts$valid & attempts$logLik>best$logLik+1e-6)
  best$standardization <- c(center=center,scale=scale)
  best$bounds <- rbind(lower=lower,upper=upper)
  if(best$higher_unvalidated) warning('A higher ABPN likelihood candidate was not validated.')
  structure(best,class='fitABPN_mle')
}
#' @importFrom stats dnorm pnorm qnorm runif sd optim uniroot integrate setNames
#' @export
#' @noRd
print.fitABPN_mle <- function(x,...) {
  cat('Asymmetric bimodal power-normal | ML multistart\n')
  cat('Status:',x$reason,'\n')
  if(isTRUE(x$accepted)) {
    print(data.frame(estimate=x$coefficients,se=x$se),digits=7)
    cat(sprintf('logLik = %.8f | n = %d\n',x$logLik,x$n))
    cat('Inference:',x$inference_status,'\n')
    cat('Higher unvalidated:',x$higher_unvalidated,'\n')
  }
  invisible(x)
}
