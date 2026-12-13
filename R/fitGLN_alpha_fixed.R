# GL-Normal | Perfil de alpha: optimizacion RESTRINGIDA mu,sigma,beta.
# Independiente de GLF/GLB. Requiere utils_gln.R, gln.R, numDeriv.
# alpha fijo > -1; sigma>0 y beta>0. No modifica la muestra ni escribe archivos.
# El mayor logLik entre maximos interiores VALIDADOS se usa como aproximacion
# del perfil. El supremo global, inclusive en fronteras, no queda garantizado.

# Internal restricted fit: alpha fixed, optimize mu, sigma and beta.
#' @importFrom stats sd setNames rnorm optim
fitGLN_alpha_fixed <- function(x, alpha, seed=123L, warm_start=NULL,
                               n_screen=16L, n_final=5L,
                               screen_maxit=150L, final_maxit=650L,
                               rescue_top=5L, rescue_maxit=1000L,
                               gradient_tol=1e-5,
                               original_gradient_tol=1e-5,
                               beta_gradient_tol=1e-5,
                               near_bound_tol=1e-4,
                               verbose=FALSE) {
  if (!exists('log_dGLN',mode='function')) stop('Cargar R/utils_gln.R y R/gln.R')
  if (!requireNamespace('numDeriv',quietly=TRUE)) stop('Instalar paquete numDeriv')
  if (!is.numeric(x) || length(x)<5L || any(!is.finite(x)) || sd(x)<=0)
    stop('x debe contener al menos cinco datos finitos no constantes')
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=-1)
    stop('alpha fijo debe ser mayor que -1')
  n_screen <- as.integer(n_screen); n_final <- as.integer(n_final)
  rescue_top <- as.integer(rescue_top)
  if (any(!is.finite(c(n_screen,n_final,rescue_top))) ||
      any(c(n_screen,n_final,rescue_top)<1)) stop('Controles de busqueda invalidos')
  n <- length(x); mx <- mean(x); sx <- sd(x)
  names3 <- c('mu','sigma','beta')
  lower <- c(min(x)-8*sx, log(max(0.02*sx,1e-10)), log(1e-8))
  upper <- c(max(x)+8*sx, log(50*sx), log(100))
  decode <- function(z) setNames(c(z[1],exp(z[2]),exp(z[3])),names3)
  encode <- function(p) {
    if (!all(names3 %in% names(p))) stop('warm_start: mu,sigma,beta requeridos')
    p <- p[names3]
    if (any(!is.finite(p)) || p['sigma']<=0 || p['beta']<=0)
      stop('warm_start contiene parametros invalidos')
    unname(c(p['mu'],log(p['sigma']),log(p['beta'])))
  }
  clamp <- function(z) pmax(lower+1e-3,pmin(upper-1e-3,z))
  objective <- function(z) {
    p <- decode(z)
    ld <- tryCatch(suppressWarnings(log_dGLN(x,p[1],p[2],alpha,p[3])),
                   error=function(e) NULL)
    if (is.null(ld) || length(ld)!=n || any(!is.finite(ld))) return(1e30)
    -mean(ld)
  }
  grad <- function(z) numDeriv::grad(objective,z,method='Richardson')
  # Preservar estado RNG de la sesion.
  has_rng <- exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if (has_rng) old_rng <- get('.Random.seed',envir=.GlobalEnv)
  on.exit({
    if (has_rng) assign('.Random.seed',old_rng,envir=.GlobalEnv)
    else if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
      rm('.Random.seed',envir=.GlobalEnv)
  },add=TRUE)
  set.seed(as.integer(seed))

  starts <- list(clamp(c(mx,log(sx),log(1))),
                 clamp(c(mx,log(sx),log(15))),
                 clamp(c(mx,log(sx),log(30))))
  if (!is.null(warm_start)) {
    warm <- tryCatch(encode(warm_start),error=function(e) NULL)
    if (!is.null(warm)) starts <- c(list(clamp(warm)),starts)
  }
  beta_grid <- c(0.03,0.3,1,3,8,15,25,40,70)
  while(length(starts)<n_screen) {
    b <- beta_grid[(length(starts) %% length(beta_grid))+1L]
    z <- c(mx+rnorm(1,0,0.45*sx),log(sx)+rnorm(1,0,0.35),log(b))
    starts[[length(starts)+1L]] <- clamp(z)
  }
  starts <- starts[seq_len(n_screen)]
  candidates <- list()
  add <- function(z,stage,maxit,analytic=FALSE) {
    op <- tryCatch(suppressWarnings(optim(
      z,objective,gr=if(analytic) grad else NULL,
      method='L-BFGS-B',lower=lower,upper=upper,
      control=list(maxit=maxit,factr=if(analytic) 1e4 else 1e7,
                   pgtol=if(analytic) 1e-10 else 1e-8))),error=function(e) NULL)
    if (!is.null(op) && is.finite(op$value) && op$value<1e29)
      candidates[[length(candidates)+1L]] <<-
        list(z=op$par,logLik=-n*objective(op$par),source=stage,
             convergence=op$convergence)
    invisible(NULL)
  }
  for(i in seq_along(starts)) add(starts[[i]],paste0('screen_',i),screen_maxit)
  if (!length(candidates)) stop('No se obtuvieron candidatos finitos')
  ranked <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  distinct <- function(lst, cand, tolerance=0.05) {
    !length(lst) || !any(vapply(lst,function(a)
      max(abs(a$z-cand$z))<tolerance,logical(1)))
  }
  top <- list()
  for(cand in ranked) {
    if(distinct(top,cand)) top[[length(top)+1L]] <- cand
    if(length(top)>=n_final) break
  }
  for(i in seq_along(top)) add(top[[i]]$z,paste0('refine_',i),final_maxit)
  ranked <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  top <- list()
  for(cand in ranked) {
    if(distinct(top,cand,0.025)) top[[length(top)+1L]] <- cand
    if(length(top)>=rescue_top) break
  }
  for(i in seq_along(top)) {
    add(top[[i]]$z,paste0('rescue_',i),rescue_maxit,analytic=TRUE)
    if(verbose) cat(sprintf('  alpha=%g | rescue %d/%d\n',alpha,i,length(top)))
  }
  ranked <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  representative <- list()
  for(cand in ranked) {
    same <- length(representative) && any(vapply(representative,function(a)
      max(abs(a$z-cand$z))<0.01 && abs(a$logLik-cand$logLik)<1e-4,logical(1)))
    if(!same) representative[[length(representative)+1L]] <- cand
  }
  check <- function(cand) {
    z <- cand$z; p <- decode(z)
    g <- tryCatch(grad(z),error=function(e) rep(NA_real_,3))
    gorig <- g / c(1,p['sigma'],p['beta'])
    near <- any(z-lower<near_bound_tol | upper-z<near_bound_tol)
    maxeta <- if(all(is.finite(g))) max(abs(g)) else NA_real_
    maxorig <- if(all(is.finite(gorig))) max(abs(gorig)) else NA_real_
    beta_score <- unname(gorig[3])
    good <- is.finite(maxeta) && maxeta<gradient_tol &&
      is.finite(maxorig) && maxorig<original_gradient_tol &&
      is.finite(beta_score) && abs(beta_score)<beta_gradient_tol && !near
    lambda_min <- kappa <- NA_real_
    se <- setNames(rep(NA_real_,3),names3)
    if(good) {
      H <- tryCatch(numDeriv::hessian(objective,z,method='Richardson')*n,
                    error=function(e) NULL)
      if(!is.null(H) && all(is.finite(H))) {
        H <- (H+t(H))/2
        ev <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
        lambda_min <- min(ev)
        if(lambda_min>0) {
          kappa <- max(ev)/lambda_min
          Vi <- tryCatch(solve(H),error=function(e) NULL)
          if(!is.null(Vi)) {
            J <- diag(c(1,p['sigma'],p['beta']),3)
            vv <- diag(J%*%Vi%*%J)
            if(all(is.finite(vv)) && all(vv>0))
              se <- setNames(sqrt(vv),names3)
          }
        }
      }
    }
    valid <- good && is.finite(lambda_min) && lambda_min>0 &&
      all(is.finite(se)) && all(se>0)
    data.frame(source=cand$source,logLik=cand$logLik,
      mu=unname(p['mu']),sigma=unname(p['sigma']),alpha=alpha,
      beta=unname(p['beta']),se_mu=se['mu'],se_sigma=se['sigma'],
      se_beta=se['beta'],gradient_eta=maxeta,gradient_original=maxorig,
      gradient_beta=beta_score,lambda_min=lambda_min,kappa=kappa,
      near_limit=near,valid=valid,convergence=cand$convergence,
      row.names=NULL)
  }
  attempts <- do.call(rbind,lapply(representative,check))
  rownames(attempts) <- NULL
  ok <- attempts[attempts$valid,,drop=FALSE]
  if(!nrow(ok)) return(list(accepted=FALSE,alpha=alpha,
    reason='No hay maximo interior restringido validado',
    logLik=NA_real_,coefficients=c(mu=NA_real_,sigma=NA_real_,alpha=alpha,beta=NA_real_),
    se=c(mu=NA_real_,sigma=NA_real_,beta=NA_real_),attempts=attempts,
    best_finite_logLik=max(attempts$logLik),n=n))
  best <- ok[which.max(ok$logLik),,drop=FALSE]
  list(accepted=TRUE,alpha=alpha,reason='Validado',logLik=best$logLik,
    coefficients=c(mu=best$mu,sigma=best$sigma,alpha=alpha,beta=best$beta),
    se=c(mu=best$se_mu,sigma=best$se_sigma,beta=best$se_beta),
    selected_source=best$source,gradient_eta=best$gradient_eta,
    gradient_original=best$gradient_original,gradient_beta=best$gradient_beta,
    lambda_min=best$lambda_min,kappa=best$kappa,
    attempts=attempts,best_finite_logLik=max(attempts$logLik),n=n)
}
