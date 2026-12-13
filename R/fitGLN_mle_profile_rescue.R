# GL-Normal: validacion y rescate del ML mediante perfiles de alpha.
# Requiere: utils_gln.R, gln.R, fitGLN_mle.R (version score),
# fitGLN_alpha_fixed.R y numDeriv. No usa parametros verdaderos.
# NO garantiza un maximo global, ni resuelve por si solo supremos de frontera.
# Internal profile-based audit and unrestricted numerical rescue.
#' @importFrom stats sd setNames pnorm dnorm optim
#' @importFrom utils head flush.console
fitGLN_mle_profile_rescue <- function(x, seed=123L,
    alpha_grid=c(0,1,2,5,8,12,18,25,35,45,55,75,120),
    max_profile_starts=8L,
    full_control=list(n_screen=24L,n_final=8L,screen_maxit=180L,
      final_maxit=1200L,polish_maxit=800L,rescue_top=8L,
      rescue_maxit=1800L,gradient_tol=1e-5,
      original_gradient_tol=1e-5,beta_gradient_tol=1e-5,verbose=FALSE),
    fixed_control=list(n_screen=12L,n_final=4L,screen_maxit=120L,
      final_maxit=550L,rescue_top=4L,rescue_maxit=900L,
      gradient_tol=1e-5,original_gradient_tol=1e-5,
      beta_gradient_tol=1e-5,verbose=FALSE),
    gradient_tol=1e-5, original_gradient_tol=1e-5,
    direction_step=0.01, ll_tolerance=1e-5, verbose=TRUE) {
  if (!exists('fitGLN_mle',mode='function') ||
      !exists('fitGLN_alpha_fixed',mode='function'))
    stop('Cargar fitGLN_mle.R y fitGLN_alpha_fixed.R antes de llamar.')
  if (!requireNamespace('numDeriv',quietly=TRUE)) stop('Instalar numDeriv.')
  if (!is.numeric(x) || length(x)<5L || any(!is.finite(x)) || sd(x)<=0)
    stop('Se requiere una muestra finita no constante de n>=5.')
  if (!length(alpha_grid) || any(!is.finite(alpha_grid)) || any(alpha_grid<=-1))
    stop('alpha_grid debe contener valores finitos > -1.')
  alpha_grid <- sort(unique(as.numeric(alpha_grid)))
  n <- length(x)
  nm <- c('mu','sigma','alpha','beta')
  safe <- function(fun,args) tryCatch(do.call(fun,args),error=function(e)
    list(accepted=FALSE,reason=conditionMessage(e)))
  dec <- function(z) setNames(c(z[1],exp(z[2]),expm1(z[3]),exp(z[4])),nm)
  enc <- function(p) {
    p <- p[nm]
    if (any(!is.finite(p)) || p['sigma']<=0 || p['alpha']<=-1 || p['beta']<=0)
      stop('Inicio invalido.')
    unname(c(p['mu'],log(p['sigma']),log1p(p['alpha']),log(p['beta'])))
  }
  obj <- function(z) {
    p <- dec(z)
    if (any(!is.finite(p)) || p['sigma']<=0 || p['alpha']<=-1 || p['beta']<=0)
      return(1e30)
    ld <- tryCatch(suppressWarnings(log_dGLN(x,p[1],p[2],p[3],p[4])),
                   error=function(e) NULL)
    if (is.null(ld) || length(ld)!=n || any(!is.finite(ld))) return(1e30)
    -sum(ld)
  }
  score <- function(z) {
    p <- dec(z)
    if (any(!is.finite(p)) || p['sigma']<=0 || p['alpha']<=-1 || p['beta']<=0)
      return(rep(NA_real_,4L))
    zz <- (x-p['mu'])/p['sigma']
    lu <- pnorm(zz,log.p=TRUE)
    u <- exp(lu)
    lr <- dnorm(zz,log=TRUE)
    r <- exp(lr)
    ru <- exp(lr-lu)
    w <- exp(gln_logWexp(lu+p['alpha']*u+p['beta']))
    cval <- exp(gln_logWexp(p['alpha']+p['beta']))
    invsq <- 1/(1+w)^2
    rA <- p['alpha']*r*invsq-ru*w*(2+w)*invsq+p['alpha']*r/(1+p['alpha']*u)
    S <- cbind(mu=(zz-rA)/p['sigma'],
       sigma=(zz^2-1-zz*rA)/p['sigma'],
       alpha=u*invsq+u/(1+p['alpha']*u)-1/(1+cval),
       beta=invsq-1/(1+cval))
    if (any(!is.finite(S))) return(rep(NA_real_,4L))
    unname(-colSums(S)*c(1,p['sigma'],1+p['alpha'],p['beta']))
  }
  validate <- function(z, label) {
    p <- dec(z); LL <- -obj(z)
    ans <- list(source=label,coefficients=p,logLik=LL,
      valid=FALSE,reason='no validado',se=setNames(rep(NA_real_,4),nm),
      gradient_eta=NA_real_,gradient_original=NA_real_,
      lambda_min=NA_real_,kappa=NA_real_,direction_ok=FALSE)
    if (!is.finite(LL) || LL < -1e29) {
      ans$reason <- 'logLik no finita';return(ans)
    }
    g <- score(z)
    if (any(!is.finite(g))) {ans$reason <- 'score no finito';return(ans)}
    go <- g/c(1,p['sigma'],1+p['alpha'],p['beta'])
    ans$gradient_eta <- max(abs(g))/n
    ans$gradient_original <- max(abs(go))/n
    if (ans$gradient_eta>=gradient_tol || ans$gradient_original>=original_gradient_tol) {
      ans$reason <- 'gradiente excesivo';return(ans)
    }
    H <- tryCatch(numDeriv::jacobian(score,z,method='Richardson'),
                  error=function(e) NULL)
    if (is.null(H) || any(!is.finite(H))) {ans$reason <- 'H no finita';return(ans)}
    H <- (H+t(H))/2
    eg <- eigen(H,symmetric=TRUE)
    ans$lambda_min <- min(eg$values)
    if (ans$lambda_min<=1e-8) {ans$reason <- 'Hessian score no PD';return(ans)}
    ans$kappa <- max(eg$values)/ans$lambda_min
    # Chequeo de curvatura en las cuatro direcciones principales.
    # Para pasos pequenos, la variacion lineal por score puede ser no nula:
    # permitir el efecto lineal mas un margen numerico diminuto.
    for (j in seq_len(4L)) {
      v <- eg$vectors[,j]
      for (sgn in c(-1,1)) {
        t <- sgn*direction_step
        ll_new <- -obj(z+t*v)
        delta <- ll_new-LL
        if (!is.finite(delta) || delta > 1e-6 + abs(sum(g*v))*abs(t)*1.1) {
          ans$reason <- 'perturbacion mejora logLik';return(ans)
        }
      }
    }
    ans$direction_ok <- TRUE
    Vi <- tryCatch(solve(H),error=function(e) NULL)
    if (is.null(Vi)) {ans$reason <- 'H singular';return(ans)}
    J <- diag(c(1,p['sigma'],1+p['alpha'],p['beta']))
    vv <- diag(J%*%Vi%*%J)
    if (any(!is.finite(vv)) || any(vv<=0)) {
      ans$reason <- 'varianzas invalidas';return(ans)
    }
    ans$se <- setNames(sqrt(vv),nm)
    ans$valid <- TRUE;ans$reason <- 'interior validado'
    ans
  }
  polish <- function(p,label) {
    z <- tryCatch(enc(p),error=function(e) NULL)
    if (is.null(z)) return(NULL)
    sols <- list(z)
    for (i in 1:2) {
      o <- tryCatch(suppressWarnings(optim(z,obj,gr=score,method='BFGS',
              control=list(maxit=1600L,reltol=1e-13))),error=function(e) NULL)
      if (is.null(o) || !is.finite(o$value) || o$value>obj(z)+1e-8) break
      z <- o$par
      sols[[length(sols)+1L]] <- z
    }
    checks <- lapply(sols,function(q) validate(q,label))
    good <- which(vapply(checks,`[[`,logical(1),'valid'))
    if (length(good))
      return(checks[[good[which.max(vapply(checks[good],`[[`,numeric(1),'logLik'))]]])
    checks[[which.max(vapply(checks,`[[`,numeric(1),'logLik'))]]
  }
  full <- safe(fitGLN_mle,c(list(x=x,seed=seed),full_control))
  if (verbose) cat(sprintf('MLE simultaneo: %s | LL=%s\n',
    if(isTRUE(full$accepted)) 'OK' else 'FAIL',
    if(isTRUE(full$accepted)) sprintf('%.8f',full$logLik) else 'NA'))
  fits <- vector('list',length(alpha_grid))
  records <- vector('list',length(alpha_grid))
  warm <- NULL
  for (i in seq_along(alpha_grid)) {
    f <- safe(fitGLN_alpha_fixed,c(list(x=x,alpha=alpha_grid[i],
              seed=as.integer(seed+700000L+i),warm_start=warm),fixed_control))
    fits[[i]] <- f
    ok <- isTRUE(f$accepted)
    if (ok) warm <- f$coefficients
    records[[i]] <- data.frame(alpha=alpha_grid[i], accepted=ok,
       logLik=if(ok) f$logLik else NA_real_,
       best_finite=if(!is.null(f$best_finite_logLik)) f$best_finite_logLik else NA_real_)
    if (verbose) {
      cat(sprintf('Perfil %2d/%2d alpha=%8.2f | %-4s | LL=%s\n',i,length(fits),
        alpha_grid[i],if(ok) 'OK' else 'FAIL',
        if(ok) sprintf('%.8f',f$logLik) else 'NA'))
      flush.console()
    }
  }
  profile <- do.call(rbind,records)
  good <- which(vapply(fits,function(f) isTRUE(f$accepted),logical(1L)))
  good <- good[order(vapply(fits[good],`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  good <- head(good,as.integer(max_profile_starts))
  starts <- list(); labels <- character()
  if (isTRUE(full$accepted)) {
    starts[[length(starts)+1L]] <- full$coefficients
    labels <- c(labels,'MLE_original')
  }
  for (i in good) {
    starts[[length(starts)+1L]] <- fits[[i]]$coefficients
    labels <- c(labels,sprintf('perfil_%.3f',alpha_grid[i]))
  }
  if (!length(starts)) stop('No hay candidatos para rescate.')
  refined <- lapply(seq_along(starts),function(i) {
    f <- polish(starts[[i]],labels[i])
    if (verbose) cat(sprintf('Pulido %-14s | %-4s | alpha=%9.4f LL=%11.6f | %s\n',
      labels[i], if(isTRUE(f$valid)) 'OK' else 'FAIL',
      f$coefficients['alpha'],f$logLik,f$reason))
    f
  })
  v <- which(vapply(refined,function(f) isTRUE(f$valid),logical(1L)))
  selected <- if (length(v)) refined[[v[which.max(vapply(refined[v],`[[`,numeric(1),'logLik'))]]] else NULL
  ll_prof <- if(length(good)) max(profile$logLik,na.rm=TRUE) else NA_real_
  ordering_ok <- !is.null(selected) && is.finite(ll_prof) &&
    selected$logLik >= ll_prof-ll_tolerance
  accepted <- !is.null(selected) && ordering_ok
  list(accepted=accepted,reason=if(accepted) 'Maximo local validado; domina malla restringida'
        else 'No se ha validado maximo interior dominante',
    coefficients=if(accepted) selected$coefficients else setNames(rep(NA_real_,4),nm),
    se=if(accepted) selected$se else setNames(rep(NA_real_,4),nm),
    logLik=if(accepted) selected$logLik else NA_real_,
    gradient_mean_max=if(accepted) selected$gradient_eta else NA_real_,
    gradient_original_mean_max=if(accepted) selected$gradient_original else NA_real_,
    hessian_condition_number=if(accepted) selected$kappa else NA_real_,
    lambda_min=if(accepted) selected$lambda_min else NA_real_,
    original=full, profile=profile, profile_fits=fits,
    refined=refined, selected=selected,
    max_profile_logLik=ll_prof,ordering_ok=ordering_ok,n=n)
}
