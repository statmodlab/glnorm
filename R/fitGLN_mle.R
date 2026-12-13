# GL-Normal: estimacion ML multistart, independiente de GLF/GLB.
# Requiere R/utils_gln.R, R/gln.R y numDeriv para Jacobiana del score.
# Dominio del ajuste: mu real, sigma>0, alpha>-1, beta>0.
# eta=(mu,log(sigma),log1p(alpha),log(beta)).
# Seleccion: mayor logLik entre candidatos numericamente estacionarios, interiores,
# con Hessiana de -logLik definida positiva y errores estandar finitos.
# No se asegura encontrar el maximo global; puede existir no identificabilidad.

#' Maximum likelihood fitting of the generalized Lambert-normal distribution
#'
#' Multi-start numerical maximization of the GLN log-likelihood, with
#' analytical score and numerical observed information in transformed coordinates.
#' @param x Numeric vector of at least five finite, nonconstant observations.
#' @param seed Seed for the randomized starting points. The caller's RNG state
#'   is restored after fitting.
#' @param n_screen,n_final Positive integer numbers of screening starts and
#'   distinct candidates retained for refinement and polishing, respectively.
#' @param screen_maxit,final_maxit,polish_maxit Positive iteration limits for
#'   the screening, refinement and polishing stages.
#' @param rescue_top,rescue_maxit Maximum number of distinct rescue starts and
#'   iteration limit for bounded analytical-score rescue.
#' @param gradient_tol,original_gradient_tol Positive tolerances for the
#'   maximum absolute mean negative log-likelihood gradient in transformed
#'   and original coordinates, respectively.
#' @param beta_gradient_tol Positive tolerance for the original beta gradient.
#' @param near_bound_tol Distance tolerance for computational bounds in
#'   transformed coordinates.
#' @param verbose Logical; report optimization progress.
#' @details The fitted domain is mu real, sigma positive, alpha greater than
#'   -1, and beta positive (narrower than the distribution functions' domain).
#'   Optimization uses (mu, log(sigma), log(1+alpha), log(beta)) with finite
#'   computational bounds. Candidates are screened, refined, polished and
#'   rescued using the analytical score. Acceptance requires interior
#'   stationarity, a positive-definite Hessian of the total negative
#'   log-likelihood and a directional curvature check. The selected candidate
#'   has the largest log-likelihood among validated candidates found. Neither
#'   global optimality nor identifiability is guaranteed. Standard errors use
#'   the inverse observed information and delta method; Wald inference can be
#'   unreliable near nonidentifiability or parameter boundaries.
#' @return An object of class \code{fitGLN_mle}. Existing fields include
#'   accepted, reason, coefficients, se, logLik, n and attempts (candidate
#'   diagnostics), with additional gradient and Hessian diagnostics for an
#'   accepted fit. The covariance matrix is stored in vcov and the sample in
#'   data. If no candidate passes validation, accepted is FALSE and estimates
#'   are missing; some numerical failures instead signal an error.
#' @seealso \code{\link{dGLN}}
#' @examples
#' \donttest{
#' set.seed(123)
#' x <- rGLN(500, alpha = 20, beta = 25)
#' fit <- fitGLN_mle(x, n_screen = 24L, n_final = 8L)
#' print(fit)
#' if (fit$accepted) summary(fit)
#' }
#' @importFrom stats sd setNames rnorm optim pnorm dnorm
#' @export
fitGLN_mle <- function(x, seed=20261120L,
                       n_screen=36L, n_final=10L,
                       screen_maxit=180L, final_maxit=1200L,
                       polish_maxit=800L, rescue_top=8L, rescue_maxit=1800L,
                       gradient_tol=1e-5, original_gradient_tol=1e-5,
                       beta_gradient_tol=1e-5,
                       near_bound_tol=1e-4, verbose=FALSE) {
  if (!exists('log_dGLN',mode='function'))
    stop("Cargar source('R/utils_gln.R') y source('R/gln.R').")
  if (!requireNamespace('numDeriv',quietly=TRUE))
    stop("Este estimador requiere install.packages('numDeriv').")
  if (!is.numeric(x) || length(x)<5L || any(!is.finite(x)))
    stop('x debe contener al menos 5 observaciones reales finitas.')
  if (!is.finite(sd(x)) || sd(x)<=0) stop('La desviacion estandar de x debe ser positiva.')
  if (length(seed)!=1L || !is.finite(seed)) stop('seed debe ser finita.')
  n_screen <- as.integer(n_screen); n_final <- as.integer(n_final)
  screen_maxit <- as.integer(screen_maxit); final_maxit <- as.integer(final_maxit)
  polish_maxit <- as.integer(polish_maxit)
  rescue_top <- as.integer(rescue_top); rescue_maxit <- as.integer(rescue_maxit)
  if (any(!is.finite(c(n_screen,n_final,screen_maxit,final_maxit,polish_maxit,rescue_top,rescue_maxit))) ||
      any(c(n_screen,n_final,screen_maxit,final_maxit,polish_maxit,rescue_top,rescue_maxit)<1))
    stop('Controles de iteracion y de inicios deben ser positivos.')
  if (!is.finite(gradient_tol) || gradient_tol<=0 ||
      !is.finite(original_gradient_tol) || original_gradient_tol<=0 ||
      !is.finite(beta_gradient_tol) || beta_gradient_tol<=0)
    stop('Las tolerancias de gradiente deben ser positivas.')

  n <- length(x); mx <- mean(x); sx <- sd(x)
  nm <- c('mu','sigma','alpha','beta')
  eta_names <- c('mu','log_sigma','log1p_alpha','log_beta')
  # Acotaciones COMPUTACIONALES, no restricciones teoricas del modelo.
  lower <- c(min(x)-8*sx, log(max(sx*0.02,1e-10)),log(1e-5),log(1e-8))
  upper <- c(max(x)+8*sx, log(sx*50),log(1001),log(100))
  decode <- function(z) {
    setNames(c(z[1],exp(z[2]),expm1(z[3]),exp(z[4])),nm)
  }
  encode <- function(p) {
    p <- setNames(as.numeric(p),nm)
    if (any(!is.finite(p)) || p['sigma']<=0 || p['alpha']<=-1 || p['beta']<=0)
      stop('Parametros iniciales invalidos.')
    c(p['mu'],log(p['sigma']),log1p(p['alpha']),log(p['beta']))
  }
  clamp <- function(z) pmin(pmax(z,lower+1e-3),upper-1e-3)
  objective <- function(z) {
    p <- decode(z)
    ld <- tryCatch(suppressWarnings(log_dGLN(x,p[1],p[2],p[3],p[4])),
                   error=function(e) NULL)
    if (is.null(ld) || length(ld)!=n || any(!is.finite(ld))) return(1e30)
    val <- -mean(ld)
    if (is.finite(val)) val else 1e30
  }
  # Preservar estado de generacion de numeros aleatorios del usuario.
  has_rng <- exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if (has_rng) old_rng <- get('.Random.seed',envir=.GlobalEnv)
  on.exit({
    if (has_rng) assign('.Random.seed',old_rng,envir=.GlobalEnv)
    else if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
      rm('.Random.seed',envir=.GlobalEnv)
  },add=TRUE)
  set.seed(as.integer(seed))

  # Inicios exploratorios: diversidad tanto basal como del generador.
  grid <- expand.grid(alpha=c(-.75,-.25,0,1,5,15,40,120),
                      beta=c(.1,.5,2,5,10,15,25,45),
                      KEEP.OUT.ATTRS=FALSE)
  grid <- grid[sample.int(nrow(grid)),,drop=FALSE]
  starts <- vector('list',n_screen)
  for (i in seq_len(n_screen)) {
    if (i==1L) {
      starts[[i]] <- clamp(encode(c(mx,sx,0,1)))
    } else if (i==2L) {
      starts[[i]] <- clamp(encode(c(mx,sx,15,15)))
    } else {
      gg <- grid[(i-3L) %% nrow(grid)+1L,,drop=FALSE]
      mu0 <- mx + rnorm(1,0,sx*.4)
      sg0 <- sx * exp(rnorm(1,0,.35))
      starts[[i]] <- clamp(encode(c(mu0,sg0,gg$alpha,gg$beta)))
    }
  }
  run_opt <- function(z,maxit,source) {
    op <- tryCatch(suppressWarnings(optim(z,objective,method='L-BFGS-B',
                   lower=lower,upper=upper,
                   control=list(maxit=maxit,factr=1e7,pgtol=1e-8))),
                   error=function(e) NULL)
    if (is.null(op) || !is.finite(op$value) || op$value>=1e29) return(NULL)
    list(z=op$par, logLik=-n*op$value, convergence=op$convergence,source=source)
  }
  candidates <- list()
  append_candidate <- function(z,maxit,source) {
    op <- run_opt(z,maxit,source)
    if (!is.null(op)) candidates[[length(candidates)+1L]] <<- op
  }
  for (i in seq_along(starts)) {
    append_candidate(starts[[i]],screen_maxit,paste0('screen_',i))
    if (verbose && (i%%10L==0L || i==n_screen))
      cat(sprintf('Screen: %d/%d\n',i,n_screen))
  }
  if (!length(candidates)) stop('No se obtuvieron candidatos numericos finitos.')
  screen <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  # Refinar mejores soluciones y algunas regiones diversas.
  seeds_refine <- list()
  for (cand in screen) {
    is_new <- !length(seeds_refine) ||
      !any(vapply(seeds_refine,function(q) max(abs(q$z-cand$z))<.1,logical(1)))
    if (is_new) seeds_refine[[length(seeds_refine)+1L]] <- cand
    if (length(seeds_refine)>=n_final) break
  }
  for (i in seq_along(seeds_refine))
    append_candidate(seeds_refine[[i]]$z,final_maxit,paste0('refine_',i))
  ranked <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  seeds_polish <- list()
  for (cand in ranked) {
    is_new <- !length(seeds_polish) ||
      !any(vapply(seeds_polish,function(q) max(abs(q$z-cand$z))<.04,logical(1)))
    if (is_new) seeds_polish[[length(seeds_polish)+1L]] <- cand
    if (length(seeds_polish)>=n_final) break
  }
  for (i in seq_along(seeds_polish))
    append_candidate(seeds_polish[[i]]$z,polish_maxit,paste0('polish_',i))

  # Rescate de los mejores candidatos, SIN filtrar previamente por gradiente.
  # L-BFGS-B con score analitico y BFGS interior opcional.
  # Conservamos resultados anteriores: un rescate nunca reemplaza un mejor punto.
  # Score analitico en coordenadas originales, calculado en forma estable.
  # El objetivo del optimizador es la log-verosimilitud NEGATIVA MEDIA.
  score_original <- function(z) {
    p <- decode(z)
    zz <- (x-p['mu'])/p['sigma']
    lu <- pnorm(zz,log.p=TRUE)
    u <- exp(lu)
    lr <- dnorm(zz,log=TRUE)
    r <- exp(lr)
    ru <- exp(lr-lu)
    w <- exp(gln_logWexp(lu+p['alpha']*u+p['beta']))
    cval <- exp(gln_logWexp(p['alpha']+p['beta']))
    invsq <- 1/(1+w)^2
    rA <- p['alpha']*r*invsq - ru*w*(2+w)*invsq +
          p['alpha']*r/(1+p['alpha']*u)
    S <- cbind(mu=(zz-rA)/p['sigma'],
               sigma=(zz^2-1-zz*rA)/p['sigma'],
               alpha=u*invsq+u/(1+p['alpha']*u)-1/(1+cval),
               beta=invsq-1/(1+cval))
    if (any(!is.finite(S))) return(rep(NA_real_,4L))
    unname(-colMeans(S))
  }
  gradient <- function(z) {
    p <- decode(z)
    unname(score_original(z)*c(1,p['sigma'],1+p['alpha'],p['beta']))
  }
  ranked_rescue <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  seeds_rescue <- list()
  for (cand in ranked_rescue) {
    distinct <- !length(seeds_rescue) ||
      !any(vapply(seeds_rescue,function(q) max(abs(q$z-cand$z))<.04,logical(1)))
    if (distinct) seeds_rescue[[length(seeds_rescue)+1L]] <- cand
    if (length(seeds_rescue)>=rescue_top) break
  }
  for (i in seq_along(seeds_rescue)) {
    start <- seeds_rescue[[i]]
    op <- tryCatch(suppressWarnings(optim(start$z,objective,gr=gradient,
             method='L-BFGS-B',lower=lower,upper=upper,
             control=list(maxit=rescue_maxit,factr=1e4,pgtol=1e-10))),
             error=function(e) NULL)
    z <- start$z
    if (!is.null(op) && is.finite(op$value) && op$value<=objective(z)+1e-12 &&
        all(op$par>=lower) && all(op$par<=upper)) z <- op$par
    if (min(z-lower,upper-z)>0.1) {
      op2 <- tryCatch(suppressWarnings(optim(z,objective,gr=gradient,
             method='BFGS',control=list(maxit=1000L,reltol=1e-13))),
             error=function(e) NULL)
      if (!is.null(op2) && is.finite(op2$value) &&
          all(op2$par>lower+near_bound_tol) &&
          all(op2$par<upper-near_bound_tol) &&
          op2$value<=objective(z)+1e-12) z <- op2$par
    }
    candidates[[length(candidates)+1L]] <- list(
      z=z,logLik=-n*objective(z),convergence=if(is.null(op)) NA_integer_ else op$convergence,
      source=paste0('rescue_',i))
    if (verbose) cat(sprintf('Rescue: %d/%d | logLik=%.9f\n',i,length(seeds_rescue),-n*objective(z)))
  }

  ranked <- candidates[order(vapply(candidates,`[[`,numeric(1),'logLik'),decreasing=TRUE)]
  representatives <- list()
  for (cand in ranked) {
    same <- length(representatives) &&
      any(vapply(representatives,function(q)
        max(abs(q$z-cand$z))<.015 && abs(q$logLik-cand$logLik)<1e-4,
        logical(1)))
    if (!same) representatives[[length(representatives)+1L]] <- cand
  }
  validate <- function(cand) {
    z <- cand$z; p <- decode(z)
    result <- list(source=cand$source,logLik=-n*objective(z),
                   convergence=cand$convergence,coefficients=p,
                   gradient_mean_max=NA_real_,gradient_original_mean_max=NA_real_,
                   gradient_beta_mean=NA_real_, beta_stationary=FALSE,
                   lambda_min=NA_real_,hessian_condition_number=NA_real_,
                   se=setNames(rep(NA_real_,4),nm),valid=FALSE,
                   near_computational_limit=any(z-lower<near_bound_tol |
                                                upper-z<near_bound_tol))
    g <- tryCatch(gradient(z),error=function(e) rep(NA_real_,4))
    if (!all(is.finite(g))) return(result)
    result$gradient_mean_max <- max(abs(g))
    # Scores originales: d/d beta = (d/d log(beta))/beta.
    # Esta comprobacion evita falsa estacionariedad con beta cercano a cero.
    g_orig <- g/c(1,p['sigma'],1+p['alpha'],p['beta'])
    result$gradient_original_mean_max <- max(abs(g_orig))
    result$gradient_beta_mean <- unname(g_orig[4])
    result$beta_stationary <- is.finite(g_orig[4]) && abs(g_orig[4])<beta_gradient_tol
    if (result$near_computational_limit ||
        result$gradient_mean_max>=gradient_tol ||
        result$gradient_original_mean_max>=original_gradient_tol ||
        !result$beta_stationary) return(result)
    # Hessiana de -logLik TOTAL: Jacobiana del gradiente analitico de -logLik MEDIA.
    # Evita cancelacion numerica al diferenciar dos veces la log-densidad.
    H <- tryCatch(numDeriv::jacobian(gradient,z,method='Richardson')*n,
                  error=function(e) NULL)
    if (is.null(H) || any(!is.finite(H))) return(result)
    H <- (H+t(H))/2
    ev <- tryCatch(eigen(H,symmetric=TRUE,only.values=TRUE)$values,
                   error=function(e) rep(NA_real_,4))
    if (any(!is.finite(ev))) return(result)
    result$lambda_min <- min(ev)
    if (min(ev)<=1e-8) return(result)
    # Comprobacion direccional de curvatura en los autovectores: el logLik
    # no debe superar el valor central mediante perturbaciones pequenas.
    # El paso esta en unidades de las coordenadas eta transformadas.
    EE <- eigen(H,symmetric=TRUE)
    LL0 <- -n*objective(z)
    checks <- vapply(seq_len(4L),function(j) {
      v <- EE$vectors[,j]
      d <- vapply(c(-0.01,0.01),function(t) {
        zz <- z+t*v
        if (any(zz<=lower) || any(zz>=upper)) return(NA_real_)
        -n*objective(zz)-LL0
      },numeric(1L))
      if (any(!is.finite(d))) return(FALSE)
      all(d <= 1e-6)
    },logical(1L))
    if (!all(checks)) return(result)
    result$hessian_condition_number <- max(ev)/min(ev)
    Veta <- tryCatch(solve(H),error=function(e) NULL)
    if (is.null(Veta)) return(result)
    jac <- diag(c(1,p['sigma'],1+p['alpha'],p['beta']),4)
    V <- jac%*%Veta%*%jac
    vv <- diag(V)
    if (any(!is.finite(vv)) || any(vv<=0)) return(result)
    result$se <- setNames(sqrt(vv),nm)
    dimnames(V) <- list(nm, nm)
    result$vcov <- V
    result$valid <- TRUE
    result
  }
  checked <- lapply(representatives,validate)
  attempts <- do.call(rbind,lapply(checked,function(cand)
    data.frame(source=cand$source,logLik=cand$logLik,
               mu=unname(cand$coefficients['mu']),
               sigma=unname(cand$coefficients['sigma']),
               alpha=unname(cand$coefficients['alpha']),
               beta=unname(cand$coefficients['beta']),
               se_alpha=unname(cand$se['alpha']),
               gradient_mean_max=cand$gradient_mean_max,
               gradient_original_mean_max=cand$gradient_original_mean_max,
               gradient_beta_mean=cand$gradient_beta_mean,
               beta_stationary=cand$beta_stationary,
               lambda_min=cand$lambda_min,
               hessian_condition_number=cand$hessian_condition_number,
               near_computational_limit=cand$near_computational_limit,
               valid=cand$valid,convergence=cand$convergence)))
  attempts <- attempts[order(-attempts$logLik),,drop=FALSE]
  rownames(attempts) <- NULL
  viable <- which(vapply(checked,`[[`,logical(1),'valid'))
  if (!length(viable)) {
    return(structure(list(accepted=FALSE,reason='Sin maximos interiores validados',
                          coefficients=setNames(rep(NA_real_,4),nm),
                          se=setNames(rep(NA_real_,4),nm),logLik=NA_real_,
                          gradient_mean_max=NA_real_,
                          gradient_original_mean_max=NA_real_,
                          gradient_beta_mean=NA_real_,
                          hessian_condition_number=NA_real_,
                          attempts=attempts,n=n,
                          vcov=matrix(NA_real_,4L,4L,dimnames=list(nm,nm)),
                          data=x),class='fitGLN_mle'))
  }
  k <- viable[which.max(vapply(checked[viable],`[[`,numeric(1),'logLik'))]
  best <- checked[[k]]
  structure(list(accepted=TRUE,reason='Interior estacionario y Hessiana PD',
                 coefficients=best$coefficients,se=best$se,
                 logLik=best$logLik,gradient_mean_max=best$gradient_mean_max,
                 gradient_original_mean_max=best$gradient_original_mean_max,
                 gradient_beta_mean=best$gradient_beta_mean,
                 hessian_condition_number=best$hessian_condition_number,
                 lambda_min=best$lambda_min,selected_source=best$source,
                 attempts=attempts,n=n,vcov=best$vcov,data=x),class='fitGLN_mle')
}

# Internal utilities for the public S3 methods.
.gln_fit_criteria <- function(x) {
  k <- length(x$coefficients)
  ll <- x$logLik
  aic <- -2 * ll + 2 * k
  c(`Log-likelihood` = ll, AIC = aic,
    AICc = if (x$n > k + 1) aic + 2*k*(k+1)/(x$n-k-1) else NA_real_,
    BIC = -2*ll + k*log(x$n))
}

#' Methods for fitted generalized Lambert-normal models
#'
#' Extract estimates, covariance, likelihood and Wald intervals, or display
#' the numerical fit and its diagnostics.
#' @name GLN_fit_methods
#' @param x,object An object returned by \code{fitGLN_mle}; for the summary
#'   print method, the result of \code{summary} on such an object.
#' @param digits Number of significant digits used for printing.
#' @param parm Character parameter names or integer parameter indices.
#' @param level Confidence level strictly between zero and one.
#' @param type Plot type: fitted density or cumulative distribution function.
#' @param breaks Histogram breaks (density plot only).
#' @param xlim Optional increasing pair of finite plot limits.
#' @param xlab,ylab Axis labels.
#' @param main Plot title.
#' @param n_grid Number of evaluation points for the fitted curve.
#' @param ... Further graphical arguments passed to the initial plot;
#'   unused by the other methods.
#' @details The likelihood and information criteria refer to the selected
#'   validated local solution, not a certified global maximum. Wald intervals
#'   are on the original parameter scale and are not truncated to the fitted
#'   domain. They may be unreliable near boundaries or nonidentifiability.
#'   The covariance matrix and data are retained by current fits; legacy
#'   objects without these fields must be refitted for vcov or plot.
#' @return The coefficient method returns a named vector, vcov a covariance
#'   matrix, logLik a logLik object, nobs the sample size, and confint a matrix
#'   of Wald limits. The summary method returns a structured list of class
#'   summary.fitGLN_mle; print and plot return their input invisibly.
#'   Unaccepted fits have missing inference quantities and cannot be plotted.
#' @seealso \code{\link{fitGLN_mle}}
#' @importFrom stats coef vcov logLik nobs confint qnorm ecdf
#' @importFrom graphics plot hist lines abline axTicks box
#' @export
coef.fitGLN_mle <- function(object, ...) object$coefficients

#' @rdname GLN_fit_methods
#' @export
vcov.fitGLN_mle <- function(object, ...) {
  if (is.null(object$vcov))
    stop("Covariance matrix unavailable in this legacy fit; refit the model.")
  object$vcov
}

#' @rdname GLN_fit_methods
#' @export
logLik.fitGLN_mle <- function(object, ...) {
  structure(object$logLik, df = length(object$coefficients),
            nobs = object$n, class = "logLik")
}

#' @rdname GLN_fit_methods
#' @export
nobs.fitGLN_mle <- function(object, ...) object$n

#' @rdname GLN_fit_methods
#' @export
confint.fitGLN_mle <- function(object, parm, level = 0.95, ...) {
  stopifnot(is.numeric(level), length(level) == 1L, is.finite(level),
            level > 0, level < 1)
  nm <- names(object$coefficients)
  if (missing(parm)) parm <- nm
  if (is.numeric(parm)) {
    if (any(!is.finite(parm)) || any(parm != as.integer(parm)) ||
        any(parm < 1L | parm > length(nm))) stop("Invalid parameter indices.")
    parm <- nm[parm]
  }
  if (!is.character(parm) || anyNA(parm) || !all(parm %in% nm))
    stop("Unknown parameter names.")
  q <- qnorm((1 + level)/2)
  b <- object$coefficients[parm]
  se <- object$se[parm]
  ci <- cbind(b-q*se, b+q*se)
  colnames(ci) <- paste0(format(100*c((1-level)/2, (1+level)/2), trim=TRUE), "%")
  ci
}

#' @rdname GLN_fit_methods
#' @export
print.fitGLN_mle <- function(x, digits = 7L, ...) {
  cat("Generalized Lambert-Normal Distribution\nMaximum Likelihood Estimation\n\n")
  cat("Sample size:", x$n, "\n\n")
  if (!isTRUE(x$accepted)) {
    cat("Numerical diagnostics:\n  Validated solution  No\n")
    cat("  No validated interior solution found.\n")
    return(invisible(x))
  }
  cat("Coefficients:\n")
  print(cbind(Estimate = x$coefficients, `Std. Error` = x$se), digits = digits)
  cat("\nModel fit:\n")
  v <- .gln_fit_criteria(x)
  cat(paste0("  ", format(names(v), width=15L, justify="left"), "  ",
             format(v, digits=digits, trim=TRUE)), sep="\n")
  cat("\nNumerical diagnostics:\n",
      "  Validated solution       Yes\n",
      "  Interior solution        Yes\n",
      "  Positive-definite Hessian Yes\n", sep="")
  invisible(x)
}

#' @rdname GLN_fit_methods
#' @export
summary.fitGLN_mle <- function(object, level = 0.95, ...) {
  ci <- confint(object, level=level)
  structure(list(fit=object, level=level,
                 coefficients=cbind(Estimate=object$coefficients,
                                    `Std. Error`=object$se, ci),
                 criteria=.gln_fit_criteria(object),
                 attempts=object$attempts), class="summary.fitGLN_mle")
}

#' @rdname GLN_fit_methods
#' @export
print.summary.fitGLN_mle <- function(x, digits = 7L, ...) {
  print(x$fit, digits=digits)
  f <- x$fit
  if (isTRUE(f$accepted)) {
    cat(sprintf("\nWald confidence intervals (%g%%):\n", 100*x$level))
    print(x$coefficients, digits=digits)
    cat("\nOptimization diagnostics:\n")
    cat(sprintf("  Max mean gradient (transformed)  %.4g\n", f$gradient_mean_max))
    cat(sprintf("  Max mean gradient (original)     %.4g\n", f$gradient_original_mean_max))
    cat(sprintf("  Mean beta gradient               %.4g\n", f$gradient_beta_mean))
    cat(sprintf("  Minimum Hessian eigenvalue       %.4g\n", f$lambda_min))
    cat(sprintf("  Hessian condition number         %.4g\n", f$hessian_condition_number))
    cat("  Selected candidate               ", f$selected_source, "\n", sep="")
  }
  if (is.data.frame(f$attempts)) {
    cat("  Distinct candidates checked      ", nrow(f$attempts), "\n", sep="")
    cat("  Validated candidates             ", sum(f$attempts$valid), "\n", sep="")
    if (isTRUE(f$accepted) && any(f$attempts$logLik > f$logLik + 1e-5 & !f$attempts$valid))
      cat("  Warning: higher unvalidated candidate log-likelihood(s).\n")
  }
  invisible(x)
}

#' @rdname GLN_fit_methods
#' @export
plot.fitGLN_mle <- function(x, type=c("density", "cdf"), breaks="Sturges",
                            xlim=NULL, xlab="x", ylab=NULL, main="",
                            n_grid=2001L, ...) {
  if (!isTRUE(x$accepted)) stop("Cannot plot an unaccepted fit.")
  if (is.null(x$data)) stop("Sample unavailable in this legacy fit; refit the model.")
  type <- match.arg(type)
  stopifnot(length(n_grid)==1L, is.finite(n_grid), n_grid>=2,
            n_grid==as.integer(n_grid))
  theta <- as.list(x$coefficients)
  if (is.null(xlim)) {
    q <- do.call(qGLN, c(list(p=c(0.001,0.999)), theta))
    xlim <- range(c(x$data,q))
  }
  stopifnot(is.numeric(xlim), length(xlim)==2L, all(is.finite(xlim)), diff(xlim)>0)
  xx <- seq(xlim[1L],xlim[2L],length.out=n_grid)
  if (type=="density") {
    yy <- do.call(dGLN,c(list(x=xx),theta))
    h <- hist(x$data,breaks=breaks,plot=FALSE)
    if (is.null(ylab)) ylab <- "Density"
    plot(h,freq=FALSE,col="gray92",border="white",xlim=xlim,
         ylim=c(0,1.05*max(c(h$density,yy))),xlab=xlab,ylab=ylab,main=main,...)
    abline(v=axTicks(1),h=axTicks(2),col="gray85",lty=3,lwd=0.7)
    lines(xx,yy,col="#235C86",lwd=2)
  } else {
    yy <- do.call(pGLN,c(list(q=xx),theta))
    if (is.null(ylab)) ylab <- "Cumulative probability"
    plot(ecdf(x$data),xlim=xlim,ylim=c(0,1),verticals=TRUE,do.points=FALSE,
         xlab=xlab,ylab=ylab,main=main,...)
    lines(xx,yy,col="#235C86",lwd=2)
  }
  box()
  invisible(x)
}
