# ============================================================
# GL-NORMAL: MODEL COMPARISON
# N, GLN, BN, ABSN, ABPN, HMN and MN (ASN and KwN optional)
# Existing estimators are used without modification.
# ============================================================

.cgm_parameters <- list(N=c("mu","sigma"),
  GLN=c("mu","sigma","alpha","beta"), BN=c("mu","sigma","a","b"),
  ABSN=c("mu","sigma","alpha","beta"), ABPN=c("mu","sigma","alpha","beta"), ASN=c("mu","sigma","alpha"), KwN=c("mu","sigma","a","b"), HMN=c("pi1","mu1","mu2","sigma"),
  MN=c("pi1","mu1","mu2","sigma1","sigma2"))

.cgm_fit_normal <- function(x) {
  n <- length(x); mu <- mean(x); sigma <- sqrt(mean((x-mu)^2))
  theta <- c(mu=mu,sigma=sigma)
  V <- diag(c(sigma^2/n,sigma^2/(2*n)))
  dimnames(V) <- list(names(theta),names(theta))
  list(accepted=TRUE,reason="Closed-form normal MLE",coefficients=theta,
       se=setNames(sqrt(diag(V)),names(theta)),vcov=V,
       logLik=sum(dnorm(x,mu,sigma,log=TRUE)),n=n)
}

.cgm_density <- function(model, x, theta, log=FALSE) {
  fun <- switch(model,N=stats::dnorm,GLN=dGLN,BN=dBN,ABSN=dABSN,ABPN=dABPN,ASN=dASN,KwN=dKwN,
                HMN=dHMN,MN=dMN,stop("Unknown model"))
  theta <- theta[.cgm_parameters[[model]]]
  if (model=="N") names(theta) <- c("mean","sd")
  do.call(fun,c(list(x),as.list(theta),list(log=log)))
}

.cgm_cdf <- function(model, q, theta) {
  fun <- switch(model,N=stats::pnorm,GLN=pGLN,BN=pBN,ABSN=pABSN,ABPN=pABPN,
                ASN=pASN,KwN=pKwN,HMN=pHMN,MN=pMN,stop("Unknown model"))
  theta <- theta[.cgm_parameters[[model]]]
  if (model=="N") names(theta) <- c("mean","sd")
  do.call(fun,c(list(q),as.list(theta)))
}

.cgm_plot_styles <- function() {
  list(col=c(N="gray35",GLN="#235C86",BN="#835B89",ABSN="#B68B42",
             ABPN="#AD5261",ASN="#A65C91",KwN="#8A8175",HMN="#B86B2B",MN="#477D68"),
       lty=c(N="twodash",GLN="solid",BN="dotdash",ABSN="longdash",
             ABPN="73",ASN="twodash",KwN="longdash",HMN="dashed",MN="dotted"))
}

.cgm_scalar <- function(f, name) {
  a <- f[[name]]
  if (is.numeric(a) && length(a)==1L && is.finite(a)) as.numeric(a) else NA_real_
}

.cgm_higher <- function(f) {
  if (!isTRUE(f$accepted)) return(NA)
  if (is.logical(f$higher_unvalidated) && length(f$higher_unvalidated)==1L)
    return(f$higher_unvalidated)
  a <- f$attempts
  if (is.data.frame(a) && all(c("valid","logLik") %in% names(a)))
    return(any(!a$valid & is.finite(a$logLik) & a$logLik>f$logLik+1e-6,na.rm=TRUE))
  NA
}

#' Compare the GLN Distribution with Alternative Models
#'
#' Fit continuous distributions to a common sample and compare their
#' selected, numerically validated fits using information criteria.
#'
#' @param x Numeric vector of at least five finite, nonconstant observations.
#' @param models Character vector of model identifiers, or a single preset:
#'   \code{"all"} (N, GLN, BN, ABSN, ABPN, HMN, MN),
#'   \code{"all_with_KwN"} (also KwN), or \code{"all_extended"}
#'   (also KwN and ASN).
#' @param sort_by Ranking criterion: AIC, AICc, BIC, LogLik or none.
#' @param seed Integer seed passed to component estimators. The caller's
#'   random-number state is restored on exit.
#' @param n_screen,n_final Positive integer controls for multistart estimation.
#' @param sd_floor Minimum mixture component standard deviation as a fraction
#'   of the sample standard deviation, strictly between zero and one.
#' @param pi_floor Lower bound for each mixture weight, between zero and 0.5.
#' @param verbose Logical; display progress during fitting.
#' @details N denotes the normal distribution, BN beta-normal, ASN
#'   alpha-skew-normal, ABSN alpha-beta-skew-normal, ABPN asymmetric bimodal
#'   power-normal, KwN Kumaraswamy-normal, HMN a two-component normal mixture
#'   with common variance, and MN a two-component normal mixture with separate
#'   variances. GLN is the generalized Lambert-normal distribution.
#'   Component fits are audited by recomputing their log-likelihoods, with
#'   additional nested-model checks where applicable. Rejected fits are not
#'   ranked. Selected numerical solutions are not proofs of global optimality.
#'   At an accepted nonregular ABPN cusp, standard errors may be unavailable.
#'   AICc is unavailable when the sample size is not greater than k + 1,
#'   where k is the number of model parameters. Information criteria are
#'   nominal comparisons, particularly for nonregular models and constrained
#'   mixture fits.
#' @return An object of class \code{compareGLNmodels}, containing the sample
#'   size and observations (n, x), model identifiers, comparison and estimates
#'   tables, numerical diagnostics, component fits, errors, warnings,
#'   best_AIC, best_AICc and best_BIC, settings and session_info.
#' @seealso \code{\link{fitGLN_mle}}
#' @examples
#' x <- c(-2, -1.5, -1, 0, 0.5, 1, 2, 3)
#' cmp <- compareGLNmodels(x, models = "N", verbose = FALSE)
#' print(cmp)
#' summary(cmp)
#' plot(cmp)
#' @importFrom stats dnorm sd setNames
#' @importFrom utils sessionInfo
#' @export
compareGLNmodels <- function(x, models="all", sort_by="AIC", seed=2026L,
                             n_screen=24L, n_final=8L, sd_floor=.05,
                             pi_floor=1e-4, verbose=TRUE) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x)<5L || any(!is.finite(x)))
    stop("x must be a numeric vector with at least five finite observations.")
  x <- as.numeric(x); n <- length(x)
  if (!is.finite(sd(x)) || sd(x)<=0) stop("Nonconstant data required.")
  all_models <- names(.cgm_parameters)
  if (identical(models,"all")) models <- setdiff(all_models,c("KwN","ASN"))
  if (identical(models,"all_with_KwN")) models <- setdiff(all_models,"ASN")
  if (identical(models,"all_extended")) models <- all_models
  if (!is.character(models) || !length(models) || anyNA(models) ||
      any(!models %in% all_models)) stop("Unknown model identifier.")
  models <- unique(models)
  sort_by <- match.arg(sort_by,c("AIC","AICc","BIC","LogLik","none"))
  stopifnot(length(seed)==1L,is.finite(seed),seed==as.integer(seed),
            length(n_screen)==1L,is.finite(n_screen),n_screen>=1,
            n_screen==as.integer(n_screen),length(n_final)==1L,
            is.finite(n_final),n_final>=1,n_final==as.integer(n_final),
            length(sd_floor)==1L,is.finite(sd_floor),sd_floor>0,sd_floor<1,
            length(pi_floor)==1L,is.finite(pi_floor),pi_floor>0,pi_floor<.5,
            is.logical(verbose),length(verbose)==1L,!is.na(verbose))
  # Preserve the caller's RNG state (the component fits set their own seeds).
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if (had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  on.exit(if (had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv)
          else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
            rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  fits <- setNames(vector("list",length(models)),models)
  errors <- setNames(rep(NA_character_,length(models)),models)
  warnings <- setNames(vector("list",length(models)),models)
  # HMN must precede MN, even when the requested presentation order differs.
  run_order <- all_models[all_models %in% models]
  for (m in run_order) {
    if (verbose) cat("\n---",m,"---\n")
    w <- character()
    f <- tryCatch(withCallingHandlers({
      args <- list(x=x,seed=seed,n_screen=n_screen,n_final=n_final,verbose=verbose)
      switch(m,
        N=.cgm_fit_normal(x),
        GLN=do.call(fitGLN_mle,args),
        BN=do.call(fitBN_mle,args),
        ABSN=do.call(fitABSN_mle,args),
        ABPN=do.call(fitABPN_mle,args),
        ASN=do.call(fitASN_mle,args),
        KwN=do.call(fitKwN_mle,args),
        HMN=do.call(fitHMN_mle,c(args,list(sd_floor=sd_floor,pi_floor=pi_floor))),
        MN=do.call(fitMN_mle,c(args,list(sd_floor=sd_floor,pi_floor=pi_floor,
                  fit_HMN=fits[["HMN"]]))))
    },warning=function(e) {w <<- c(w,conditionMessage(e)); invokeRestart("muffleWarning")}),
      error=function(e) list(accepted=FALSE,reason=conditionMessage(e)))
    warnings[[m]] <- unique(w)
    fits[[m]] <- f
    if (!isTRUE(f$accepted)) {
      errors[m] <- if (length(f$reason)) as.character(f$reason)[1L] else "Fit not accepted"
      next
    }
    # Audit the estimator's reported likelihood on the original sample.
    nm <- .cgm_parameters[[m]]
    audit <- tryCatch({
      th <- f$coefficients[nm]
      se <- f$se[nm]
      cusp <- m=="ABPN" && identical(f$inference_status,"nonregular_cusp")
      se_ok <- length(se)==length(nm) && (if(cusp) all(is.na(se)) else all(is.finite(se)&se>0))
      if (length(th)!=length(nm) || any(!is.finite(th)) ||
          !se_ok ||
          !is.finite(.cgm_scalar(f,"logLik"))) stop("Invalid fit output")
      ll <- sum(.cgm_density(m,x,th,log=TRUE))
      if (!is.finite(ll) || abs(ll-f$logLik)>1e-6)
        stop("Reported and recomputed log-likelihood disagree")
      TRUE
    },error=function(e) {errors[m] <<- conditionMessage(e); FALSE})
    if (!audit && verbose) cat("Likelihood audit failed:",errors[m],"\n")
  }
  ok <- vapply(fits,function(f) isTRUE(f$accepted),logical(1)) & is.na(errors)
  # A rejected audit excludes the model from ranking but retains its raw fit.
  if (all(c("HMN","MN") %in% models) && all(ok[c("HMN","MN")]) &&
      fits$MN$logLik < fits$HMN$logLik-1e-6) {
    ok["MN"] <- FALSE; errors["MN"] <- "Nested likelihood audit failed"
  }
  for (nested_model in intersect(c("N","ASN"),models)) {
    if ("ABSN" %in% models && all(ok[c(nested_model,"ABSN")]) &&
        fits$ABSN$logLik < fits[[nested_model]]$logLik-1e-6) {
      ok["ABSN"] <- FALSE; errors["ABSN"] <- "Nested likelihood audit failed"
    }
  }
  if (all(c("N","ABPN") %in% models) && all(ok[c("N","ABPN")]) &&
      fits$ABPN$logLik < fits$N$logLik-1e-6) {
    ok["ABPN"] <- FALSE; errors["ABPN"] <- "Nested normal likelihood audit failed"
  }
  k <- lengths(.cgm_parameters[models])
  ll <- vapply(models,function(m) if(ok[m]) fits[[m]]$logLik else NA_real_,numeric(1))
  aic <- -2*ll+2*k; bic <- -2*ll+log(n)*k
  aicc <- rep(NA_real_,length(k)); eligible <- n>k+1
  aicc[eligible] <- aic[eligible]+2*k[eligible]*(k[eligible]+1)/(n-k[eligible]-1)
  tab <- data.frame(Model=models,Parameters=unname(k),Accepted=unname(ok),
                    LogLik=unname(ll),AIC=unname(aic),AICc=unname(aicc),BIC=unname(bic),
                    row.names=NULL)
  if(sort_by!="none") tab <- tab[order(if(sort_by=="LogLik") -tab$LogLik else tab[[sort_by]],na.last=TRUE),,drop=FALSE]
  rownames(tab) <- NULL
  estimates <- do.call(rbind,lapply(models,function(m) {
    nm <- .cgm_parameters[[m]]; f <- fits[[m]]
    data.frame(Model=m,Parameter=nm,
      Estimate=if(ok[m]) unname(f$coefficients[nm]) else rep(NA_real_,length(nm)),
      SE=if(ok[m]) unname(f$se[nm]) else rep(NA_real_,length(nm)))
  }))
  diagnostics <- do.call(rbind,lapply(models,function(m) {
    f <- fits[[m]]
    data.frame(Model=m,Accepted=unname(ok[m]),
      Gradient_eta=.cgm_scalar(f,"gradient_mean_max"),
      Gradient_original=.cgm_scalar(f,"gradient_original_mean_max"),
      Lambda_min=.cgm_scalar(f,"lambda_min"),
      Hessian_condition=.cgm_scalar(f,"hessian_condition_number"),
      Higher_unvalidated=.cgm_higher(f),
      SD_floor=.cgm_scalar(f,"sd_floor_absolute"),
      Reason=if(!is.na(errors[m])) unname(errors[m]) else if(length(f$reason)) f$reason else "Accepted")
  }))
  rownames(estimates) <- rownames(diagnostics) <- NULL
  best <- function(z) if(any(is.finite(z))) tab$Model[which.min(z)] else NA_character_
  structure(list(n=n,x=x,models=models,comparison=tab,estimates=estimates,
    diagnostics=diagnostics,fits=fits,errors=errors[!is.na(errors)],warnings=warnings,
    best_AIC=best(tab$AIC),best_AICc=best(tab$AICc),best_BIC=best(tab$BIC),
    settings=list(seed=seed,n_screen=n_screen,n_final=n_final,sd_floor=sd_floor,
                  pi_floor=pi_floor,sort_by=sort_by),session_info=sessionInfo()),
    class="compareGLNmodels")
}

#' Methods for GLN Model Comparisons
#'
#' @param x An object of class \code{compareGLNmodels} or its summary.
#' @param object An object of class \code{compareGLNmodels}.
#' @param digits Number of significant digits used for printing.
#' @param ... Additional graphical arguments for plot; unused for print and summary.
#' @param models Model identifiers for the density or CDF comparison. Only
#'   accepted fits are drawn. If omitted, the density plot uses all fitted
#'   models and the CDF plot uses GLN alone.
#' @param breaks Histogram break specification passed to \code{hist}.
#' @param xlab,ylab,main Axis labels and title.
#' @param type Density comparison or empirical versus selected fitted cumulative
#'   distribution functions.
#' @param n_grid Number of grid points; defaults to 4001 for density and
#'   501 for CDF (observed values are additionally included for CDF).
#' @param legend Logical; whether to display the legend in density and CDF
#'   plots. Defaults to \code{TRUE}.
#' @return Print and plot return their input invisibly. Summary returns an
#'   object of class \code{summary.compareGLNmodels} with estimates, criteria,
#'   diagnostics, errors and warnings.
#' @name GLN_comparison_methods
NULL

.cgm_print_comparison <- function(x, digits) {
  cat("Generalized Lambert-Normal Distribution\nModel Comparison\n\n")
  cat("Sample size: ", x$n, "\n", sep="")
  cat("Models fitted: ", nrow(x$comparison), "\n", sep="")
  cat("Accepted fits: ", sum(x$comparison$Accepted), "\n", sep="")
  cat("Ranking criterion: ", x$settings$sort_by, "\n", sep="")
  tab <- x$comparison
  names(tab)[names(tab)=="Parameters"] <- "df"
  if (all(tab$Accepted)) tab$Accepted <- NULL
  cat("\nModel comparison:\n")
  print(tab, digits=digits, row.names=FALSE)
  cat("\nBest model:\n")
  for (criterion in c("AIC", "AICc", "BIC")) {
    best <- x[[paste0("best_", criterion)]]
    cat(sprintf("  %-5s %s\n", criterion,
                if (length(best) && !is.na(best)) best else "Unavailable"))
  }
  if (length(x$errors)) {
    cat("\nRejected or failed fits:\n")
    print(x$errors)
  }
  invisible(NULL)
}

#' @rdname GLN_comparison_methods
#' @export
print.compareGLNmodels <- function(x,digits=6,...) {
  .cgm_print_comparison(x, digits)
  if (any(lengths(x$warnings)>0L)) {
    cat("\nWarnings recorded; see summary() or $warnings.\n")
  }
  invisible(x)
}

#' @rdname GLN_comparison_methods
#' @export
summary.compareGLNmodels <- function(object,...) {
  structure(list(comparison=object$comparison,estimates=object$estimates,
    diagnostics=object$diagnostics,errors=object$errors,warnings=object$warnings,
    n=object$n,settings=object$settings,best_AIC=object$best_AIC,
    best_AICc=object$best_AICc,best_BIC=object$best_BIC),
    class="summary.compareGLNmodels")
}

#' @rdname GLN_comparison_methods
#' @export
print.summary.compareGLNmodels <- function(x,digits=6,...) {
  .cgm_print_comparison(x, digits)
  cat("\nParameter estimates:\n")
  print(x$estimates,digits=digits,row.names=FALSE)
  cat("\nNumerical diagnostics:\n")
  print(x$diagnostics,digits=digits,row.names=FALSE)
  if(any(lengths(x$warnings)>0L)) {
    cat("\nWarnings:\n")
    print(x$warnings[lengths(x$warnings)>0L])
  }
  invisible(x)
}

#' @rdname GLN_comparison_methods
#' @importFrom graphics plot par hist grid lines legend box
#' @export
plot.compareGLNmodels <- function(x,models=x$models,breaks=20,xlab="x",
                                  ylab=NULL,main="",...,type=c("density","cdf"),n_grid=NULL,legend=TRUE) {
  type <- match.arg(type)
  stopifnot(is.logical(legend),length(legend)==1L,!is.na(legend))
  if(is.null(ylab)) ylab <- if(type=="density") "Density function" else "Cumulative distribution function"
  if(is.null(n_grid)) n_grid <- if(type=="density") 4001L else 501L
  stopifnot(is.numeric(n_grid),length(n_grid)==1L,is.finite(n_grid),n_grid>=2,n_grid==as.integer(n_grid))
  # Preserve the default GLN-only CDF plot, but allow explicit model selection.
  if(type=="cdf" && missing(models)) models <- "GLN"
  if(!is.character(models) || any(!models %in% x$models)) stop("Unknown fitted model")
  models <- unique(models)
  accepted <- x$comparison$Model[x$comparison$Accepted]
  models <- models[models %in% accepted]
  if(!length(models)) stop("No accepted models to plot")
  styles <- .cgm_plot_styles()
  cols <- styles$col; lt <- styles$lty
  op <- par(no.readonly=TRUE); on.exit(par(op),add=TRUE)
  par(mar=c(4.2,5.3,1.5,1),mgp=c(3.2,.7,0),las=1,tcl=-.3)
  if(type=="density") {
    h <- hist(x$x,breaks=breaks,plot=FALSE)
    xr <- range(c(x$x,h$breaks)); pad <- .05*diff(xr)
    xx <- seq(xr[1]-pad,xr[2]+pad,length.out=n_grid)
    yy <- lapply(models,function(m) .cgm_density(m,xx,x$fits[[m]]$coefficients))
    plot(h,freq=FALSE,main=main,xlab=xlab,ylab=ylab,col="gray95",border="gray60",
         xlim=range(xx),ylim=c(0,1.1*max(c(h$density,unlist(yy)))),...)
    grid(col="gray85",lty=3,lwd=.7)
    # Draw competitors first, then GLN on top; retain the original legend order.
    draw_order <- c(which(models!="GLN"),which(models=="GLN"))
    lw <- ifelse(models=="GLN",2.4,2)
    for(i in draw_order) lines(xx,yy[[i]],col=cols[models[i]],lty=lt[models[i]],lwd=lw[i])
    if(legend) {
      graphics::legend("topright",legend=models,col=cols[models],lty=lt[models],lwd=lw,bty="n")
    }
  } else {
    xr <- range(x$x); pad <- .05*diff(xr)
    xx <- sort(unique(c(seq(xr[1]-pad,xr[2]+pad,length.out=n_grid),x$x)))
    yy <- lapply(models,function(m) .cgm_cdf(m,xx,x$fits[[m]]$coefficients))
    if(any(vapply(yy,function(y) length(y)!=length(xx) || any(!is.finite(y)) ||
                  any(y < -1e-8 | y > 1+1e-8) || any(diff(y) < -1e-8),logical(1))))
      stop("Invalid fitted CDF values")
    Fn <- stats::ecdf(x$x)
    plot(xx,Fn(xx),type="n",main=main,xlab=xlab,ylab=ylab,
         xlim=range(xx),ylim=c(0,1),...)
    grid(col="gray85",lty=3,lwd=.7)
    # Exact right-continuous empirical CDF, including tied observations.
    knots <- sort(unique(c(min(xx),x$x,max(xx))))
    lines(knots,Fn(knots),type="s",col="gray15",lty="solid",lwd=1.2)
    # Draw competitors first, then GLN on top, as in the density plot.
    draw_order <- c(which(models!="GLN"),which(models=="GLN"))
    lw <- ifelse(models=="GLN",2.4,2)
    for(i in draw_order) lines(xx,yy[[i]],col=cols[models[i]],lty=lt[models[i]],lwd=lw[i])
    if(legend) {
      graphics::legend("bottomright",legend=c("Empirical",models),
                       col=c("gray15",cols[models]),lty=c("solid",lt[models]),
                       lwd=c(1.2,lw),bty="n")
    }
  }
  box(); invisible(x)
}
