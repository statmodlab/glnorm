# GL-Normal goodness of fit: KS, CvM and AD, parametric bootstrap.
# Uses the existing fitGLN_mle estimator (alpha > -1, beta > 0).
# No modification of distribution functions or estimation routines.

.gln_gof_names <- function() c("KS", "CvM", "AD")

# Stable upper tail for z >= 2. If v = 1-Phi(z), c = W(exp(alpha+beta))
# and r = 1-G(x), then
#   -log(1-r)+c*r = -log(1-v)+alpha*v = delta.
# Evaluate delta/v and [-log(1-r)+c*r]/r by convergent series.
# The small-v region avoids subtraction of almost equal Lambert W values.
.gln_gof_logtails <- function(x, theta) {
  z <- (x-theta["mu"])/theta["sigma"]
  a <- unname(theta["alpha"]); b <- unname(theta["beta"])
  lf <- pGLN(x,theta["mu"],theta["sigma"],a,b,log.p=TRUE)
  ls <- pGLN(x,theta["mu"],theta["sigma"],a,b,
             lower.tail=FALSE,log.p=TRUE)
  ix <- which(z >= 2)
  if (length(ix)) {
    lv <- pnorm(z[ix],lower.tail=FALSE,log.p=TRUE)
    v <- exp(lv)
    c0 <- exp(gln_logWexp(a+b))
    d <- rep(1+a,length(v))
    for (k in 2:16) d <- d + v^(k-1)/k
    ld <- lv + log(d)
    lr <- ld-log1p(c0)
    for (j in seq_len(12L)) {
      r <- exp(lr)
      h <- rep(1+c0,length(r))
      for (k in 2:16) h <- h + r^(k-1)/k
      lr <- ld-log(h)
    }
    ls[ix] <- lr
    lf[ix] <- log1p(-exp(lr))
  }
  list(logF=lf,logS=ls)
}

.gln_gof_statistics <- function(x, theta) {
  nm <- c("mu","sigma","alpha","beta")
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)))
    stop("x must contain finite observations.")
  if (!is.numeric(theta) || !all(nm %in% names(theta)))
    stop("theta must have named GLN parameters.")
  theta <- theta[nm]
  gln_check_params(theta[1],theta[2],theta[3],theta[4])
  n <- length(x); i <- seq_len(n)
  tails <- .gln_gof_logtails(sort(x),theta)
  lf <- tails$logF; ls <- tails$logS
  if (any(!is.finite(lf)) || any(!is.finite(ls)) ||
      any(lf>0) || any(ls>0)) stop("Non-finite or invalid log probabilities.")
  u <- exp(lf)
  # D+ = S(x_i) - (n-i)/n; D- = F(x_i) - (i-1)/n.
  KS <- max(exp(ls)-(n-i)/n,u-(i-1)/n)
  CvM <- 1/(12*n)+sum((u-(2*i-1)/(2*n))^2)
  AD <- -n-sum((2*i-1)*(lf+rev(ls)))/n
  if (!is.finite(AD) || AD < -1e-8) stop("Invalid AD statistic.")
  c(KS=KS,CvM=CvM,AD=max(0,AD))
}

.gln_gof_int <- function(x, name, min=0L) {
  if (!is.numeric(x) || length(x)!=1L || !is.finite(x) ||
      x<min || x>.Machine$integer.max || x!=floor(x))
    stop(name," must be an integer >= ",min,".")
  as.integer(x)
}

.gln_gof_fit <- function(x, seed, control) {
  tryCatch(do.call(fitGLN_mle,c(list(x=x,seed=seed,verbose=FALSE),control)),
           error=function(e) list(accepted=FALSE,reason=conditionMessage(e)))
}

# Checkpoint records include failed fits. A retry uses the SAME sample.
.gln_gof_rep <- function(i, seeds, theta, n, fit_seed, retries, control,
                         rng_kind, round_digits=NULL) {
  start <- proc.time()[3L]
  do.call(RNGkind,as.list(rng_kind))
  set.seed(seeds[i])
  sample_star <- tryCatch(do.call(rGLN,c(list(n=n),as.list(theta))),
                          error=function(e) e)
  if (!inherits(sample_star,"error") && !is.null(round_digits))
    sample_star <- round(sample_star,digits=round_digits)
  stat <- setNames(rep(NA_real_,3L),.gln_gof_names())
  result <- list(id=i,seed=seeds[i],accepted=FALSE,statistics=stat,
                 attempts=0L,reason="",fit=NULL,warnings=character())
  if (inherits(sample_star,"error") || any(!is.finite(sample_star))) {
    result$reason <- if (inherits(sample_star,"error")) conditionMessage(sample_star) else "Non-finite simulated sample"
  } else {
    for (j in 0:retries) {
      f <- withCallingHandlers(.gln_gof_fit(sample_star,fit_seed+j,control),
        warning=function(w) { result$warnings <<- c(result$warnings,conditionMessage(w)); invokeRestart("muffleWarning") })
      result$attempts <- j+1L
      result$fit <- f
      result$reason <- if (length(f$reason)) as.character(f$reason)[1L] else "Rejected fit"
      if (isTRUE(f$accepted)) {
        s <- tryCatch(.gln_gof_statistics(sample_star,f$coefficients),error=function(e)e)
        if (!inherits(s,"error") && all(is.finite(s))) {
          result$accepted <- TRUE; result$statistics <- s; result$reason <- "Accepted"
          break
        }
        result$reason <- if (inherits(s,"error")) conditionMessage(s) else "Invalid statistics"
      }
    }
  }
  result$elapsed <- unname(proc.time()[3L]-start)
  result
}

.gln_gof_atomic <- function(object,path) {
  tmp <- tempfile(pattern="checkpoint_",tmpdir=dirname(path))
  on.exit(unlink(tmp),add=TRUE)
  saveRDS(object,tmp)
  if (file.exists(path) || !file.rename(tmp,path)) stop("Cannot write checkpoint: ",path)
  invisible(path)
}

# Conditional Monte Carlo p-values from validated replicates.
# Bounds account for unknown exceedances among unresolved replicates.
# MCSE is the plug-in binomial standard error conditional on validation.
.gln_gof_table <- function(observed, boot, B) {
  ok <- boot$Accepted
  m <- sum(ok); fail <- B-m
  if (B==0L) {
    k <- rep(NA_integer_,3L); lo <- hi <- p <- mcse <- rep(NA_real_,3L)
  } else {
    k <- vapply(names(observed),function(s) sum(boot[[s]][ok]>=observed[s]),integer(1L))
    lo <- (1+k)/(B+1); hi <- (1+k+fail)/(B+1)
    p <- if (m>0L) (1+k)/(m+1) else rep(NA_real_,3L)
    mcse <- if (m>0L) sqrt((k/m)*(1-k/m)/m) else rep(NA_real_,3L)
  }
  data.frame(Test=names(observed),Statistic=unname(observed),
             Exceedances=unname(k),P_value=unname(p),
             P_lower=unname(lo),P_upper=unname(hi),MCSE=unname(mcse),
             row.names=NULL)
}

# B=0: descriptive statistics only. workers>1 uses PSOCK (Windows compatible).
# checkpoint_dir is dedicated to one fixed analysis; never mix runs.
# For a supplied fit, use the same fit_seed and fit_control as the original fit.
#' Goodness-of-fit tests for the generalized Lambert-normal distribution
#'
#' Compute Kolmogorov--Smirnov (KS), Cramer--von Mises (CvM) and
#' Anderson--Darling (AD) statistics and calibrate them by parametric
#' bootstrap with parameter re-estimation.
#' @param x Numeric vector of at least five finite, nonconstant observations.
#' @param fit Optional accepted object returned by \code{fitGLN_mle} for
#'   the same data. If NULL, the model is fitted internally. Use the same
#'   fitting controls and fit seed as in the original fit when supplying it.
#' @param B Nonnegative integer number of bootstrap replicates. Use zero
#'   to compute descriptive goodness-of-fit statistics without p-values.
#' @param seed Nonnegative integer seed for generating replicate-specific seeds.
#' @param fit_seed Nonnegative integer seed for the fitting algorithm.
#' @param n_screen,n_final Positive integer numbers of screening starts and
#'   candidates retained for refinement, passed to \code{fitGLN_mle}.
#' @param retries Nonnegative integer maximum number of additional fitting
#'   attempts after an unsuccessful attempt. Each retry uses the same sample
#'   with an incremented fitting seed.
#' @param fit_control Uniquely named list of additional arguments to
#'   \code{fitGLN_mle}, excluding x, seed, verbose, n_screen and n_final.
#' @param workers Positive integer number of workers. One uses sequential
#'   execution; larger values use a PSOCK cluster for pending replicates.
#' @param checkpoint_dir Optional directory dedicated to a single analysis.
#'   Completed replicate records and a manifest are saved as RDS files.
#'   Compatible subsequent calls resume from these records, including failures.
#' @param source_dir Retained for compatibility; currently unused. Workers
#'   receive the loaded functions rather than sourcing files from this directory.
#' @param verbose Logical; report bootstrap progress.
#' @param round_digits NULL for unrounded simulated data, or an integer from
#'   zero to 15 specifying decimal rounding of bootstrap samples. Observed
#'   data must already conform to this precision.
#' @param valid Logical; show the number of validated replicates when printing.
#' @param time Logical; show computational timing when printing.
#' @details The fitted domain follows \code{fitGLN_mle}: real mu, positive
#'   sigma, alpha greater than -1 and positive beta. A supplied fit must be
#'   accepted and agree with the sample size and recomputed log-likelihood.
#'   Each bootstrap sample is generated from the observed fitted model and
#'   refitted before computing its test statistics. Only accepted fits with
#'   finite statistics enter the conditional Monte Carlo p-values. The caller's
#'   RNG state is restored. Ties without specified rounding trigger a warning;
#'   rounding does not account for dependence or clustering.
#'
#'   If m of B replicates are validated and k of those have statistics at
#'   least as large as the observed statistic, the reported p-value is
#'   (1+k)/(m+1) for m > 0. The lower and upper bounds are (1+k)/(B+1)
#'   and (1+k+B-m)/(B+1), respectively, treating unresolved exceedances
#'   as unknown. These are not confidence intervals. MCSE is the plug-in
#'   binomial standard error based on k/m and m. Conditional p-values may
#'   be affected by selective fitting failures; a warning is issued when
#'   fewer than 95 percent of requested replicates are validated. If none
#'   are validated, p-values and MCSE are unavailable. With B = 0, all
#'   bootstrap-based summaries are missing.
#'
#'   Checkpoints require identical data, fitted parameters, settings, seeds
#'   and recorded function signatures; incompatible analyses are rejected.
#'   Use a new directory to rerun failed replicates or change the analysis.
#' @return An object of class \code{gofGLN}, a list containing:
#'   \describe{
#'     \item{statistics}{Named vector of observed KS, CvM and AD statistics.}
#'     \item{p_values}{Named vector of conditional bootstrap p-values.}
#'     \item{results}{Data frame with Test, Statistic, Exceedances, P_value,
#'       P_lower, P_upper and MCSE.}
#'     \item{bootstrap}{Replicate-level data frame with identifiers, seeds,
#'       acceptance indicators, attempts, statistics, reasons and elapsed times.}
#'     \item{diagnostics}{Requested, successful, failed, success_rate, retried,
#'       resumed, ties, round_digits and call_elapsed diagnostics (elapsed
#'       times in seconds).}
#'     \item{records}{Full replicate records, including fit objects and warnings.}
#'     \item{fit}{Observed fitted model.}
#'     \item{settings}{Bootstrap and fitting settings.}
#'     \item{n}{Sample size.}
#'     \item{valid,time}{Default printing options.}
#'   }
#' @seealso \code{\link{fitGLN_mle}}, \code{\link{pGLN}}, \code{\link{rGLN}}
#' @examples
#' \donttest{
#' set.seed(123)
#' x <- rGLN(500, alpha = 20, beta = 25)
#' fit <- fitGLN_mle(x, seed = 2026L, n_screen = 24L, n_final = 8L)
#' if (fit$accepted) {
#'   g <- gofGLN(x, fit = fit, B = 0L, workers = 1L)
#'   print(g)
#'   # A small bootstrap run for illustration, not final inference:
#'   g <- gofGLN(x, fit = fit, B = 10L, workers = 1L, valid = TRUE)
#'   print(g)
#' }
#' }
#' @importFrom stats pnorm sd setNames median
#' @importFrom utils flush.console
#' @export
gofGLN <- function(x, fit=NULL, B=1000L, seed=2026L, fit_seed=2026L,
                   n_screen=24L, n_final=8L, retries=1L,
                   fit_control=list(), workers=4L, checkpoint_dir=NULL,
                   source_dir="R", verbose=TRUE, round_digits=NULL,
                   valid=FALSE, time=FALSE) {
  call_start <- proc.time()[3L]
  if (!is.logical(time) || length(time)!=1L || is.na(time))
    stop("time must be TRUE or FALSE.")
  if (!is.logical(valid) || length(valid)!=1L || is.na(valid))
    stop("valid must be TRUE or FALSE.")
  if (!is.null(round_digits)) {
    round_digits <- .gln_gof_int(round_digits,"round_digits")
    if (round_digits>15L) stop("round_digits must be <= 15.")
  }
  B <- .gln_gof_int(B,"B"); seed <- .gln_gof_int(seed,"seed")
  fit_seed <- .gln_gof_int(fit_seed,"fit_seed")
  retries <- .gln_gof_int(retries,"retries")
  workers <- .gln_gof_int(workers,"workers",1L)
  n_screen <- .gln_gof_int(n_screen,"n_screen",1L)
  n_final <- .gln_gof_int(n_final,"n_final",1L)
  if (as.double(fit_seed)+retries>.Machine$integer.max) stop("Retry seed overflow.")
  if (!is.numeric(x) || length(x)<5L || any(!is.finite(x)) ||
      !is.finite(sd(x)) || sd(x)<=0) stop("Require finite nonconstant data, n >= 5.")
  x <- as.numeric(x); n <- length(x)
  if (!is.null(round_digits) && any(x != round(x,digits=round_digits)))
    stop("Observed data do not match round_digits; check measurement precision.")
  if (!is.list(fit_control) || (length(fit_control) &&
      (is.null(names(fit_control)) || any(!nzchar(names(fit_control))) || anyDuplicated(names(fit_control)))))
    stop("fit_control must be a uniquely named list.")
  allowed <- setdiff(names(formals(fitGLN_mle)),c("x","seed","verbose","n_screen","n_final"))
  if (any(!names(fit_control) %in% allowed)) stop("Unknown or reserved fit_control argument.")
  control <- c(list(n_screen=n_screen,n_final=n_final),fit_control)
  rng_kind <- RNGkind()
  had_rng <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if (had_rng) old_rng <- get(".Random.seed",envir=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(rng_kind))
    if (had_rng) assign(".Random.seed",old_rng,envir=.GlobalEnv)
    else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  if (is.null(fit)) {
    for (j in 0:retries) {
      fit <- .gln_gof_fit(x,fit_seed+j,control)
      if (isTRUE(fit$accepted)) break
    }
  }
  if (!isTRUE(fit$accepted)) stop("Observed GLN fit was not accepted.")
  theta <- fit$coefficients[c("mu","sigma","alpha","beta")]
  gln_check_params(theta[1],theta[2],theta[3],theta[4])
  if (theta["beta"]<=0) stop("Bootstrap estimator requires beta > 0.")
  ll <- sum(do.call(dGLN,c(list(x=x,log=TRUE),as.list(theta))))
  if (length(fit$n)!=1L || fit$n!=n || length(fit$logLik)!=1L ||
      !is.finite(ll) || !is.finite(fit$logLik) || abs(ll-fit$logLik)>1e-5)
    stop("Supplied fit is inconsistent with x.")
  observed <- .gln_gof_statistics(x,theta)
  set.seed(seed)
  seeds <- if (B) sample.int(.Machine$integer.max,B,replace=FALSE) else integer()
  # Record loaded source signatures to reject incompatible resumed runs.
  core <- c("gln_check_params","gln_logWexp","pGLN","qGLN","rGLN","dGLN","log_dGLN","fitGLN_mle",
            ".gln_gof_names",".gln_gof_logtails",".gln_gof_statistics",".gln_gof_fit",".gln_gof_rep")
  signature <- function(fn) list(formals=deparse(formals(fn)),body=deparse(body(fn)))
  signatures <- setNames(lapply(core,function(s) signature(get(s,mode="function"))),core)
  settings <- list(B=B,seed=seed,fit_seed=fit_seed,retries=retries,fit_control=control,
                   round_digits=round_digits,RNGkind=rng_kind,R=R.version.string,numDeriv=as.character(utils::packageVersion("numDeriv")))
  manifest <- list(version=2L,x=x,theta=theta,observed=observed,settings=settings,seeds=seeds,signatures=signatures)
  records <- vector("list",B)
  if (!is.null(checkpoint_dir)) {
    dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
    mf <- file.path(checkpoint_dir,"manifest.rds")
    if (file.exists(mf)) {
      if (!identical(readRDS(mf),manifest)) stop("Checkpoint differs from this analysis; use a new directory.")
    } else {
      if (length(list.files(checkpoint_dir,pattern="^rep_[0-9]+[.]rds$"))) stop("Replicate files without manifest.")
      .gln_gof_atomic(manifest,mf)
    }
    path_rep <- function(i) file.path(checkpoint_dir,sprintf("rep_%07d.rds",i))
    for (i in seq_len(B)) if (file.exists(path_rep(i))) {
      r <- readRDS(path_rep(i))
      if (!identical(r$id,i) || !identical(r$seed,seeds[i])) stop("Invalid checkpoint record.")
      records[[i]] <- r
    }
  }
  todo <- which(vapply(records,is.null,logical(1L)))
  if (verbose) {
    if (length(todo)) {
      cat("Running parametric bootstrap...\n")
      if (B-length(todo)>0L)
        cat(sprintf("%d/%d processed (%.1f%%) [resumed]\n",
                    B-length(todo), B, 100*(B-length(todo))/B))
    } else if (B>0L) cat("Bootstrap results loaded from checkpoints.\n")
    flush.console()
  }
  cl <- NULL
  if (workers>1L && length(todo)) {
    # Transfer the actual loaded functions, not copies read from disk.
    # Explicitly include the private dependency of the distribution functions.
    worker_names <- unique(c(core, ".gln_need_utils"))
    worker_functions <- setNames(lapply(worker_names, function(nm) {
      get(nm, mode = "function", envir = environment(gofGLN), inherits = TRUE)
    }), worker_names)
    cl <- parallel::makePSOCKcluster(min(workers,length(todo)))
    on.exit(parallel::stopCluster(cl),add=TRUE)
    worker_init <- function(funs, core) {
      # Rebind each transferred function to the worker global environment.
      # No source(), sys.source(), or implicit dependency lookup is needed.
      target <- globalenv()
      for (nm in names(funs)) {
        f <- funs[[nm]]
        environment(f) <- target
        assign(nm, f, envir = target)
      }
      missing <- names(funs)[!vapply(names(funs), function(nm) {
        exists(nm, envir = target, mode = "function", inherits = FALSE)
      }, logical(1L))]
      if (length(missing)) stop("Missing worker functions: ", paste(missing, collapse = ", "))
      if (!requireNamespace("numDeriv", quietly = TRUE))
        stop("numDeriv is unavailable on a worker.")
      # Exercise the dependency chain before running expensive fits.
      get("gln_check_params", envir = target)(0, 1, 1, 0)
      check <- get(".gln_gof_statistics", envir = target)(
        c(-1, 0, 1), c(mu=0, sigma=1, alpha=1, beta=0))
      if (!all(is.finite(check))) stop("Worker GOF preflight failed.")
      stats::setNames(lapply(core, function(nm) {
        f <- get(nm, envir = target, mode = "function", inherits = FALSE)
        list(formals = deparse(formals(f)), body = deparse(body(f)))
      }), core)
    }
    environment(worker_init) <- baseenv()
    ws <- parallel::clusterCall(cl, worker_init, worker_functions, core)
    if (!all(vapply(ws,identical,logical(1L),y=signatures)))
      stop("Worker functions differ from loaded functions.")
    worker_rep <- function(i, ...) {
      f <- get(".gln_gof_rep", envir = globalenv(), mode = "function", inherits = FALSE)
      f(i, ...)
    }
    environment(worker_rep) <- baseenv()
  }
  args <- list(seeds=seeds,theta=theta,n=n,fit_seed=fit_seed,retries=retries,control=control,rng_kind=rng_kind,round_digits=round_digits)
  # Save each completed batch (one replicate when workers=1).
  if (length(todo)) for (first in seq.int(1L,length(todo),by=workers)) {
    ids <- todo[first:min(length(todo),first+workers-1L)]
    batch <- if (is.null(cl)) lapply(ids,function(i) do.call(.gln_gof_rep,c(list(i=i),args))) else
      do.call(parallel::parLapply,c(list(cl=cl,X=ids,fun=worker_rep),args))
    for (j in seq_along(ids)) {
      i <- ids[j]; records[[i]] <- batch[[j]]
      if (!is.null(checkpoint_dir)) .gln_gof_atomic(batch[[j]],path_rep(i))
    }
    if (verbose) {
      processed <- B-length(todo)+first+length(ids)-1L
      cat(sprintf("%d/%d processed (%.1f%%)\n",
                  processed, B, 100*processed/B))
      flush.console()
    }
  }
  boot <- data.frame(Replicate=seq_len(B),Seed=seeds,Accepted=logical(B),Attempts=integer(B),
                     KS=rep(NA_real_,B),CvM=rep(NA_real_,B),AD=rep(NA_real_,B),
                     Reason=character(B),Elapsed=rep(NA_real_,B))
  for (i in seq_len(B)) {
    r <- records[[i]]
    boot$Accepted[i] <- r$accepted; boot$Attempts[i] <- r$attempts
    boot[i,c("KS","CvM","AD")] <- as.list(r$statistics)
    boot$Reason[i] <- r$reason; boot$Elapsed[i] <- r$elapsed
  }
  tab <- .gln_gof_table(observed,boot,B)
  m <- sum(boot$Accepted)
  if (B>0L && m==0L)
    warning("No validated bootstrap replicates: p-values unavailable.")
  else if (B>0L && m/B<0.95)
    warning("Fewer than 95% of bootstrap replicates validated; interpret p-values cautiously (see diagnostics and P_lower/P_upper).")
  if (anyDuplicated(x) && is.null(round_digits))
    warning("Ties in observed data: continuous iid bootstrap does not reproduce rounding or clustering.")
  structure(list(statistics=observed,p_values=setNames(tab$P_value,tab$Test),results=tab,
                 bootstrap=boot,diagnostics=list(requested=B,successful=m,failed=B-m,
                   success_rate=if (B) m/B else NA_real_,retried=sum(boot$Attempts>1L),
                   resumed=B-length(todo),ties=anyDuplicated(x)>0L,round_digits=round_digits,
                   call_elapsed=unname(proc.time()[3L]-call_start)),
                 records=records,fit=fit,settings=settings,n=n,valid=valid,time=time),class="gofGLN")
}

#' Print GL-Normal goodness-of-fit results
#'
#' Display the observed test statistics and conditional bootstrap p-values,
#' with optional validation and computational timing summaries.
#' @rdname GLN_gof_methods
#' @param x An object of class \code{gofGLN}.
#' @param digits Number of decimal places used to display statistics and
#'   p-values; stored values retain their original precision.
#' @param ... Additional arguments, currently unused.
#' @param valid Logical; report the number and percentage of validated replicates.
#' @param time Logical; report computational timing, when available.
#' @param timing_workers Optional positive integer historical worker count.
#'   For resumed analyses, this permits an estimated total time by summing
#'   the maximum replicate time within each consecutive batch of that size.
#'   Use only if the original run used exactly this batching scheme.
#' @details Mean and median replicate times include failed replicates when
#'   all timings are available. Total call time is reported for non-resumed
#'   runs. Historical batch estimates omit overhead and are not measured
#'   wall-clock times. With B = 0 only descriptive statistics are displayed.
#' @return Invisibly returns x, unchanged.
#' @seealso \code{\link{gofGLN}}
#' @export
print.gofGLN <- function(x,digits=6,...,valid=isTRUE(x$valid),time=isTRUE(x$time),
                         timing_workers=NULL) {
  # Supply timing_workers only for a known historical run in consecutive batches.
  if (!is.null(timing_workers))
    timing_workers <- .gln_gof_int(timing_workers,"timing_workers",1L)
  if (!is.logical(time) || length(time)!=1L || is.na(time))
    stop("time must be TRUE or FALSE.")
  if (!is.logical(valid) || length(valid)!=1L || is.na(valid))
    stop("valid must be TRUE or FALSE.")
  cat("GL-Normal goodness-of-fit tests\n\n")
  tab <- x$results[,c("Test","Statistic","P_value"),drop=FALSE]
  # Fixed decimal places for presentation only; stored values retain precision.
  for (nm in c("Statistic","P_value"))
    tab[[nm]] <- formatC(tab[[nm]],format="f",digits=digits)
  print(tab,row.names=FALSE,right=TRUE)
  B <- x$diagnostics$requested
  m <- x$diagnostics$successful
  if (valid && B>0L)
    cat(sprintf("\nValidated bootstrap replicates: %d/%d (%.1f%%)\n",m,B,100*m/B))
  if (time && B>0L) {
    elapsed <- x$bootstrap$Elapsed
    times_ok <- length(elapsed)==B && all(is.finite(elapsed)) && all(elapsed>=0)
    call_elapsed <- x$diagnostics$call_elapsed
    resumed <- x$diagnostics$resumed
    full_call <- length(call_elapsed)==1L && is.finite(call_elapsed) &&
      call_elapsed>=0 && length(resumed)==1L && !is.na(resumed) && resumed==0L
    if (times_ok || full_call) {
      cat("\nComputational time:\n")
      if (times_ok) {
        cat(sprintf(" Mean per replicate:    %.2f seconds\n",mean(elapsed)))
        cat(sprintf(" Median per replicate:  %.2f seconds\n",median(elapsed)))
      }
      if (full_call) {
        cat(sprintf(" Total execution time:  %.2f hours\n",call_elapsed/3600))
      } else if (times_ok && !is.null(timing_workers)) {
        # Historical estimate: assumes all replicates ran in consecutive batches
        # of this size, with no changes of worker count or batch membership.
        ids <- x$bootstrap$Replicate
        if (length(ids)!=B || anyNA(ids) || !identical(sort(as.integer(ids)),seq_len(B)))
          stop("Invalid replicate identifiers for batch timing estimate.")
        elapsed <- elapsed[order(ids)]
        batch <- ceiling(seq_along(elapsed)/timing_workers)
        estimate <- sum(tapply(elapsed,batch,max))
        cat(sprintf(" Estimated total time:  %.2f hours (%d workers)\n",
                    estimate/3600,timing_workers))
      }
    }
  }
  if (B==0L) cat("\nDescriptive statistics only.\n")
  invisible(x)
}
