# ============================================================
# GL-NORMAL: MONTE CARLO SIMULATION -- SCENARIO A
# ============================================================

# Run from the root of the full source repository.
# Archived manuscript results are read-only inputs.
# New simulations are sequential and can resume from their own checkpoints.

# 1. Package -------------------------------------------------

library(glnorm)

if (!requireNamespace("numDeriv", quietly = TRUE)) {
  stop("Package numDeriv is required.")
}


# 2. Configuration -------------------------------------------

truth <- c(
  mu = 0,
  sigma = 1,
  alpha = 15,
  beta = 15
)

sample_sizes <- seq.int(100L, 1000L, by = 25L)

B <- 1000L

confidence <- 0.95

zcrit <- qnorm(1 - (1 - confidence) / 2)

params <- names(truth)

checkpoint_every <- 25L


# FALSE: reproduce the manuscript from archived checkpoints.
# TRUE: run or resume a new study under results_new/.
force_recompute <- FALSE

# Change this identifier for a different new study. Keep it to resume.
run_id <- "run_001"

stopifnot(is.logical(force_recompute), length(force_recompute) == 1L,
          !is.na(force_recompute))
run_simulation <- force_recompute

if (run_simulation) {
  stopifnot(is.character(run_id), length(run_id) == 1L,
            !is.na(run_id), grepl("^run_[A-Za-z0-9_-]+$", run_id))
  output_dir <- file.path("results_new", "simulations", "scenario_A", run_id)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(output_dir))
  # Reject redirected output directories that resolve inside the archive.
  archive_root <- normalizePath("results", winslash = "/", mustWork = FALSE)
  target_root <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  if (.Platform$OS.type == "windows") {
    archive_root <- tolower(archive_root)
    target_root <- tolower(target_root)
  }
  if (identical(target_root, archive_root) ||
      startsWith(target_root, paste0(archive_root, "/"))) {
    stop("New results must not be written inside the manuscript archive.")
  }
} else {
  output_dir <- "results/simulations/scenario_A"
  if (!dir.exists(output_dir)) {
    stop("Archived results are missing. Use the full source repository.")
  }
}


# Maximum likelihood estimation

control_full <- list(
  n_screen = 24L,
  n_final = 8L,
  screen_maxit = 180L,
  final_maxit = 1200L,
  polish_maxit = 800L,
  rescue_top = 8L,
  rescue_maxit = 1800L,
  gradient_tol = 1e-5,
  original_gradient_tol = 1e-5,
  beta_gradient_tol = 1e-5,
  verbose = FALSE
)


# Profile likelihood audit

profile_grid <- c(
  0, 1, 2, 5, 8, 12, 18, 25, 30,
  35, 40, 45, 50, 55, 60, 75, 110, 160
)

profile_alpha_threshold <- 35
profile_beta_threshold <- 25
profile_se_alpha_threshold <- 20

enable_profile_audit <- TRUE

audit_normal_probability <- 0.02


# Computational configuration

configuration <- list(
  truth = truth,
  sample_sizes = sample_sizes,
  B = B,
  confidence = confidence,
  control_full = control_full,
  profile_grid = profile_grid,
  profile_alpha_threshold = profile_alpha_threshold,
  profile_beta_threshold = profile_beta_threshold,
  profile_se_alpha_threshold = profile_se_alpha_threshold,
  enable_profile_audit = enable_profile_audit,
  audit_normal_probability = audit_normal_probability,
  seed_scheme = paste0(
    "data=20261120+100000*j+b; ",
    "fit=30000+100000*j+b; ",
    "audit=800000+100000*j+b"
  )
)


# Check stored configuration

config_file <- file.path(
  output_dir,
  "configuracion.rds"
)

if (file.exists(config_file)) {

  old_config <- readRDS(config_file)

  if (!identical(old_config, configuration)) {
    stop(
      "Stored configuration is incompatible.",
      call. = FALSE
    )
  }

} else {

  existing_checkpoints <- list.files(
    output_dir,
    pattern = "^detalle_n[0-9]+\\.rds$"
  )

  if (length(existing_checkpoints) > 0L) {
    stop("Checkpoints exist but configuration is missing.")
  }

  if (!run_simulation) {
    stop("No stored results. Set force_recompute = TRUE for a new study.")
  }

  saveRDS(configuration, config_file)

}


# Record software provenance for new studies only.
if (run_simulation) {
  provenance_file <- file.path(output_dir, "provenance.rds")
  provenance <- list(package_version = as.character(packageVersion("glnorm")),
                     session = sessionInfo())
  if (file.exists(provenance_file)) {
    old_provenance <- readRDS(provenance_file)
    if (!identical(old_provenance$package_version, provenance$package_version)) {
      stop("Package version differs from the stored run; choose a new run_id.")
    }
  } else {
    saveRDS(provenance, provenance_file)
  }
}


# 3. Numerical helpers ---------------------------------------


# Safe model fitting

safe_call <- function(fun, args) {

  tryCatch(

    do.call(fun, args),

    error = function(e) {

      list(
        accepted = FALSE,
        reason = paste0(
          "ERROR: ",
          conditionMessage(e)
        )
      )

    }

  )

}


# Extract numerical diagnostics

num_field <- function(object, name) {

  value <- object[[name]]

  if (
    is.null(value) ||
    length(value) != 1L ||
    !is.numeric(value) ||
    !is.finite(value)
  ) {
    return(NA_real_)
  }

  as.numeric(value)

}


# Extract parameter estimates and standard errors

num_param <- function(
    object,
    key,
    field = "coefficients"
) {

  value <- object[[field]]

  if (
    is.null(value) ||
    is.null(names(value)) ||
    !(key %in% names(value)) ||
    !is.finite(value[[key]])
  ) {
    return(NA_real_)
  }

  unname(as.numeric(value[[key]]))

}


# Extract validation status

reason_of <- function(object) {

  if (isTRUE(object$accepted)) {
    return("OK")
  }

  if (is.null(object$reason)) {
    return("NO_ACEPTADO")
  }

  paste(
    substr(as.character(object$reason), 1L, 160L),
    collapse = ";"
  )

}


# Diagnostic criteria for profile audit

needs_audit <- function(fit) {

  if (!isTRUE(fit$accepted)) {
    return(TRUE)
  }

  a <- num_param(fit, "alpha")

  b <- num_param(fit, "beta")

  se_a <- num_param(fit, "alpha", "se")

  any(!is.finite(c(a, b, se_a))) ||
    a > profile_alpha_threshold ||
    b > profile_beta_threshold ||
    se_a > profile_se_alpha_threshold

}


# Independent random audit

should_randomly_audit <- function(j, b) {

  set.seed(
    as.integer(800000L + 100000L * j + b)
  )

  runif(1L) < audit_normal_probability

}


# 4. Monte Carlo replicate ------------------------------------

run_one <- function(n, j, b) {

  # Independent seeds

  data_seed <- as.integer(
    20261120L + 100000L * j + b
  )

  fit_seed <- as.integer(
    30000L + 100000L * j + b
  )


  # Random sample

  set.seed(data_seed)

  x <- rGLN(
    n,
    truth[["mu"]],
    truth[["sigma"]],
    truth[["alpha"]],
    truth[["beta"]]
  )

  start <- proc.time()[["elapsed"]]


  # Maximum likelihood estimation

  full <- safe_call(
    fitGLN_mle,
    c(
      list(x = x, seed = fit_seed),
      control_full
    )
  )


  # Profile audit criteria

  audit_trigger <- needs_audit(full)

  audit_random <-
    !audit_trigger &&
    should_randomly_audit(j, b)

  audited <-
    enable_profile_audit &&
    (audit_trigger || audit_random)

  rescue <- NULL

  selected <- full

  method <- "simultaneo_corregido"


  # Profile likelihood audit and rescue

  if (audited) {

    rescue <- safe_call(
      glnorm:::fitGLN_mle_profile_rescue,
      list(
        x = x,
        seed = fit_seed,
        alpha_grid = profile_grid,
        max_profile_starts = 8L,
        full_control = control_full,
        verbose = FALSE
      )
    )

    if (isTRUE(rescue$accepted)) {

      if (
        !isTRUE(full$accepted) ||
        rescue$logLik > full$logLik + 1e-7
      ) {

        selected <- rescue

        method <- "rescate_perfil"

      } else {

        method <- "simultaneo_auditado"

      }

    } else if (
      isTRUE(full$accepted) &&
      is.finite(num_field(rescue, "max_profile_logLik")) &&
      num_field(rescue, "max_profile_logLik") >
        full$logLik + 1e-5
    ) {

      selected <- list(
        accepted = FALSE,
        reason = "Perfil restringido supera maximo completo"
      )

      method <- "inconsistencia_orden_LL"

    } else {

      method <- if (isTRUE(full$accepted)) {
        "simultaneo_auditoria_inconclusa"
      } else {
        "sin_maximo_validado"
      }

    }

  }


  # Extract estimates and standard errors

  ok <- isTRUE(selected$accepted)

  est <- setNames(
    vapply(
      params,
      function(p) {
        if (ok) num_param(selected, p) else NA_real_
      },
      numeric(1L)
    ),
    params
  )

  se <- setNames(
    vapply(
      params,
      function(p) {
        if (ok) num_param(selected, p, "se") else NA_real_
      },
      numeric(1L)
    ),
    params
  )


  # Numerical diagnostics

  ll <- if (ok) {
    num_field(selected, "logLik")
  } else {
    NA_real_
  }

  g1 <- if (ok) {
    num_field(selected, "gradient_mean_max")
  } else {
    NA_real_
  }

  g2 <- if (ok) {
    num_field(selected, "gradient_original_mean_max")
  } else {
    NA_real_
  }

  lm <- if (ok) {
    num_field(selected, "lambda_min")
  } else {
    NA_real_
  }


  # Final numerical validation

  if (
    ok &&
    (
      !all(is.finite(c(est, se, ll, g1, g2, lm))) ||
      any(se <= 0) ||
      lm <= 0
    )
  ) {

    ok <- FALSE

    method <- "diagnostico_incompleto"

  }

  if (!ok) {

    est[] <- NA_real_
    se[] <- NA_real_

    ll <- NA_real_
    g1 <- NA_real_
    g2 <- NA_real_
    lm <- NA_real_

  }


  # Computational time

  elapsed <- proc.time()[["elapsed"]] - start


  # Replicate results

  out <- data.frame(
    n = n,
    replicate = b,
    data_seed = data_seed,
    fit_seed = fit_seed,
    accepted = ok,
    profile_audited = audited,
    audit_trigger = audit_trigger,
    audit_random = audit_random,
    profile_rescue_ok = if (is.null(rescue)) {
      NA
    } else {
      isTRUE(rescue$accepted)
    },
    method = method,
    mu_hat = unname(est["mu"]),
    sigma_hat = unname(est["sigma"]),
    alpha_hat = unname(est["alpha"]),
    beta_hat = unname(est["beta"]),
    se_mu = unname(se["mu"]),
    se_sigma = unname(se["sigma"]),
    se_alpha = unname(se["alpha"]),
    se_beta = unname(se["beta"]),
    logLik = ll,
    gradient_eta = g1,
    gradient_original = g2,
    lambda_min = lm,
    elapsed_sec = elapsed,
    reason = if (ok) "OK" else reason_of(selected),
    stringsAsFactors = FALSE
  )


  # Wald confidence intervals

  for (p in params) {

    out[[paste0(p, "_WaldCP")]] <- if (ok) {

      abs(est[[p]] - truth[[p]]) <=
        zcrit * se[[p]]

    } else {

      NA

    }

    out[[paste0(p, "_WaldLength")]] <- if (ok) {

      2 * zcrit * se[[p]]

    } else {

      NA_real_

    }

  }

  out

}


# 5. Checkpoints ----------------------------------------------


# Checkpoint file

checkpoint_file <- function(n) {

  file.path(
    output_dir,
    sprintf("detalle_n%04d.rds", n)
  )

}


# Load checkpoint

load_checkpoint <- function(n) {

  file <- checkpoint_file(n)

  if (!file.exists(file)) {
    return(NULL)
  }

  d <- readRDS(file)

  required_columns <- c(
    "n",
    "replicate",
    "data_seed",
    "fit_seed",
    "accepted",
    "profile_audited",
    "audit_trigger",
    "audit_random",
    "profile_rescue_ok",
    "method",
    "mu_hat",
    "sigma_hat",
    "alpha_hat",
    "beta_hat",
    "se_mu",
    "se_sigma",
    "se_alpha",
    "se_beta",
    "logLik",
    "gradient_eta",
    "gradient_original",
    "lambda_min",
    "elapsed_sec",
    "reason",
    paste0(params, "_WaldCP"),
    paste0(params, "_WaldLength")
  )

  stopifnot(
    is.data.frame(d),
    nrow(d) >= 1L,
    nrow(d) <= B,
    all(required_columns %in% names(d)),
    all(d$n == n),
    identical(
      as.integer(d$replicate),
      seq_len(nrow(d))
    ),
    is.logical(d$accepted),
    !anyNA(d$accepted),
    all(is.finite(d$elapsed_sec)),
    all(d$elapsed_sec >= 0)
  )


  # Verify stored seeds

  j <- match(n, sample_sizes)

  stopifnot(
    all(
      d$data_seed ==
        20261120L + 100000L * j + d$replicate
    ),
    all(
      d$fit_seed ==
        30000L + 100000L * j + d$replicate
    )
  )

  d

}


# Save checkpoint

write_checkpoint <- function(d, n) {

  if (!run_simulation) stop("Archived checkpoints are read-only.")

  target <- checkpoint_file(n)

  tmp <- paste0(target, ".tmp")

  saveRDS(
    d,
    tmp,
    compress = TRUE
  )

  stopifnot(
    identical(readRDS(tmp), d)
  )

  if (!file.copy(tmp, target, overwrite = TRUE)) {
    stop("Could not save checkpoint: ", target)
  }

  unlink(tmp)

}


# 6. Numerical summaries -------------------------------------


# Summary for each sample size

summarize_one <- function(d) {

  n <- unique(d$n)

  valid <- d[d$accepted, , drop = FALSE]

  N <- nrow(valid)

  ans <- data.frame(
    n = n,
    B_planned = B,
    B_completed = nrow(d),
    accepted = N,
    acceptance = N / nrow(d),
    audited = sum(d$profile_audited),
    audited_random = sum(
      d$audit_random & d$profile_audited
    ),
    rescued = sum(d$method == "rescate_perfil"),
    elapsed_hours = sum(d$elapsed_sec) / 3600,
    mean_elapsed_sec = mean(d$elapsed_sec)
  )


  # Parameter-specific performance measures

  for (p in params) {

    estimates <- valid[[paste0(p, "_hat")]]

    standard_errors <- valid[[paste0("se_", p)]]

    errors <- estimates - truth[[p]]

    ans[[paste0(p, "_bias")]] <- if (N) {
      mean(errors)
    } else {
      NA_real_
    }

    ans[[paste0(p, "_rmse")]] <- if (N) {
      sqrt(mean(errors^2))
    } else {
      NA_real_
    }

    ans[[paste0(p, "_sd")]] <- if (N > 1L) {
      sd(estimates)
    } else {
      NA_real_
    }

    ans[[paste0(p, "_meanSE")]] <- if (N) {
      mean(standard_errors)
    } else {
      NA_real_
    }

    ans[[paste0(p, "_WaldCP")]] <- if (N) {
      mean(valid[[paste0(p, "_WaldCP")]])
    } else {
      NA_real_
    }

    ans[[paste0(p, "_WaldLength")]] <- if (N) {
      mean(valid[[paste0(p, "_WaldLength")]])
    } else {
      NA_real_
    }

  }

  ans

}


# Load and summarize all checkpoints

load_all <- function() {

  checkpoints <- lapply(
    sample_sizes,
    load_checkpoint
  )

  checkpoints <- Filter(
    Negate(is.null),
    checkpoints
  )

  if (length(checkpoints) == 0L) {
    return(NULL)
  }

  detail <- do.call(rbind, checkpoints)

  rownames(detail) <- NULL

  summary <- do.call(
    rbind,
    lapply(checkpoints, summarize_one)
  )

  rownames(summary) <- NULL

  list(
    detail = detail,
    summary = summary
  )

}


# Save numerical results

write_outputs <- function() {

  if (!run_simulation) stop("Archived results are read-only.")

  ans <- load_all()

  if (is.null(ans)) {
    return(invisible(NULL))
  }

  saveRDS(
    ans$summary,
    file.path(output_dir, "resumen.rds")
  )

  write.csv(
    ans$summary,
    file.path(output_dir, "resumen.csv"),
    row.names = FALSE
  )

  write.csv(
    ans$detail,
    file.path(output_dir, "detalle.csv"),
    row.names = FALSE
  )

  invisible(ans)

}


# 7. Run or recover simulations -------------------------------


# Inspect stored checkpoints

checkpoints <- lapply(
  sample_sizes,
  load_checkpoint
)

completed <- vapply(

  checkpoints,

  function(d) {

    if (is.null(d)) 0L else nrow(d)

  },

  integer(1L)

)

rm(checkpoints)

total_replicates <- length(sample_sizes) * B

cat(sprintf(
  "\nScenario A: %d/%d replicates stored.\n",
  sum(completed),
  total_replicates
))


# Prevent accidental simulations

if (!run_simulation && any(completed != B)) {

  stop(
    paste(
      "Incomplete results.",
      "Restore checkpoints or set force_recompute = TRUE for a new study."
    ),
    call. = FALSE
  )

}


# Compute missing replicates

if (run_simulation) {

  for (j in seq_along(sample_sizes)) {

    n <- sample_sizes[j]

    d <- load_checkpoint(n)

    done <- completed[j]

    if (done == B) {
      next
    }

    cat(sprintf(
      "\nn = %d: resuming from %d/%d\n",
      n,
      done,
      B
    ))

    new_rows <- vector(
      "list",
      B - done
    )


    for (b in seq.int(done + 1L, B)) {

      new_rows[[b - done]] <- run_one(n, j, b)


      # Save intermediate results

      if (b %% checkpoint_every == 0L || b == B) {

        block <- do.call(
          rbind,
          new_rows[seq_len(b - done)]
        )

        current <- if (is.null(d)) {
          block
        } else {
          rbind(d, block)
        }

        write_checkpoint(current, n)

        cat(sprintf(
          "n = %d | %d/%d processed | accepted: %d\n",
          n,
          b,
          B,
          sum(current$accepted)
        ))

        flush.console()

      }

    }

    write_outputs()

  }

}


# 8. Final results --------------------------------------------

GLN_MC_grid25 <- load_all()

stopifnot(
  !is.null(GLN_MC_grid25),
  nrow(GLN_MC_grid25$detail) == total_replicates,
  identical(
    as.integer(GLN_MC_grid25$summary$n),
    sample_sizes
  ),
  all(GLN_MC_grid25$summary$B_completed == B)
)


# Save consolidated results

if (run_simulation) {
  GLN_MC_grid25 <- write_outputs()
} else {
  cat("\nReproduction mode: archived checkpoints were read without writing results.\n")
}


# Parameter estimation results

print(

  GLN_MC_grid25$summary[, c(
    "n",
    "B_completed",
    "accepted",
    "audited",
    "rescued",
    "alpha_bias",
    "alpha_rmse",
    "alpha_WaldCP",
    "beta_bias",
    "beta_rmse",
    "beta_WaldCP"
  )],

  row.names = FALSE,
  digits = 5

)


# Global numerical and computational summary

d <- GLN_MC_grid25$detail

global_summary <- data.frame(
  Replicates = nrow(d),
  Accepted = sum(d$accepted),
  Acceptance = mean(d$accepted),
  Triggered = sum(d$audit_trigger & d$profile_audited),
  Random = sum(d$audit_random & d$profile_audited),
  Audited = sum(d$profile_audited),
  Rescued = sum(d$method == "rescate_perfil"),
  Mean_time_sec = mean(d$elapsed_sec),
  Median_time_sec = median(d$elapsed_sec),
  Cumulative_time_hours = sum(d$elapsed_sec) / 3600
)

cat("\nGlobal simulation summary\n\n")

print(
  global_summary,
  row.names = FALSE,
  digits = 5
)

cat("\nResults directory:", output_dir, "\n")

