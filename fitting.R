# =========================================================
# Fit Sparse Dimension Reduction
#
# Tune on training data, then refit on training plus validation data.
# Try candidates in validation-MSE order until one is accepted.
# Runtime includes preparation, tuning, and refitting, not evaluation.
#
# Returns:
#   B_hat, runtime, selected parameters, tuning, and final-fit details.
#   A failed fit has B_hat = NULL and runtime = NA.
#   G_failure means all G failed during tuning, or all attempted
#   refitted G failed if refitting began. Rank failure is separate.
# =========================================================
fit_sparse_DR <- function(
    X_train,
    y_train,
    X_validation,
    y_validation,
    GM_estimator,
    lambda1_grid,
    lambda2_grid,
    d,
    GM_parameter_grid = NULL,
    fixed_GM_arguments = list(),
    k_validation = NULL,
    orthonormalize = TRUE,
    epsilon = 1e-6
) {
  start_time <- proc.time()[["elapsed"]]

  # Use the same PD threshold in the estimator and solver.
  if ("epsilon" %in% names(formals(GM_estimator))) {
    fixed_GM_arguments$epsilon <- epsilon
  }

  # Cache the training covariance for estimators that accept it.
  if ("Sigma_available" %in% names(formals(GM_estimator))) {
    fixed_GM_arguments$Sigma_available <-
      estimate_covariance_available(X_train)
  }

  tuning <- tune_sparse_DR(
    X_train = X_train,
    y_train = y_train,
    X_validation = X_validation,
    y_validation = y_validation,
    GM_estimator = GM_estimator,
    lambda1_grid = lambda1_grid,
    lambda2_grid = lambda2_grid,
    d = d,
    GM_parameter_grid = GM_parameter_grid,
    fixed_GM_arguments = fixed_GM_arguments,
    k = k_validation,
    orthonormalize = orthonormalize,
    epsilon = epsilon
  )

  validation_results <- tuning$validation_results
  G_failure <- tuning$G_failure
  final_fit <- NULL
  final_parameters <- NULL

  if (nrow(validation_results) > 0) {
    X_final <- rbind(X_train, X_validation)
    y_final <- c(y_train, y_validation)

    # Recompute and cache covariance for the combined sample.
    if ("Sigma_available" %in% names(formals(GM_estimator))) {
      fixed_GM_arguments$Sigma_available <-
        estimate_covariance_available(X_final)
    }

    GM_parameter_names <- names(GM_parameter_grid)
    parameter_names <- c(GM_parameter_names, "lambda1", "lambda2")

    # Check G again during refitting.
    G_failure <- TRUE

    for (i in seq_len(nrow(validation_results))) {
      candidate <- validation_results[i, , drop = FALSE]
      GM_parameters <- as.list(
        candidate[1, GM_parameter_names, drop = FALSE]
      )

      GM_final <- do.call(
        GM_estimator,
        c(
          list(X = X_final, y = y_final),
          fixed_GM_arguments,
          GM_parameters
        )
      )

      fit <- solve_sparse_DR(
        G_hat = GM_final$G_hat,
        M_hat = GM_final$M_hat,
        d = d,
        lambda1 = candidate$lambda1,
        lambda2 = candidate$lambda2,
        epsilon = epsilon,
        G_eigen = GM_final$G_eigen
      )

      # Keep covariance rejection separate from loading rejection.
      if (fit$G_is_PD) {
        G_failure <- FALSE
      }

      if (is.null(fit$B_hat)) {
        next
      }

      final_fit <- fit
      final_fit$H_used <- GM_final$H_used
      final_parameters <- candidate[, parameter_names, drop = FALSE]
      break
    }
  }

  runtime <- proc.time()[["elapsed"]] - start_time

  if (is.null(final_fit$B_hat)) {
    runtime <- NA_real_
  }

  list(
    B_hat = final_fit$B_hat,
    runtime = runtime,
    G_failure = G_failure,
    final_parameters = final_parameters,
    tuning = tuning,
    final_fit = final_fit
  )
}


# =========================================================
# Run One Simulation Replication
#
# Fit and evaluate each method on the same supplied dataset.
# setting and the names of estimation_methods label the results.
# Each method supplies GM_estimator and optional fitting arguments.
# Final evaluation is outside the fitting timer.
#
# Returns:
#   A comparison table and detailed fits for all methods.
# =========================================================
run_one_replication <- function(
    setting,
    dat,
    estimation_methods,
    lambda1_grid,
    lambda2_grid,
    d,
    k_validation = NULL,
    k_test = NULL,
    orthonormalize = TRUE,
    epsilon = 1e-6
) {
  if (is.null(k_test)) {
    k_test <- ceiling(sqrt(nrow(dat$X_test)))
  }

  estimation_results <- vector(
    mode = "list",
    length = length(estimation_methods)
  )
  names(estimation_results) <- names(estimation_methods)
  summary_rows <- estimation_results

  for (estimation_method in names(estimation_methods)) {
    specification <- estimation_methods[[estimation_method]]

    # Pass each method's estimator and optional arguments to the fitter.
    fit <- do.call(
      fit_sparse_DR,
      c(
        list(
          X_train = dat$X_train_missing,
          y_train = dat$y_train,
          X_validation = dat$X_validation,
          y_validation = dat$y_validation,
          lambda1_grid = lambda1_grid,
          lambda2_grid = lambda2_grid,
          d = d,
          k_validation = k_validation,
          orthonormalize = orthonormalize,
          epsilon = epsilon
        ),
        specification
      )
    )

    fit_success <- !is.null(fit$B_hat)

    # Failed fits remain in the table with NA metrics.
    evaluation <- data.frame(
      projection_distance = NA_real_,
      TP1 = NA_real_,
      TP2 = NA_real_,
      FP1 = NA_real_,
      FP2 = NA_real_,
      test_loo_knn_mse = NA_real_,
      loading_similarity1 = NA_real_,
      loading_similarity2 = NA_real_
    )

    if (fit_success) {
      loading_metrics <- evaluate_two_loadings(
        B_hat = fit$B_hat,
        B_true = dat$B_true
      )

      evaluation[names(loading_metrics)] <- loading_metrics
      evaluation$test_loo_knn_mse <- loo_knn_mse(
        X = dat$X_test,
        y = dat$y_test,
        B = fit$B_hat,
        k = k_test,
        orthonormalize = orthonormalize
      )
    }

    summary_rows[[estimation_method]] <- data.frame(
      estimation_method = estimation_method,
      fit_success = fit_success,
      G_failure = fit$G_failure,
      evaluation,
      runtime = fit$runtime
    )

    estimation_results[[estimation_method]] <- fit
  }

  summary_table <- data.frame(
    setting = setting,
    do.call(rbind, summary_rows),
    row.names = NULL
  )

  list(
    summary = summary_table,
    details = estimation_results
  )
}
