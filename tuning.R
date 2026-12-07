# =========================================================
# Tune Sparse Dimension Reduction
#
# Fit training candidates and rank valid fits by validation LOO-KNN MSE.
# Reuse each G, M pair across the lambda grid.
#
# Args:
#   GM_estimator       : function returning G_hat and M_hat
#   GM_parameter_grid  : estimator-specific tuning combinations
#   fixed_GM_arguments : untuned estimator arguments
#   lambda1_grid       : lasso penalties
#   lambda2_grid       : ridge penalties
#
# Returns:
#   validation_results (MSE order), k, and G_failure.
#   G_failure is TRUE only if every training G fails the PD check.
# =========================================================
tune_sparse_DR <- function(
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
    k = NULL,
    orthonormalize = TRUE,
    epsilon = 1e-6
) {
  # Default k = ceiling(sqrt(validation sample size)).
  if (is.null(k)) {
    k <- ceiling(
      sqrt(nrow(X_validation))
    )
  }

  # Use the same PD threshold in the estimator and solver.
  if ("epsilon" %in% names(formals(GM_estimator))) {
    fixed_GM_arguments$epsilon <- epsilon
  }
  
  # Build the estimator parameter combinations.
  if (is.null(GM_parameter_grid)) {
    GM_candidates <- list(
      list()
    )
  } else {
    GM_candidates <- lapply(
      seq_len(nrow(GM_parameter_grid)),
      function(g) {
        as.list(
          GM_parameter_grid[g, , drop = FALSE]
        )
      }
    )
  }
  
  # Build the lasso/ridge penalty combinations.
  solver_grid <- expand.grid(
    lambda1 = lambda1_grid,
    lambda2 = lambda2_grid,
    KEEP.OUT.ATTRS = FALSE
  )
  
  # Reserve space for all candidate scores.
  validation_results <- vector(
    mode = "list",
    length = length(GM_candidates) *
      nrow(solver_grid)
  )
  
  result_index <- 0
  G_failure <- TRUE
  
  for (GM_parameters in GM_candidates) {
    # Construct G and M once for this estimator parameter combination.
    GM <- do.call(
      GM_estimator,
      c(
        list(
          X = X_train,
          y = y_train
        ),
        fixed_GM_arguments,
        GM_parameters
      )
    )
    
    # Reuse G_eigen, or compute it once for this G.
    G_eigen <- GM$G_eigen
    if (is.null(G_eigen)) {
      G_eigen <- eigen(
        (GM$G_hat + t(GM$G_hat)) / 2,
        symmetric = TRUE
      )
    }
    
    G_is_PD <- min(G_eigen$values) >= epsilon

    # Skip all lambda pairs if G fails the PD check.
    if (!G_is_PD) {
      next
    }

    # Rank rejection does not count as covariance failure.
    G_failure <- FALSE
    
    # Reuse G, M, and G_eigen across lambda pairs.
    for (s in seq_len(nrow(solver_grid))) {
      lambda1 <- solver_grid$lambda1[s]
      lambda2 <- solver_grid$lambda2[s]
      
      fit <- solve_sparse_DR(
        G_hat = GM$G_hat,
        M_hat = GM$M_hat,
        d = d,
        lambda1 = lambda1,
        lambda2 = lambda2,
        epsilon = epsilon,
        G_eigen = G_eigen
      )
      
      if (is.null(fit$B_hat)) {
        next
      }

      validation_mse <- loo_knn_mse(
        X = X_validation,
        y = y_validation,
        B = fit$B_hat,
        k = k,
        orthonormalize = orthonormalize
      )

      if (!is.finite(validation_mse)) {
        next
      }
      
      result_index <- result_index + 1
      
      validation_results[[result_index]] <- as.data.frame(
        c(
          GM_parameters,
          list(
            lambda1 = lambda1,
            lambda2 = lambda2,
            validation_mse = validation_mse
          )
        )
      )
      if (!is.null(GM$H_used)) {
        validation_results[[result_index]]$H_used <- GM$H_used
      }
    }
  }
  
  # Sort retained finite-score candidates; the table may be empty.
  if (result_index == 0) {
    validation_results <- data.frame()
  } else {
    validation_results <- do.call(
      rbind,
      validation_results
    )

    validation_results <- validation_results[
      order(validation_results$validation_mse),
      ,
      drop = FALSE
    ]
  }

  list(
    validation_results = validation_results,
    k = k,
    G_failure = G_failure
  )
}
