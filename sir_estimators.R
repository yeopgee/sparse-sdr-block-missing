# =========================================================
# Estimate G and M for Complete-Case SIR
#
# Use complete rows for G and all slice means.
# =========================================================
estimate_GM_SIR_complete <- function(X, y, H = 8) {
  complete_rows <- complete.cases(X)
  
  X_complete <- X[complete_rows, , drop = FALSE]
  y_complete <- y[complete_rows]
  
  G_hat <- stats::cov(X_complete)

  M_hat <- estimate_M_SIR(
    X = X_complete,
    y = y_complete,
    H = H
  )
  
  list(
    G_hat = G_hat,
    M_hat = M_hat
  )
}

# =========================================================
# Estimate G and M for Available-Case SIR
#
# Use pairwise covariance for G and observed values for slice means.
# =========================================================
estimate_GM_SIR_available <- function(X, y, H = 8) {
  G_hat <- estimate_covariance_available(X)

  M_hat <- estimate_M_SIR(
    X = X,
    y = y,
    H = H
  )
  
  list(
    G_hat = G_hat,
    M_hat = M_hat
  )
}

# =========================================================
# Estimate G and M for Shrinkage SIR
#
# Use shrinkage G and the available-case SIR kernel M.
# Sigma_available optionally supplies the precomputed covariance.
# =========================================================
estimate_GM_SIR_shrinkage <- function(
    X,
    y,
    block_sizes,
    alpha1,
    alpha2,
    H = 8,
    Sigma_available = NULL
) {
  G_hat <- estimate_covariance_shrinkage(
    X = X,
    block_sizes = block_sizes,
    alpha1 = alpha1,
    alpha2 = alpha2,
    Sigma_available = Sigma_available
  )

  M_hat <- estimate_M_SIR(
    X = X,
    y = y,
    H = H
  )
  
  list(
    G_hat = G_hat,
    M_hat = M_hat
  )
}

# =========================================================
# Estimate G and M for SoftImpute SIR
#
# Fill missing entries with SoftImpute, then estimate G and M.
# lambda_impute controls the penalty; rank_max caps the fitted rank.
# thresh and maxit control imputation convergence.
# =========================================================
estimate_GM_SIR_softimpute <- function(
    X,
    y,
    lambda_impute,
    H = 8,
    rank_max = min(dim(X)) - 1,
    thresh = 1e-5,
    maxit = 200
) {
  imputation_fit <- softImpute::softImpute(
    x = X,
    rank.max = rank_max,
    lambda = lambda_impute,
    type = "svd",
    thresh = thresh,
    maxit = maxit,
    trace.it = FALSE
  )
  
  X_imputed <- softImpute::complete(
    x = X,
    object = imputation_fit
  )
  
  G_hat <- stats::cov(X_imputed)

  M_hat <- estimate_M_SIR(
    X = X_imputed,
    y = y,
    H = H
  )
  
  list(
    G_hat = G_hat,
    M_hat = M_hat
  )
}
