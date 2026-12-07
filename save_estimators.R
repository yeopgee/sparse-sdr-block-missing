# =========================================================
# Estimate G and M for Complete-Case SAVE
#
# Use complete rows for G and all slice covariances.
# =========================================================
estimate_GM_SAVE_complete <- function(X, y, H = 8, epsilon = 1e-6) {
  complete_rows <- complete.cases(X)
  X_complete <- X[complete_rows, , drop = FALSE]
  y_complete <- y[complete_rows]

  G_hat <- stats::cov(X_complete)

  estimate_GM_SAVE(
    X = X_complete,
    y = y_complete,
    G_hat = G_hat,
    H = H,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Available-Case SAVE
#
# Use pairwise covariances for G and each response slice.
# =========================================================
estimate_GM_SAVE_available <- function(X, y, H = 8, epsilon = 1e-6) {
  G_hat <- estimate_covariance_available(X)

  estimate_GM_SAVE(
    X = X,
    y = y,
    G_hat = G_hat,
    H = H,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Shrinkage SAVE
#
# Use shrinkage G; keep the unshrunk available-case slice covariances.
# Sigma_available optionally supplies the precomputed covariance.
# =========================================================
estimate_GM_SAVE_shrinkage <- function(
    X,
    y,
    block_sizes,
    alpha1,
    alpha2,
    H = 8,
    Sigma_available = NULL,
    epsilon = 1e-6
) {
  G_hat <- estimate_covariance_shrinkage(
    X = X,
    block_sizes = block_sizes,
    alpha1 = alpha1,
    alpha2 = alpha2,
    Sigma_available = Sigma_available
  )

  estimate_GM_SAVE(
    X = X,
    y = y,
    G_hat = G_hat,
    H = H,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate SAVE with Available-Case Contrasts and Shrinkage G
#
# M = sum_h p_h D_h G^{-1} D_h, D_h = Sigma_available - Gamma_h.
# Only shrinkage G must be PD; both available-case covariances may be indefinite.
# Returns G_hat, M_hat, G_eigen, and H_used, as in the original estimator.
# =========================================================
estimate_GM_SAVE_shrinkage_available_contrast <- function(
    X,
    y,
    block_sizes,
    alpha1,
    alpha2,
    H = 8,
    Sigma_available = NULL,
    epsilon = 1e-6
) {
  n <- nrow(X)
  p <- ncol(X)

  if (is.null(Sigma_available)) {
    Sigma_available <- estimate_covariance_available(X)
  }
  Sigma_available <- (Sigma_available + t(Sigma_available)) / 2

  G_hat <- estimate_covariance_shrinkage(
    X = X,
    block_sizes = block_sizes,
    alpha1 = alpha1,
    alpha2 = alpha2,
    Sigma_available = Sigma_available
  )
  G_hat <- (G_hat + t(G_hat)) / 2
  G_eigen <- eigen(G_hat, symmetric = TRUE)
  result <- list(
    G_hat = G_hat,
    M_hat = NULL,
    G_eigen = G_eigen,
    H_used = NA_integer_
  )

  # Apply the existing solver's PD threshold only to shrinkage G.
  if (min(G_eigen$values) < epsilon) {
    return(result)
  }

  G_inverse <- G_eigen$vectors %*%
    diag(1 / G_eigen$values, nrow = p) %*%
    t(G_eigen$vectors)
  slices <- make_slices(y, H)
  M_hat <- matrix(0, nrow = p, ncol = p)

  for (h in seq_len(slices$H)) {
    rows_h <- slices$slice_id == h
    Gamma_h <- estimate_covariance_available(
      X[rows_h, , drop = FALSE]
    )

    covariance_difference <- Sigma_available - Gamma_h
    p_h <- sum(rows_h) / n
    M_hat <- M_hat + p_h *
      covariance_difference %*% G_inverse %*% covariance_difference
  }

  result$M_hat <- (M_hat + t(M_hat)) / 2
  result$H_used <- slices$H
  result
}


# =========================================================
# Estimate G and M for SoftImpute SAVE
#
# Fill missing entries with SoftImpute, then estimate G and M.
# lambda_impute controls the penalty; rank_max caps the fitted rank.
# thresh and maxit control imputation convergence.
# =========================================================
estimate_GM_SAVE_softimpute <- function(
    X,
    y,
    lambda_impute,
    H = 8,
    rank_max = min(dim(X)) - 1,
    thresh = 1e-5,
    maxit = 200,
    epsilon = 1e-6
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

  estimate_GM_SAVE(
    X = X_imputed,
    y = y,
    G_hat = G_hat,
    H = H,
    epsilon = epsilon
  )
}
