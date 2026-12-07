# =========================================================
# Estimate G and M for Complete-Case y-Based PHD
#
# Use complete rows for G and the response-weighted moment T_Y.
# =========================================================
estimate_GM_PHD_complete <- function(X, y, epsilon = 1e-6) {
  complete_rows <- complete.cases(X)
  X_complete <- X[complete_rows, , drop = FALSE]
  y_complete <- y[complete_rows]

  G_hat <- stats::cov(X_complete)

  estimate_GM_PHD(
    X = X_complete,
    y = y_complete,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Available-Case y-Based PHD
#
# Use jointly observed variable pairs for G and T_Y.
# =========================================================
estimate_GM_PHD_available <- function(X, y, epsilon = 1e-6) {
  G_hat <- estimate_covariance_available(X)

  estimate_GM_PHD(
    X = X,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Shrinkage y-Based PHD
#
# Use shrinkage G; keep the unshrunk available-case moment T_Y.
# Sigma_available optionally supplies the precomputed covariance.
# =========================================================
estimate_GM_PHD_shrinkage <- function(
    X,
    y,
    block_sizes,
    alpha1,
    alpha2,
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

  estimate_GM_PHD(
    X = X,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for SoftImpute y-Based PHD
#
# Fill missing entries with SoftImpute, then estimate G and M.
# lambda_impute controls the penalty; rank_max caps the fitted rank.
# thresh and maxit control imputation convergence.
# =========================================================
estimate_GM_PHD_softimpute <- function(
    X,
    y,
    lambda_impute,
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

  estimate_GM_PHD(
    X = X_imputed,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Construct Residual-Based PHD Matrices from G
#
# b = G^{-1} c, T_r = T_Y - sum_l b_l C_l, M = T_r G^{-1} T_r.
# Estimate c from observed predictor-response pairs, T_Y from
# observed predictor pairs, and C_l from observed predictor triples.
# Center each moment on its own joint observation set.
# Third moments use n / ((n - 1)(n - 2)); at least 3 rows are needed.
# Returns G_hat, M_hat, and G_eigen; rejected G gives M_hat = NULL.
# =========================================================
estimate_GM_PHD_residual <- function(X, y, G_hat, epsilon = 1e-6) {
  p <- ncol(X)
  if (length(y) != nrow(X) || any(!is.finite(y))) {
    stop("Residual-based PHD requires a fully observed response for every row.")
  }
  G_hat <- (G_hat + t(G_hat)) / 2

  G_eigen <- eigen(G_hat, symmetric = TRUE)
  result <- list(
    G_hat = G_hat,
    M_hat = NULL,
    G_eigen = G_eigen
  )

  # Reject G before inversion; pass G_eigen to the solver.
  if (min(G_eigen$values) < epsilon) {
    return(result)
  }

  G_inverse <- G_eigen$vectors %*%
    diag(1 / G_eigen$values, nrow = p) %*%
    t(G_eigen$vectors)

  observed <- !is.na(X)
  c_hat <- numeric(p)
  for (j in seq_len(p)) {
    rows_j <- observed[, j]
    if (sum(rows_j) < 3) {
      stop("Residual-based PHD requires at least three observed values for predictor ",
           j, ".")
    }
    c_hat[j] <- stats::cov(X[rows_j, j], y[rows_j])
  }
  b_hat <- as.vector(G_inverse %*% c_hat)

  T_residual <- matrix(0, nrow = p, ncol = p)

  # Form the residual moment from component estimates, without rowwise residuals.
  for (j in seq_len(p)) {
    for (k in seq_len(j)) {
      rows_jk <- observed[, j] & observed[, k]
      n_jk <- sum(rows_jk)
      if (n_jk < 3) {
        stop("Residual-based PHD requires at least three jointly observed observations for pair ",
             j, ", ", k, ".")
      }

      x_j <- X[rows_jk, j]
      x_k <- X[rows_jk, k]
      y_jk <- y[rows_jk]

      residual_moment <- n_jk / ((n_jk - 1) * (n_jk - 2)) *
        sum((y_jk - mean(y_jk)) *
              (x_j - mean(x_j)) * (x_k - mean(x_k)))

      for (ell in seq_len(p)) {
        rows_jkl <- rows_jk & observed[, ell]
        n_jkl <- sum(rows_jkl)
        if (n_jkl < 3) {
          stop("Residual-based PHD requires at least three jointly observed observations for triple ",
               j, ", ", k, ", ", ell, ".")
        }

        x_j <- X[rows_jkl, j]
        x_k <- X[rows_jkl, k]
        x_ell <- X[rows_jkl, ell]

        moment_jkl <- n_jkl / ((n_jkl - 1) * (n_jkl - 2)) *
          sum((x_j - mean(x_j)) *
                (x_k - mean(x_k)) * (x_ell - mean(x_ell)))
        residual_moment <- residual_moment - b_hat[ell] * moment_jkl
      }

      T_residual[j, k] <- residual_moment
      T_residual[k, j] <- residual_moment
    }
  }

  M_hat <- T_residual %*% G_inverse %*% T_residual
  result$M_hat <- (M_hat + t(M_hat)) / 2
  result
}


# =========================================================
# Estimate G and M for Complete-Case Residual-Based PHD
#
# Use complete rows for G and all residual-moment components.
# =========================================================
estimate_GM_PHD_residual_complete <- function(X, y, epsilon = 1e-6) {
  complete_rows <- complete.cases(X)
  X_complete <- X[complete_rows, , drop = FALSE]
  y_complete <- y[complete_rows]

  G_hat <- stats::cov(X_complete)

  estimate_GM_PHD_residual(
    X = X_complete,
    y = y_complete,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Available-Case Residual-Based PHD
#
# Use pairwise covariance for G and available-case residual moments.
# =========================================================
estimate_GM_PHD_residual_available <- function(X, y, epsilon = 1e-6) {
  G_hat <- estimate_covariance_available(X)

  estimate_GM_PHD_residual(
    X = X,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for Shrinkage Residual-Based PHD
#
# Use shrinkage G in b and M; keep available-case c, T_Y, and C_l.
# Sigma_available optionally supplies the precomputed covariance.
# =========================================================
estimate_GM_PHD_residual_shrinkage <- function(
    X,
    y,
    block_sizes,
    alpha1,
    alpha2,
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

  estimate_GM_PHD_residual(
    X = X,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}


# =========================================================
# Estimate G and M for SoftImpute Residual-Based PHD
#
# Fill missing entries with SoftImpute, then estimate G and T_r.
# lambda_impute controls the penalty; rank_max caps the fitted rank.
# thresh and maxit control imputation convergence.
# =========================================================
estimate_GM_PHD_residual_softimpute <- function(
    X,
    y,
    lambda_impute,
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

  estimate_GM_PHD_residual(
    X = X_imputed,
    y = y,
    G_hat = G_hat,
    epsilon = epsilon
  )
}
