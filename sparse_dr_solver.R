# =========================================================
# Solve the Sparse Generalized Eigenvalue Problem
#
# Args:
#   G_hat, M_hat : covariance metric and kernel matrix
#   d            : number of directions
#   lambda1      : lasso penalty, scalar or length d
#   lambda2      : ridge penalty
#   maxit, tol   : iteration limit and columnwise relative-change tolerance
#   epsilon      : minimum acceptable eigenvalue of G_hat
#   loading_tol  : threshold for a numerically zero loading column
#   G_eigen      : optional eigendecomposition of symmetric G_hat
#
# Returns:
#   B_hat and PD, rank, and convergence diagnostics.
#   B_hat is NULL if G is rejected or loading rank differs from d.
#   Nonconvergence alone does not reject a fit.
# =========================================================
solve_sparse_DR <- function(
    G_hat,
    M_hat,
    d,
    lambda1,
    lambda2,
    maxit = 500,
    tol = 1e-5,
    epsilon = 1e-6,
    loading_tol = 1e-8,
    G_eigen = NULL
) {
  G_hat <- (G_hat + t(G_hat)) / 2
  p <- ncol(G_hat)
  
  # Reuse G_eigen when supplied, then check G.
  if (is.null(G_eigen)) {
    G_eigen <- eigen(G_hat, symmetric = TRUE)
  }
  min_eigen_G <- min(G_eigen$values)
  G_is_PD <- min_eigen_G >= epsilon
  
  if (!G_is_PD) {
    return(list(
      B_hat = NULL,
      G_is_PD = FALSE,
      converged = FALSE,
      iterations = NA_integer_,
      rank = NA_integer_
    ))
  }
  
  # Form matrix square roots; truncate negative eigenvalues of M.
  M_hat <- (M_hat + t(M_hat)) / 2
  M_eigen <- eigen(M_hat, symmetric = TRUE)
  M_values <- pmax(M_eigen$values, 0)
  
  G_half <- G_eigen$vectors %*%
    diag(sqrt(G_eigen$values), nrow = p) %*%
    t(G_eigen$vectors)
  
  G_inv_half <- G_eigen$vectors %*%
    diag(G_eigen$values^(-1 / 2), nrow = p) %*%
    t(G_eigen$vectors)
  
  M_half <- M_eigen$vectors %*%
    diag(sqrt(M_values), nrow = p) %*%
    t(M_eigen$vectors)
  
  # Initialize from the leading generalized eigenvectors.
  A_hat <- G_inv_half %*% M_hat %*% G_inv_half
  A_hat <- (A_hat + t(A_hat)) / 2
  
  A_eigen <- eigen(A_hat, symmetric = TRUE)
  
  alpha <- G_inv_half %*%
    A_eigen$vectors[, seq_len(d), drop = FALSE]
  
  beta <- alpha
  
  # Expand a shared lasso penalty to all directions.
  if (length(lambda1) == 1L) {
    lambda1 <- rep(lambda1, d)
  }
  
  if (length(lambda1) != d) {
    stop("lambda1 must be a scalar or a vector of length d.")
  }
  
  # Encode the ridge term in the augmented lasso design.
  X_augmented <- rbind(
    M_half,
    sqrt(lambda2) * G_half
  )
  
  n_augmented <- nrow(X_augmented)
  converged <- FALSE
  
  for (iteration in seq_len(maxit)) {
    beta_old <- beta
    beta <- matrix(0, nrow = p, ncol = d)
    
    # Update each sparse loading with lasso.
    for (j in seq_len(d)) {
      y_augmented <- c(
        M_half %*% alpha[, j],
        rep(0, p)
      )
      
      lambda_glmnet <- lambda1[j] / (2 * n_augmented)
      
      lasso_fit <- glmnet::glmnet(
        x = X_augmented,
        y = as.numeric(y_augmented),
        family = "gaussian",
        intercept = FALSE,
        standardize = FALSE,
        alpha = 1,
        lambda = lambda_glmnet
      )
      
      beta[, j] <- as.numeric(
        stats::coef(
          lasso_fit,
          s = lambda_glmnet
        )
      )[-1]
    }
    
    # Update alpha by SVD.
    alpha_update <- G_inv_half %*% (M_hat %*% beta)
    alpha_svd <- svd(alpha_update, nu = d, nv = d)
    
    alpha <- G_inv_half %*%
      alpha_svd$u[, seq_len(d), drop = FALSE] %*%
      t(alpha_svd$v[, seq_len(d), drop = FALSE])
    
    # Check convergence relative to each column's scale.
    old_column_norms <- sqrt(colSums(beta_old^2))
    new_column_norms <- sqrt(colSums(beta^2))

    column_scale <- pmax(
      old_column_norms,
      new_column_norms
    )

    column_change <- sqrt(
      colSums((beta - beta_old)^2)
    )

    # Ignore columns that are numerically zero in both iterations.
    active_columns <- column_scale > loading_tol

    relative_change <- max(
      0,
      column_change[active_columns] /
        column_scale[active_columns]
    )
    
    if (relative_change < tol) {
      converged <- TRUE
      break
    }
  }
  
  # Normalize nonzero loading columns.
  column_norms <- sqrt(colSums(beta^2))
  nonzero_columns <- column_norms > loading_tol

  B_hat <- matrix(0, nrow = p, ncol = d)

  B_hat[, nonzero_columns] <- sweep(
    beta[, nonzero_columns, drop = FALSE],
    MARGIN = 2,
    STATS = column_norms[nonzero_columns],
    FUN = "/"
  )
  
  # Reject loadings with rank different from d.
  rank_B <- qr(B_hat)$rank

  if (rank_B != d) {
    B_hat <- NULL
  }

  list(
    B_hat = B_hat,
    G_is_PD = TRUE,
    converged = converged,
    iterations = iteration,
    rank = rank_B
  )
}
