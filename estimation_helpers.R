# =========================================================
# Construct Balanced Response Slices
#
# Sort y into H slices with nearly equal sizes.
# Returns each row's slice, H, and the slice sizes.
# =========================================================
make_slices <- function(y, H = 8) {
  n <- length(y)

  
  ordered_rows <- order(y)
  
  ordered_slice_id <- ceiling(
    seq_len(n) * H / n
  )
  
  slice_id <- integer(n)
  slice_id[ordered_rows] <- ordered_slice_id
  
  list(
    slice_id = slice_id,
    H = H,
    slice_sizes = tabulate(
      slice_id,
      nbins = H
    )
  )
}


# =========================================================
# Estimate Available-Case Covariance
#
# Compute each covariance from jointly observed variable pairs.
# =========================================================
estimate_covariance_available <- function(X) {
  stats::cov(
    X,
    use = "pairwise.complete.obs"
  )
}


# =========================================================
# Estimate Blockwise Shrinkage Covariance
#
# alpha1 and alpha2 weight within- and cross-modality covariances.
# Shrink within-modality covariance toward gamma_hat * I.
# Sigma_available optionally supplies the precomputed covariance.
# =========================================================
estimate_covariance_shrinkage <- function(
    X,
    block_sizes,
    alpha1,
    alpha2,
    Sigma_available = NULL
) {
  p <- ncol(X)

  if (is.null(Sigma_available)) {
    Sigma_available <- estimate_covariance_available(X)
  }

  modality_id <- rep(
    seq_along(block_sizes),
    times = block_sizes
  )

  same_modality <- outer(
    modality_id,
    modality_id,
    FUN = "=="
  )

  Sigma_intra <- Sigma_available
  Sigma_intra[!same_modality] <- 0

  Sigma_cross <- Sigma_available - Sigma_intra

  gamma_hat <- mean(
    diag(Sigma_available)
  )

  alpha1 * Sigma_intra +
    alpha2 * Sigma_cross +
    (1 - alpha1) * gamma_hat * diag(p)
}


# =========================================================
# Estimate the SIR Kernel
#
# M = sum_h p_h (mu_h - mu)(mu_h - mu)^T.
# Compute each variable's mean from its observed values.
# =========================================================
estimate_M_SIR <- function(X, y, H = 8) {
  n <- nrow(X)
  p <- ncol(X)

  slices <- make_slices(
    y = y,
    H = H
  )

  mu_hat <- colMeans(
    X,
    na.rm = TRUE
  )

  M_hat <- matrix(
    0,
    nrow = p,
    ncol = p
  )

  for (h in seq_len(slices$H)) {
    rows_h <- slices$slice_id == h

    mu_h <- colMeans(
      X[rows_h, , drop = FALSE],
      na.rm = TRUE
    )

    mean_difference <- mu_h - mu_hat
    p_h <- sum(rows_h) / n

    M_hat <- M_hat +
      p_h * tcrossprod(mean_difference)
  }

  M_hat
}


# =========================================================
# Construct SAVE Matrices from G
#
# M = sum_h p_h (G - Gamma_h) G^{-1} (G - Gamma_h).
# Gamma_h is the available-case covariance in slice h.
# Returns G_hat, M_hat, G_eigen, and H_used.
# Rejected G gives M_hat = NULL; undefined slice covariance stops.
# =========================================================
estimate_GM_SAVE <- function(X, y, G_hat, H = 8, epsilon = 1e-6) {
  n <- nrow(X)
  p <- ncol(X)
  G_hat <- (G_hat + t(G_hat)) / 2

  G_eigen <- eigen(G_hat, symmetric = TRUE)
  result <- list(
    G_hat = G_hat,
    M_hat = NULL,
    G_eigen = G_eigen,
    H_used = NA_integer_
  )

  # Reject G before inversion using the solver's PD threshold.
  if (min(G_eigen$values) < epsilon) {
    return(result)
  }

  slices <- make_slices(y, H)

  # Reuse G_eigen to form the inverse.
  G_inverse <- G_eigen$vectors %*%
    diag(1 / G_eigen$values, nrow = p) %*%
    t(G_eigen$vectors)

  M_hat <- matrix(0, nrow = p, ncol = p)

  for (h in seq_len(H)) {
    rows_h <- slices$slice_id == h
    Gamma_h <- estimate_covariance_available(
      X[rows_h, , drop = FALSE]
    )
    if (!all(is.finite(Gamma_h))) {
      stop("Covariance is undefined in slice ", h,
           ". Use fewer slices or more jointly observed data.")
    }

    covariance_difference <- G_hat - Gamma_h
    p_h <- sum(rows_h) / n

    M_hat <- M_hat + p_h *
      covariance_difference %*% G_inverse %*% covariance_difference
  }

  result$M_hat <- (M_hat + t(M_hat)) / 2
  result$H_used <- H
  result
}


# =========================================================
# Construct y-Based PHD Matrices from G
#
# M = T_Y G^{-1} T_Y; no response slices are needed.
# Estimate T_Y from pair-specific centered moments with the correction
# n_jk / ((n_jk - 1)(n_jk - 2)); stop if any pair has fewer than 3 rows.
# Returns G_hat, M_hat, and G_eigen; rejected G gives M_hat = NULL.
# =========================================================
estimate_GM_PHD <- function(X, y, G_hat, epsilon = 1e-6) {
  p <- ncol(X)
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

  observed <- !is.na(X)
  T_hat <- matrix(0, nrow = p, ncol = p)

  # Compute each variable pair once, including diagonal entries.
  for (j in seq_len(p)) {
    for (k in seq_len(j)) {
      rows_jk <- observed[, j] & observed[, k]
      n_jk <- sum(rows_jk)
      if (n_jk < 3) {
        stop("PHD requires at least three jointly observed observations for pair ",
             j, ", ", k, ".")
      }

      x_j <- X[rows_jk, j]
      x_k <- X[rows_jk, k]
      y_jk <- y[rows_jk]

      moment_jk <- n_jk / ((n_jk - 1) * (n_jk - 2)) *
        sum((y_jk - mean(y_jk)) *
              (x_j - mean(x_j)) * (x_k - mean(x_k)))
      T_hat[j, k] <- moment_jk
      T_hat[k, j] <- moment_jk
    }
  }

  G_inverse <- G_eigen$vectors %*%
    diag(1 / G_eigen$values, nrow = p) %*%
    t(G_eigen$vectors)

  M_hat <- T_hat %*% G_inverse %*% T_hat
  result$M_hat <- (M_hat + t(M_hat)) / 2
  result
}
