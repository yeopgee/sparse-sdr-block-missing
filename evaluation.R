# =========================================================
# Compute Projection Distance
#
# Returns ||P_hat - P_true||_F; smaller means better subspace recovery.
# =========================================================
projection_distance <- function(B_hat, B_true) {
  Q_hat <- qr.Q(qr(as.matrix(B_hat)))
  Q_true <- qr.Q(qr(as.matrix(B_true)))
  
  P_hat <- tcrossprod(Q_hat)
  P_true <- tcrossprod(Q_true)
  
  norm(P_hat - P_true, type = "F")
}


# =========================================================
# Match Two Loading Directions
#
# Choose the column order maximizing total absolute cosine similarity.
# Both matrices must have two unit-norm columns.
# =========================================================
match_two_loadings <- function(B_hat, B_true) {
  B_hat <- as.matrix(B_hat)
  B_true <- as.matrix(B_true)
  
  if (ncol(B_hat) != 2L || ncol(B_true) != 2L) {
    stop("B_hat and B_true must each contain two loadings.")
  }
  
  similarity <- abs(crossprod(B_hat, B_true))
  
  direct_score <- similarity[1, 1] +
    similarity[2, 2]
  
  switched_score <- similarity[2, 1] +
    similarity[1, 2]
  
  if (direct_score >= switched_score) {
    c(1L, 2L)
  } else {
    c(2L, 1L)
  }
}


# =========================================================
# Evaluate Two Loading Directions
#
# Match columns, then return projection distance and each direction's
# TP, FP, and absolute cosine similarity. Both inputs have unit columns.
# Coefficients with absolute value above tol count as selected.
# =========================================================
evaluate_two_loadings <- function(
    B_hat,
    B_true,
    tol = 1e-6
) {
  B_hat <- as.matrix(B_hat)
  B_true <- as.matrix(B_true)
  
  permutation <- match_two_loadings(
    B_hat = B_hat,
    B_true = B_true
  )
  
  B_hat_matched <- B_hat[
    ,
    permutation,
    drop = FALSE
  ]
  
  selected_hat <- abs(B_hat_matched) > tol
  selected_true <- abs(B_true) > tol
  
  TP <- colSums(
    selected_hat & selected_true
  )
  
  FP <- colSums(
    selected_hat & !selected_true
  )
  
  loading_similarity <- abs(
    diag(crossprod(B_hat_matched, B_true))
  )
  
  list(
    projection_distance = projection_distance(
      B_hat = B_hat,
      B_true = B_true
    ),
    TP1 = TP[1],
    TP2 = TP[2],
    FP1 = FP[1],
    FP2 = FP[2],
    loading_similarity1 = loading_similarity[1],
    loading_similarity2 = loading_similarity[2]
  )
}


# =========================================================
# Compute Leave-One-Out KNN MSE
#
# Project complete X onto B and predict each y from k other observations.
# Orthonormalization makes distances depend only on span(B).
# =========================================================
loo_knn_mse <- function(
    X,
    y,
    B,
    k,
    orthonormalize = TRUE
) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  B <- as.matrix(B)
  
  if (orthonormalize) {
    B <- qr.Q(qr(B))
  }
  
  Z <- X %*% B
  
  neighbors <- FNN::get.knn(
    data = Z,
    k = k
  )$nn.index
  
  neighbor_responses <- matrix(
    y[neighbors],
    nrow = nrow(X),
    ncol = k
  )
  
  y_pred <- rowMeans(neighbor_responses)
  
  mean((y - y_pred)^2)
}
