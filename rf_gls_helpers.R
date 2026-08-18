suppressPackageStartupMessages({
  library(randomForest)
  library(BRISC)
  library(lhs)
  library(ggplot2)
  library(gridExtra)
})

m1 <- function(x) {
  10 * sin(pi * x[, 1])
}

m2 <- function(x) {
  (10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + 5 * x[, 5]) / 6
}

exponential_cov <- function(loc_a, loc_b = NULL, sigma2, phi) {
  if (is.null(loc_b)) loc_b <- loc_a
  n_a <- nrow(loc_a)
  n_b <- nrow(loc_b)
  dist_mat <- as.matrix(dist(rbind(loc_a, loc_b)))
  dist_mat[seq_len(n_a), n_a + seq_len(n_b), drop = FALSE] * 0 + sigma2 * exp(-phi * dist_mat[seq_len(n_a), n_a + seq_len(n_b), drop = FALSE])
}

spatial_holdout_mask <- function(loc, grid = 10, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  box <- 1 / grid
  rows <- pmin(floor(loc[, 2] / box), grid - 1)
  cols <- pmin(floor(loc[, 1] / box), grid - 1)
  perm <- sample.int(grid, grid) - 1
  chosen <- cbind(0:(grid - 1), perm)
  mask <- rep(FALSE, nrow(loc))
  for (i in seq_len(nrow(loc))) {
    mask[i] <- any(chosen[, 1] == rows[i] & chosen[, 2] == cols[i])
  }
  mask
}

simulate_once <- function(n, D, mean_fn, sigma2, phi, mu, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  loc <- matrix(runif(n * 2), ncol = 2)
  X <- matrix(runif(n * D), ncol = D)
  m <- if (mean_fn == "m1") m1(X[, 1, drop = FALSE]) else m2(X)
  C <- exponential_cov(loc, sigma2 = sigma2, phi = phi)
  tau2 <- mu * sigma2
  w <- drop(t(chol(C + 1e-8 * diag(n))) %*% rnorm(n))
  eps <- rnorm(n, sd = sqrt(tau2))
  Y <- m + w + eps
  list(X = X, Y = Y, loc = loc, m = m, tau2 = tau2)
}

latin_hypercube_points <- function(n, d, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  randomLHS(n, d)
}

fit_rf <- function(X_train, Y_train, X_pred, mtry, ntree = 100, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  X_train <- as.data.frame(X_train)
  X_pred <- as.data.frame(X_pred)
  p <- ncol(X_train)
  cn <- paste0("V", seq_len(p))
  colnames(X_train) <- cn
  colnames(X_pred) <- cn
  fit <- randomForest(x = X_train, y = Y_train, ntree = ntree, mtry = min(mtry, p))
  list(pred = predict(fit, X_pred), fit = fit)
}

estimate_cov_brisc <- function(resid, loc) {
  fit <- BRISC_estimation(
    y = resid,
    x = matrix(1, nrow = length(resid), ncol = 1),
    coords = loc,
    cov.model = "exponential"
  )
  theta <- fit$Theta
  list(sigma2 = as.numeric(theta[1]), tau2 = as.numeric(theta[2]), phi = as.numeric(theta[3]))
}

compute_mtry <- function(D) {
  max(1, floor(D / 3))
}

build_membership <- function(n, leaves) {
  Z <- matrix(0, nrow = n, ncol = length(leaves))
  for (j in seq_along(leaves)) {
    Z[leaves[[j]]$idxs, j] <- 1
  }
  Z
}

gls_beta <- function(Z, Y, Q) {
  solve(t(Z) %*% Q %*% Z, t(Z) %*% Q %*% Y)
}

dart_score <- function(Z0, Z, Y, Q, loss_before = NULL) {
  if (is.null(loss_before)) {
    beta0 <- gls_beta(Z0, Y, Q)
    resid0 <- Y - Z0 %*% beta0
    loss_before <- as.numeric(t(resid0) %*% Q %*% resid0)
  }
  beta <- gls_beta(Z, Y, Q)
  resid <- Y - Z %*% beta
  loss_after <- as.numeric(t(resid) %*% Q %*% resid)
  loss_before - loss_after
}

candidate_thresholds <- function(x) {
  ux <- sort(unique(x))
  if (length(ux) < 2) return(numeric(0))
  (ux[-length(ux)] + ux[-1]) / 2
}

make_node <- function(idxs) {
  list(
    idxs = idxs,
    lower = NULL,
    upper = NULL,
    leaf_id = NA_integer_
  )
}

fit_gls_tree <- function(X, Y, Q, tn = 10, tc = 5, Mtry = NULL) {
  n <- nrow(X)
  D <- ncol(X)
  if (is.null(Mtry)) Mtry <- D
  root <- make_node(seq_len(n))
  root$lower <- rep(-Inf, D)
  root$upper <- rep(Inf, D)
  leaves <- list(root)

  while (length(leaves) < tn && any(vapply(leaves, function(node) length(node$idxs) > tc, logical(1)))) {
    Z0 <- build_membership(n, leaves)
    beta0 <- gls_beta(Z0, Y, Q)
    resid0 <- Y - Z0 %*% beta0
    loss_before <- as.numeric(t(resid0) %*% Q %*% resid0)
    new_leaves <- list()

    for (leaf_idx in seq_along(leaves)) {
      node <- leaves[[leaf_idx]]
      if (length(node$idxs) <= tc || length(new_leaves) >= tn) {
        new_leaves[[length(new_leaves) + 1]] <- node
        next
      }

      features <- sample.int(D, min(Mtry, D), replace = FALSE)
      best_score <- -Inf
      best_split <- NULL

      for (d in features) {
        thrs <- candidate_thresholds(X[node$idxs, d])
        for (c in thrs) {
          left_idxs <- node$idxs[X[node$idxs, d] < c]
          right_idxs <- node$idxs[X[node$idxs, d] >= c]
          if (length(left_idxs) == 0 || length(right_idxs) == 0) next

          Z_left <- matrix(0, nrow = n, ncol = 1)
          Z_right <- matrix(0, nrow = n, ncol = 1)
          Z_left[left_idxs, 1] <- 1
          Z_right[right_idxs, 1] <- 1
          cols_before <- if (leaf_idx > 1) Z0[, seq_len(leaf_idx - 1), drop = FALSE] else NULL
          cols_after <- if (leaf_idx < ncol(Z0)) Z0[, (leaf_idx + 1):ncol(Z0), drop = FALSE] else NULL
          Z <- do.call(cbind, Filter(Negate(is.null), list(cols_before, Z_left, Z_right, cols_after)))
          score <- dart_score(Z0, Z, Y, Q, loss_before)
          if (score > best_score) {
            best_score <- score
            best_split <- list(feature = d, threshold = c, left = left_idxs, right = right_idxs)
          }
        }
      }

      if (is.null(best_split)) {
        new_leaves[[length(new_leaves) + 1]] <- node
      } else {
        left_node <- make_node(best_split$left)
        right_node <- make_node(best_split$right)
        left_node$lower <- node$lower
        left_node$upper <- node$upper
        right_node$lower <- node$lower
        right_node$upper <- node$upper
        left_node$upper[best_split$feature] <- best_split$threshold
        right_node$lower[best_split$feature] <- best_split$threshold
        new_leaves[[length(new_leaves) + 1]] <- left_node
        new_leaves[[length(new_leaves) + 1]] <- right_node
      }
    }
    leaves <- new_leaves
  }

  for (j in seq_along(leaves)) leaves[[j]]$leaf_id <- j
  Z <- build_membership(n, leaves)
  beta <- gls_beta(Z, Y, Q)
  list(leaves = leaves, beta = beta)
}

predict_gls_tree <- function(tree, X) {
  preds <- numeric(nrow(X))
  for (i in seq_len(nrow(X))) {
    assigned <- FALSE
    for (j in seq_along(tree$leaves)) {
      leaf <- tree$leaves[[j]]
      inside <- all(X[i, ] >= leaf$lower) && all(X[i, ] < leaf$upper)
      if (inside) {
        preds[i] <- tree$beta[leaf$leaf_id]
        assigned <- TRUE
        break
      }
    }
    if (!assigned) preds[i] <- tree$beta[length(tree$beta)]
  }
  preds
}

fit_rf_gls <- function(X, Y, Sigma, ntree = 100, tn = 10, tc = 5, Mtry = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  eig <- eigen(Sigma, symmetric = TRUE)
  vals <- pmax(eig$values, 1e-10)
  Sigma_inv_sqrt <- eig$vectors %*% diag(1 / sqrt(vals)) %*% t(eig$vectors)
  trees <- vector("list", ntree)
  n <- nrow(X)
  for (t in seq_len(ntree)) {
    Rt <- sample.int(n, n, replace = TRUE)
    counts <- tabulate(Rt, nbins = n)
    D_t <- diag(counts)
    Q_t <- t(Sigma_inv_sqrt) %*% D_t %*% Sigma_inv_sqrt
    trees[[t]] <- fit_gls_tree(X, Y, Q_t, tn = tn, tc = tc, Mtry = Mtry)
  }
  list(trees = trees)
}

predict_rf_gls_mean <- function(model, X) {
  preds <- numeric(nrow(X))
  for (t in seq_along(model$trees)) {
    preds <- preds + predict_gls_tree(model$trees[[t]], X)
  }
  preds / length(model$trees)
}

kriging_residual <- function(resid_train, loc_train, loc_test, sigma2, phi, tau2) {
  Sigma <- exponential_cov(loc_train, sigma2 = sigma2, phi = phi) + tau2 * diag(nrow(loc_train))
  C_cross <- exponential_cov(loc_test, loc_train, sigma2 = sigma2, phi = phi)
  alpha <- solve(Sigma + 1e-8 * diag(nrow(Sigma)), resid_train)
  drop(C_cross %*% alpha)
}

rf_gls_predict_spatial <- function(model, X_train, Y_train, loc_train, X_test, loc_test, sigma2, phi, tau2) {
  m_train <- predict_rf_gls_mean(model, X_train)
  m_test <- predict_rf_gls_mean(model, X_test)
  resid_train <- Y_train - m_train
  m_test + kriging_residual(resid_train, loc_train, loc_test, sigma2, phi, tau2)
}

relative_mse <- function(y_true, y_pred) {
  mse <- mean((y_true - y_pred)^2)
  denom <- mean((y_true - mean(y_true))^2)
  if (denom <= 0) return(NA_real_)
  mse / denom
}

rf_predict_named <- function(fit, X_new) {
  X_new <- as.data.frame(X_new)
  p <- ncol(X_new)
  colnames(X_new) <- paste0("V", seq_len(p))
  predict(fit, X_new)
}
