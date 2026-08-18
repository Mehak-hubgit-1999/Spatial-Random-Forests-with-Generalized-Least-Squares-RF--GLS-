source("/Users/mehakgupta/Desktop/project/faster_dec_trees/codes/rf_gls_helpers.R")

run_simulation_3 <- function(reps = 40, n = 250, ntree = 100, tc = 5,
                             out_prefix = "fig_s1_3", seed = 123) {
  set.seed(seed)
  sigma_phi_pairs <- list(
    c(1, 3 / (0.75 * sqrt(2))),
    c(5, 3 / (0.5 * sqrt(2))),
    c(10, 3 / (0.25 * sqrt(2)))
  )
  mu_list <- c(0.01, 0.1, 0.25)
  D <- 1
  mean_fn <- "m1"
  Mtry <- compute_mtry(D)

  total_runs <- length(sigma_phi_pairs) * length(mu_list) * reps
  run_counter <- 0

  est_df <- list()
  pred_df <- list()
  idx_e <- 1
  idx_p <- 1

  for (sp in sigma_phi_pairs) {
    sigma2 <- sp[1]
    phi <- sp[2]
    for (mu in mu_list) {
        est_rf <- est_gls <- numeric(reps)
        pred_rf <- pred_rfrk <- pred_gls <- pred_rfloc <- pred_rfsp <- numeric(reps)

        for (r in seq_len(reps)) {
          t_run <- Sys.time()
          run_counter <- run_counter + 1
          cat(sprintf(
            "[Simulation 3] run=%d/%d | mean=%s | sigma2=%.1f | phi=%.1f | tau%%=%d | replicate=%d/%d\n",
            run_counter, total_runs, mean_fn, sigma2, round(phi, 1),
            c(1, 10, 25)[match(mu, mu_list)], r, reps
          ))

          sim <- simulate_once(n = n, D = D, mean_fn = mean_fn, sigma2 = sigma2, phi = phi, mu = mu,
                               seed = sample.int(1e8, 1))
          holdout <- spatial_holdout_mask(sim$loc, grid = 10, seed = sample.int(1e8, 1))
          train <- !holdout

          X_train <- sim$X[train, , drop = FALSE]
          Y_train <- sim$Y[train]
          loc_train <- sim$loc[train, , drop = FALSE]
          X_test <- sim$X[holdout, , drop = FALSE]
          Y_test <- sim$Y[holdout]
          loc_test <- sim$loc[holdout, , drop = FALSE]

          t_rf <- Sys.time()
          cat("  -> fitting RF\n")
          rf_fit_obj <- fit_rf(X_train, Y_train, X_train, mtry = Mtry, ntree = ntree, seed = sample.int(1e8, 1))
          rf_pred_train <- rf_fit_obj$pred
          rf_model <- rf_fit_obj$fit
          rf_pred_test <- rf_predict_named(rf_model, X_test)
          cat(sprintf("     RF finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_rf, units = "secs"))))

          t_brisc <- Sys.time()
          cat("  -> estimating covariance with BRISC\n")
          cov_hat <- estimate_cov_brisc(Y_train - rf_pred_train, loc_train)
          cat(sprintf("     BRISC finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_brisc, units = "secs"))))

          t_gls <- Sys.time()
          cat("  -> fitting RF-GLS\n")
          Sigma_hat <- exponential_cov(loc_train, sigma2 = cov_hat$sigma2, phi = cov_hat$phi) +
            cov_hat$tau2 * diag(nrow(loc_train))
          rf_gls_model <- fit_rf_gls(X_train, Y_train, Sigma_hat, ntree = ntree, tn = 10, tc = tc,
                                     Mtry = Mtry, seed = sample.int(1e8, 1))
          cat(sprintf("     RF-GLS finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_gls, units = "secs"))))

          t_rfrk <- Sys.time()
          cat("  -> computing RF-RK prediction\n")
          rf_rk_pred <- rf_pred_test + kriging_residual(Y_train - rf_pred_train, loc_train, loc_test,
                                                        cov_hat$sigma2, cov_hat$phi, cov_hat$tau2)
          cat(sprintf("     RF-RK finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_rfrk, units = "secs"))))

          t_gls_pred <- Sys.time()
          cat("  -> computing RF-GLS spatial prediction\n")
          rf_gls_pred <- rf_gls_predict_spatial(rf_gls_model, X_train, Y_train, loc_train, X_test, loc_test,
                                                cov_hat$sigma2, cov_hat$phi, cov_hat$tau2)
          cat(sprintf("     RF-GLS prediction finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_gls_pred, units = "secs"))))

          t_rfloc <- Sys.time()
          cat("  -> fitting RF-Loc\n")
          X_loc_train <- cbind(X_train, loc_train)
          X_loc_test <- cbind(X_test, loc_test)
          rf_loc_pred <- fit_rf(X_loc_train, Y_train, X_loc_test, mtry = Mtry, ntree = ntree,
                                seed = sample.int(1e8, 1))$pred
          cat(sprintf("     RF-Loc finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_rfloc, units = "secs"))))

          t_rfsp <- Sys.time()
          cat("  -> fitting RFsp\n")
          dist_train <- as.matrix(dist(loc_train))
          dist_test <- as.matrix(dist(rbind(loc_test, loc_train)))[
            seq_len(nrow(loc_test)),
            nrow(loc_test) + seq_len(nrow(loc_train)),
            drop = FALSE
          ]
          X_sp_train <- cbind(X_train, dist_train)
          X_sp_test <- cbind(X_test, dist_test)
          rf_sp_pred <- fit_rf(X_sp_train, Y_train, X_sp_test, mtry = Mtry, ntree = ntree,
                               seed = sample.int(1e8, 1))$pred
          cat(sprintf("     RFsp finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_rfsp, units = "secs"))))

          X_eval <- matrix(seq(0, 1, length.out = 1000), ncol = 1)
          m_eval <- m1(X_eval)
          est_rf[r] <- mean((m_eval - rf_predict_named(rf_model, X_eval))^2)
          est_gls[r] <- mean((m_eval - predict_rf_gls_mean(rf_gls_model, X_eval))^2)

          pred_rf[r] <- relative_mse(Y_test, rf_pred_test)
          pred_rfrk[r] <- relative_mse(Y_test, rf_rk_pred)
          pred_gls[r] <- relative_mse(Y_test, rf_gls_pred)
          pred_rfloc[r] <- relative_mse(Y_test, rf_loc_pred)
          pred_rfsp[r] <- relative_mse(Y_test, rf_sp_pred)
          cat(sprintf("  -> total run time: %.2f sec\n", as.numeric(difftime(Sys.time(), t_run, units = "secs"))))
        }

        est_df[[idx_e]] <- data.frame(
          SigmaSq = sigma2,
          Phi = round(phi, 1),
          TauPct = c(1, 10, 25)[match(mu, mu_list)],
          Method = c("RF", "RF-GLS"),
          Value = c(median(est_rf), median(est_gls))
        )
        idx_e <- idx_e + 1

        pred_df[[idx_p]] <- data.frame(
          SigmaSq = sigma2,
          Phi = round(phi, 1),
          TauPct = c(1, 10, 25)[match(mu, mu_list)],
          Method = c("RF", "RF-RK", "RF-GLS", "RF-Loc", "RFsp"),
          Value = c(median(pred_rf), median(pred_rfrk), median(pred_gls), median(pred_rfloc), median(pred_rfsp))
        )
        idx_p <- idx_p + 1
    }
  }

  est_df <- do.call(rbind, est_df)
  pred_df <- do.call(rbind, pred_df)
  write.csv(est_df, sprintf("%s_estimation.csv", out_prefix), row.names = FALSE)
  write.csv(pred_df, sprintf("%s_prediction.csv", out_prefix), row.names = FALSE)
  est_df$TauPct <- factor(est_df$TauPct, levels = c(1, 10, 25))
  pred_df$TauPct <- factor(pred_df$TauPct, levels = c(1, 10, 25))
  pair_levels <- c("Sigma.Sq = 1
Phi = 2.8", "Sigma.Sq = 5
Phi = 4.2", "Sigma.Sq = 10
Phi = 8.5")
  est_df$Panel <- factor(sprintf("Sigma.Sq = %s
Phi = %.1f", est_df$SigmaSq, est_df$Phi), levels = pair_levels)
  pred_df$Panel <- factor(sprintf("Sigma.Sq = %s
Phi = %.1f", pred_df$SigmaSq, pred_df$Phi), levels = pair_levels)

  p_est <- ggplot(est_df, aes(x = TauPct, y = Value, fill = Method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "black") +
    facet_wrap(~ Panel, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c("RF" = "#0b7fab", "RF-GLS" = "#7a1616")) +
    labs(x = "Tau.sq.%", y = "MISE") +
    theme_grey(base_size = 14) +
    theme(legend.position = "bottom", strip.text = element_text(size = 12))

  p_pred <- ggplot(pred_df, aes(x = TauPct, y = Value, fill = Method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "black") +
    facet_wrap(~ Panel, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(
      "RF" = "#0b7fab",
      "RF-RK" = "#32ff00",
      "RF-GLS" = "#7a1616",
      "RF-Loc" = "#ff5c73",
      "RFsp" = "#e8c36a"
    )) +
    labs(x = "Tau.sq.%", y = "Relative MSE") +
    theme_grey(base_size = 14) +
    theme(legend.position = "bottom", strip.text = element_text(size = 12))

  p_est <- p_est + theme(
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

  p_pred <- p_pred + theme(
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

  label_left <- grid::textGrob("(a) Estimation performance", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))
  label_right <- grid::textGrob("(b) Prediction performance", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))

  caption_grob <- grid::textGrob(
    "Figure 5-style reduced setting comparison on (a) estimation and (b) spatial prediction when the mean function is m = m1.",
    x = 0.02, hjust = 0,
    gp = grid::gpar(fontsize = 18, fontfamily = "serif")
  )

  png(sprintf("%s.png", out_prefix), width = 1800, height = 1100, res = 150)
  grid::grid.newpage()
  layout <- grid::grid.layout(
    nrow = 3, ncol = 2,
    heights = grid::unit(c(0.72, 0.08, 0.20), "npc"),
    widths = grid::unit(c(0.5, 0.5), "npc")
  )
  grid::pushViewport(grid::viewport(layout = layout))
  print(p_est, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_pred, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid::grid.draw(label_left)
  popViewport()
  pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  grid::grid.draw(label_right)
  popViewport()
  pushViewport(grid::viewport(layout.pos.row = 3, layout.pos.col = 1:2))
  grid::grid.draw(caption_grob)
  popViewport()
  dev.off()

  invisible(list(estimation = est_df, prediction = pred_df))
}

if (sys.nframe() == 0) {
  t0 <- Sys.time()
  run_simulation_3(reps = 40, n = 250, ntree = 100, tc = 5, out_prefix = "fig5_m1_r")
  t1 <- Sys.time()
  cat(sprintf("Runtime: %.2f seconds\n", as.numeric(difftime(t1, t0, units = "secs"))))
}
