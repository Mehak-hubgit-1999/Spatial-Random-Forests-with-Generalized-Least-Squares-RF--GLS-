source("/Users/mehakgupta/Desktop/project/faster_dec_trees/codes/rf_gls_helpers.R")

run_simulation_2 <- function(reps = 40, n = 250, ntree = 100, tc = 5, out_prefix = "fig_s1_2", seed = 123) {
  set.seed(seed)
  sigma_phi_pairs <- list(
    c(1, 3 / (0.75 * sqrt(2))),
    c(5, 3 / (0.5 * sqrt(2))),
    c(10, 3 / (0.25 * sqrt(2)))
  )
  mu_list <- c(0.01, 0.1, 0.25)
  fig_df <- list(); idx <- 1
  total_runs <- 2 * length(sigma_phi_pairs) * length(mu_list) * reps
  run_counter <- 0
  for (mean_fn in c("m1", "m2")) {
    D <- if (mean_fn == "m1") 1 else 5
    Mtry <- compute_mtry(D)
    for (sp in sigma_phi_pairs) {
      sigma2 <- sp[1]
      phi <- sp[2]
      for (mu in mu_list) {
          mise_est <- mise_oracle <- numeric(reps)
          for (r in seq_len(reps)) {
            t_run <- Sys.time()
            run_counter <- run_counter + 1
            cat(sprintf(
              "[Simulation 2] run=%d/%d | mean=%s | sigma2=%.1f | phi=%.1f | tau%%=%d | replicate=%d/%d\n",
              run_counter, total_runs, mean_fn, sigma2, round(phi, 1), c(1, 10, 25)[match(mu, mu_list)], r, reps
            ))
            sim <- simulate_once(n, D, mean_fn, sigma2, phi, mu, seed = sample.int(1e8, 1))
            holdout <- spatial_holdout_mask(sim$loc, grid = 10, seed = sample.int(1e8, 1))
            train <- !holdout
            X_train <- sim$X[train, , drop = FALSE]; Y_train <- sim$Y[train]; loc_train <- sim$loc[train, , drop = FALSE]

            t_oracle <- Sys.time()
            cat("  -> fitting RF-GLS (Oracle)\n")
            Sigma_oracle <- exponential_cov(loc_train, sigma2 = sigma2, phi = phi) + sim$tau2 * diag(nrow(loc_train))
            model_oracle <- fit_rf_gls(X_train, Y_train, Sigma_oracle, ntree = ntree, tn = 10, tc = tc, Mtry = Mtry, seed = sample.int(1e8, 1))
            cat(sprintf("     RF-GLS (Oracle) finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_oracle, units = "secs"))))

            t_rf <- Sys.time()
            cat("  -> fitting RF for residuals\n")
            rf_fit_obj <- fit_rf(X_train, Y_train, X_train, mtry = Mtry, ntree = ntree, seed = sample.int(1e8, 1))
            cat(sprintf("     RF finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_rf, units = "secs"))))

            t_brisc <- Sys.time()
            cat("  -> estimating covariance with BRISC\n")
            cov_hat <- estimate_cov_brisc(Y_train - rf_fit_obj$pred, loc_train)
            cat(sprintf("     BRISC finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_brisc, units = "secs"))))

            t_est <- Sys.time()
            cat("  -> fitting RF-GLS (estimated covariance)\n")
            Sigma_hat <- exponential_cov(loc_train, sigma2 = cov_hat$sigma2, phi = cov_hat$phi) + cov_hat$tau2 * diag(nrow(loc_train))
            model_est <- fit_rf_gls(X_train, Y_train, Sigma_hat, ntree = ntree, tn = 10, tc = tc, Mtry = Mtry, seed = sample.int(1e8, 1))
            cat(sprintf("     RF-GLS finished in %.2f sec\n", as.numeric(difftime(Sys.time(), t_est, units = "secs"))))
            n0 <- 1000
            if (mean_fn == "m1") { X_eval <- matrix(seq(0, 1, length.out = n0), ncol = 1); m_eval <- m1(X_eval) } else { X_eval <- latin_hypercube_points(n0, 5, seed = sample.int(1e8, 1)); m_eval <- m2(X_eval) }
            mise_est[r] <- mean((m_eval - predict_rf_gls_mean(model_est, X_eval))^2)
            mise_oracle[r] <- mean((m_eval - predict_rf_gls_mean(model_oracle, X_eval))^2)
            cat(sprintf("  -> total run time: %.2f sec\n", as.numeric(difftime(Sys.time(), t_run, units = "secs"))))
          }
          fig_df[[idx]] <- data.frame(MeanFn = mean_fn, SigmaSq = sigma2, Phi = round(phi, 1), TauPct = c(1, 10, 25)[match(mu, mu_list)], Method = c("RF-GLS", "RF-GLS (Oracle)"), Value = c(median(mise_est), median(mise_oracle))); idx <- idx + 1
      }
    }
  }
  fig_df <- do.call(rbind, fig_df)
  write.csv(fig_df, sprintf("%s_estimation.csv", out_prefix), row.names = FALSE)
  fig_df$TauPct <- factor(fig_df$TauPct, levels = c(1, 10, 25))
  fig_df$MeanFn <- factor(fig_df$MeanFn, levels = c("m1", "m2"))
  pair_levels <- c("Sigma.Sq = 1
Phi = 2.8", "Sigma.Sq = 5
Phi = 4.2", "Sigma.Sq = 10
Phi = 8.5")
  fig_df$Panel <- factor(sprintf("Sigma.Sq = %s
Phi = %.1f", fig_df$SigmaSq, fig_df$Phi), levels = pair_levels)

  make_block <- function(mean_name, y_label = NULL) {
    dat <- subset(fig_df, MeanFn == mean_name)
    ggplot(dat, aes(x = TauPct, y = Value, fill = Method)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "black") +
      facet_wrap(~ Panel, nrow = 1, scales = "free_y") +
      scale_fill_manual(values = c("RF-GLS" = "#7a1616", "RF-GLS (Oracle)" = "#ff8c00")) +
      labs(x = "Tau.sq.%", y = y_label) +
      theme_grey(base_size = 14) +
      theme(
        legend.position = "bottom",
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12),
        strip.text = element_text(size = 12),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16)
      )
  }

  p_m1 <- make_block("m1", y_label = "MISE")
  p_m2 <- make_block("m2", y_label = "MISE")

  title_grob <- grid::textGrob(
    "S1.2   Performance comparison between RF-GLS and RF-GLS (Oracle)",
    x = 0.02, hjust = 0,
    gp = grid::gpar(fontsize = 24, fontface = "bold", fontfamily = "serif")
  )

  para_grob <- grid::textGrob(
    "In Figure 4 we show that in the practical implementation of RF-GLS, where the covariance\nparameters are unknown and estimated from classical RF residual performs comparably to\nRF-GLS (Oracle), where the original parameters are known and used in model fitting.",
    x = 0.02, hjust = 0,
    gp = grid::gpar(fontsize = 17, fontfamily = "serif")
  )

  label_left <- grid::textGrob("(a) m = m1", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))
  label_right <- grid::textGrob("(b) m = m2", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))

  caption_grob <- grid::textGrob(
    "Figure 4-style reduced setting comparison between RF-GLS and RF-GLS (Oracle) on estimation when mean function is (a) m = m1 and (b) m = m2.",
    x = 0.02, hjust = 0,
    gp = grid::gpar(fontsize = 18, fontfamily = "serif")
  )

  png(sprintf("%s.png", out_prefix), width = 1800, height = 1300, res = 150)
  grid::grid.newpage()
  layout <- grid::grid.layout(
    nrow = 5, ncol = 2,
    heights = grid::unit(c(0.10, 0.16, 0.56, 0.07, 0.11), "npc"),
    widths = grid::unit(c(0.5, 0.5), "npc")
  )
  grid::pushViewport(grid::viewport(layout = layout))
  pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1:2))
  grid::grid.draw(title_grob)
  popViewport()
  pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1:2))
  grid::grid.draw(para_grob)
  popViewport()
  print(p_m1, vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
  print(p_m2, vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 2))
  pushViewport(grid::viewport(layout.pos.row = 4, layout.pos.col = 1))
  grid::grid.draw(label_left)
  popViewport()
  pushViewport(grid::viewport(layout.pos.row = 4, layout.pos.col = 2))
  grid::grid.draw(label_right)
  popViewport()
  pushViewport(grid::viewport(layout.pos.row = 5, layout.pos.col = 1:2))
  grid::grid.draw(caption_grob)
  popViewport()
  dev.off()
  invisible(fig_df)
}

if (sys.nframe() == 0) { t0 <- Sys.time(); run_simulation_2(reps = 40); t1 <- Sys.time(); cat(sprintf("Runtime: %.2f seconds\n", as.numeric(difftime(t1, t0, units = "secs")))) }
