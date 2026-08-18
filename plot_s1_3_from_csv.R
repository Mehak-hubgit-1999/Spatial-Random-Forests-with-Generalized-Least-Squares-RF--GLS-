suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

plot_simulation_3_from_csv <- function(
  est_csv = "fig5_m1_r_estimation.csv",
  pred_csv = "fig5_m1_r_prediction.csv",
  out_png = "fig5_m1_r_from_csv.png"
) {
  est_df <- read.csv(est_csv, stringsAsFactors = FALSE)
  pred_df <- read.csv(pred_csv, stringsAsFactors = FALSE)

  est_df$TauPct <- factor(est_df$TauPct, levels = c(1, 10, 25))
  pred_df$TauPct <- factor(pred_df$TauPct, levels = c(1, 10, 25))

  pair_levels <- c("Sigma.Sq = 1\nPhi = 2.8", "Sigma.Sq = 5\nPhi = 4.2", "Sigma.Sq = 10\nPhi = 8.5")
  est_df$Panel <- factor(sprintf("Sigma.Sq = %s\nPhi = %.1f", est_df$SigmaSq, est_df$Phi), levels = pair_levels)
  pred_df$Panel <- factor(sprintf("Sigma.Sq = %s\nPhi = %.1f", pred_df$SigmaSq, pred_df$Phi), levels = pair_levels)

  p_est <- ggplot(est_df, aes(x = TauPct, y = Value, fill = Method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "black") +
    facet_wrap(~ Panel, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c("RF" = "#0b7fab", "RF-GLS" = "#7a1616")) +
    labs(x = "Tau.sq.%", y = "MISE") +
    theme_grey(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      strip.text = element_text(size = 12),
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16)
    )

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
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      strip.text = element_text(size = 12),
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16)
    )

  label_left <- grid::textGrob("(a) Estimation performance", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))
  label_right <- grid::textGrob("(b) Prediction performance", gp = grid::gpar(fontsize = 20, fontfamily = "serif"))
  caption_grob <- grid::textGrob(
    "Comparison on (a) estimation and (b) spatial prediction when the mean function is m = m1.",
    x = 0.02, hjust = 0,
    gp = grid::gpar(fontsize = 18, fontfamily = "serif")
  )

  png(out_png, width = 1800, height = 1100, res = 150)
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
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  est_csv <- if (length(args) >= 1) args[1] else "fig5_m1_r_estimation.csv"
  pred_csv <- if (length(args) >= 2) args[2] else "fig5_m1_r_prediction.csv"
  out_png <- if (length(args) >= 3) args[3] else "fig_s1_3_from_csv.png"
  plot_simulation_3_from_csv(est_csv, pred_csv, out_png)
}
