suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

plot_simulation_2_from_csv <- function(
  est_csv = "fig_s1_2_estimation.csv",
  out_png = "fig_s1_2_from_csv.png"
) {
  fig_df <- read.csv(est_csv, stringsAsFactors = FALSE)

  fig_df$TauPct <- factor(fig_df$TauPct, levels = c(1, 10, 25))
  fig_df$MeanFn <- factor(fig_df$MeanFn, levels = c("m1", "m2"))
  pair_levels <- c("Sigma.Sq = 1\nPhi = 2.8", "Sigma.Sq = 5\nPhi = 4.2", "Sigma.Sq = 10\nPhi = 8.5")
  fig_df$Panel <- factor(sprintf("Sigma.Sq = %s\nPhi = %.1f", fig_df$SigmaSq, fig_df$Phi), levels = pair_levels)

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

  png(out_png, width = 1800, height = 1300, res = 150)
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
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  est_csv <- if (length(args) >= 1) args[1] else "fig_s1_2_estimation.csv"
  out_png <- if (length(args) >= 2) args[2] else "fig_s1_2_from_csv.png"
  plot_simulation_2_from_csv(est_csv, out_png)
}
