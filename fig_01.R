# Figure 1: S-LDSC, MAGMA scatter, odd/even chromosomes, pathway scores.

plot_fig01 <- function() {
  a <- read_src("Fig1a.csv")
  cdat <- read_src("Fig1c.csv")
  d <- read_src("Fig1d.csv")
  e <- read_src("Fig1e.csv")
  enull <- read_src("Fig1e_null.csv")

  a[, celltype := factor(celltype, levels = rev(CT_ORDER))]
  a[, passed := as_bool(bonferroni_pass)]
  a[, p_lab := fmt_p(tau_p_one_sided)]
  a[, pass_lab := factor(ifelse(passed, "Bonferroni pass", "Not passed"),
                         levels = c("Bonferroni pass", "Not passed"))]
  pa <- ggplot(a, aes(x = tau_star, y = celltype)) +
    hline0() +
    geom_errorbarh(
      aes(xmin = ci_low, xmax = ci_high, colour = celltype),
      width = 0, linewidth = 0.6, show.legend = FALSE
    ) +
    geom_point(
      aes(colour = celltype, shape = pass_lab),
      size = 2.2, stroke = 0.7
    ) +
    geom_text(
      aes(x = Inf, label = p_lab),
      hjust = 1.05, size = 2.3, colour = COL_INK, family = "Arial"
    ) +
    scale_colour_manual(values = setNames(ct_colour(CT_ORDER), CT_ORDER), guide = "none") +
    scale_shape_manual(values = c("Bonferroni pass" = 16, "Not passed" = 1), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.38))) +
    labs(x = "S-LDSC tau* (95% CI)", y = NULL) +
    theme_journal() +
    theme(legend.position = "bottom", legend.direction = "horizontal")

  cdat[, hl := highlight]
  cdat[, cat := category]
  c_other <- cdat[hl == "other"]
  c_ref <- cdat[hl == "reference"]
  c_main <- cdat[hl == "main"]
  c_main[, lab := "Synapse assembly (GO:0007416)"]
  pb <- ggplot() +
    geom_point(
      data = c_other, aes(stouffer_z, neglog10_magma_p),
      colour = COL_GREY, size = 0.45, alpha = 0.7, stroke = 0
    ) +
    geom_point(
      data = c_ref, aes(stouffer_z, neglog10_magma_p, colour = "ref"),
      size = 1.15, stroke = 0
    ) +
    geom_point(
      data = c_main, aes(stouffer_z, neglog10_magma_p),
      colour = COL_LOCK, size = 2.2
    ) +
    geom_text_repel(
      data = c_main, aes(stouffer_z, neglog10_magma_p, label = lab),
      colour = COL_LOCK, size = 2.3, family = "Arial",
      nudge_y = 0.55, nudge_x = 1.6, segment.colour = COL_LOCK,
      segment.size = 0.25, min.segment.length = 0
    ) +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.35, linetype = "22") +
    scale_colour_manual(
      values = c(ref = COL_GLIA2),
      labels = "Translation / ribosome gene sets (reference)",
      name = NULL
    ) +
    labs(x = "Bulk MDD effect (Stouffer z)", y = "-log10 MAGMA P") +
    theme_journal() +
    theme(legend.position = "bottom")

  d[, half := factor(test_half, levels = c("Test on odd chromosomes", "Test on even chromosomes"))]
  d[, y := fifelse(grepl("odd", test_half, ignore.case = TRUE), 2, 1)]
  d_ref <- d[highlight == "reference"]
  d_main <- d[highlight == "main"]
  d_main[, p_lab := fmt_p(test_p)]
  y_lab <- c("1" = "Even chromosomes", "2" = "Odd chromosomes")
  pc <- ggplot() +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.35, linetype = "22") +
    geom_jitter(
      data = d_ref, aes(x = test_beta, y = y),
      colour = COL_GLIA2, height = 0.16, width = 0, size = 1.15, alpha = 0.85
    ) +
    geom_errorbarh(
      data = d_main, aes(xmin = test_ci_low, xmax = test_ci_high, y = y),
      width = 0, colour = COL_LOCK, linewidth = 0.7
    ) +
    geom_point(
      data = d_main, aes(x = test_beta, y = y),
      colour = COL_LOCK, size = 2.4
    ) +
    geom_text(
      data = d_main, aes(x = test_beta, y = y + 0.38, label = p_lab),
      size = 2.3, colour = COL_INK, family = "Arial"
    ) +
    scale_y_continuous(breaks = c(1, 2), labels = y_lab, limits = c(0.45, 2.7)) +
    labs(x = "MAGMA beta (95% CI)", y = NULL) +
    theme_journal()

  e <- e[set == "GO:0007416 (parent)"]
  e[, celltype := factor(celltype, levels = c("ExN", "InN", "Ast", "OPC", "Oli", "Mic", "End"))]
  e[, cohort_lab := factor(
    fifelse(cohort == "male", "McGill male\n(GSE144136)", "McGill female\n(GSE213982)"),
    levels = c("McGill male\n(GSE144136)", "McGill female\n(GSE213982)")
  )]
  zann <- enull[set == "GO:0007416 (parent)"]
  zann[, celltype := factor(celltype, levels = levels(e$celltype))]
  zann[, cohort_lab := factor(
    fifelse(cohort == "male", "McGill male\n(GSE144136)", "McGill female\n(GSE213982)"),
    levels = levels(e$cohort_lab)
  )]
  zann[, zlab := formatC(matched_z, digits = 1, format = "f")]
  ytop <- max(e$score, na.rm = TRUE)
  pd <- ggplot(e, aes(celltype, score, colour = celltype, fill = celltype)) +
    vline0() +
    geom_boxplot(
      outlier.shape = NA, linewidth = 0.35, width = 0.7, alpha = 0.35
    ) +
    geom_jitter(width = 0.12, height = 0, size = 0.45, alpha = 0.7, stroke = 0) +
    geom_text(
      data = zann, aes(celltype, y = max(e$score, na.rm = TRUE) + 0.18, label = zlab),
      size = 2.0, colour = COL_INK, family = "Arial", inherit.aes = FALSE
    ) +
    coord_cartesian(ylim = c(min(e$score, na.rm = TRUE) - 0.05, max(e$score, na.rm = TRUE) + 0.28), clip = "off") +
    facet_grid(. ~ cohort_lab, scales = "free_x") +
    scale_colour_manual(values = setNames(ct_colour(CT_ORDER), CT_ORDER), guide = "none") +
    scale_fill_manual(values = setNames(ct_colour(CT_ORDER), CT_ORDER), guide = "none") +
    labs(x = NULL, y = "Pathway score") +
    theme_journal() +
    theme(axis.text.x = element_text(size = 6.5))

  assemble(pa, pb, pc, pd, ncol = 2, heights = c(1, 1.05))
}

fig01 <- plot_fig01()
save_figure(fig01, "Fig1", height_mm = 145)
