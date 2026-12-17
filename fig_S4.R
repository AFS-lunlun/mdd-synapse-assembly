# Supplementary Figure 4: tissue composition, snRNA states, extra assays, OFC, Hwang contrasts.

plot_figS4 <- function() {
  a <- read_src("FigS6a.csv")
  b <- read_src("FigS6b.csv")
  c <- read_src("FigS6c.csv")
  d <- read_src("FigS6d.csv")
  e <- read_src("FigS6e.csv")

  a[, model_lab := fifelse(model == "M0", "Unadjusted", "Adjusted for cell composition")]
  a[, cohort := factor(cohort, levels = rev(unique(cohort)))]
  pa <- ggplot(a, aes(est, cohort, colour = model_lab)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.55, position = position_dodge(width = 0.55)) +
    geom_point(size = 1.9, position = position_dodge(width = 0.55)) +
    scale_colour_manual(
      values = c(Unadjusted = COL_INK, "Adjusted for cell composition" = COL_NEURON),
      name = NULL
    ) +
    labs(x = "Tissue score, MDD − control (SD, 95% CI)", y = NULL) +
    theme_journal() +
    theme(legend.position = "bottom")

  b[, level := factor(level, levels = c("All ExN", "L6 CT state"))]
  b[, unit_lab := label_set(unit)]
  b[, unit_lab := factor(unit_lab, levels = c("Pathway (276)", "59-gene core"))]
  b[, cohort_lab := label_cohort(cohort)]
  b[, is_pool := cohort == "Combined (4 cohorts)"]
  pb <- ggplot(b, aes(z, cohort_lab, colour = is_pool)) +
    hline0() +
    geom_point(size = 2.1) +
    facet_grid(unit_lab ~ level) +
    scale_colour_manual(values = c("TRUE" = COL_LOCK, "FALSE" = COL_NEURON), guide = "none") +
    labs(x = "Single-nucleus cohorts, MDD - control (calibrated z)", y = NULL) +
    theme_journal() +
    theme(strip.text = element_text(size = 6.2))

  c[, axis := paste(dataset, region, assay, sep = " · ")]
  c[, axis := factor(axis, levels = rev(axis))]
  c[, p_lab := fmt_p(p)]
  pc <- ggplot(c, aes(z, axis)) +
    hline0() +
    geom_point(size = 2.0, colour = COL_INK) +
    geom_text(aes(x = 2.05, label = p_lab), hjust = 0, size = 2.1, family = "Arial", colour = COL_INK) +
    coord_cartesian(xlim = c(min(c$z, na.rm = TRUE) - 0.3, 3.4)) +
    labs(x = "MDD − control (signed z)", y = NULL) +
    theme_journal()

  d <- copy(d)
  d[, axis := cohort]
  pd <- ggplot(d, aes(est, axis)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.6, colour = COL_INK) +
    geom_point(size = 2.1, colour = COL_INK) +
    geom_text(aes(x = Inf, label = fmt_p(p)), hjust = 1.05, size = 2.2, family = "Arial", colour = COL_INK) +
    labs(x = "OFC tissue score, MDD − control\n(SD, 95% CI)", y = NULL) +
    theme_journal()

  e[, level_lab := fcase(
    grepl("S14|L6 CT", level), "L6 CT state",
    grepl("all|All", level, ignore.case = TRUE), "All ExN",
    default = level
  )]
  e[, level_lab := factor(level_lab, levels = c("All ExN", "L6 CT state"))]
  e[, contrast := factor(contrast, levels = rev(unique(contrast)))]
  pe <- ggplot(e, aes(z, contrast)) +
    hline0() +
    geom_point(colour = COL_LOCK, size = 2.2) +
    facet_grid(. ~ level_lab) +
    labs(x = "Hwang 2025, z", y = NULL) +
    theme_journal() +
    theme(strip.text = element_text(size = 6.2))

  top <- (pa | pb) + plot_layout(widths = c(1, 1.05))
  bot <- (pc | (pd / pe)) + plot_layout(widths = c(1.35, 0.85))
  (top / bot) + plot_layout(heights = c(1, 1.15)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

figS4 <- plot_figS4()
save_figure(figS4, "FigS4", height_mm = 175)
