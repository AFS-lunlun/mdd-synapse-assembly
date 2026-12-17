# Figure 2: module sizes, MAGMA, S-LDSC of the 59-gene core, PIP, heatmap, traits.

plot_fig02 <- function() {
  a <- read_src("Fig2a.csv")
  b <- read_src("Fig2b.csv")
  c <- read_src("Fig2c.csv")
  d <- read_src("Fig2d.csv")
  e <- read_src("Fig2e.csv")
  g <- read_src("Fig2g.csv")

  a[, ylab := fcase(
    module == "parent", "Synapse assembly (GO:0007416)",
    module == "detected", as.character(level),
    startsWith(as.character(module), "M"), paste0("Male co-expression module ", sub("^M", "", module)),
    default = as.character(module)
  )]
  a[, fill := fcase(
    module == "M1", COL_LOCK,
    module %in% c("M2", "M3"), COL_NEURON,
    module %in% c("parent", "detected"), COL_GREY,
    default = "#D0D7DE"
  )]
  a[, ylab := factor(ylab, levels = rev(ylab))]
  pa <- ggplot(a, aes(n_genes, ylab, fill = fill)) +
    geom_col(width = 0.72, colour = NA) +
    geom_text(
      aes(label = n_genes, x = n_genes + 4),
      hjust = 0, size = 2.2, colour = COL_INK, family = "Arial"
    ) +
    scale_fill_identity() +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12)), limits = c(0, max(a$n_genes) * 1.12)) +
    labs(x = "Number of genes", y = NULL) +
    theme_journal()

  b[, ylab := label_set(label)]
  b[, ylab := factor(ylab, levels = rev(c("59-gene core", "Rest of pathway", "Whole pathway (276)")))]
  b[, col := fifelse(grepl("59", ylab), COL_LOCK, COL_INK)]
  b[, p_lab := fmt_p(magma_p)]
  pb <- ggplot(b, aes(magma_beta, ylab, colour = col)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.65) +
    geom_point(size = 2.2) +
    geom_text(
      aes(x = Inf, label = p_lab),
      hjust = 1.05, size = 2.3, colour = COL_INK, family = "Arial"
    ) +
    scale_colour_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.45))) +
    labs(x = "MAGMA beta, ExN background (95% CI)", y = NULL) +
    theme_journal()

  d1 <- d[row == "Submodule | ct peaks"]
  d1[, ylab := paste0(celltype, " peaks")]
  d1[, ylab := factor(ylab, levels = rev(c("ExN peaks", "InN peaks")))]
  d1[, p_lab := fmt_p(tau_p_one_sided)]
  pc <- ggplot(d1, aes(tau_star, ylab)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, colour = COL_LOCK, linewidth = 0.7) +
    geom_point(colour = COL_LOCK, fill = COL_LOCK, shape = 22, size = 2.3) +
    geom_text(
      aes(x = max(ci_high) + 0.05, label = p_lab),
      hjust = 0, size = 2.3, colour = COL_INK, family = "Arial"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.42))) +
    labs(x = "Conditional S-LDSC tau* of the 59-gene core (95% CI)", y = NULL) +
    theme_journal()

  pip <- copy(c)
  pip[, ylab := label_set(set)]
  pip[, ylab := factor(ylab, levels = rev(c("59-gene core", "Rest of pathway", "Whole pathway (276)")))]
  pip[, p_lab := fmt_p(emp_p)]
  pip[, pt_col := fifelse(grepl("59", ylab), COL_LOCK, COL_INK)]
  pd <- ggplot(pip, aes(y = ylab)) +
    geom_col(aes(x = null_hi_ratio), fill = COL_GREY, width = 0.28, colour = NA) +
    geom_point(aes(x = obs_exp, colour = pt_col), size = 2.1) +
    geom_text(aes(x = Inf, label = p_lab), hjust = 1.05, size = 2.3, colour = COL_INK, family = "Arial") +
    facet_grid(celltype ~ ., scales = "free_y", space = "free_y") +
    scale_colour_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.28))) +
    labs(x = "Credible-variant PIP\nin linked peaks\n(observed / expected)", y = NULL) +
    theme_journal()

  eh <- copy(e)
  eh[, set_lab := factor(
    fifelse(grepl("59", set), "Core (59)", "Pathway (276)"),
    levels = c("Pathway (276)", "Core (59)")
  )]
  eh[, cohort_lab := factor(
    fifelse(cohort == "male", "McGill male\n(GSE144136)", "McGill female\n(GSE213982)"),
    levels = c("McGill male\n(GSE144136)", "McGill female\n(GSE213982)")
  )]
  eh[, celltype := factor(celltype, levels = rev(c("ExN", "InN", "Ast", "OPC", "Oli", "Mic", "End")))]
  eh[, zlab := formatC(matched_z, digits = 1, format = "f")]
  zlim <- max(abs(eh$matched_z), na.rm = TRUE)
  pe <- ggplot(eh, aes(set_lab, celltype, fill = matched_z)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = zlab), size = 2.2, family = "Arial", colour = COL_INK) +
    facet_grid(. ~ cohort_lab) +
    scale_fill_gradient2(
      low = COL_NEURON, mid = "white", high = COL_RED,
      midpoint = 0, limits = c(-zlim, zlim), name = "z"
    ) +
    labs(x = NULL, y = NULL) +
    theme_heatmap() +
    theme(
      legend.position = "bottom",
      legend.key.width = unit(8, "mm"),
      legend.key.height = unit(2.2, "mm"),
      strip.text = element_text(size = 6.2),
      axis.text.x = element_text(size = 6)
    )

  g[, trait := factor(trait, levels = rev(trait))]
  g[, grp := factor(group, levels = unique(group))]
  grp_cols <- c(
    "MDD" = COL_LOCK,
    "Related behavioural traits" = COL_NEURON,
    "Psychotic / bipolar" = COL_GLIA2,
    "Negative control" = COL_INK
  )
  g[, lab := paste0(fmt_z(z, 2), "; ", fmt_p(p))]
  pf <- ggplot(g, aes(z, trait, colour = grp)) +
    hline0() +
    geom_point(size = 2.2) +
    geom_text(aes(x = Inf, label = lab), hjust = 1.05, size = 2.2, colour = COL_INK, family = "Arial") +
    scale_colour_manual(
      values = grp_cols,
      labels = c(
        "MDD" = "Major depression",
        "Related behavioural traits" = "Related traits",
        "Psychotic / bipolar" = "Psychotic / bipolar",
        "Negative control" = "Negative control"
      ),
      name = NULL
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.72))) +
    labs(x = "Enrichment z, 59-gene core", y = NULL) +
    theme_journal() +
    theme(legend.position = "bottom", legend.direction = "horizontal")

  top <- (pa | (pb / pc)) + plot_layout(widths = c(1.15, 1))
  bot <- (pd | pe | pf) + plot_layout(widths = c(0.9, 1.05, 1.15))
  (top / bot) + plot_layout(heights = c(1.05, 1.15)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

fig02 <- plot_fig02()
save_figure(fig02, "Fig2", height_mm = 155)
