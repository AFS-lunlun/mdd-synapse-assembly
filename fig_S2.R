# Supplementary Figure 2: NGEF locus, Hwang dots, subtype correspondence, SDK1 by state.

plot_nge_locus <- function() {
  e <- read_src("Fig3e.csv")
  g <- read_src("Fig3e_genes.csv")
  var <- e[part == "variant"][1]
  pk <- e[part == "peak"]
  xlim <- c(232.72e6, 232.88e6)
  gsum <- g[, .(start = min(start), end = max(end), strand = strand[1]), by = label]
  exons <- g[end >= xlim[1] & start <= xlim[2]]
  p_axis <- ggplot() +
    scale_x_continuous(
      limits = xlim, expand = c(0, 0),
      labels = function(x) paste0(formatC(x / 1e6, format = "f", digits = 2), " Mb")
    ) +
    labs(x = NULL, y = "chr2\n(hg38)") +
    theme_void() +
    theme(
      axis.text.x = element_text(size = 6, family = "Arial", colour = COL_INK),
      axis.line.x = element_line(colour = COL_AXIS, linewidth = 0.4),
      axis.ticks.x = element_line(colour = COL_AXIS, linewidth = 0.35),
      axis.title.y = element_text(size = 6.5, family = "Arial", colour = COL_INK, angle = 0, vjust = 0.5),
      plot.margin = margin(1, 2, 0.2, 2, "mm")
    )
  p_var <- ggplot() +
    geom_segment(
      aes(x = var$start, xend = var$start, y = 0.1, yend = 0.9),
      colour = COL_LOCK, linewidth = 0.9
    ) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "Variant") +
    theme_journal() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1)
    )
  p_pk <- ggplot(pk) +
    geom_rect(aes(xmin = start, xmax = end, ymin = 0.25, ymax = 0.75), fill = COL_NEURON, colour = NA) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "ExN peak") +
    theme_journal() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1)
    )
  p_cre <- ggplot(exons[label != unique(exons$label)]) + theme_void()
  p_gene <- ggplot() +
    geom_segment(
      data = gsum, aes(x = start, xend = end, y = 0.4, yend = 0.4),
      colour = COL_INK, linewidth = 0.35
    ) +
    geom_rect(
      data = exons, aes(xmin = start, xmax = end, ymin = 0.25, ymax = 0.55),
      fill = COL_GLIA2, colour = NA
    ) +
    geom_text(
      data = gsum, aes(x = (start + end) / 2, y = 0.85, label = label),
      size = 2.1, family = "Arial", colour = COL_INK
    ) +
    scale_x_continuous(
      limits = xlim, expand = c(0, 0),
      labels = function(x) paste0(formatC(x / 1e6, format = "f", digits = 2), " Mb")
    ) +
    scale_y_continuous(limits = c(0, 1.1)) +
    labs(x = NULL, y = "Genes") +
    theme_journal() +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1)
    )
  p_axis / p_var / p_pk / p_gene + plot_layout(heights = c(0.35, 0.4, 0.4, 0.8))
}

plot_figS2 <- function() {
  pa <- plot_nge_locus()

  e <- read_src("Fig4e.csv")
  e[, state_lab := paste0(state, " (n = ", n_donors, ")")]
  st <- unique(e[, .(state, state_lab, n_donors)])
  st <- st[order(-state)]
  e[, state_lab := factor(state_lab, levels = st$state_lab)]
  e[, gene := factor(gene, levels = unique(gene))]
  pb <- ggplot(e, aes(gene, state_lab)) +
    geom_point(aes(size = donor_detect_frac, colour = pooled_log2cpm1)) +
    scale_colour_gradient(low = "#F6E4C0", high = COL_LOCK, name = expression(log[2] * "(CPM + 1)")) +
    scale_size_continuous(range = c(0.6, 4.4), name = "Donors detected") +
    labs(x = NULL, y = "ExN state (Hwang 2025)") +
    theme_journal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6))

  c4 <- read_src("Fig4c.csv")
  al <- read_src("Fig4c_allen.csv")
  c4[, src := fcase(
    grepl("Hwang", source), "Hwang 2025",
    grepl("Maitra", source), "Maitra 2023",
    grepl("Nagy", source), "Nagy 2020",
    default = source
  )]
  c4 <- c4[, .(
    auroc_sym = max(auroc_sym, na.rm = TRUE),
    high_correspondence = any(as_bool(high_correspondence))
  ), by = .(row_id, published_label, src)]
  row_lev <- paste0("ExN_S", sprintf("%02d", 1:20))
  c4[, row_id := factor(row_id, levels = rev(row_lev))]
  lab_order <- unique(c4$published_label)
  c4[, published_label := factor(published_label, levels = lab_order)]
  c4[, src := factor(src, levels = c("Hwang 2025", "Maitra 2023", "Nagy 2020"))]
  p_heat <- ggplot(c4, aes(published_label, row_id, fill = auroc_sym)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_point(data = c4[high_correspondence == TRUE], aes(published_label, row_id), size = 0.7, colour = COL_INK) +
    facet_grid(. ~ src, scales = "free_x", space = "free_x") +
    scale_fill_gradient(low = "white", high = COL_NEURON, limits = c(0.5, 1), oob = squish, name = "AUROC") +
    labs(x = "Published subtypes (AUROC)", y = NULL) +
    theme_heatmap() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.2),
      legend.position = "bottom",
      legend.key.width = unit(8, "mm"),
      legend.key.height = unit(2.2, "mm")
    )

  al[, state := factor(state, levels = rev(union(row_lev, unique(al$state))))]
  al[, subclass := factor(subclass, levels = unique(subclass))]
  p_al <- ggplot(al, aes(subclass, state, fill = rho_median)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    scale_fill_gradient2(
      low = COL_NEURON, mid = "white", high = COL_GLIA2,
      midpoint = 0, name = "Spearman rho"
    ) +
    labs(x = "Allen M1 (rho)", y = NULL) +
    theme_heatmap() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.4),
      axis.text.y = element_blank(),
      legend.position = "bottom",
      legend.key.width = unit(8, "mm"),
      legend.key.height = unit(2.2, "mm")
    )
  pc <- p_heat + p_al + plot_layout(widths = c(3.2, 1))

  dc <- read_src("Fig4d_cohorts.csv")
  tes <- read_src("Fig4d_tests.csv")
  dc[, cohort_lab := label_cohort(cohort)]
  tes[, cohort_lab := label_cohort(cohort)]
  tes[, strip := sprintf(
    "%s\nL6 CT − other states: %+0.2f log2; P = %s; n = %s; rank %s",
    cohort_lab, median_d, fmt_p(p_one_sided), n_donors, s14_rank
  )]
  dc <- merge(dc, tes[, .(cohort, strip)], by = "cohort", all.x = TRUE)
  st_show <- unique(dc$state)
  dc[, state := factor(state, levels = sort(unique(state)))]
  dc[, grp := fcase(
    state == "ExN_S14", "L6 CT state (ExN_S14)",
    state == "ExN_S16", "L5/6 NP state (ExN_S16)",
    default = "Other ExN states"
  )]
  dc[, grp := factor(grp, levels = c(
    "Other ExN states", "L6 CT state (ExN_S14)", "L5/6 NP state (ExN_S16)"
  ))]
  dc[, strip := factor(strip, levels = unique(tes$strip))]
  pd <- ggplot(dc, aes(state, log2cpm1, colour = grp, fill = grp)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3, alpha = 0.35) +
    geom_jitter(width = 0.12, height = 0, size = 0.35, alpha = 0.65, stroke = 0) +
    facet_wrap(~strip, ncol = 2, scales = "free_x") +
    scale_colour_manual(
      values = c(
        "Other ExN states" = COL_GREY,
        "L6 CT state (ExN_S14)" = COL_LOCK,
        "L5/6 NP state (ExN_S16)" = COL_NEURON
      ),
      name = NULL
    ) +
    scale_fill_manual(
      values = c(
        "Other ExN states" = COL_GREY,
        "L6 CT state (ExN_S14)" = COL_LOCK,
        "L5/6 NP state (ExN_S16)" = COL_NEURON
      ),
      name = NULL
    ) +
    labs(x = NULL, y = expression("SDK1 " * log[2] * "(CPM + 1), control donors")) +
    theme_journal() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.2),
      legend.position = "bottom"
    )

  top <- (wrap_elements(pa) | pb) + plot_layout(widths = c(1.15, 1))
  (top / wrap_elements(pc) / pd) + plot_layout(heights = c(0.7, 1.15, 1.25)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

figS2 <- plot_figS2()
save_figure(figS2, "FigS2", height_mm = 220)
