# Figure 3: SDK1 locus, coloc scatter, expression, UMAP, marker dots.
# Track panels are drawn with ggplot2 (Gviz is not required).

locus_window <- function(tracks, genes, wide = TRUE) {
  pip <- tracks[track == "Credible set PIP"]
  if (wide) {
    c(3.08e6, 3.72e6)
  } else {
    rng <- range(pip$start)
    c(rng[1] - 4e4, rng[2] + 4e4)
  }
}

plot_axis_track <- function(xlim, lab) {
  ggplot() +
    scale_x_continuous(
      limits = xlim, expand = c(0, 0),
      labels = function(x) paste0(formatC(x / 1e6, format = "f", digits = 2), " Mb")
    ) +
    labs(x = NULL, y = lab) +
    theme_journal() +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 6.5),
      plot.margin = margin(0.4, 2, 0.4, 2, "mm")
    )
}

plot_assoc_track <- function(dt, xlim, ylab, highlight = TRUE) {
  sub <- dt[start >= xlim[1] - 5e4 & start <= xlim[2] + 5e4]
  sub[, cs := as_bool(in_cs)]
  ggplot(sub, aes(start, value)) +
    geom_point(
      data = sub[cs == FALSE], colour = COL_GREY, size = 0.35, stroke = 0, alpha = 0.85
    ) +
    geom_point(
      data = sub[cs == TRUE], colour = COL_LOCK, size = 0.9, stroke = 0
    ) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = NULL, y = ylab) +
    theme_journal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1),
      plot.margin = margin(0.5, 2, 0.2, 2, "mm")
    )
}

plot_pip_track <- function(pip, xlim) {
  sub <- pip[start >= xlim[1] & start <= xlim[2]]
  ggplot(sub, aes(start, value)) +
    geom_segment(aes(xend = start, y = 0, yend = value), colour = COL_LOCK, linewidth = 0.45) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = "PIP") +
    theme_journal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1),
      plot.margin = margin(0.4, 2, 0.2, 2, "mm")
    )
}

plot_variant_track <- function(pip, xlim, label_zoom = FALSE) {
  sub <- pip[start >= xlim[1] & start <= xlim[2]]
  lead <- unique(sub$lead_variant)
  step2 <- unique(sub$step2_variant)
  sub[, is_mark := label %in% c(lead, step2)]
  p <- ggplot(sub, aes(start, 0.5)) +
    geom_segment(aes(xend = start, y = 0.15, yend = 0.85), colour = COL_INK, linewidth = 0.4) +
    geom_segment(
      data = sub[is_mark == TRUE],
      aes(xend = start, y = 0.05, yend = 0.95), colour = COL_LOCK, linewidth = 0.7
    ) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = "Variants") +
    theme_journal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1),
      plot.margin = margin(0.3, 2, 0.2, 2, "mm")
    )
  if (isTRUE(label_zoom) && nrow(sub[is_mark == TRUE])) {
    p <- p + geom_text(
      data = sub[is_mark == TRUE],
      aes(y = 1.15, label = label),
      size = 2.0, family = "Arial", colour = COL_INK, vjust = 0
    ) + coord_cartesian(ylim = c(0, 1.45), clip = "off")
  }
  p
}

plot_bed_track <- function(bed, xlim, ylab, fill, highlight = NULL) {
  sub <- bed[end >= xlim[1] & start <= xlim[2]]
  p <- ggplot() +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = ylab) +
    theme_journal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1),
      plot.margin = margin(0.2, 2, 0.15, 2, "mm")
    )
  if (nrow(sub)) {
    p <- p + geom_rect(
      data = sub,
      aes(xmin = start, xmax = end, ymin = 0.2, ymax = 0.8),
      fill = fill, colour = NA
    )
  }
  if (!is.null(highlight) && nrow(highlight)) {
    h <- highlight[end >= xlim[1] & start <= xlim[2]]
    if (nrow(h)) {
      p <- p + geom_rect(
        data = h,
        aes(xmin = start, xmax = end, ymin = 0.12, ymax = 0.88),
        fill = COL_LOCK, colour = NA
      )
    }
  }
  p
}

plot_gene_track <- function(genes, xlim, xlab = FALSE) {
  g <- copy(genes)
  gsum <- g[, .(start = min(start), end = max(end), strand = strand[1]), by = symbol]
  gsum <- gsum[end >= xlim[1] & start <= xlim[2]]
  exons <- g[end >= xlim[1] & start <= xlim[2]]
  p <- ggplot() +
    scale_x_continuous(
      limits = xlim, expand = c(0, 0),
      labels = function(x) paste0(formatC(x / 1e6, format = "f", digits = 2), " Mb")
    ) +
    scale_y_continuous(limits = c(0, 1.35), expand = c(0, 0)) +
    labs(x = if (xlab) NULL else NULL, y = "Genes") +
    theme_journal() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.title.y = element_text(size = 6.5, angle = 0, vjust = 0.5, hjust = 1),
      axis.text.x = if (xlab) element_text() else element_blank(),
      axis.ticks.x = if (xlab) element_line() else element_blank(),
      plot.margin = margin(0.2, 2, 1.2, 2, "mm")
    )
  if (nrow(gsum)) {
    p <- p + geom_segment(
      data = gsum,
      aes(x = pmax(start, xlim[1]), xend = pmin(end, xlim[2]), y = 0.45, yend = 0.45),
      colour = COL_INK, linewidth = 0.35
    )
  }
  if (nrow(exons)) {
    p <- p + geom_rect(
      data = exons,
      aes(xmin = start, xmax = end, ymin = 0.28, ymax = 0.62),
      fill = COL_GLIA2, colour = NA
    )
  }
  if (nrow(gsum)) {
    p <- p + geom_text(
      data = gsum,
      aes(x = (pmax(start, xlim[1]) + pmin(end, xlim[2])) / 2, y = 0.95, label = symbol),
      size = 2.1, family = "Arial", colour = COL_INK
    )
  }
  p
}

build_locus <- function(tracks, peaks, genes, xlim, zoom_labels = FALSE) {
  gwas <- tracks[track == "MDD GWAS"]
  eqtl <- tracks[track == "L6 CT eQTL (SDK1)"]
  pip <- tracks[track == "Credible set PIP"]
  exn <- peaks[track == "ExN open chromatin"]
  inn <- peaks[track == "InN open chromatin"]
  cre <- peaks[track == "Hwang 2025 CRE–SDK1 link"]
  cre_hit <- cre[as_bool(contains_linked_variant) == TRUE]
  axis <- ggplot() +
    scale_x_continuous(
      limits = xlim, expand = c(0, 0),
      labels = function(x) paste0(formatC(x / 1e6, format = "f", digits = 2), " Mb")
    ) +
    labs(x = NULL, y = "chr7\n(hg38)") +
    theme_void() +
    theme(
      axis.text.x = element_text(size = 6, family = "Arial", colour = COL_INK),
      axis.ticks.x = element_line(colour = COL_AXIS, linewidth = 0.35),
      axis.line.x = element_line(colour = COL_AXIS, linewidth = 0.4),
      axis.title.y = element_text(size = 6.5, family = "Arial", colour = COL_INK, angle = 0, vjust = 0.5),
      plot.margin = margin(1, 2, 0.2, 2, "mm")
    )
  plot_assoc_track(gwas, xlim, "GWAS\n-log10(P)") /
    plot_assoc_track(eqtl, xlim, "eQTL\n-log10(P)") /
    plot_pip_track(pip, xlim) /
    plot_variant_track(pip, xlim, label_zoom = zoom_labels) /
    plot_bed_track(exn, xlim, "ExN peaks", COL_NEURON) /
    plot_bed_track(inn, xlim, "InN peaks", "#A0C4DE") /
    plot_bed_track(cre, xlim, "CRE–SDK1", COL_GLIA2, highlight = cre_hit) /
    plot_gene_track(genes, xlim, xlab = TRUE) +
    plot_layout(heights = c(0.28, 1.1, 1.1, 0.55, 0.38, 0.32, 0.32, 0.32, 0.55))
}

plot_fig03 <- function() {
  tracks <- read_src("Fig3a_tracks.csv")
  peaks <- read_src("Fig3a_peaks.csv")
  genes <- read_src("Fig3_genes.csv")
  c3 <- read_src("Fig3c.csv")
  coloc <- read_src("Fig3c_coloc.csv")
  d <- read_src("Fig3d.csv")
  um <- read_src("Fig4a.csv")
  dots <- read_src("Fig4b.csv")
  allen <- read_src("Fig4c_allen.csv")

  xlim_a <- c(3.08e6, 3.72e6)
  xlim_b <- c(3.48e6, 3.62e6)
  loc_a <- build_locus(tracks, peaks, genes, xlim_a, zoom_labels = FALSE)
  loc_b <- build_locus(tracks, peaks, genes, xlim_b, zoom_labels = TRUE)

  c3[, cs := as_bool(in_cs)]
  c3[, lead := as_bool(is_lead)]
  c3[, linked := as_bool(in_linked_peak)]
  c3[, gwas_nl := -log10(gwas_p)]
  c3[, eqtl_nl := -log10(eqtl_p)]
  lab <- c3[lead == TRUE | linked == TRUE]
  coloc_row <- coloc[celltype == "Ext6" & mode == "merged" & abs(prior_p12 - 1e-5) < 1e-12]
  pp <- if (nrow(coloc_row)) coloc_row$PP.H4[1] else NA_real_
  pc <- ggplot() +
    geom_point(
      data = c3[cs == FALSE], aes(gwas_nl, eqtl_nl),
      colour = COL_GREY, size = 0.4, stroke = 0, alpha = 0.8
    ) +
    geom_point(
      data = c3[cs == TRUE], aes(gwas_nl, eqtl_nl),
      colour = COL_LOCK, size = 1.4
    ) +
    geom_text_repel(
      data = lab, aes(gwas_nl, eqtl_nl, label = SNP),
      size = 2.1, family = "Arial", colour = COL_INK,
      min.segment.length = 0, segment.size = 0.25, box.padding = 0.35
    ) +
    annotate(
      "text", x = 0.2, y = max(c3$eqtl_nl, na.rm = TRUE),
      label = sprintf("coloc PP.H4 = %s", formatC(pp, digits = 3, format = "f")),
      hjust = 0, vjust = 1, size = 2.4, colour = COL_LOCK, family = "Arial"
    ) +
    labs(x = expression("MDD GWAS " * -log[10] * italic(P)), y = expression("L6 CT eQTL (SDK1) " * -log[10] * italic(P))) +
    theme_journal()

  d[, celltype := factor(celltype, levels = c("ExN", "InN", "Ast", "OPC", "Oli", "Mic", "End"))]
  d[, cohort_lab := factor(
    fifelse(cohort == "male", "McGill male\n(GSE144136)", "McGill female\n(GSE213982)"),
    levels = c("McGill male\n(GSE144136)", "McGill female\n(GSE213982)")
  )]
  pd <- ggplot(d, aes(celltype, log2cpm1, colour = celltype, fill = celltype)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.35, alpha = 0.35) +
    geom_jitter(width = 0.12, height = 0, size = 0.4, alpha = 0.7, stroke = 0) +
    facet_grid(. ~ cohort_lab) +
    scale_colour_manual(values = setNames(ct_colour(CT_ORDER), CT_ORDER), guide = "none") +
    scale_fill_manual(values = setNames(ct_colour(CT_ORDER), CT_ORDER), guide = "none") +
    labs(x = NULL, y = expression("SDK1 " * log[2] * "(CPM + 1), control donors")) +
    theme_journal()

  st_map <- unique(allen[, .(state, subclass, rho_median)])
  s14 <- st_map[subclass == "L6 CT"][order(-rho_median), state][1]
  s16 <- st_map[subclass == "L5/6 NP"][order(-rho_median), state][1]
  um[, highlight := state_id %in% c(s14, s16)]
  cents <- um[highlight == TRUE, .(umap_1 = median(umap_1), umap_2 = median(umap_2)), by = state_id]
  cents[, lab := fifelse(
    state_id == s14, paste0(state_id, " (L6 CT)"),
    fifelse(state_id == s16, paste0(state_id, " (L5/6 NP)"), state_id)
  )]
  pe <- ggplot(um, aes(umap_1, umap_2, colour = expr)) +
    geom_point(size = 0.15, stroke = 0) +
    geom_text_repel(
      data = cents, aes(umap_1, umap_2, label = lab),
      colour = COL_LOCK, size = 2.2, family = "Arial", inherit.aes = FALSE,
      min.segment.length = 0, segment.colour = COL_LOCK, segment.size = 0.25
    ) +
    scale_colour_gradient(low = "#F5E6C8", high = COL_LOCK, name = "SDK1") +
    labs(x = "UMAP 1 (McGill female cohort, ExN nuclei)", y = "UMAP 2") +
    theme_journal() +
    theme(
      legend.position = "right",
      legend.key.height = unit(8, "mm"),
      legend.key.width = unit(2.4, "mm")
    )

  st_lab <- unique(as.character(dots$state_id))
  lab_map <- setNames(st_lab, st_lab)
  if (length(s14) && s14 %in% st_lab) lab_map[s14] <- paste0(s14, " (L6 CT)")
  if (length(s16) && s16 %in% st_lab) lab_map[s16] <- paste0(s16, " (L5/6 NP)")
  gene_lev <- unique(dots$gene)
  st_lev <- sort(st_lab)
  dots[, gene := factor(gene, levels = gene_lev)]
  dots[, state_lab := factor(lab_map[as.character(state_id)], levels = unname(lab_map[st_lev]))]
  pf <- ggplot(dots, aes(gene, state_lab)) +
    geom_point(aes(size = pct_expr, colour = mean_expr)) +
    scale_colour_gradient(low = "#F6E4C0", high = COL_LOCK, name = "Mean\nexpression") +
    scale_size_continuous(range = c(0.4, 4.2), name = "Fraction\nexpressing") +
    labs(x = NULL, y = "ExN state (McGill female cohort)") +
    theme_journal() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5),
      legend.position = "right"
    )

  top <- (wrap_elements(loc_a) | wrap_elements(loc_b)) + plot_layout(widths = c(1.35, 1))
  mid <- (pc | pd) + plot_layout(widths = c(1, 1.15))
  bot <- (pe | pf) + plot_layout(widths = c(0.85, 1.35))
  (top / mid / bot) + plot_layout(heights = c(1.35, 0.85, 1.05)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

fig03 <- plot_fig03()
save_figure(fig03, "Fig3", height_mm = 195)
