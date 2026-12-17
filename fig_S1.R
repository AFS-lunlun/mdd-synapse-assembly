# Supplementary Figure 1: joint S-LDSC, PIP leave-one-out, conditional models, ancestry, traits.

plot_figS1 <- function() {
  b <- read_src("Fig1b.csv")
  pip <- read_src("Fig2c.csv")
  loo <- read_src("Fig2c_loo.csv")
  d <- read_src("Fig2d.csv")
  h <- read_src("Fig2h.csv")
  i <- read_src("Fig2i.csv")

  b[, facet := fcase(
    model == "Single annotation", "Alone",
    model == "J1", "ExN + InN joint",
    model == "J2", "ExN + neurons + non-neurons",
    default = as.character(model)
  )]
  b[, facet := factor(facet, levels = c("Alone", "ExN + InN joint", "ExN + neurons + non-neurons"))]
  b[, ylab := fcase(
    grepl("NonNeuron|Non-neuron", annotation), "Non-neuron",
    grepl("Neuron", annotation) & !grepl("ExN|InN", annotation), "Neuron (ExN + InN)",
    grepl("ExN", annotation), "ExN",
    grepl("InN", annotation), "InN",
    default = annotation_label
  )]
  b[, col := fifelse(ylab == "Non-neuron", COL_GLIA2, COL_NEURON)]
  b[, p_lab := fmt_p(tau_p_one_sided)]
  b[, yord := ave(seq_len(.N), facet, FUN = seq_along)]
  # order within facet as in CSV
  b[, ylab := factor(ylab, levels = rev(c("ExN", "InN", "Neuron (ExN + InN)", "Non-neuron")))]
  pa <- ggplot(b, aes(tau_star, annotation_label, colour = col)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.6) +
    geom_point(size = 2.0) +
    geom_text(aes(x = Inf, label = p_lab), hjust = 1.05, size = 2.2, colour = COL_INK, family = "Arial") +
    facet_grid(facet ~ ., scales = "free_y", space = "free_y") +
    scale_colour_identity() +
    scale_y_discrete(labels = function(x) {
      x <- gsub(" top 10% peaks", "", x)
      x <- gsub("Neuron \\(ExN \\+ InN\\)", "Neuron (ExN + InN)", x)
      x
    }) +
    labs(x = "S-LDSC tau* (95% CI)", y = NULL) +
    theme_journal()

  pip2 <- copy(pip)
  pip2[, kind := "core"]
  pip2[, ylab := label_set(set)]
  loo2 <- copy(loo)
  loo2[, ylab := paste0("Core without ", gene, " locus")]
  loo2[, kind := "loo"]
  loo2[, null_hi_ratio := NA_real_]
  keep <- c("celltype", "ylab", "obs_exp", "emp_p", "kind", "null_hi_ratio")
  both <- rbind(pip2[, ..keep], loo2[, ..keep], fill = TRUE)
  both[, ylab := factor(ylab, levels = rev(c(
    unique(loo2$ylab), "59-gene core", "Rest of pathway", "Whole pathway (276)"
  )))]
  both[, p_lab := fmt_p(emp_p)]
  both[, pt_col := fifelse(grepl("59-gene|without", ylab), COL_LOCK, COL_INK)]
  pb <- ggplot(both, aes(y = ylab)) +
    geom_col(
      data = both[kind == "core"], aes(x = null_hi_ratio),
      fill = COL_GREY, width = 0.28, colour = NA
    ) +
    geom_point(data = both[kind == "core"], aes(x = obs_exp, colour = pt_col), size = 2.0) +
    geom_point(
      data = both[kind == "loo"], aes(x = obs_exp),
      colour = COL_RED, fill = "white", shape = 21, size = 2.1, stroke = 0.7
    ) +
    geom_text(aes(x = Inf, label = p_lab), hjust = 1.05, size = 2.2, colour = COL_INK, family = "Arial") +
    facet_grid(celltype ~ .) +
    scale_colour_identity() +
    labs(x = "Credible-variant PIP in linked peaks\n(observed / expected)", y = NULL) +
    theme_journal()

  d[, row_lab := label_row_sldsc(row)]
  row_lev <- c(
    "Core | cell-type peaks",
    "Core | cell-type peaks + pathway",
    "Pathway | cell-type peaks + core",
    "Pathway | cell-type peaks",
    "Rest of pathway | cell-type peaks"
  )
  d[, row_lab := factor(row_lab, levels = rev(row_lev))]
  d[, celltype := factor(celltype, levels = c("ExN", "InN"))]
  d[, col := fifelse(grepl("^Core", row_lab), COL_LOCK, COL_INK)]
  d[, p_lab := fmt_p(tau_p_one_sided)]
  pc <- ggplot(d, aes(tau_star, row_lab, colour = col)) +
    hline0() +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.6) +
    geom_point(size = 2.1) +
    geom_text(aes(x = Inf, label = p_lab), hjust = 1.05, size = 2.2, colour = COL_INK, family = "Arial") +
    facet_grid(celltype ~ ., scales = "free_y") +
    scale_colour_identity() +
    labs(x = "Conditional S-LDSC tau* (95% CI)", y = NULL) +
    theme_journal()

  anc_map <- c(
    AFR = "African", EAS = "East Asian", SAS = "South Asian",
    HIS = "Hispanic / Latino", "Non-European pooled" = "Non-European, pooled"
  )
  h[, ylab := ifelse(ancestry %in% names(anc_map), unname(anc_map[ancestry]), ancestry)]
  h[, ylab := factor(ylab, levels = rev(unname(anc_map)))]
  h[, lab := paste0(fmt_z(z, 2), "; ", fmt_p(p))]
  pd <- ggplot(h, aes(z, ylab)) +
    hline0() +
    geom_point(colour = COL_LOCK, size = 2.2) +
    geom_text(aes(x = Inf, label = lab), hjust = 1.05, size = 2.2, colour = COL_INK, family = "Arial") +
    labs(x = "Enrichment z of the 59-gene core\nin non-European MDD GWAS", y = NULL) +
    theme_journal()

  i[, set_lab := fcase(
    set == "All 146", "All 146",
    grepl("core", set) & grepl("^41", set), "Core (41)",
    grepl("outside", set), "Non-core (105)",
    default = set
  )]
  i[, set_lab := factor(set_lab, levels = c("All 146", "Core (41)", "Non-core (105)"))]
  trait_lev <- unique(read_src("Fig2g.csv")$trait)
  i[, trait := factor(trait, levels = rev(trait_lev))]
  i[, zlab := formatC(z, digits = 1, format = "f")]
  zlim <- max(abs(i$z), na.rm = TRUE)
  pe <- ggplot(i, aes(set_lab, trait, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_text(aes(label = zlab), size = 2.2, family = "Arial", colour = COL_INK) +
    scale_fill_gradient2(
      low = COL_NEURON, mid = "white", high = COL_RED,
      midpoint = 0, limits = c(-zlim, zlim), name = "z"
    ) +
    labs(x = NULL, y = NULL) +
    theme_heatmap() +
    theme(
      legend.position = "right",
      legend.key.height = unit(8, "mm"),
      legend.key.width = unit(2.4, "mm")
    )

  pa <- pa + labs(tag = "a")
  pb <- pb + labs(tag = "b")
  pc <- pc + labs(tag = "c")
  pd <- pd + labs(tag = "d")
  pe <- pe + labs(tag = "e")
  left <- (pa / pc) + plot_layout(heights = c(1, 1.15))
  right <- (pb / pd / pe) + plot_layout(heights = c(1.15, 0.7, 1.1))
  (left | right) + plot_layout(widths = c(1.05, 1)) & tag_theme()
}

figS1 <- plot_figS1()
save_figure(figS1, "FigS1", height_mm = 180)
