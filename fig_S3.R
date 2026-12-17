# Supplementary Figure 3: cohort forests, extra astrocyte sets, homogenate, definitions, adjustment, diagnosis, cell type.

plot_figS3 <- function() {
  a <- read_src("Fig6a.csv")
  s6f <- read_src("FigS6f.csv")
  f <- read_src("Fig6f.csv")
  b <- read_src("Fig6b.csv")
  c <- read_src("Fig6c.csv")
  d <- read_src("Fig6d.csv")
  e <- read_src("Fig6e.csv")

  a <- add_delta(a, "z", "n")
  a[, cell_class := factor(cell_class, levels = c("Astrocytes", "Excitatory neurons"))]
  a[, role := factor(role, levels = c("Discovery", "Validation"))]
  a[, is_pool := as_bool(pooled)]
  ds_lev <- unique(a$dataset)
  a[, dataset := factor(dataset, levels = rev(ds_lev))]
  a[, y := as.numeric(dataset)]
  singles <- a[is_pool == FALSE]
  pools <- a[is_pool == TRUE]
  poly <- forest_diamonds(pools, y = "y", half = 0.32)
  poly <- merge(
    poly,
    pools[, .(id = seq_len(.N), fill = fifelse(role == "Discovery", COL_NEURON, COL_LOCK), cell_class, role)],
    by = "id"
  )
  singles[, txt := paste0("z = ", fmt_z(z, 2))]
  pools[, txt := paste0("z = ", fmt_z(z, 2), "; ", fmt_p(p))]
  y_breaks <- seq_along(levels(a$dataset))
  y_labs <- levels(a$dataset)
  pa <- ggplot() +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22") +
    geom_errorbarh(
      data = singles, aes(xmin = delta_lo, xmax = delta_hi, y = y, colour = role),
      width = 0, linewidth = 0.55
    ) +
    geom_point(data = singles, aes(x = delta, y = y, colour = role), size = 1.8) +
    geom_polygon(
      data = poly, aes(x, y, group = id, fill = fill),
      colour = COL_INK, linewidth = 0.25
    ) +
    geom_text(
      data = rbind(singles[, .(y, txt, cell_class, role)], pools[, .(y, txt, cell_class, role)]),
      aes(x = Inf, y = y, label = txt),
      hjust = 1.05, size = 2.1, family = "Arial", colour = COL_INK
    ) +
    facet_grid(role ~ cell_class, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(Discovery = COL_NEURON, Validation = COL_LOCK), guide = "none") +
    scale_fill_identity() +
    scale_y_continuous(breaks = y_breaks, labels = y_labs) +
    labs(x = "MDD effect on the gene set: standardized effect per donor, d = z/sqrt(n) (90% CI)", y = NULL) +
    theme_journal()

  s6f <- add_delta(s6f, "z", "n")
  s6f[, y := as.numeric(factor(dataset, levels = rev(dataset)))]
  s6f[, lab := unique(dataset)[rev(seq_along(unique(dataset)))]]
  s6f[, axis := as.character(dataset)]
  pb <- ggplot(s6f, aes(delta, axis)) +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22") +
    geom_errorbarh(aes(xmin = delta_lo, xmax = delta_hi), width = 0, colour = COL_GLIA2, linewidth = 0.6) +
    geom_point(colour = COL_GLIA2, size = 2.1) +
    geom_text(aes(x = Inf, label = paste0("z = ", fmt_z(z, 2))), hjust = 1.05, size = 2.2, family = "Arial", colour = COL_INK) +
    labs(x = "Astrocytes, other datasets:\nstandardized effect per donor, d = z/sqrt(n) (90% CI)", y = NULL) +
    theme_journal()

  f <- add_delta(f, "z", n = "n_mdd")
  # n for homogenate is n_mdd + n_ctrl
  f[, n_tot := n_mdd + n_ctrl]
  f <- add_delta(f, "z", "n_tot")
  f[, axis := paste0(cohort, " (", n_mdd, " MDD, ", n_ctrl, " controls)")]
  f[, axis := fifelse(cohort == "Pooled", paste0("Pooled (5 cohorts)"), axis)]
  f[, y := as.numeric(factor(cohort, levels = rev(cohort)))]
  f[, axis := factor(axis, levels = axis)]
  poolf <- f[cohort == "Pooled"]
  singf <- f[cohort != "Pooled"]
  polyf <- forest_diamonds(poolf, y = "y", half = 0.28)
  pc <- ggplot() +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22") +
    geom_errorbarh(data = singf, aes(xmin = delta_lo, xmax = delta_hi, y = y), width = 0, colour = COL_INK, linewidth = 0.55) +
    geom_point(data = singf, aes(delta, y), colour = COL_INK, size = 1.8) +
    geom_polygon(data = polyf, aes(x, y, group = id), fill = COL_INK, colour = COL_INK, linewidth = 0.25) +
    geom_text(data = f, aes(x = Inf, y = y, label = paste0("z = ", fmt_z(z, 2))), hjust = 1.05, size = 2.1, family = "Arial", colour = COL_INK) +
    scale_y_continuous(breaks = f$y, labels = as.character(f$axis)) +
    labs(x = "Tissue homogenate: standardized\neffect per donor, d = z/sqrt(n) (90% CI)", y = NULL) +
    theme_journal()

  b[, definition := factor(definition, levels = rev(unique(definition)))]
  pd <- ggplot(b, aes(z, definition, colour = dataset)) +
    hline0() +
    geom_point(size = 2.2) +
    geom_text(aes(x = Inf, label = n_genes, colour = dataset), hjust = 1.1, size = 2.2, family = "Arial") +
    scale_colour_manual(values = c("Iatrou 2026" = COL_GLIA2, "GSE333974 astrocyte domain" = COL_LOCK), name = NULL) +
    labs(x = "z", y = NULL) +
    theme_journal() +
    theme(legend.position = "bottom")

  c1 <- c[matching == "length x expression"]
  c1 <- add_delta(c1, "z", "n")
  c1[, cell_class := factor(target, levels = c("Astrocytes", "Excitatory neurons"))]
  c1[, adj := factor(adjusted, levels = c("Unadjusted", "Adjusted for the other cell type"))]
  c1[, cohort := factor(cohort, levels = rev(c("McGill male", "McGill female", "Hwang 2025", "Pooled")))]
  c1[, y := as.numeric(cohort)]
  c1[, is_pool := cohort == "Pooled"]
  pools <- c1[is_pool == TRUE]
  sings <- c1[is_pool == FALSE]
  polyp <- forest_diamonds(pools, y = "y", half = 0.28)
  polyp <- merge(polyp, pools[, .(id = seq_len(.N), adj, cell_class, fill = COL_NEURON)], by = "id")
  pe <- ggplot() +
    geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22") +
    geom_errorbarh(
      data = sings, aes(xmin = delta_lo, xmax = delta_hi, y = y, colour = adj),
      width = 0, linewidth = 0.5
    ) +
    geom_point(data = sings, aes(delta, y, colour = adj), size = 1.7) +
    geom_polygon(data = polyp, aes(x, y, group = id, fill = adj), colour = COL_INK, linewidth = 0.25) +
    geom_text(
      data = c1, aes(x = Inf, y = y, label = paste0("z = ", fmt_z(z, 2))),
      hjust = 1.05, size = 2.0, family = "Arial", colour = COL_INK
    ) +
    facet_grid(cell_class ~ adj) +
    scale_colour_manual(values = c(Unadjusted = "#A7C1D9", "Adjusted for the other cell type" = COL_NEURON), guide = "none") +
    scale_fill_manual(values = c(Unadjusted = "#A7C1D9", "Adjusted for the other cell type" = COL_NEURON), guide = "none") +
    scale_y_continuous(breaks = unique(c1$y), labels = as.character(unique(c1$cohort))) +
    labs(x = "Discovery cohorts: standardized effect per donor, d = z/sqrt(n) (90% CI)", y = NULL) +
    theme_journal()

  d[, dataset := factor(dataset, levels = unique(dataset))]
  d[, contrast := factor(contrast, levels = rev(unique(contrast)))]
  d[, fill := fifelse(z < -1, COL_LOCK, COL_GREY)]
  pf <- ggplot(d, aes(z, contrast, fill = fill)) +
    hline0() +
    geom_col(width = 0.65, colour = NA) +
    facet_grid(dataset ~ ., scales = "free_y", space = "free_y") +
    scale_fill_identity() +
    labs(x = "z by diagnosis", y = NULL) +
    theme_journal()

  e[, cell_type := factor(cell_type, levels = rev(cell_type))]
  e[, fill := fcase(
    cell_type == "Excitatory neurons", COL_NEURON,
    cell_type == "Astrocytes", COL_LOCK,
    default = COL_GREY
  )]
  pg <- ggplot(e, aes(z, cell_type, fill = fill)) +
    hline0() +
    geom_col(width = 0.7, colour = NA) +
    geom_text(aes(x = Inf, label = paste0(n_genes, " genes")), hjust = 1.05, size = 2.1, family = "Arial", colour = COL_INK) +
    scale_fill_identity() +
    labs(x = "Iatrou 2026: z by cell type", y = NULL) +
    theme_journal()

  row1 <- pa
  row2 <- (pb | pc) + plot_layout(widths = c(1, 1.05))
  row3 <- (pd | pe) + plot_layout(widths = c(0.85, 1.25))
  row4 <- (pf | pg) + plot_layout(widths = c(1, 1.05))
  (row1 / row2 / row3 / row4) + plot_layout(heights = c(1.15, 0.7, 0.95, 0.85)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

figS3 <- plot_figS3()
save_figure(figS3, "FigS3", height_mm = 230)
