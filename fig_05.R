# Figure 5: pooled discovery/validation forests and mutual adjustment.

plot_fig05 <- function() {
  a <- read_src("Fig6a.csv")
  c <- read_src("Fig6c.csv")

  a <- a[as_bool(pooled) == TRUE]
  a <- add_delta(a, z = "z", n = "n")
  a[, cell_class := factor(cell_class, levels = c("Astrocytes", "Excitatory neurons"))]
  a[, axis_lab := paste0(
    role, ", pooled\n(",
    fifelse(role == "Discovery", "3 cohorts", "2 datasets"),
    ", n = ", n, ")"
  )]
  a[, y := as.numeric(factor(role, levels = c("Discovery", "Validation")))]
  a[, fill_key := fifelse(role == "Discovery", COL_NEURON, COL_LOCK)]
  a[, txt := paste0("z = ", fmt_z(z, 2), "; ", fmt_p(p))]
  a[role == "Validation" & is.finite(p_holm), txt := paste0(txt, "\nHolm-adjusted ", fmt_p(p_holm))]

  make_facet_forest <- function(dt, xlab) {
    poly <- forest_diamonds(dt, y = "y", half = 0.22)
    meta <- dt[, .(id = seq_len(.N), fill_key, cell_class, txt, axis_lab)]
    poly <- merge(poly, meta, by = "id")
    ylabs <- unique(dt[, .(y, axis_lab)])
    ggplot() +
      geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22") +
      geom_polygon(
        data = poly, aes(x, y, group = id, fill = fill_key),
        colour = COL_INK, linewidth = 0.25
      ) +
      geom_text(
        data = dt, aes(x = 0.02, y = y, label = txt),
        hjust = 0, vjust = 0.5, size = 2.15, family = "Arial", colour = COL_INK
      ) +
      facet_wrap(~cell_class, ncol = 1, strip.position = "top") +
      scale_fill_identity() +
      scale_y_reverse(breaks = ylabs$y, labels = ylabs$axis_lab) +
      labs(x = xlab, y = NULL) +
      theme_journal() +
      theme(plot.margin = margin(2, 32, 4, 2, "mm"))
  }

  pa <- make_facet_forest(
    a,
    "MDD effect on the gene set, pooled:\nstandardized effect per donor, d = z/sqrt(n) (90% CI)"
  ) + coord_cartesian(xlim = c(-0.42, 0.02), clip = "off")

  c1 <- c[matching == "length x expression" & cohort == "Pooled"]
  c1 <- add_delta(c1, z = "z", n = "n")
  c1[, cell_class := factor(target, levels = c("Astrocytes", "Excitatory neurons"))]
  c1[, axis_lab := adjusted]
  c1[, y := as.numeric(factor(adjusted, levels = c("Unadjusted", "Adjusted for the other cell type")))]
  c1[, fill_key := fifelse(adjusted == "Unadjusted", "#A7C1D9", COL_NEURON)]
  c1[, txt := paste0("z = ", fmt_z(z, 2), "; ", fmt_p(p))]
  c1[, p_holm := NA_real_]
  pb <- make_facet_forest(
    c1,
    "Discovery cohorts, pooled:\nstandardized effect per donor, d = z/sqrt(n) (90% CI)"
  ) + coord_cartesian(xlim = c(-0.42, 0.02), clip = "off")

  (pa | pb) + plot_annotation(tag_levels = "a") & tag_theme()
}

fig05 <- plot_fig05()
save_figure(fig05, "Fig5", height_mm = 100)
