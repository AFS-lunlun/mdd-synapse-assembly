# Figure 4: mouse phenotype bars and gene-by-phenotype tiles.

plot_fig04 <- function() {
  a <- read_src("Fig5a.csv")
  b <- read_src("Fig5b.csv")

  a[, panel := gsub(": ", ":\n", panel)]
  a[, panel := factor(panel, levels = unique(panel))]
  a[, phenotype := gsub(" / ", "/\n", phenotype)]
  a[, phenotype := factor(phenotype, levels = unique(phenotype))]
  long <- rbind(
    a[, .(panel, phenotype, y = 100 * observed, grp = "59-gene core")],
    a[, .(panel, phenotype, y = 100 * expected, grp = "Comparator")]
  )
  long[, grp := factor(grp, levels = c("59-gene core", "Comparator"))]
  pa <- ggplot(long, aes(phenotype, y, fill = grp)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.68, colour = NA) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c("59-gene core" = COL_LOCK, "Comparator" = COL_GREY), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = "Genes with mouse phenotype (%)") +
    theme_journal() +
    theme(
      axis.text.x = element_text(size = 5.8, lineheight = 0.9),
      strip.text = element_text(size = 6.2),
      legend.position = "top",
      legend.direction = "horizontal"
    )

  b[, gene := factor(gene, levels = unique(gene[order(ord)]))]
  ph_lev <- c("Emotion / affect", "Fear / anxiety", "Behaviour / neurological", "Skeleton")
  b[, phenotype := factor(phenotype, levels = rev(ph_lev))]
  b[, present := as_bool(present)]
  pb <- ggplot(b, aes(gene, phenotype, fill = present)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(
      values = c("TRUE" = COL_LOCK, "FALSE" = "#F2F2F2"),
      labels = c("TRUE" = "Annotated", "FALSE" = "Not annotated"),
      name = NULL
    ) +
    labs(x = NULL, y = NULL) +
    theme_heatmap() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.4),
      axis.text.y = element_text(size = 6.5),
      legend.position = "top",
      legend.direction = "horizontal"
    )

  (pa / pb) + plot_layout(heights = c(1.05, 0.85)) +
    plot_annotation(tag_levels = "a") & tag_theme()
}

fig04 <- plot_fig04()
save_figure(fig04, "Fig4", height_mm = 140)
