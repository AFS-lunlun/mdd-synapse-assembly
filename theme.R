# Journal plotting, scheme=cell. Arial, white background, no plot titles.

COL_NEURON <- "#4E79A7"
COL_GLIA   <- "#EDC948"
COL_GLIA2  <- "#F28E2B"
COL_LOCK   <- "#8B3A3A"
COL_RED    <- "#E15759"
COL_GREY   <- "#C8C8C8"
COL_INK    <- "#333333"
COL_MUTED  <- "#666666"
COL_AXIS   <- "#BDBDBD"
COL_BG     <- "#FFFFFF"
COL_FILL_NEURON <- "#E8F0F7"
COL_FILL_GLIA   <- "#FFF7D6"
COL_FILL_LOCK   <- "#F8E1E1"
COL_FILL_ORANGE <- "#FCEAD5"

CELL_MAIN <- c(
  "#4E79A7", "#F28E2B", "#59A14F", "#E15759",
  "#B07AA1", "#76B7B2", "#D98C9F", "#EDC948"
)

CT_ORDER <- c("ExN", "InN", "Ast", "OPC", "Oli", "End", "Mic")
NEURON_CT <- c("ExN", "InN")

ct_colour <- function(ct) {
  ifelse(as.character(ct) %in% NEURON_CT, COL_NEURON, COL_GLIA)
}

theme_journal <- function(base_size = 8, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      text = element_text(colour = COL_INK, family = base_family),
      axis.text = element_text(colour = COL_INK, size = base_size - 1, family = base_family),
      axis.title = element_text(colour = COL_INK, size = base_size, family = base_family),
      axis.line = element_line(colour = COL_AXIS, linewidth = 0.4),
      axis.ticks = element_line(colour = COL_AXIS, linewidth = 0.4),
      legend.text = element_text(size = base_size - 1, family = base_family),
      legend.title = element_text(size = base_size, family = base_family),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(3.2, "mm"),
      panel.background = element_rect(fill = COL_BG, colour = NA),
      plot.background = element_rect(fill = COL_BG, colour = NA),
      strip.background = element_rect(fill = "#F5F5F5", colour = NA),
      strip.text = element_text(colour = COL_INK, size = base_size, family = base_family),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.tag = element_text(
        colour = COL_INK, size = base_size, face = "bold",
        family = base_family, hjust = 0, vjust = 1
      ),
      plot.margin = margin(2, 4, 2, 2, "mm"),
      complete = TRUE
    )
}

theme_heatmap <- function(base_size = 8, base_family = "Arial") {
  theme_journal(base_size, base_family) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank()
    )
}

tag_theme <- function() {
  theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial", colour = COL_INK))
}

div_fill <- function(limits = c(-9, 9)) {
  scale_fill_gradient2(
    low = COL_NEURON, mid = "white", high = COL_RED,
    midpoint = 0, limits = limits, oob = squish, name = NULL
  )
}
