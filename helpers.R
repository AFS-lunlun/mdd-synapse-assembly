# CSV readers, p-value labels, disease-forest δ, PNG+PDF export.

ascii_text <- function(x) {
  x <- as.character(x)
  x <- gsub("\u00d7", "x", x)
  x <- gsub("\u2212", "-", x)
  x <- gsub("\u2013", "-", x)
  x <- gsub("\u2014", "-", x)
  x <- gsub("\u00a0", " ", x)
  x
}

register_arial <- function() {
  if (!requireNamespace("systemfonts", quietly = TRUE)) return(invisible(FALSE))
  sf <- systemfonts::system_fonts()
  pick <- function(style) {
    hit <- sf$path[sf$family == "Arial" & sf$style == style]
    if (length(hit)) hit[1] else ""
  }
  regular <- pick("Regular")
  if (!nzchar(regular)) return(invisible(FALSE))
  if (requireNamespace("sysfonts", quietly = TRUE) && requireNamespace("showtext", quietly = TRUE)) {
    fams <- tryCatch(sysfonts::font_families(), error = function(e) character())
    if (!("Arial" %in% fams)) {
      sysfonts::font_add(
        "Arial",
        regular = regular,
        bold = {
          b <- pick("Bold"); if (nzchar(b)) b else regular
        },
        italic = {
          i <- pick("Italic"); if (nzchar(i)) i else regular
        },
        bolditalic = {
          bi <- pick("Bold Italic"); if (nzchar(bi)) bi else regular
        }
      )
    }
    showtext::showtext_auto(enable = TRUE)
    showtext::showtext_opts(dpi = 600)
    return(invisible(TRUE))
  }
  invisible(FALSE)
}

register_arial()

read_src <- function(file) {
  path <- file.path(DATA_DIR, file)
  if (!file.exists(path)) stop("Missing source CSV: ", path)
  dt <- fread(path, encoding = "UTF-8")
  for (nm in names(dt)) {
    if (is.character(dt[[nm]])) dt[[nm]] <- ascii_text(dt[[nm]])
  }
  dt
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(x != 0)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}

fmt_p <- function(p, digits = 1L) {
  p <- as.numeric(p)
  vapply(p, function(x) {
    if (!is.finite(x)) return("")
    if (x >= 0.001) {
      paste0("P = ", formatC(x, digits = 3L, format = "f", drop0trailing = FALSE))
    } else {
      e <- floor(log10(x))
      m <- x / 10^e
      paste0("P = ", formatC(m, digits = digits, format = "f"), " x 10^", e)
    }
  }, character(1))
}

fmt_z <- function(z, digits = 2L) {
  z <- as.numeric(z)
  ifelse(!is.finite(z), "", formatC(z, digits = digits, format = "f"))
}

fmt_z_p <- function(z, p) {
  paste0(fmt_z(z, 2L), "; ", fmt_p(p))
}

add_delta <- function(dt, z = "z", n = "n", z_crit = 1.645) {
  out <- copy(as.data.table(dt))
  zz <- out[[z]]
  nn <- out[[n]]
  out[, `:=`(
    delta = zz / sqrt(nn),
    delta_lo = zz / sqrt(nn) - z_crit / sqrt(nn),
    delta_hi = zz / sqrt(nn) + z_crit / sqrt(nn)
  )]
  out
}

label_set <- function(x) {
  x <- as.character(x)
  x <- gsub("^Genetic submodule \\(59\\)$", "59-gene core", x)
  x <- gsub("^Rest of program$", "Rest of pathway", x)
  x <- gsub("^GO:0007416 \\(parent\\)$", "Whole pathway (276)", x)
  x <- gsub("^Program GO:0007416$", "Pathway (276)", x)
  x
}

label_row_sldsc <- function(x) {
  x <- as.character(x)
  x <- gsub("Submodule \\| ct peaks \\+ program", "Core | cell-type peaks + pathway", x, perl = TRUE)
  x <- gsub("^Submodule \\| ct peaks$", "Core | cell-type peaks", x)
  x <- gsub("Program \\| ct peaks \\+ submodule", "Pathway | cell-type peaks + core", x, perl = TRUE)
  x <- gsub("^Program \\| ct peaks$", "Pathway | cell-type peaks", x)
  x <- gsub("Rest of program \\| ct peaks", "Rest of pathway | cell-type peaks", x)
  x
}

label_cohort <- function(x) {
  x <- as.character(x)
  map <- c(
    male = "McGill male (GSE144136)",
    female = "McGill female (GSE213982)",
    zenodo = "Hwang 2025",
    gse344216 = "GSE344216",
    "Combined (4 cohorts)" = "Four cohorts, pooled",
    "Pooled (7)" = "Pooled (7)",
    Pooled = "Pooled"
  )
  out <- map[x]
  ifelse(is.na(out), x, unname(out))
}

grade_en <- function(x) {
  x <- as.character(x)
  as.character(x)
}

panel_lab <- function(x) {
  x <- as.character(x)
  x <- gsub("\n", " ", x, fixed = TRUE)
  x
}

forest_diamonds <- function(dt, y, x = "delta", lo = "delta_lo", hi = "delta_hi", half = 0.28) {
  dt <- as.data.table(dt)
  yy <- dt[[y]]
  rbindlist(lapply(seq_len(nrow(dt)), function(i) {
    data.table(
      id = i,
      x = c(dt[[lo]][i], dt[[x]][i], dt[[hi]][i], dt[[x]][i]),
      y = c(yy[i], yy[i] + half, yy[i], yy[i] - half)
    )
  }))
}

save_figure <- function(plot, stem, width_mm = FIG_WIDTH_MM, height_mm = 120, dpi = 600) {
  stem <- sub("\\.(pdf|png)$", "", stem, ignore.case = TRUE)
  if (!grepl("^/", stem)) stem <- file.path(OUT_DIR, stem)
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  w <- width_mm / MM_PER_INCH
  h <- height_mm / MM_PER_INCH
  png_file <- paste0(stem, ".png")
  pdf_file <- paste0(stem, ".pdf")
  ggsave(
    filename = png_file, plot = plot, device = "png",
    width = w, height = h, units = "in", dpi = dpi, bg = "white",
    limitsize = FALSE
  )
  pdf_ok <- FALSE
  if (isTRUE(capabilities("cairo"))) {
    pdf_ok <- isTRUE(tryCatch({
      ggsave(
        filename = pdf_file, plot = plot, device = grDevices::cairo_pdf,
        width = w, height = h, units = "in", bg = "white",
        limitsize = FALSE
      )
      file.exists(pdf_file) && isTRUE(file.info(pdf_file)$size > 0)
    }, error = function(e) FALSE))
  }
  if (!isTRUE(pdf_ok)) {
    pdf_ok <- isTRUE(tryCatch({
      grDevices::pdf(pdf_file, width = w, height = h, useDingbats = FALSE, family = "sans")
      print(plot)
      grDevices::dev.off()
      file.exists(pdf_file) && file.info(pdf_file)$size > 0
    }, error = function(e) {
      if (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
      FALSE
    }))
  }
  if (!isTRUE(pdf_ok)) {
    warning("PDF export failed for ", stem)
  }
  sync_figures(stem)
  invisible(c(png_file, pdf_file))
}

sync_figures <- function(stem) {
  id <- basename(stem)
  name <- FIG_NAMES[[id]]
  if (is.null(name) || !nzchar(name)) return(invisible(NULL))
  dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("png", "pdf")) {
    src <- paste0(stem, ".", ext)
    if (file.exists(src)) {
      file.copy(src, file.path(FIG_DIR, paste0(name, ".", ext)), overwrite = TRUE)
    }
  }
  invisible(NULL)
}

wrap_tag <- function(p) {
  p + tag_theme()
}

assemble <- function(..., heights = NULL, widths = NULL, ncol = NULL, nrow = NULL, design = NULL) {
  plots <- list(...)
  wrap <- wrap_plots(plots, ncol = ncol, nrow = nrow, widths = widths, heights = heights, design = design)
  wrap + plot_annotation(tag_levels = "a") & tag_theme()
}

hline0 <- function() geom_vline(xintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22")
vline0 <- function() geom_hline(yintercept = 0, colour = COL_GREY, linewidth = 0.4, linetype = "22")
