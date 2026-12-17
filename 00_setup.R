# Paths for source-CSV figure scripts. scheme=cell.

if (!exists("SCRIPT_DIR") || !length(SCRIPT_DIR) || !nzchar(SCRIPT_DIR[1])) {
  SCRIPT_DIR <- tryCatch(
    dirname(normalizePath(sys.frame(1)$ofile)),
    error = function(e) {
      ca <- commandArgs(trailingOnly = FALSE)
      f <- sub("^--file=", "", ca[grepl("^--file=", ca)])
      if (length(f)) dirname(normalizePath(f[1])) else getwd()
    }
  )
}
SCRIPT_DIR <- normalizePath(SCRIPT_DIR, mustWork = TRUE)

data_override <- Sys.getenv("FIGURE_DATA_DIR", unset = "")
if (nzchar(data_override)) {
  DATA_DIR <- normalizePath(data_override, mustWork = TRUE)
} else {
  DATA_DIR <- file.path(SCRIPT_DIR, "data")
  if (!dir.exists(DATA_DIR)) {
    stop("Missing data directory: ", DATA_DIR, "\nSet FIGURE_DATA_DIR to the CSV folder.")
  }
}

OUT_DIR <- file.path(SCRIPT_DIR, "output")
FIG_DIR <- file.path(SCRIPT_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

needed <- list.files(DATA_DIR, pattern = "\\.csv$", ignore.case = TRUE)
if (length(needed) < 40L) {
  stop("Expected panel CSVs under ", DATA_DIR, " (found ", length(needed), ").")
}

MM_PER_INCH <- 25.4
FIG_WIDTH_MM <- 180
FIG_WIDTH_IN <- FIG_WIDTH_MM / MM_PER_INCH

FIG_NAMES <- c(
  Fig1 = "Fig1", Fig2 = "Fig2", Fig3 = "Fig3", Fig4 = "Fig4", Fig5 = "Fig5",
  FigS1 = "FigS1", FigS2 = "FigS2", FigS3 = "FigS3", FigS4 = "FigS4"
)

NEED_PKGS <- c(
  "data.table", "ggplot2", "patchwork", "ggrepel", "scales",
  "systemfonts", "sysfonts", "showtext"
)
missing <- NEED_PKGS[!vapply(NEED_PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop(
    "Missing R packages: ", paste(missing, collapse = ", "),
    "\nInstall with: Rscript install_packages.R"
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(grid)
})
