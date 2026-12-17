#!/usr/bin/env Rscript
# Install R packages required to redraw the manuscript figures.

pkgs <- c(
  "data.table",
  "ggplot2",
  "patchwork",
  "ggrepel",
  "scales",
  "systemfonts",
  "sysfonts",
  "showtext"
)

need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (!length(need)) {
  message("All required packages are already installed.")
  quit(save = "no", status = 0)
}

message("Installing: ", paste(need, collapse = ", "))
install.packages(need, repos = "https://cloud.r-project.org")

still <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(still)) {
  stop("Failed to install: ", paste(still, collapse = ", "))
}
message("Done.")
