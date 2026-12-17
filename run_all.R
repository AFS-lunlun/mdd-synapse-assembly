#!/usr/bin/env Rscript
# Draw manuscript figures from source CSVs. scheme=cell.

args <- commandArgs(trailingOnly = TRUE)
ca <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", ca[grepl("^--file=", ca)])
if (length(file_arg)) {
  SCRIPT_DIR <- dirname(normalizePath(file_arg[1]))
} else {
  SCRIPT_DIR <- getwd()
}
setwd(SCRIPT_DIR)

source(file.path(SCRIPT_DIR, "00_setup.R"), local = FALSE)
source(file.path(SCRIPT_DIR, "theme.R"), local = FALSE)
source(file.path(SCRIPT_DIR, "helpers.R"), local = FALSE)

fig_map <- c(
  "1" = "fig_01.R", "2" = "fig_02.R", "3" = "fig_03.R",
  "4" = "fig_04.R", "5" = "fig_05.R",
  "S1" = "fig_S1.R", "S2" = "fig_S2.R", "S3" = "fig_S3.R", "S4" = "fig_S4.R"
)

if (!length(args)) args <- names(fig_map)
args <- unique(as.character(args))
unknown <- setdiff(args, names(fig_map))
if (length(unknown)) stop("Unknown figure ids: ", paste(unknown, collapse = ", "))

gviz_ok <- requireNamespace("Gviz", quietly = TRUE)
if (!gviz_ok) {
  message("Gviz is not installed; locus panels use ggplot2 tracks.")
}

results <- list()
for (id in args) {
  script <- fig_map[[id]]
  message("=== Figure ", id, " : ", script, " ===")
  ok <- TRUE
  err <- NULL
  t0 <- proc.time()[["elapsed"]]
  tryCatch(
    source(file.path(SCRIPT_DIR, script), local = FALSE),
    error = function(e) {
      ok <<- FALSE
      err <<- conditionMessage(e)
    }
  )
  elapsed <- round(proc.time()[["elapsed"]] - t0, 1)
  results[[id]] <- list(ok = ok, error = err, elapsed = elapsed)
  if (ok) message("OK (", elapsed, " s)") else message("FAILED: ", err)
}

cat("\n-------- summary --------\n")
for (id in names(results)) {
  r <- results[[id]]
  cat(sprintf(
    "Fig %s: %s%s (%.1f s)\n",
    id, if (r$ok) "success" else "FAILED",
    if (!r$ok) paste0(" — ", r$error) else "",
    r$elapsed
  ))
}
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("Synced copies: ", FIG_DIR, "\n", sep = "")
