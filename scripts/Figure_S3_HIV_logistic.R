# =============================================================================
# Figure S3 — Logistic regression of HIV status on log(FRNT50), by vaccine
# Participants sampled <3 months after vaccination. 2x2 panel, one per vaccine.
# Output: figures/FigureS3_HIV_logistic.(pdf|tiff|png)
#         figures/panels/FigureS3_*.png, results/FigureS3_HIV_logistic_stats.csv
#
# Author:       Afrah Khairallah
# Date:         15 December 2026 (last updated)
# R version:    4.5.3 (package versions in results/sessionInfo.txt)
# Run from:     repository root, e.g.  Rscript R/FigureS3_HIV_logistic.R
# Data:         participant-level data are not public; see data/README.md
# =============================================================================
source(local({
  sourced <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  command_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script_paths <- c(rev(unlist(sourced)), command_file[command_file != "-"])
  candidates <- c(
    file.path(dirname(script_paths), "00_setup.R"),
    "00_setup.R",
    file.path("scripts", "00_setup.R")
  )
  existing <- candidates[file.exists(candidates)]
  if (!length(existing)) stop("Cannot locate scripts/00_setup.R.")
  normalizePath(existing[[1L]], winslash = "/", mustWork = TRUE)
}), local = TRUE)

logistic_figure(
  outcome     = "HIV_binary",
  line_colour = "#2E6F40",
  legend_name = "HIV status",
  y_label     = "HIV Probability",
  title       = bquote(bold("Logistic Regression of HIV Status on " * log(FRNT[50]))),
  file_stub   = "FigureS3_HIV_logistic"
)
