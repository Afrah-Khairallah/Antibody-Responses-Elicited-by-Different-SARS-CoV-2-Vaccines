# =============================================================================
# Figure S6 — Logistic regression of prior SARS-CoV-2 infection on log(FRNT50),
# by vaccine. Participants sampled <3 months after vaccination.
# Prior infection = diagnosed "Before Vaccination" or "After Second Dose".
# Output: figures/FigureS6_prior_infection_logistic.(pdf|tiff|png)
#         figures/panels/FigureS6_*.png,
#         results/FigureS6_prior_infection_logistic_stats.csv
#
# Author:       Afrah Khairallah
# Date:         15 December 2026 (last updated)
# R version:    4.5.3 (package versions in results/sessionInfo.txt)
# Run from:     repository root, e.g.  Rscript R/FigureS6_prior_infection_logistic.R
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
  outcome     = "covid_binary",
  line_colour = "orange",
  legend_name = "Prior infection",
  y_label     = "Prior Infection Probability",
  title       = bquote(bold("Logistic Regression of Prior Infection on " * log(FRNT[50]))),
  file_stub   = "FigureS6_prior_infection_logistic"
)
