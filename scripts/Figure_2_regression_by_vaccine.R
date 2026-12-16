# =============================================================================
# Figure 2 — Linear regression of log10(FRNT50) on days post-vaccination,
# faceted by vaccine (days post-vaccination <= 300).
# Output: figures/Figure2_regression_by_vaccine.(pdf|tiff|png),
#         results/Figure2_regression_stats.csv
#
# Author:       Afrah Khairallah
# Date:         15 December 2026 (last updated)
# R version:    4.5.3 (package versions in results/sessionInfo.txt)
# Run from:     repository root, e.g.  Rscript R/Figure2_regression_by_vaccine.R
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

df <- read.csv(data_file("merged_data_3_27102024.csv"))

df_clean <- df %>%
  filter(
    !is.na(FRNT50_D614G),
    !is.na(days_postvac),
    !is.na(Vaccine),
    days_postvac <= 300
  ) %>%
  mutate(
    log_FRNT50    = log10(FRNT50_D614G),
    Vaccine_label = label_vaccine(Vaccine)
  ) %>%
  filter(!is.na(Vaccine_label))

# Per-vaccine regression statistics
regression_stats <- df_clean %>%
  group_by(Vaccine_label) %>%
  group_modify(~ {
    m <- lm(log_FRNT50 ~ days_postvac, data = .x)
    s <- summary(m)
    tibble(
      n     = nobs(m),
      slope = coef(m)[["days_postvac"]],
      r2    = round(s$r.squared, 3),
      p_raw = s$coefficients["days_postvac", 4]
    )
  }) %>%
  ungroup() %>%
  mutate(
    p_txt = ifelse(p_raw < 0.001, "<0.001", as.character(signif(p_raw, 2))),
    label = paste0("R² = ", r2, "\nP = ", p_txt)
  )

print(regression_stats)
write.csv(select(regression_stats, -label),
          file.path(results_dir, "Figure2_regression_stats.csv"), row.names = FALSE)

# Annotation placement: bottom-left of each facet
df_annotate <- df_clean %>%
  group_by(Vaccine_label) %>%
  summarise(x = min(days_postvac) + 5, y = min(log_FRNT50) + 0.15, .groups = "drop") %>%
  left_join(select(regression_stats, Vaccine_label, label), by = "Vaccine_label")

p <- ggplot(df_clean, aes(x = days_postvac, y = log_FRNT50)) +
  geom_point(alpha = 0.7, color = "black") +
  geom_smooth(method = "lm", se = TRUE, color = "blue", linewidth = 1.8) +
  facet_wrap(~ Vaccine_label, ncol = 2) +
  labs(
    title = bquote(bold("Regression of " * log[10](FRNT[50]) * " vs Days Post-Vaccination")),
    x = "Days Post Vaccination",
    y = bquote(bold(log[10](FRNT[50])))
  ) +
  theme_publication_reg() +
  geom_label(
    data = df_annotate,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0, vjust = 0,
    size = 4.5, fontface = "bold",
    color = "black", fill = "white",
    linewidth = 0.3,
    label.padding = unit(0.25, "lines")
  )

if (interactive()) print(p)
save_figure(p, "Figure2_regression_by_vaccine", width = 10, height = 9)
