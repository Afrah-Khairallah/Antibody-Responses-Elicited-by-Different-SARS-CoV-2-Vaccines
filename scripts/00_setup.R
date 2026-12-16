# =============================================================================
# Shared setup for manuscript analysis scripts.
# Loads packages and defines paths, themes, and analysis and export helpers.
# Run from:     Source from the manuscript project root before dependent scripts.
# Data:         Private inputs in data/ or the folder set by MANUSCRIPT_DATA_DIR.
# Output:       Creates figures/, figures/panels/, and results/ relative to the
#               working directory. Helpers save outputs when called.
#
# Author:       Afrah Khairallah and Shannon Ramkistan
# Date:         16 December 2026 (header updated)
# R version:    4.5.2 (syntax checked)
# =============================================================================

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, ggplot2, ggthemes, ggpubr, RColorBrewer, scales, patchwork)

# --- Project paths -----------------------------------------------------------
setup_file <- tail(Filter(Negate(is.null), lapply(sys.frames(), function(frame) {
  frame$ofile
})), 1L)[[1L]]
project_dir <- dirname(dirname(normalizePath(setup_file, winslash = "/")))
processed_data_dir <- file.path(project_dir, "data", "processed")
master_data_dir <- Sys.getenv("MANUSCRIPT_MASTER_DATA_DIR", unset = processed_data_dir)
data_dir <- Sys.getenv("MANUSCRIPT_DATA_DIR", unset = processed_data_dir)
output_root <- Sys.getenv("MANUSCRIPT_OUTPUT_DIR", unset = file.path(project_dir, "outputs"))
fig_dir <- file.path(output_root, "figures")
output_dir <- fig_dir
panel_dir <- file.path(fig_dir, "panels")
results_dir <- file.path(output_root, "Results")
for (d in c(fig_dir, panel_dir, results_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

data_file <- function(name, dir = data_dir) {
  path <- file.path(dir, name)
  if (!file.exists(path)) stop("Data file not found: ", path, call. = FALSE)
  path
}

master_data_file <- function() {
  data_file("microneutralisation_master.csv", dir = master_data_dir)
}

# --- Vaccine labels (same order and naming in every figure) -------------------
# Research codes are the identifiers used throughout the manuscript:
#   BNT162b2 (Pfizer-BioNTech), Ad26.COV2.S (Janssen),
#   ChAdOx1-S (AstraZeneca), CoronaVac (Sinovac).
# The raw data record the manufacturer; label_vaccine() maps it to the code.
vaccine_levels <- c(
  "BNT162b2",
  "Ad26.COV2.S",
  "ChAdOx1-S",
  "CoronaVac"
)

label_vaccine <- function(x) {
  lab <- dplyr::case_when(
    grepl("Pfizer",  x, ignore.case = TRUE) ~ "BNT162b2",
    grepl("Johnson", x, ignore.case = TRUE) |
      grepl("Janssen", x, ignore.case = TRUE) ~ "Ad26.COV2.S",
    grepl("Astra",   x, ignore.case = TRUE) ~ "ChAdOx1-S",
    grepl("Sinovac", x, ignore.case = TRUE) ~ "CoronaVac",
    TRUE ~ as.character(x)
  )
  factor(lab, levels = vaccine_levels)
}

# P-value formatting used in figure annotations
fmt_p <- function(p) {
  if (p < 0.001) "<0.001" else format(round(p, 3), nsmall = 3)
}

# --- Saving figures ------------------------------------------------------------
# Every figure is written in three formats at the same physical size:
#   PDF  - vector, fonts embedded (best for the journal / any zoom level)
#   TIFF - 600 dpi, lossless LZW compression (standard journal raster format)
#   PNG  - 600 dpi (for slides, GitHub preview, Word)
fig_dpi <- 600

save_figure <- function(plot, name, width, height, dir = fig_dir,
                        formats = c("pdf", "tiff", "png")) {
  base <- file.path(dir, name)
  if ("pdf" %in% formats)
    ggsave(paste0(base, ".pdf"), plot, width = width, height = height,
           units = "in", bg = "white", device = cairo_pdf)
  if ("tiff" %in% formats)
    ggsave(paste0(base, ".tiff"), plot, width = width, height = height,
           units = "in", dpi = fig_dpi, bg = "white", compression = "lzw")
  if ("png" %in% formats)
    ggsave(paste0(base, ".png"), plot, width = width, height = height,
           units = "in", dpi = fig_dpi, bg = "white")
  invisible(base)
}

# --- Themes ------------------------------------------------------------------
# Regression figures (Figure 2, Figure 4 continuous-age panel)
theme_publication_reg <- function(base_size = 18, base_family = "helvetica") {
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(hjust = 0.5),
      text = element_text(face = "bold"),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(colour = NA),
      axis.title   = element_text(size = 21),
      axis.title.y = element_text(angle = 90, vjust = 2, size = 21),
      axis.title.x = element_text(vjust = -0.2),
      axis.text    = element_text(size = 21),
      axis.line    = element_line(colour = "black", linewidth = 1.8),
      axis.ticks   = element_line(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.margin = unit(c(10, 5, 5, 5), "mm"),
      strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text = element_text(face = "bold", size = 18)
    )
}

# Logistic regression figures (Figures S3 and S6)
theme_publication_logistic <- function(base_size = 18, base_family = "helvetica") {
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = 19, hjust = 0.5),
      text = element_text(face = "bold"),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(colour = NA),
      axis.title   = element_text(face = "bold", size = 21),
      axis.title.y = element_text(angle = 90, vjust = 2, size = 21),
      axis.title.x = element_text(vjust = -0.2),
      axis.text    = element_text(size = 21),
      axis.line    = element_line(colour = "black", linewidth = 1.8),
      axis.ticks   = element_line(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.size = unit(0.2, "lines"),
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title = element_blank(),
      plot.margin = unit(c(10, 5, 5, 5), "mm"),
      strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text = element_text(face = "bold")
    )
}

# Age-group violin figure (Figure 4)
theme_publication_violin <- function(base_size = 20, base_family = "helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title    = element_text(face = "bold", size = 22, hjust = 0.5),
      plot.subtitle = element_text(size = 14, hjust = 0.5),
      axis.title.x = element_text(face = "bold", size = 20),
      axis.title.y = element_text(face = "bold", size = 20),
      axis.text.x  = element_text(face = "bold", size = 18),
      axis.text.y  = element_text(face = "bold", size = 18),
      axis.line    = element_line(linewidth = 1.2, colour = "black"),
      axis.ticks   = element_line(linewidth = 1),
      panel.grid   = element_blank(),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      legend.position = "none",
      plot.margin = margin(10, 10, 10, 10)
    )
}

# Forest plot (Figure S8)
theme_publication_forest <- function(base_size = 19, base_family = "helvetica") {
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      text             = element_text(face = "bold"),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(colour = NA),
      plot.title       = element_text(face = "bold", size = 15, hjust = 0.5,
                                      margin = margin(b = 12)),
      plot.title.position = "plot",
      axis.title.x     = element_text(face = "bold", size = 14, vjust = -0.2),
      axis.title.y     = element_blank(),
      axis.text.y      = element_text(face = "bold", size = 13, hjust = 1),
      axis.text.x      = element_text(face = "bold", size = 12),
      axis.line.x      = element_line(colour = "black"),
      axis.line.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.position  = "none",
      plot.margin      = unit(c(10, 5, 5, 5), "mm")
    )
}

# --- Logistic regression data + panels (Figures S3 and S6) --------------------
# Participants vaccinated <3 months before sampling; outcome vs log(FRNT50).
load_logistic_data <- function() {
  d <- read.csv(data_file("merged_data_comb8.csv"))
  d$D614G        <- as.numeric(as.character(d$D614G))
  d$log_D614G    <- log(d$D614G)
  d$covid_binary <- ifelse(d$cov_18c_whendiagnosis %in%
                             c("Before Vaccination", "After Second Dose"), 1, 0)
  d$HIV_binary   <- ifelse(d$cov_19a_other_healthcond___1 %in% "HIV positive", 1, 0)
  d %>%
    filter(cov_q17a_vacmonths == "<3months", !is.na(cov_q15_vac_received)) %>%
    mutate(Vaccine_label = label_vaccine(cov_q15_vac_received))
}

# One panel: logistic fit of `outcome` on log(FRNT50) for one vaccine.
# Returns list(plot, stats). McFadden pseudo-R² = 1 - deviance / null deviance.
logistic_panel <- function(dat, outcome, vaccine_label, line_colour,
                           legend_name, y_label) {
  model <- glm(as.formula(paste(outcome, "~ log_D614G")),
               data = dat, family = binomial)
  p_value <- summary(model)$coefficients[2, 4]
  r2      <- round(1 - model$deviance / model$null.deviance, 3)
  p_txt   <- ifelse(p_value < 0.001, "< 0.001", paste0("= ", signif(p_value, 3)))

  grid <- data.frame(log_D614G = seq(min(dat$log_D614G, na.rm = TRUE),
                                     max(dat$log_D614G, na.rm = TRUE),
                                     length.out = 100))
  grid$Predicted <- predict(model, newdata = grid, type = "response")

  p <- ggplot(dat, aes(x = log_D614G, y = .data[[outcome]])) +
    geom_jitter(aes(color = as.factor(.data[[outcome]])),
                width = 0.05, height = 0, size = 3, alpha = 0.7) +
    geom_line(data = grid, aes(x = log_D614G, y = Predicted),
              color = line_colour, linewidth = 3) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_color_manual(values = c("0" = "#cc4b33", "1" = "#629D64"),
                       name = legend_name) +
    labs(title = vaccine_label,
         x = bquote(bold(log(FRNT[50]))),
         y = y_label) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5,
             label = paste0("R² = ", r2, "\nP ", p_txt),
             size = 8, fontface = "bold") +
    theme_publication_logistic()

  stats <- data.frame(
    vaccine = vaccine_label,
    n = nobs(model),
    n_events = sum(model$y),
    log_OR = unname(coef(model)[2]),
    OR = unname(exp(coef(model)[2])),
    p_value = p_value,
    mcfadden_R2 = r2
  )
  list(plot = p, stats = stats)
}

# Build the 2x2 multi-panel figure for one outcome; also saves single panels.
logistic_figure <- function(outcome, line_colour, legend_name, y_label,
                            title, file_stub) {
  dat <- load_logistic_data()
  res <- lapply(vaccine_levels, function(v) {
    logistic_panel(filter(dat, Vaccine_label == v), outcome, v,
                   line_colour, legend_name, y_label)
  })

  for (i in seq_along(res)) {
    save_figure(res[[i]]$plot,
                paste0(file_stub, "_", LETTERS[i], "_",
                                       gsub("[^A-Za-z0-9]+", "_", vaccine_levels[i])),
                width = 10, height = 9, dir = panel_dir, formats = "png")
  }

  combined <- wrap_plots(lapply(res, `[[`, "plot"), ncol = 2) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = title,
      theme = theme(plot.title = element_text(face = "bold", size = 26, hjust = 0.5),
                    legend.position = "bottom")
    )

  stats <- do.call(rbind, lapply(res, `[[`, "stats"))
  write.csv(stats, file.path(results_dir, paste0(file_stub, "_stats.csv")),
            row.names = FALSE)
  print(stats)

  save_figure(combined, file_stub, width = 20, height = 18)
  invisible(combined)
}
