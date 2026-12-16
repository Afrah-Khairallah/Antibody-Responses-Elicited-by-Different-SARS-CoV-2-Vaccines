# =============================================================================
# Figure S8 — Adjusted associations with D614G neutralisation titres.
# Multivariable OLS (mean) regression of log(FRNT50_D614G), shown as a forest
# plot, with median quantile regression (tau = 0.5) as a sensitivity analysis.
#
# Reference categories: CoronaVac (vaccine), female (sex), PWoH (HIV status),
# no COVID-19 history (infection timing).
# Terminology: PWH = people with HIV; PWoH = people without HIV.
#
# Analysis notes:
#  - cov_18c_whendiagnosis is NA for participants with no COVID-19 history.
#    It is recoded to "None" before the dummies are built; otherwise lm()/rq()
#    would drop these participants by listwise deletion.
#  - rq() uses method = "pfn" (Frisch-Newton interior point). The default
#    simplex method fails because no BNT162b2 or Ad26.COV2.S participant had COVID-19
#    after the first dose (near-separation). "pfn" uses random subsampling,
#    so a seed is set to make the quantile estimates reproducible.
#  - One participant with days_postvac = 4126 (~11 years, a likely data entry
#    error) is excluded, giving N = 254.
#
# Output: figures/FigureS8_ols_forest.(pdf|tiff|png)
#         results/FigureS8_ols_quantile_table.csv
#
# Author:       Afrah Khairallah
# Date:         15 December 2026 (last updated)
# R version:    4.5.3 (package versions in results/sessionInfo.txt)
# Run from:     repository root, e.g.  Rscript R/FigureS8_ols_forest.R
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
pacman::p_load(tidyr, forcats, broom, quantreg)

# ---- 1. Load & clean ---------------------------------------------------------
df_raw <- read.csv(data_file("merged_data_3.csv"))

df <- df_raw %>%
  mutate(
    covid_timing = tidyr::replace_na(cov_18c_whendiagnosis, "None"),
    covid_before = as.integer(covid_timing == "Before Vaccination"),
    covid_after1 = as.integer(covid_timing == "After First Dose"),
    covid_after2 = as.integer(covid_timing == "After Second Dose"),

    # Raw data record the manufacturer; the reference level is Sinovac
    # (CoronaVac). Display labels with research codes are set in label_map.
    Vaccine  = if_else(Vaccine == "SinoVac", "Sinovac", Vaccine),
    Vaccine  = fct_relevel(factor(Vaccine), "Sinovac"),
    sex      = fct_relevel(factor(cov_scrlog_q3_sex), "Female"),
    # Data are coded "HIV -" / "PLWH"; recode to standard PWoH / PWH
    hiv      = factor(recode(HIV, "HIV -" = "PWoH", "PLWH" = "PWH"),
                      levels = c("PWoH", "PWH")),
    age      = as.numeric(cov_scrlog_q5_age),
    days_vac = as.numeric(days_postvac),
    log_FRNT50 = log(FRNT50_D614G)
  ) %>%
  filter(days_vac < 1000, !is.na(log_FRNT50))

cat("Analysis N:", nrow(df), "\n")

model_vars <- c("log_FRNT50", "hiv", "Vaccine", "days_vac", "sex", "age",
                "covid_before", "covid_after1", "covid_after2")
stopifnot("Missing values in model variables" =
            all(sapply(df[model_vars], function(x) sum(is.na(x))) == 0))

cat("\nCOVID-19 timing counts:\n")
cat("  No COVID-19 (reference):", sum(df$covid_timing == "None"), "\n")
cat("  Before vaccination:     ", sum(df$covid_before), "\n")
cat("  After first dose:       ", sum(df$covid_after1), "\n")
cat("  After second dose:      ", sum(df$covid_after2), "\n")

# ---- 2. Models ---------------------------------------------------------------
formula_main <- log_FRNT50 ~ hiv + Vaccine + days_vac + sex + age +
  covid_before + covid_after2 + covid_after1

ols_model  <- lm(formula_main, data = df)
set.seed(2024)
qreg_model <- rq(formula_main, tau = 0.5, data = df, method = "pfn")

cat("\n--- OLS summary ---\n")
print(summary(ols_model))
cat("\n--- Quantile regression summary (tau = 0.5, se = 'nid') ---\n")
print(summary(qreg_model, se = "nid"))

# ---- 3. Tidy & label ---------------------------------------------------------
label_map <- c(
  "hivPWH"                   = "PWH (vs PWoH)",
  "VaccinePfizer"            = "BNT162b2 (vs CoronaVac)",
  "VaccineJohnson & Johnson" = "Ad26.COV2.S (vs CoronaVac)",
  "VaccineAstraZeneca"       = "ChAdOx1-S (vs CoronaVac)",
  "days_vac"                 = "Days since vaccination",
  "sexMale"                  = "Male sex (vs female)",
  "age"                      = "Age (years)",
  "covid_before"             = "COVID before vaccination",
  "covid_after2"             = "COVID after second dose",
  "covid_after1"             = "COVID after first dose"
)
plot_order <- rev(unname(label_map))

tidy_model <- function(m, name, ...) {
  tidy(m, conf.int = TRUE, ...) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      label = factor(label_map[term], levels = plot_order),
      model = name,
      sig   = case_when(p.value < 0.01 ~ "**", p.value < 0.05 ~ "*", TRUE ~ "")
    )
}
tidy_ols  <- tidy_model(ols_model,  "OLS (mean)")
tidy_qreg <- tidy_model(qreg_model, "Quantile (median)", se.type = "nid")
stopifnot("Unlabelled model term" = !anyNA(tidy_ols$label))

# ---- 4. Forest plot (OLS) ----------------------------------------------------
x_limits <- c(-2.5, 1.25)
if (min(tidy_ols$conf.low) < x_limits[1] || max(tidy_ols$conf.high) > x_limits[2]) {
  warning("A confidence interval falls outside the x-axis limits; widen x_limits.")
}

forest <- ggplot(tidy_ols, aes(x = estimate, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "#c0392b", linewidth = 0.6) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high),
                orientation = "y", colour = "#5fa8c8",
                linewidth = 0.8, width = 0.3) +
  geom_point(colour = "#1b4f6b", fill = "#1b4f6b",
             shape = 21, size = 3, stroke = 0.3) +
  scale_x_continuous(limits = x_limits,
                     breaks = seq(-2.5, 1.0, by = 0.5),
                     expand = c(0, 0)) +
  labs(
    title = "Adjusted associations with D614G neutralisation titres",
    x     = bquote(bold("Adjusted beta coefficient for " * log(FRNT[50]) * " (D614G)")),
    y     = NULL
  ) +
  theme_publication_forest()

if (interactive()) print(forest)
save_figure(forest, "FigureS8_ols_forest", width = 8, height = 5.5)

# ---- 5. Table: OLS and quantile regression side by side ----------------------
fmt_ci <- function(lo, hi) paste0(round(lo, 3), " to ", round(hi, 3))

table_out <- tidy_ols %>%
  transmute(label, ols_beta = estimate, ols_ci = fmt_ci(conf.low, conf.high),
            ols_p = p.value) %>%
  left_join(
    tidy_qreg %>%
      transmute(label, q_beta = estimate, q_ci = fmt_ci(conf.low, conf.high),
                q_p = p.value),
    by = "label"
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  transmute(
    Term               = as.character(label),
    `OLS beta`         = ols_beta,
    `OLS 95% CI`       = ols_ci,
    `OLS p-value`      = ols_p,
    `Quantile beta`    = q_beta,
    `Quantile 95% CI`  = q_ci,
    `Quantile p-value` = q_p
  ) %>%
  arrange(match(Term, unname(label_map)))   # same row order as the plot

print(table_out, n = Inf)
write.csv(table_out, file.path(results_dir, "FigureS8_ols_quantile_table.csv"),
          row.names = FALSE)
