# =============================================================================
# Figure 4 — FRNT50 (D614G) by age group, with trend tests.
#   Figure 4:            violin/box plot by age group (0-20, 21-40, 41-60, 61-80)
#   Supporting figure:   log10(FRNT50) vs continuous age (linear regression)
# Output: figures/Figure4_FRNT50_by_age_group.(pdf|tiff|png)
#         figures/Figure4_supporting_FRNT50_vs_age.(pdf|tiff|png)
#         results/Figure4_age_stats.txt  (Kruskal-Wallis, Wilcoxon, trend tests)
#
# Author:       Afrah Khairallah
# Date:         15 December 2026 (last updated)
# R version:    4.5.3 (package versions in results/sessionInfo.txt)
# Run from:     repository root, e.g.  Rscript R/Figure4_age_groups.R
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

data <- read.csv(data_file("merged_data_3_27102024.csv"), na.strings = "")

# All statistics printed below are also written to results/
sink(file.path(results_dir, "Figure4_age_stats.txt"), split = TRUE)

# --- Age groups ---
data <- data %>%
  mutate(
    # Four 20-year bins, as in the original Figure 4 analysis.
    # cut() is right-closed: (0,20] = 0-20, (20,40] = 21-40, (40,60] = 41-60,
    # (60,80] = 61-80. Cohort age range is 20-67, so the 0-20 group contains
    # only participants aged exactly 20 (n is shown on the x-axis).
    Age_Group = cut(
      cov_scrlog_q5_age,
      breaks = c(0, 20, 40, 60, 80),
      labels = c("0-20", "21-40", "41-60", "61-80")
    )
  )

data$Age_Group <- factor(data$Age_Group, levels = c("0-20", "21-40", "41-60", "61-80"))

# --- Counts per group for x-axis labels (counts non-missing FRNT50) ---
age_n <- data %>%
  filter(!is.na(Age_Group), !is.na(FRNT50_D614G)) %>%
  count(Age_Group, name = "n")

x_labs <- setNames(
  paste0(age_n$Age_Group, "\n(n=", age_n$n, ")"),
  age_n$Age_Group
)

# --- Colors (4 groups) ---
mycolors <- RColorBrewer::brewer.pal(4, "Dark2")

# --- Global and pairwise stats (printed to console) ---
kw <- ggpubr::compare_means(
  FRNT50_D614G ~ Age_Group,
  data = data,
  method = "kruskal.test"
)

pw <- ggpubr::compare_means(
  FRNT50_D614G ~ Age_Group,
  data = data,
  method = "wilcox.test",
  ref.group = "0-20",
  p.adjust.method = "BH"
)

print(kw)
print(pw)

# ----------------------------------------------------------------
# --- TESTS FOR A DECLINING TREND IN TITER WITH AGE ---
# Kruskal-Wallis above only asks "do groups differ?"; it ignores the
# ordering of the age groups. The tests below test decline directly.
# ----------------------------------------------------------------

trend_dat <- data %>%
  filter(!is.na(cov_scrlog_q5_age), !is.na(FRNT50_D614G), FRNT50_D614G > 0)

cat("\n=============================================\n")
cat("TREND TESTS: does FRNT50 decline with age?\n")
cat("n used =", nrow(trend_dat), "\n")
cat("=============================================\n")

# (1) Spearman rank correlation on CONTINUOUS age (no binning, no
#     information thrown away). One-sided: testing for a NEGATIVE trend.
sp <- cor.test(
  trend_dat$cov_scrlog_q5_age,
  trend_dat$FRNT50_D614G,
  method = "spearman",
  alternative = "less",
  exact = FALSE
)
cat("\n(1) Spearman (continuous age, one-sided 'less'):\n")
cat("    rho =", round(unname(sp$estimate), 3),
    "  p =", signif(sp$p.value, 3), "\n")

# (2) Jonckheere-Terpstra test: the ordered-alternative version of
#     Kruskal-Wallis. Uses the age groups but respects their ORDER,
#     so it has real power against a monotone decline.
if (requireNamespace("clinfun", quietly = TRUE)) {
  jt_dat <- data %>% filter(!is.na(Age_Group), !is.na(FRNT50_D614G))
  jt <- clinfun::jonckheere.test(
    x = jt_dat$FRNT50_D614G,
    g = as.numeric(jt_dat$Age_Group),
    alternative = "decreasing",
    nperm = 10000
  )
  cat("\n(2) Jonckheere-Terpstra (ordered groups, 'decreasing'):\n")
  cat("    JT =", unname(jt$statistic), "  p =", signif(jt$p.value, 3), "\n")
} else {
  # Base-R fallback so this runs without clinfun installed.
  # JT statistic = sum over all ordered group pairs i<j of the number of
  # (x_i, x_j) pairs with x_i < x_j, ties counted as 1/2.
  jt_stat <- function(vals, grp) {
    lv <- levels(grp)
    total <- 0
    for (i in seq_along(lv)[-length(lv)]) {
      for (j in (i + 1):length(lv)) {
        a <- vals[grp == lv[i]]
        b <- vals[grp == lv[j]]
        total <- total + sum(outer(a, b, "<")) + 0.5 * sum(outer(a, b, "=="))
      }
    }
    total
  }

  jt_dat <- data %>% filter(!is.na(Age_Group), !is.na(FRNT50_D614G))
  jt_dat$Age_Group <- droplevels(jt_dat$Age_Group)
  obs <- jt_stat(jt_dat$FRNT50_D614G, jt_dat$Age_Group)

  # Permutation null: shuffle group labels, recompute. A DECREASING trend
  # means few (x_i < x_j) pairs, so the p-value is the lower tail.
  set.seed(42)
  nperm <- 10000
  null <- replicate(
    nperm,
    jt_stat(jt_dat$FRNT50_D614G, sample(jt_dat$Age_Group))
  )
  p_dec <- (sum(null <= obs) + 1) / (nperm + 1)

  cat("\n(2) Jonckheere-Terpstra (base-R permutation, 'decreasing'):\n")
  cat("    JT =", obs, "  p =", signif(p_dec, 3),
      "  (", nperm, "permutations )\n")
}

# (3) Linear model on log10 titer -> gives an effect SIZE, not just a
#     p-value: the fold-change in FRNT50 per decade of age.
fit <- lm(log10(FRNT50_D614G) ~ cov_scrlog_q5_age, data = trend_dat)
slope_decade <- coef(fit)[["cov_scrlog_q5_age"]] * 10
ci_decade    <- confint(fit)["cov_scrlog_q5_age", ] * 10

cat("\n(3) Linear model, log10(FRNT50) ~ age:\n")
cat("    fold-change per decade =", round(10^slope_decade, 3),
    "  (95% CI", round(10^ci_decade[1], 3), "-", round(10^ci_decade[2], 3), ")\n")
cat("    p =", signif(summary(fit)$coefficients["cov_scrlog_q5_age", 4], 3), "\n")
cat("    (a fold-change < 1 means titers fall as age rises)\n")

# ----------------------------------------------------------------
# --- CORRELATION FIGURE: titer vs continuous age ---
# Stats shown on the plot are computed here, not typed in, so the
# annotation can never drift out of step with the data.
# ----------------------------------------------------------------

# Two-sided Spearman for the figure. The one-sided test above (sp) is the
# directional hypothesis test; a figure annotation should report the
# conventional two-sided p so readers are not misled.
sp2 <- cor.test(
  trend_dat$cov_scrlog_q5_age,
  trend_dat$FRNT50_D614G,
  method = "spearman",
  exact = FALSE
)

trend_dat$log_FRNT50 <- log10(trend_dat$FRNT50_D614G)

fit_sum  <- summary(fit)
r2       <- fit_sum$r.squared
p_slope  <- fit_sum$coefficients["cov_scrlog_q5_age", 4]
fold_dec <- 10^slope_decade

# Stats box, matching the Sigmoid/Regression.R figures: plain text lines
# inside a bordered white label.
lab_box <- paste0(
  "R\u00B2 = ", format(round(r2, 3), nsmall = 3), "\n",
  "P = ", fmt_p(p_slope), "\n",
  "Spearman rho = ", format(round(unname(sp2$estimate), 3), nsmall = 3), "\n",
  "P = ", fmt_p(sp2$p.value), "\n",
  format(round(fold_dec, 2), nsmall = 2), "-fold / decade"
)

# Bottom-left placement, as in Regression.R
x_at <- min(trend_dat$cov_scrlog_q5_age)
y_at <- min(trend_dat$log_FRNT50)

p_trend <- ggplot(trend_dat, aes(x = cov_scrlog_q5_age, y = log_FRNT50)) +
  geom_point(alpha = 0.7, color = "black") +
  geom_smooth(method = "lm", se = TRUE, color = "blue", linewidth = 1.8) +
  labs(
    title = bquote(bold("Regression of " * log[10](FRNT[50]) * " vs Age")),
    x = "Age (years)",
    y = bquote(bold(log[10](FRNT[50])))
  ) +
  theme_publication_reg() +
  geom_label(
    data = data.frame(x = x_at + 1, y = y_at + 0.15, label = lab_box),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0, vjust = 0,
    size = 4.5,
    fontface = "bold",
    color = "black",
    fill = "white",
    linewidth = 0.3,
    label.padding = unit(0.25, "lines")
  )

if (interactive()) print(p_trend)
save_figure(p_trend, "Figure4_supporting_FRNT50_vs_age", width = 10, height = 9)

# --- Brackets + p-values, taken from the computed pairwise tests above.
#     These are NOT hardcoded: they update automatically with the data. ---
maxy <- max(data$FRNT50_D614G, na.rm = TRUE)

brackets_df <- data.frame(
  g1 = as.character(pw$group1),
  g2 = as.character(pw$group2),
  # Raw Wilcoxon p, shown to 2 decimals. A value that would round to exactly
  # 0.05 is shown to 3 decimals instead, so a p below the conventional
  # threshold is not displayed as if it sat on it.
  p  = paste0("p = ", ifelse(round(pw$p, 2) == 0.05,
                             format(round(pw$p, 3), nsmall = 3),
                             format(round(pw$p, 2), nsmall = 2))),
  stringsAsFactors = FALSE
)
# stack the brackets at increasing heights on the log scale
brackets_df$y <- maxy * 1.5 * (3 ^ (seq_len(nrow(brackets_df)) - 1))

# numeric x positions for bracket drawing
brackets_df$x1 <- as.numeric(factor(brackets_df$g1, levels = levels(data$Age_Group)))
brackets_df$x2 <- as.numeric(factor(brackets_df$g2, levels = levels(data$Age_Group)))
brackets_df$xm <- (brackets_df$x1 + brackets_df$x2) / 2

# --- Plot ---
p <- ggplot(data, aes(x = Age_Group, y = FRNT50_D614G, fill = Age_Group)) +
  # Violin
  geom_violin(alpha = 0.85, scale = "width", width = 0.70) +

  # Jitter FIRST (so boxplot is on top)
  geom_jitter(
    aes(color = Age_Group),
    width = 0.18,
    size = 3,
    alpha = 0.6
  ) +

  # Boxplot ON TOP
  geom_boxplot(
    width = 0.25,
    fill = "white",
    colour = "black",
    linewidth = 1.2,
    outlier.shape = NA
  ) +

  # Log scale + 10^x labels
  scale_y_log10(
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +

  scale_x_discrete(labels = x_labs) +
  scale_fill_manual(values = mycolors) +
  scale_color_manual(values = mycolors) +

  labs(
    title = expression(bold(FRNT[50]~"by Age Groups (Log Scale)")),
    x = "Age Group",
    y = expression(bold(FRNT[50]))
  ) +

  theme_publication_violin() +

  # Brackets
  geom_segment(
    data = brackets_df,
    aes(x = x1, xend = x2, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 1.1
  ) +
  geom_segment(
    data = brackets_df,
    aes(x = x1, xend = x1, y = y * 0.93, yend = y),
    inherit.aes = FALSE,
    linewidth = 1.1
  ) +
  geom_segment(
    data = brackets_df,
    aes(x = x2, xend = x2, y = y * 0.93, yend = y),
    inherit.aes = FALSE,
    linewidth = 1.1
  ) +

  # Lifted p-values ABOVE brackets
  geom_text(
    data = brackets_df,
    aes(x = xm, y = y * 1.12, label = p),
    vjust = 0,
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  )

if (interactive()) print(p)

# --- Save
save_figure(p, "Figure4_FRNT50_by_age_group", width = 10, height = 8)

sink()
