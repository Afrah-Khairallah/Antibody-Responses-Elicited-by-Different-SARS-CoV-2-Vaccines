# SARS-CoV-2 microneutralisation analysis workflow

R scripts for the manuscript figures and analyses of SARS-CoV-2 neutralising antibody titres (FRNT50). **Contributors** Afrah Khairallah and Shannon Ramkistan. Afrah Khairallah contributed the regression and age-group analyses for Figures 2, 4, S3, S6, and S8.

## Run a figure

Use R with the packages declared in each script and in `scripts/00_setup.R`. From the project root, run a script with Rscript, or open it in RStudio and source it from the top.

~~~powershell
Rscript scripts/Figure_2_regression_by_vaccine.R.
~~~

All figure scripts source [scripts/00_setup.R](scripts/00_setup.R). It defines the input and output directories. Set these environment variables before running a script if you need to use another location.

| Variable | Default |
| --- | --- |
| `MANUSCRIPT_MASTER_DATA_DIR` | `data/processed/` |
| `MANUSCRIPT_DATA_DIR` | `data/processed/` for the merged analysis CSVs |
| `MANUSCRIPT_OUTPUT_DIR` | `outputs/` |

## Data

The participant-level CSVs are private. The master contains 255 participants. The `in_comb8_variant_panel` field identifies the original 93-sample variant panel. Filtering only for positive D614G and JN.1 selects 94 rows.

| Input under `data/processed/` | Analyses |
| --- | --- |
| `microneutralisation_master.csv` | Figures 1, 3, S2, S4, S5 and S7, plus the variant heatmap |
| `merged_data_3_27102024.csv` | Figures 2 and 4 |
| `merged_data_comb8.csv` | Figures S3 and S6 |
| `merged_data_3.csv` | Figure S8 |

The merged files and the master contain the same participants. Some vaccination timing, vaccine labels, or Delta titres differ between versions, so each script uses its designated CSV.

## Figures and exports

| Figure | Analysis | Script | Output filename or stem |
| --- | --- | --- | --- |
| 1A–B | D614G neutralisation by vaccine and time since vaccination | [Figure_1A_to_B_D614G_Neutralisation_by_vaccine_time.R](scripts/Figure_1A_to_B_D614G_Neutralisation_by_vaccine_time.R) | `Figure_1A.png, Figure_1B.png` |
| 1C–D | D614G durability by vaccine and time group | [Figure_1C_to_D_D614G_neutralisation_durability_by_vaccine.R](scripts/Figure_1C_to_D_D614G_neutralisation_durability_by_vaccine.R) | `Figure_1C.png, Figure_1D.png` |
| 2 | Linear regression of D614G titres on days post-vaccination | [Figure_2_regression_by_vaccine.R](scripts/Figure_2_regression_by_vaccine.R) | `Figure2_regression_by_vaccine` |
| 3A–B | Cross-neutralisation and non-responders by variant and vaccine | [Figure_3A_to_B_cross_neutralisation.R](scripts/Figure_3A_to_B_cross_neutralisation.R) | `Figure_3A.png, Figure_3B.png` |
| 4 | D614G titres by age group and supporting continuous-age plot | [Figure_4_age_groups.R](scripts/Figure_4_age_groups.R) | `Figure4_FRNT50_by_age_group, Figure4_supporting_FRNT50_vs_age` |
| S2A–B | D614G titres and non-responders by HIV status and vaccine | [Figure_S2A_to_B_neutralisation_by_HIV_status_and_vaccine.R](scripts/Figure_S2A_to_B_neutralisation_by_HIV_status_and_vaccine.R) | `Figure_S2A.png, Figure_S2B.png` |
| S3 | Logistic regression of HIV status on D614G titres | [Figure_S3_HIV_logistic.R](scripts/Figure_S3_HIV_logistic.R) | `FigureS3_HIV_logistic` |
| S4A–C, S5A–B | Prior infection, HIV status and vaccine, with pooled and faceted plots | [Figure_S2_&_4_Prior_infection_HIV_combinations_graphs.R](scripts/Figure_S2_&_4_Prior_infection_HIV_combinations_graphs.R) | `Figure_S4A.png through Figure_S4C.png, Figure_S5A.png, Figure_S5B.png` |
| S6 | Logistic regression of prior infection on D614G titres | [Figure_S6_prior_infection_logistic.R](scripts/Figure_S6_prior_infection_logistic.R) | `FigureS6_prior_infection_logistic` |
| S7A–B | D614G titres and non-responders by recorded sex and vaccine | [Figure_S7A_to_B_neutralisation_by_sex_vaccine.R](scripts/Figure_S7A_to_B_neutralisation_by_sex_vaccine.R) | `Figure_S7A.png, Figure_S7B.png` |
| S8 | Adjusted associations with D614G titres | [Figure_S8_ols_forest.R](scripts/Figure_S8_ols_forest.R) | `FigureS8_ols_forest` |
| Supporting heatmap | Variant and vaccine GMTs | [Heatmap_variants.R](scripts/Heatmap_variants.R) | `Figure_7_Variant_&_vaccine_Heatmaps.png` |

Figures go to `outputs/figures/`. The regression and age scripts use the shared exporter for PDF, TIFF and PNG. Individual logistic regression panels are PNGs under `outputs/figures/panels/`. Statistics go to `outputs/Results/`.

- `Figure2_regression_stats.csv` reports sample size, slope, R² and p-value by vaccine.
- `Figure4_age_stats.txt` reports the Kruskal–Wallis, pairwise Wilcoxon, Spearman, Jonckheere–Terpstra and linear trend tests.
- `FigureS3_HIV_logistic_stats.csv` and `FigureS6_prior_infection_logistic_stats.csv` report sample size, events, odds ratios, p-values and McFadden pseudo-R² by vaccine.
- `FigureS8_ols_quantile_table.csv` reports adjusted coefficients, 95% confidence intervals and p-values for the OLS and median quantile regression models.

## Methods notes

- **Figure 2** fits `lm(log10(FRNT50) ~ days_postvac)` separately by vaccine for samples collected at most 300 days after vaccination.
- **Figure 4** shows age-group comparisons using unadjusted two-sided Wilcoxon p-values. The results file includes BH-adjusted values.
- **Figures S3 and S6** use vaccine-specific binomial logistic regressions on natural-log FRNT50 in the early post-vaccination group. The pseudo-R² is McFadden's. The S6 model defines prior infection as a diagnosis recorded as “Before Vaccination” or “After Second Dose”.
- **Figure S8** models natural-log FRNT50 using HIV status, vaccine, days since vaccination, sex, age and COVID-19 timing. The script excludes the implausible 4,126-day record and reports median quantile regression as a sensitivity analysis. The reference groups are people without HIV, CoronaVac, female and no COVID-19 history.
- Vaccine labels use BNT162b2 (Pfizer-BioNTech), Ad26.COV2.S (Janssen), ChAdOx1-S (AstraZeneca) and CoronaVac (Sinovac). PWH means people with HIV and PWoH means people without HIV.

## Repository checks

The workflow in `.github/workflows/check-scripts.yml` checks syntax. Review materials before staging them for publication. Keep private study data and local exports out of routine commits.
