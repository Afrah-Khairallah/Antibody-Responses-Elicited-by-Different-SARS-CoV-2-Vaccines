# SARS-CoV-2 microneutralisation analyses

The seven R scripts in scripts/ generate the publication figures and supplementary analyses. Install R and the packages loaded at the top of each script.

Use an authorised local copy of microneutralisation_master.csv as the input. Update setwd() and output_dir in each script for your machine. Each script creates its output directory before saving figures.

The GitHub Actions workflow checks the R scripts for syntax errors without running the analyses. Figure exports are in outputs/figures/. Participant-level inputs, manuscript drafts and archives are managed separately.
