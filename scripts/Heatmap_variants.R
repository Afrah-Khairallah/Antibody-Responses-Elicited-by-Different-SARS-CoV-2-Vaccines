# =============================================================================
# Variant and vaccine heatmaps for SARS-CoV-2 neutralization.
# Uses the combined variant panel to summarize D614G, Beta, Delta, and JN.1 GMTs.
# Output:       outputs/figures/Figure_7_Variant_&_vaccine_Heatmaps.png
#
# Author:       Shannon Ramkistan
# Date:         16 December 2026 (header updated)
# R version:    4.5.2 (syntax checked)
# Run from:     Run this script directly in R or RStudio.
#               Uses the input and output paths configured in 00_setup.R.
# Data:         data/processed/microneutralisation_master.csv (private).
# =============================================================================

# SCATTER PLOTS BY MONTHS OF VACCINATION
## Remove variables in global environment
rm(list = ls())

## Install packages
#install.packages("patchwork")
# install.packages("pacman")
# install.packages("dplyr")
# install.packages("ggplot2")
# install.packages("reshape2")
# install.packages("rstatix")
# install.packages("ggpubr")
#install.packgaes("vioplot")
#install.packgaes("tidyr")
#install.packages("psych")
#install.packages("ggpubr")
#install.packages("scales")

## Import packages
pacman::p_load(scales,ggpubr,psych,tidyr,dplyr, ggplot2, ggthemes, grid, rstatix, ggpubr,vioplot,patchwork)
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
#####################Extract data(I/O files)###########################################################################
dat<-read.csv(master_data_file(), fileEncoding = "UTF-8-BOM")
#select(Vaccine, D614G,cov_q18_covid_diagno,cov_18c_whendiagnosis,) %>%
dat <- dat %>%
  mutate(Vaccine = if_else(Vaccine == "Pfizer","BNT162b2",
                           if_else(Vaccine == "Sinovac", "CoronaVac",
                                   if_else(Vaccine=="Johnson & Johnson","Ad26.COV2.S",
                                           if_else(Vaccine=="AstraZeneca","ChAdOx1-S",Vaccine)))))
vaccine_levels <- c("BNT162b2", "Ad26.COV2.S", 
                    "ChAdOx1-S", "CoronaVac")

#######################################functions#############################################
#Theme to generate Publication quality figures 
theme_Publication <- function(base_size = 20, base_family = "helvetica",face = "bold") {
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.6), hjust = 0.5,vjust = 5),
      text = element_text(),
      panel.background = element_rect(colour = NA),
      plot.background = element_rect(colour = NA),
      panel.border = element_rect(colour = NA),
      axis.title = element_text(face = "bold", size = rel(1.6)),
      axis.title.y = element_text(face="bold",angle = 90, vjust = 2),
      axis.title.x = element_text(vjust = -0.5),
      axis.text.x = element_text(face = "bold",angle = 0,vjust = 1,hjust = 0.5,size=20),
      axis.text.y = element_text(face = "bold",size=20), 
      strip.text.x = element_text(
        size = 24, color = "black", face = "bold",vjust = 2),
      strip.text.y = element_text(size = 20, color = "black", face = "bold.italic"),
      strip.background.x = element_rect(color="black", fill="#46acb9", size=0.8, linetype="solid"),
      axis.line = element_line(colour = "black",size=1),
      axis.ticks = element_line(),
      axis.text = element_text(size = 20, face = "bold"),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.size = unit(1.2, "cm"),
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title = element_text(face = "bold.italic"),
      legend.text = element_text(face="bold",size=10),
      plot.margin = unit(c(10, 5, 5, 5), "mm"),
      strip.background = element_rect(colour = "white", fill = "white"),
      strip.text = element_text(face = "bold")
    )
}
# Converts scientific to notation from 1e02 format to 10^2
scientific <- function(l) {
  # turn in to character string in scientific notation
  l <- format(l, scientific = TRUE)
  # quote the part before the exponent to keep all the digits
  l <- gsub("^(.*)e\\+", "e", l)
  # turn the 'e+' into plotmatHigh format
  l <- gsub("e", "10^", l)
  # return this as an expression
  parse(text=l)
}
#create a new column months which combines the <3months and >3months 

dat$months_new <- ifelse(dat$months == "<3months", "<3months", ">3months")
# Create a new column for vaccination period grouping
# Set the correct factor levels for 'months_new'
dat$months_new <- factor(dat$months_new, levels = c("<3months", ">3months"))
#seting the correct levels for vaccine
dat$Vaccine<- factor(dat$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))

#dat<-dat%>%filter(dat$Delta<27000)
############################################selecting relevant columns###########################################
# df <- dat %>% select(Vaccine,D614G,JN1,Beta,Delta,months_new,in_comb8_variant_panel)
df <- dat %>% select(PID,Vaccine,D614G,JN1,Beta,Delta,months_new,in_comb8_variant_panel)

fvalue<- df%>%filter(df$months_new !="<3months")%>%
  
  select(Vaccine,D614G,JN1) 
fvalue<-df%>%filter(in_comb8_variant_panel == 1, D614G>0,JN1>0)
#fvalue <- na.omit(fvalue)
#fvalue <- fvalue %>% filter(!is.na(Beta)|!is.na(Delta))  # Only remove rows where D614G is NA

df_long <- fvalue %>%
  pivot_longer(
    cols = c(D614G,JN1,Beta,Delta),  # Columns to combine
    names_to = "FRNT50_VALUE_TYPE",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )

print(df_long)


## Calculate n values per vaccine
n_values <- df_long %>%
  group_by(Vaccine) %>%
  summarise(
    n = length(Vaccine)
  )
df_long$Vaccine <- factor(df_long$Vaccine, levels = vaccine_levels)
################################geom means########################################
geom_means <- df_long %>%
  group_by(FRNT50_VALUE_TYPE, Vaccine) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )
#levels the variants on the graph
geom_means$FRNT50_VALUE_TYPE <- factor(geom_means$FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1"))
geom_means$Vaccine <- factor(geom_means$Vaccine, levels = vaccine_levels)
# Merge the calculated ymin and ymax back into the original df_long
df_long <- df_long %>%
  left_join(geom_means %>% select(FRNT50_VALUE_TYPE, Vaccine, ymin, ymax), 
            by = c("FRNT50_VALUE_TYPE", "Vaccine"))

## Choose colors
colours <- c("D614G" = "#B24D6E", "Beta"="#D5B82A","Delta"="#2A47D5","JN1" = "#4DB291")
#################
df_long$FRNT50_VALUE_TYPE <- factor(df_long$FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1"))
#############################GRAPH PLOTTING#####################


########################################GRAPH PLOTTING#####################
## Significance
# stat.test <- df_long %>%
#   group_by(Vaccine)%>%
#   wilcox_test(FRNT50_Value ~ FRNT50_VALUE_TYPE, ref.group = "D614G") 

# stat test Friedman test
variant_cols <- c("D614G", "Beta", "Delta", "JN1")
paired_data <- fvalue %>%
  select(PID, Vaccine, all_of(variant_cols)) %>%
  filter(if_all(all_of(variant_cols), is.finite))

if (anyNA(paired_data$PID) ||
    any(trimws(as.character(paired_data$PID)) == "") ||
    anyDuplicated(paired_data$PID) > 0L) {
  stop("Expected one row per sample with a unique, nonmissing PID.")
}

friedman_results <- paired_data %>%
  group_by(Vaccine) %>%
  group_modify(~ {
    fit <- stats::friedman.test(as.matrix(.x[variant_cols]))
    tibble(
      n = nrow(.x),
      statistic = unname(fit$statistic),
      df = unname(fit$parameter),
      p = fit$p.value
    )
  }) %>%
  ungroup()

# stat test Paired Wilcoxon signed-rank test with Holm correction
stat.test <- paired_data %>%
  group_by(Vaccine) %>%
  group_modify(~ {
    group_data <- .x
    raw_p <- vapply(variant_cols[-1], function(variant) {
      stats::wilcox.test(
        group_data[[variant]], group_data$D614G,
        paired = TRUE, alternative = "two.sided", exact = FALSE
      )$p.value
    }, numeric(1))
    tibble(
      .y. = "FRNT50_Value",
      group1 = "D614G",
      group2 = names(raw_p),
      n1 = nrow(group_data),
      n2 = nrow(group_data),
      p = unname(raw_p),
      p.adj = unname(stats::p.adjust(raw_p, method = "holm"))
    )
  }) %>%
  ungroup()

print(friedman_results)
print(stat.test)

# Convert p-values to scientific notation
#stat.test <- stat.test %>%



### Add positioning
# stat.test <- stat.test %>%
#   add_xy_position(x = "FRNT50_VALUE_TYPE", dodge = 3, y.trans = log10, step.increase = 0.3)
stat.test <- stat.test %>%
  mutate(xmin = match(group1, variant_cols), xmax = match(group2, variant_cols),
         y.position = NA_real_)
###the p values werre plotting out of the graph and overlapping this is to add manual y positions so thta they can be set to not overlap
stat.test <- stat.test %>%
  mutate(
    y.position = case_when(
      Vaccine == "BNT162b2" & group2 == "Beta" ~ 4.5,
      Vaccine == "BNT162b2" & group2 == "Delta" ~ 4.5,
      Vaccine == "BNT162b2" & group2 == "JN1" ~ 4.5,
      
      Vaccine == "Ad26.COV2.S" & group2 == "Beta" ~ 3.2,
      Vaccine == "Ad26.COV2.S" & group2 == "Delta" ~ 3.2,
      Vaccine == "Ad26.COV2.S" & group2 == "JN1" ~ 3.2,
      
      Vaccine == "ChAdOx1-S" & group2 == "Beta" ~ 2,
      Vaccine == "ChAdOx1-S" & group2 == "Delta" ~ 2,
      Vaccine == "ChAdOx1-S" & group2 == "JN1" ~ 2,
      
      Vaccine == "CoronaVac" & group2 == "Beta" ~ 0.8,
      Vaccine == "CoronaVac" & group2 == "Delta" ~ 0.8,
      Vaccine == "CoronaVac" & group2 == "JN1" ~ 0.8,
      
      TRUE ~ y.position # default if none match
    )
    
  )


stat.test <- stat.test %>%
  mutate(stars = case_when(
    # p <= 0.001  ~ "***",   # Highly significant
    # p <= 0.01   ~ "**",    # Significant
    # p <= 0.05   ~ "*",     # Marginally significant
    p.adj <= 0.001  ~ "***",
    p.adj <= 0.01   ~ "**",
    p.adj <= 0.05   ~ "*",
    TRUE        ~ "ns"     # Not significant
  ))
stat.test$Vaccine <- factor(stat.test$Vaccine, levels = vaccine_levels)


###########################use geom means the data for the heatmap#######################################
# Calculate geometric means
# 
# heatmatrix<- geom_means%>%select(Geometric_mean,Vaccine,FRNT50_VALUE_TYPE)%>%as.matrix()
# 
# 
# 
# 
# # Then plot with base R heatmap
# heatmap(heatmatrix,scale="")
# Define a more vibrant gradient
# gradient_colors <- c("#ffffcc", "#ffeda0", "#feb24c", "#f03b20", "#bd0026")
# # # Plot heatmap
# ggplot(geom_means, aes(x = FRNT50_VALUE_TYPE, y = Vaccine, fill = Geometric_mean)) +
#   geom_tile(color = "white") +
#   scale_fill_gradientn(colors = gradient_colors) +  # You can use log scale for color
#   labs(title = "Geometric Mean FRNT50 Values (Heatmap)",
#        x = "Variant", y = "Vaccine", fill = "Geometric Mean") +
#   theme_Publication()
# 
# # 
# 
## Significance
stat.test2 <- df_long %>%
  group_by(FRNT50_VALUE_TYPE)%>%
  wilcox_test(FRNT50_Value ~ Vaccine, ref.group = "BNT162b2") 

# Convert p-values to scientific notation
#stat.test <- stat.test %>%


### Add positioning
stat.test2 <- stat.test2 %>%
  add_xy_position(x = "Vaccine", dodge = 3, y.trans = log10, step.increase = 0.3)
stat.test2 <- stat.test2 %>%
  mutate(stars = case_when(
    p <= 0.001  ~ "***",   # Highly significant
    p <= 0.01   ~ "**",    # Significant
    p <= 0.055   ~ "*",     # Marginally significant
    TRUE        ~ "ns"     # Not significant
  ))


# # Ensure correct factor levels
geom_means$Vaccine <- factor(geom_means$Vaccine, levels = vaccine_levels)
geom_means$FRNT50_VALUE_TYPE <- factor(geom_means$FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1"))

# Define a more vibrant gradient
gradient_colors <- c("#ffffcc", "#ffeda0", "#feb24c", "#f03b20", "#bd0026")
# Define a more vibrant gradient
gradient_colors2 <- c("#e0f3db", "#a8ddb5", "#7bccc4", "#43a2ca", "#0868ac")

# # Plot heatmap
p1<-ggplot(geom_means, aes(x = FRNT50_VALUE_TYPE, y = Vaccine, fill = Geometric_mean)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = gradient_colors,
                       trans = "log",
                       name = "Geometric\nMean",
                       space = "Lab",
                       breaks = scales::trans_breaks("log10", function(x) 10^x),
                       labels = scales::trans_format("log10", math_format(10^.x))
  ) +
  labs(title = "Geometric Mean FRNT50 Heatmap",
       x = "Variant", y = "Vaccine") +
  # 4. Add p-value annotations
  geom_text(data = stat.test2,
            aes(x = FRNT50_VALUE_TYPE, y = group2, label = stars),
            inherit.aes = FALSE,
            size = 8, fontface = "bold", color = "black") +
  theme_Publication()



p2<-ggplot(geom_means, aes(x = FRNT50_VALUE_TYPE, y = Vaccine, fill = Geometric_mean)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = gradient_colors2,
                       trans = "log",
                       name = "Geometric\nMean",
                       breaks = scales::trans_breaks("log10", function(x) 10^x),
                       labels = scales::trans_format("log10", math_format(10^.x))
  ) +
  labs(title = "Geometric Mean FRNT50 Heatmap",
       x = "Variant", y = "Vaccine") +
  # 4. Add p-value annotations
  geom_text(data = stat.test, 
            aes(x = group2, y = Vaccine, label = stars),
            inherit.aes = FALSE,
            size = 8, fontface = "bold", color = "black") +
  theme_Publication() +
  theme(
    plot.title=element_blank(),
    
    axis.title.y = element_blank(),   # remove y title
    axis.text.y  = element_blank(),   # remove y text
    axis.ticks.y = element_blank()    # remove y ticks
  )

p1+p2


#saving the plots
ggsave(file.path(output_dir, "Figure_7_Variant_&_vaccine_Heatmaps.png"),  width = 18, height = 7, dpi = 900, bg = "white")











