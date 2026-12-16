# =============================================================================
# Figure 3A-B - Neutralization against D614G, Beta, Delta, and JN.1 by vaccine.
# Plots titers and non-responder frequencies for samples with positive D614G
# and JN.1 measurements.
# Output:       outputs/figures/Figure_3A.png and Figure_3B.png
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
## Import packages
pacman::p_load(ggpubr,psych,tidyr,dplyr, ggplot2, ggthemes, grid, rstatix, ggpubr,vioplot)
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
dat<-read.csv(master_data_file())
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
      text = element_text(face = "bold", colour = "black"),
      panel.background = element_rect(fill = "white",colour = NA),
      plot.background = element_rect(fill = "white",colour = NA),
      panel.border = element_rect(colour = NA),
      axis.title = element_text(face = "bold", size = rel(1.6)),
      axis.title.y = element_text(face="bold",angle = 90, vjust = 2),
      axis.title.x = element_text(vjust = -0.5),
      axis.text.x = element_text(face = "bold",angle = 0,vjust = 1,hjust = 0.5,size=26,colour = "black"),
      axis.text.y = element_text(face = "bold",size=26,colour = "black"), 
      strip.text.x = element_text(
        size = 24, color = "black", face = "bold",vjust = 1),
      strip.text.y = element_text(size = 20, color = "black", face = "bold.italic"),
      strip.background.x = element_rect(color="black", fill="white", size=2, linetype="solid"),
      axis.line = element_line(colour = "black",size=1),
      axis.ticks = element_line(),
      axis.text = element_text(size = 20, face = "bold",colour = "black"),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "top",#changed to be in top
      legend.direction = "horizontal",
      legend.key.size = unit(0.8, "cm"),#changed
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title = element_blank(),
      legend.text = element_text(face="bold",size=25),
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
decimal <- function(data, column) {
  data <- data %>%
    mutate(
      label = paste0("p = ", formatC(round({{ column }} + 1e-10, 2), format = "f", digits = 2))
    )
  return(data)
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
# df <- dat %>% select(Vaccine,D614G,JN1,Beta,Delta,months_new)
df <- dat %>% select(PID,Vaccine,D614G,JN1,Beta,Delta,months_new)

fvalue<- df%>%filter(df$months_new !=">3months")%>%
  select(Vaccine,D614G,JN1) 
fvalue<-df%>%filter(D614G>0,JN1>0)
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
  filter(is.finite(FRNT50_Value), FRNT50_Value > 0) %>%
  group_by(FRNT50_VALUE_TYPE, Vaccine) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )
column <- "FRNT50_VALUE_TYPE"
reference <- "D614G"
# Define reference and compute reciprocal fold changes
geom_means <- geom_means %>%
  group_by(Vaccine) %>%
  mutate(
    Ref_mean = Geometric_mean[!!sym(column) == reference],
    Fold_change_raw = Geometric_mean / Ref_mean,
    Fold_change = ifelse(Fold_change_raw < 1, 1/Fold_change_raw, Fold_change_raw),
    Fold_change_label = ifelse(!!sym(column) == reference,
                               paste0(round(Geometric_mean,0)),
                               paste0(round(Geometric_mean,0)," (",round(Fold_change,2),"x)"))
  ) %>%
  ungroup()
#levels the variants on the graph
geom_means$FRNT50_VALUE_TYPE <- factor(geom_means$FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1"))
geom_means$Vaccine <- factor(geom_means$Vaccine, levels = vaccine_levels)
# Merge the calculated ymin and ymax back into the original df_long
df_long <- df_long %>%
  left_join(geom_means %>% select(FRNT50_VALUE_TYPE, Vaccine, ymin, ymax), 
            by = c("FRNT50_VALUE_TYPE", "Vaccine"))

## Choose colors
colours <- c("D614G" = "#B24D6E", "Beta"="#D5B82A","Delta"="#9A97E7","JN1" = "#4DB291")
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

# stat.test <- decimal(stat.test,p) #created a column that rounds up the P column
stat.test <- decimal(stat.test,p.adj)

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
      
      Vaccine == "CoronaVac" & group2 == "Beta" ~ 0.6,
      Vaccine == "CoronaVac" & group2 == "Delta" ~ 0.6,
      Vaccine == "CoronaVac" & group2 == "JN1" ~ 0.6,
      
      TRUE ~ y.position # default if none match
    )
    
  )


stat.test <- stat.test %>%
  mutate(stars = case_when(
     p <= 0.001  ~ "***",   # Highly significant
     p <= 0.01   ~ "**",    # Significant
     p <= 0.05   ~ "*",     # Marginally significant
    #p.adj <= 0.001  ~ "***",
    #p.adj <= 0.01   ~ "**",
    #p.adj <= 0.05   ~ "*",
    TRUE        ~ "ns"     # Not significant
  ))
stat.test$Vaccine <- factor(stat.test$Vaccine, levels = vaccine_levels)
#################################temporary one just for the sake of visualisait###################################

geom_segment_data <- data.frame(
  x =c((1.1499375-0.038),(1.1499375-0.038),(1.1499375-0.038),(1.1499375-0.038)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((0.8500625+0.04),(0.8500625+0.04),(0.8500625+0.04),(0.8500625+0.04)),
  y =  c(440,170,137, 93.5),  # Ensure this is of the same length as x
  yend =  c(440,170,137, 93.5),
  FRNT50_VALUE_TYPE=c("D614G"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data$Vaccine <- factor(geom_segment_data$Vaccine, levels = vaccine_levels)
geom_segment_data_2 <- data.frame(
  x =c((4.14375-0.05),(4.14375-0.05),(4.1309375-0.05),(4.1309375-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((3.86625+0.04),(3.86625+0.04),(3.8690625+0.04),(3.8690625+0.04)),
  y =  c(2.60, 1.05 ,1.35  ,2.47),    # Ensure this is of the same length as x
  yend =   c(2.60, 1.05,1.35,2.47),
  FRNT50_VALUE_TYPE=c("JN1"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)

geom_segment_data_2$Vaccine <- factor(geom_segment_data_2$Vaccine, levels = vaccine_levels)
geom_segment_data_3 <- data.frame(
  x =c((2.14375-0.05),(2.14375-0.05),(2.1309375-0.05),(2.1309375-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((1.86625+0.04),(1.86625+0.04),(1.8690625+0.04),(1.8690625+0.04)),
  y =  c(44.4,40.4,49, 35.9),    # Ensure this is of the same length as x
  yend =c(44.4,40.4,49, 35.9),
  FRNT50_VALUE_TYPE=c("Beta"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data_3$Vaccine <- factor(geom_segment_data_3$Vaccine, levels = vaccine_levels)
geom_segment_data_4 <- data.frame(
  x =c((3.14375-0.05),(3.14375-0.05),(3.1309375-0.05),(3.1309375-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((2.86625+0.04),(2.86625+0.04),(2.8690625+0.04),(2.8690625+0.04)),
  y =  c(106,142,89.5,65.7),    # Ensure this is of the same length as x
  yend =   c(106,142,89.5,65.7),
  FRNT50_VALUE_TYPE=c("Delta"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data_4$Vaccine <- factor(geom_segment_data_4$Vaccine, levels = vaccine_levels)



# # ############################################################################
# # # Create an annotation data frame
# # 
# # #########################BNT162b2###############################################################
annotation_df <- data.frame(
  x = c(1.15, 1,2,2,3,3,4,4),                        # x positions for each annotation
  y = c(10000,0.3,10000,0.3,10000,0.3,10000,0.3),                # y positions for each annotation
  label = c("440","(n=15)","44.4(9.91x)","(n= 15)","106(4.15x)","(n=15)","2.60(169.05x)","(n= 15)"),            # labels for each point
  Vaccine = "BNT162b2",            # specify vaccine facet (change as needed)
  FRNT50_type = c("D614G", "D614G","Beta","Beta","Delta","Delta","JN1", "JN1")  # specify FRNT50 type
)
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = vaccine_levels)
#Set correct factor levels for annotations
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$FRNT50_type <- factor(annotation_df$FRNT50_type, levels = c("D614G","Beta","Delta","JN1"))

# # ########################Ad26.COV2.S################################################
annotation_df_1 <- data.frame(
  x = c(1.2, 1,2,2,3,3,4.07,4),                        # x positions for each annotation
  y = c(10000,0.3,10000,0.3,10000,0.3,10000,0.3),                 # y positions for each annotation
  label = c("152","(n=26)","40.4(3.76x)","(n=26)","142(1.07x)","(n=26)","1.11(136.80x)","(n=26)"),            # labels for each point
  Vaccine = "Ad26.COV2.S",            # specify vaccine facet (change as needed)
  FRNT50_type = c("D614G", "D614G","Beta","Beta","Delta","Delta","JN1", "JN1")# specify FRNT50 type
)
#Set correct factor levels for annotations
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$FRNT50_type <- factor(annotation_df$FRNT50_type, levels = c("D614G","Beta","Delta","JN1"))

# # #####
# # ###################ChAdOx1-S###########################################################
annotation_df_2 <- data.frame(
  x = c(1, 1,2,2,3,3,4.07,4),                        # x positions for each annotation
  y = c(10000,0.3,10000,0.3,11000,0.3,10000,0.3),                # y positions for each annotation
  label = c("137","(n=28)","49(2.8x)","(n=28)","89.5(1.53x)","(n=28)","1.36(100.79x)","(n=28)"),            # labels for each point
  Vaccine = "ChAdOx1-S",            # specify vaccine facet (change as needed)
  FRNT50_type = c("D614G", "D614G","Beta","Beta","Delta","Delta","JN1", "JN1")  # specify FRNT50 type
)
#Set correct factor levels for annotations
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$FRNT50_type <- factor(annotation_df$FRNT50_type, levels = c("D614G","Beta","Delta","JN1"))

# # #####
# # ########################CoronaVac###############################################################
annotation_df_3 <- data.frame(
  x = c(1, 1,2,2,3,3,4,4),                        # x positions for each annotation
  y = c(10000,0.3,10000,0.3,10000,0.3,10000,0.3),             # y positions for each annotation
  label = c("93.5","(n=24)", "35.9(2.6x)","(n=24)","65.7(1.42x)","(n=24)", "2.47(37.85x)","(n=24)"),            # labels for each point
  Vaccine = "CoronaVac",            # specify vaccine facet (change as needed)
  FRNT50_type = c("D614G", "D614G","Beta","Beta","Delta","Delta","JN1", "JN1")  # specify FRNT50 type
)


#Set correct factor levels for annotations
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$FRNT50_type <- factor(annotation_df$FRNT50_type, levels = c("D614G","Beta","Delta","JN1"))

# annotation_df_3$FRNT50_type <- factor(annotation_df_3$FRNT50_type, levels = c("D614G", "JN1"))

#FRNT50_VALUE_TYPE="BNT162b2")
df_long$FRNT50_VALUE_TYPE <- factor(df_long$FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1"))
df_long$Vaccine <- factor(df_long$Vaccine,
                          levels = c("BNT162b2",
                                     "Ad26.COV2.S",
                                     "ChAdOx1-S",
                                     "CoronaVac"))
####level each data frame, does not assume the order of thye initial data frame
# Apply to all relevant dataframes
dat$Vaccine <- factor(dat$Vaccine, levels = vaccine_levels)
df$Vaccine <- factor(df$Vaccine, levels = vaccine_levels)
df_long$Vaccine <- factor(df_long$Vaccine, levels = vaccine_levels)
geom_means$Vaccine <- factor(geom_means$Vaccine, levels = vaccine_levels)
stat.test$Vaccine <- factor(stat.test$Vaccine, levels = vaccine_levels)
geom_segment_data$Vaccine <- factor(geom_segment_data$Vaccine, levels = vaccine_levels)
geom_segment_data_2$Vaccine <- factor(geom_segment_data_2$Vaccine, levels = vaccine_levels)
geom_segment_data_3$Vaccine <- factor(geom_segment_data_3$Vaccine, levels = vaccine_levels)
geom_segment_data_4$Vaccine <- factor(geom_segment_data_4$Vaccine, levels = vaccine_levels)
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = vaccine_levels)
annotation_df_1$Vaccine <- factor(annotation_df_1$Vaccine, levels = vaccine_levels)
annotation_df_2$Vaccine <- factor(annotation_df_2$Vaccine, levels = vaccine_levels)
annotation_df_3$Vaccine <- factor(annotation_df_3$Vaccine, levels = vaccine_levels)
# Create the faceted scatter plot
#stat.test$stars <- paste0("p = ",stat.test$stars)
ggplot(df_long, aes(x = factor(FRNT50_VALUE_TYPE, levels = c("D614G", "Beta", "Delta", "JN1")),
                    y = FRNT50_Value, 
                    color = "FRNT50_Value"
))+
  geom_jitter(aes(fill=FRNT50_VALUE_TYPE, shape = Vaccine), position = position_jitterdodge(seed = 1, jitter.width = 0.9),
 size = 8, stroke = 0.8, alpha = 0.75, color="black"
  )+
  scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
  scale_fill_manual(values = c("D614G" = "#B24D6E", "Beta"="#D5B82A","Delta"="#9A97E7","JN1" = "#4DB291")) +
  facet_wrap(~ Vaccine)+  
  labs(
    title = NULL,
    x = NULL,
    y = bquote(bold("FRNT"[50]*"")),
    color = NULL,
    
  )+
  scale_y_continuous(
    trans = "log10",
    limits = c(NA,400000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000,1000000),# creates breaks on the graph
    labels = scientific
  ) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication() +
  geom_errorbar(
    data = geom_means,
    aes(x = FRNT50_VALUE_TYPE, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.18,
    size = 1.6,
    color = "gray20"
  )+
  # Modify the geom_segment call
  geom_segment(
    data = geom_segment_data,
    aes(x = x, xend = xend, y = y, yend = yend),
    position = position_dodge(width = 0.75),
    color = "black", size = 1.1
  )+
  geom_segment(
    data = geom_segment_data_2,
    aes(x = x, xend = xend, y = y, yend = yend),
    position = position_dodge(width = 0.75),
    color = "black", size = 1.1
  )+
  geom_segment(
    data = geom_segment_data_3,
    aes(x = x, xend = xend, y = y, yend = yend),
    position = position_dodge(width = 0.75),
    color = "black", size = 1.1
  )+
  geom_segment(
    data = geom_segment_data_4,
    aes(x = x, xend = xend, y = y, yend = yend),
    position = position_dodge(width = 0.75),
    color = "black", size = 1.1
  )+
  
  # scale_fill_manual(values = colours) +
  #scale_colour_manual(values = colours) +
  ####################create the text on each facet graph########################
geom_text(
  data = annotation_df,
  aes(x = x, y = y, label = label),
  inherit.aes = FALSE, color = "black", size = 5, fontface="bold"
)+
  geom_text(
    data = annotation_df_1,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 5, fontface="bold"
  )+
  geom_text(
    data = annotation_df_2,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 5, fontface="bold"
  )+
  geom_text(
    data = annotation_df_3,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 5, fontface="bold"
  )+
  guides(
    fill = guide_legend(
      override.aes = list(size = 12, shape = 21, color = "black", alpha = 0.9, stroke = 0.5)
    )
  )+
  # Significance
  stat_pvalue_manual(stat.test, label = "stars", tip.length = 0.05, step.increase = 0.09,
                     hjust = 0.55, vjust = 0.04,size=5.5,  bracket.size = 0.6,
                     fontface="bold")
## Save plot
ggsave(file.path(output_dir, "Figure_3A.png"),  width = 12, height = 12, dpi = 900, bg = "white")
###############################frequency plots#############################################################################################


# stat test Cochran's Q
non_response <- paired_data %>%
  mutate(across(all_of(variant_cols), ~ as.integer(.x <= 10)))

pval_df <- non_response %>%
  group_by(Vaccine) %>%
  group_modify(~ {
    outcomes <- as.matrix(.x[variant_cols])
    # Friedman's test on matched binary outcomes is equivalent to Cochran's Q.
    if (!any(rowSums(outcomes) %in% seq_len(ncol(outcomes) - 1L))) {
      return(tibble(p_value = NA_real_))
    }
    tibble(p_value = stats::friedman.test(outcomes)$p.value)
  }) %>%
  ungroup() %>%
  mutate(p.label = case_when(
    is.na(p_value) ~ "Cochran's Q not estimable",
    p_value <= 0.001 ~ "p \u2264 0.001",
    p_value <= 0.01  ~ "p \u2264 0.01",
    p_value <= 0.05  ~ "p \u2264 0.05",
    TRUE ~ "p > 0.05"
  ))

count_values <- non_response %>%
  pivot_longer(all_of(variant_cols), names_to = "FRNT50_VALUE_TYPE", values_to = "non_response") %>%
  group_by(Vaccine, FRNT50_VALUE_TYPE) %>%
  summarise(
    non_responder = sum(non_response),
    responder = n() - non_responder,
    .groups = "drop"
  ) %>%
  mutate(FRNT50_VALUE_TYPE = factor(FRNT50_VALUE_TYPE, levels = variant_cols))

df_ranges <-count_values  %>%select(-non_responder)%>%
  group_by(Vaccine) %>%
  summarise(
    x = 2,   
    y_min = 103,
    .groups = "drop"
  )

df_annotate <- pval_df %>%
  left_join(df_ranges, by = "Vaccine") %>%
  mutate(
    x = x ,
    y = y_min
  )

#########creating a total column and then getting percentages
count_values <- count_values |>
  mutate(row_total = non_responder + responder)
count_values <- count_values |>
  mutate(
    non_responder_perc = signif(100 * non_responder / row_total, 2)
  )
count_values$Vaccine <- factor(count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))

df_annotate$Vaccine <- factor(df_annotate$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))



#####################histogram###############################

ggplot(count_values, aes(x = FRNT50_VALUE_TYPE, y = non_responder_perc, fill = FRNT50_VALUE_TYPE)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.8) +
  facet_wrap(~ Vaccine) +
  scale_fill_manual(values = colours) +
  geom_text(
    aes(label = paste0(non_responder_perc, "%","(n=",non_responder," )")),
    #aes(label = non_responder),
    vjust = -0.3,
    size = 6,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders",
    size=20,
    fill = NULL   
  ) +
  theme_Publication()+
  # theme_minimal() +
  theme(axis.text.x = element_text(size=28,angle = 0, hjust = 0.3,face="bold",colour = "black"),axis.text.y = element_text(size=26,colour = "black"), axis.title = element_text(size = 30))+
  ## ⬇️ Annotation in a white box so dots/lines don’t obscure it
  geom_label(
    data = df_annotate,
    aes(x = x, y = y, label =p.label),
    inherit.aes = FALSE,
    hjust = 0.5,
    vjust = 0.8,
    size = 8,
    fontface = "bold",
    color = "black",
    fill = "white",
    label.size = 0,                 # set to 0 for no border
    label.padding = unit(0.25, "lines")
  )

ggsave(file.path(output_dir, "Figure_3B.png"),  width = 12, height = 12, dpi = 900, bg = "white")


friedman_holm <- friedman_results %>%
  ungroup() %>%
  mutate(p_holm = stats::p.adjust(p, method = "holm"))

non_response_holm <- pval_df %>%
  ungroup() %>%
  mutate(p_holm = stats::p.adjust(p_value, method = "holm"))

print(friedman_holm)
print(non_response_holm)