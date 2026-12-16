# =============================================================================
# Figure 1C-D - D614G neutralization durability by vaccine.
# Compares titers and non-responder frequencies across the two recorded time groups.
# Output:       outputs/figures/Figure_1C.png and Figure_1D.png
#
# Author:       Shannon Ramkistan
# Date:         16 December 2026 (header updated)
# R version:    4.5.2 (syntax checked)
# Run from:     Run this script directly in R or RStudio.
#               Uses the input and output paths configured in 00_setup.R.
# Data:         data/processed/microneutralisation_master.csv (private).
# =============================================================================

# SCATTER PLOTS BY MONTHS OF VACCINATION
# Remove variables in global environment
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
#install.packages(ggbeeswarm)
## Import packages
pacman::p_load(ggbeeswarm,psych,tidyr,dplyr, ggplot2, ggthemes, grid, rstatix, ggpubr,vioplot)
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
dat <- dat %>%
  
  #select(Vaccine, D614G,cov_q18_covid_diagno,cov_18c_whendiagnosis,) %>%
  mutate(Vaccine = if_else(Vaccine == "Pfizer","BNT162b2",
                           if_else(Vaccine == "Sinovac", "CoronaVac",
                                   if_else(Vaccine=="Johnson & Johnson","Ad26.COV2.S",
                                           if_else(Vaccine=="AstraZeneca","ChAdOx1-S",Vaccine)))))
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
        size = 26, color = "black", face = "bold",vjust = 1),
      strip.text.y = element_text(size = 26, color = "black", face = "bold.italic"),
      strip.background.x = element_rect(color="black", fill="white", size=2, linetype="solid"),
      axis.line = element_line(colour = "black",size=1),
      axis.ticks = element_line(),
      axis.text = element_text(size = 26, face = "bold",colour = "black"),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "top",#changed to be in top
      legend.direction = "horizontal",
      legend.key.size = unit(0.8, "cm"),#changed
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title =NULL,
      legend.text = element_text(face="bold",size=25),
      plot.margin = unit(c( 5, 5, 5,5), "mm"),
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

decimal <- function(data, column) {
  data <- data %>%
    mutate(
      label = paste0("p = ", formatC(round({{ column }} + 1e-10, 2), format = "f", digits = 2))
    )
  return(data)
}


####################################################################################################
## Choose what legend label you want this positive value displayed as e.g. "PLWH"
#legend_lab <- "Yes"

# Add an empty column using mutate
#dat <- dat %>%  mutate(highlighted = NA) 

# Creates a new column 'months_new' filled with NA values
#dat$highlighted<- ifelse(dat$cov_q18_covid_diagno == "Yes"& dat$cov_18c_whendiagnosis=="Before Vaccination","yes","no")
# Replace NA values in the "highlight" column with "Normal"
#dat <- dat %>%
#mutate(highlighted = ifelse(is.na(highlighted), "no", highlighted))
#create new column for result
#dat <- dat %>%  mutate(highlight = highlighted) 

#create a new column to store the vaccine and the yes condition
#dat<-dat%>%
# mutate(dat2=ifelse(dat$highlight=="no",dat$months_new,"prior-infection"))


############################################selecting relevant columns###########################################
df <- dat %>% select(Vaccine, D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis)

fvalue<- df%>%
  select(Vaccine,D614G,months_new) 
fvalue<-df%>%filter(df$months_new !=">=6 months")

df_long <- fvalue %>%
  pivot_longer(
    cols = c(D614G),  # Columns to combine
    names_to = "Variant",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )

print(df_long)

############################geom means########################################
############################ geom means ########################################
geom_means <- df_long %>%
  group_by(months_new, Vaccine) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'
  )

column <- "months_new"
reference <- "<3months"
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


# Merge the calculated ymin and ymax back into the original df_long
df_long <- df_long %>%
  left_join(geom_means %>% select(months_new, Vaccine, ymin, ymax), 
            by = c("months_new", "Vaccine"))

## Choose colors
colours <- c("<3months" = "#3633A4", ">3months" = "#A1A433")

########################################GRAPH PLOTTING#####################
# Perform pairwise Wilcoxon tests to determine statistical significance between groups
stat.test <- df_long %>%
  group_by(Vaccine)%>%
  wilcox_test(FRNT50_Value ~ months_new, ref.group = "<3months") 

# Convert p-values to scientific notation
#stat.test <- stat.test%>%
#stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2))
stat.test <-decimal(stat.test,p)

stat.test<- stat.test%>%
  left_join(geom_means %>% select(Vaccine, months_new, Fold_change_label),
            by = c("Vaccine","group2"="months_new")) %>%
  mutate(
    p_label = paste0(label) # both p-value + fold
  )

### Add positioning
stat.test <- stat.test %>%
  add_xy_position(x = "months_new", dodge = 0.75, y.trans = log10, step.increase = 0.3)
stat.test <- stat.test %>%
  add_xy_position(x = "months_new", dodge = 0.75, y.trans = log10, step.increase = 0.5)


#############################Segment data ###########################################
geom_segment_data <- data.frame(
  x =c((1.11-0.038),(1.11-0.038),(1.11-0.038),(1.11-0.038)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((0.89+0.04),(0.89+0.04),(0.89+0.04),(0.89+0.04)),
  y =  c(430,152,130, 93.5),    #=Geometric mean, Ensure this is of the same size as x, in terms of matrix size [n][n]
  yend =  c(430,152,130,93.5),
  FRNT50_VALUE_TYPE=c("<3months"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data_2 <- data.frame(
  x =c((2.11-0.05),(2.11-0.05),(2.1-0.05),(2.1-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((1.9+0.04),(1.9+0.04),(1.9+0.04),(1.9+0.04)),
  y =  c(85.7,190,149, 151),    # Ensure this is of the same length as x
  yend =   c(85.7,190,149,151),
  FRNT50_VALUE_TYPE=c(">3months"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
#Set correct factor levels for geom_segment_data
geom_segment_data$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
geom_segment_data$FRNT50_VALUE_TYPE <- factor(geom_segment_data$FRNT50_VALUE_TYPE, levels = c("<3months", ">3months"))

#Set correct factor levels for geom_segment_data
geom_segment_data_2$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
geom_segment_data_2$FRNT50_VALUE_TYPE <- factor(geom_segment_data$FRNT50_VALUE_TYPE, levels = c("<3months", ">3months"))
# Create an annotation data frame

################################ annotation dataframe (from geom_means + stat.test) ################################

#########################BNT162b2###############################################################
annotation_df <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  label = c("430","(n= 17)","85.7(5.02x)","(n= 22)"),            # labels for each point
  Vaccine = "BNT162b2",            # specify vaccine facet (change as needed)
  months_new = c("<3months", "<3months",">3months", ">3months")  # specify FRNT50 type
)
#Set correct factor levels for geom_segment_data
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$months_new <- factor(annotation_df$months_new, levels = c("<3months", ">3months"))
########################Ad26.COV2.S################################################
annotation_df_1 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  label = c("152","    (n= 26)","190(1.25x)","(n=37)"),            # labels for each point
  Vaccine = "Ad26.COV2.S",            # specify vaccine facet (change as needed)
  months_new = c("<3months", "<3months",">3months", ">3months") 
)
#Set correct factor levels for geom_segment_data
annotation_df_1$Vaccine <- factor(annotation_df_1$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_1$months_new <- factor(annotation_df_1$months_new, levels = c("<3months", ">3months"))
#######################ChAdOx1-S####################################
annotation_df_2 <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  label = c("130","(n=30)","149(1.15x)","(n=46)"),            # labels for each point
  Vaccine = "ChAdOx1-S",            # specify vaccine facet (change as needed)
  months_new = c("<3months", "<3months",">3months", ">3months") 
)
#Set correct factor levels for geom_segment_data
annotation_df_2$Vaccine <- factor(annotation_df_2$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_2$months_new <- factor(annotation_df_2$months_new, levels = c("<3months", ">3months"))
########################CoronaVac###############################################################
annotation_df_3 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  label = c("93.5","    (n= 24)", "151(1.61x)","(n= 53)"),            # labels for each point
  Vaccine = "CoronaVac",            # specify vaccine facet (change as needed)
  months_new = c("<3months", "<3months",">3months", ">3months") 
)
#Set correct factor levels for geom_segment_data
annotation_df_3$Vaccine <- factor(annotation_df_3$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_3$months_new <- factor(annotation_df_3$months_new, levels = c("<3months", ">3months"))
#############################Create the faceted scatter plot##################################
less_3months<-"<3 months"
greater_3months<-">3 months"



##############################################################

#stat.test$p_label<-decimal(stat.test,p_label)


#stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))


fvalue<-df%>%filter(df$months_new !=">=6 months")


time_period_labels <- c("<3months" = "\u22643 months", ">3months" = ">3 months")

ggplot(df_long, aes(x = months_new, y = FRNT50_Value, color = months_new)) +
  scale_x_discrete(labels = time_period_labels) +
 geom_jitter(
    aes(fill = months_new,name = NULL, shape = Vaccine),
    width = 0.15,     # controls horizontal spread
    height = 0,
    size = 8,
    stroke = 0.8,
    alpha = 0.7,
    color = "black"
  )+
 scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
  facet_wrap(~ Vaccine)+
  labs(
    title = NULL,
    x = NULL,
    y = bquote(bold("FRNT"[50]*"")),
    colour=NULL
  ) +
  scale_y_continuous(
    trans = "log10",
    limits = c(1,250000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000),# creates breaks on the graph
    labels = scientific
  ) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication() +
  guides(color = "none", fill = guide_legend(override.aes = list(size = 12, shape = 21, stroke = 0.5))) + #this overides the size of the legend circles
  geom_errorbar(
    data = geom_means,
    aes(x = months_new, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.18,
    size = 1.6,
    color = "gray20"
  )+
  ###################################Modify the geom_segment call###########################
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
  # Fill colours
  scale_fill_manual(values = colours, labels = time_period_labels,name =NULL) +
  scale_colour_manual(values = colours, labels = time_period_labels, name= NULL) +
  ####################create the text on each facet graph########################
geom_text(
  data = annotation_df,
  aes(x = x, y = y, label = label),
  inherit.aes = FALSE, color = "black", size = 8, fontface="bold"
)+
  geom_text(
    data = annotation_df_1,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 8, fontface="bold"
  )+
  geom_text(
    data = annotation_df_2,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 8, fontface="bold"
  )+
  geom_text(
    data = annotation_df_3,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE, color = "black", size = 8, fontface="bold"
  )+
  # Significance
  stat_pvalue_manual(stat.test, label = "p_label", tip.length = 0.03, 
                     hjust = 0.55, vjust = -0.25,y.position = 5.1, size=8,  bracket.size = 0.9,
                     fontface="bold")




## Save plot
ggsave(file.path(output_dir, "Figure_1C.png"),  width = 12, height = 12, dpi = 900, bg = "white")

###############################frequency plots#############################################################################################


df_long <- df_long %>%
  mutate(
    LOD = 
      ifelse(FRNT50_Value <= 10, "non_responder", "responder")
  )



# all_vaccines <- c(
#   "Ad26.COV2.S",
#   "ChAdOx1-S",
#   "CoronaVac",
#   "BNT162b2"  # example zero-count vaccine
# )
# f$Vaccine <- factor(f$Vaccine, levels = all_vaccines)
# f2$Vaccine <- factor(f2$Vaccine, levels = all_vaccines)

## Calculate n values per vaccine
count_values <- df_long %>%
  group_by(Vaccine, months_new,LOD,.drop = FALSE) %>%
  summarise(
    n = n(),
    .groups = "drop"
  )


count_values <- count_values %>%
  pivot_wider(
    names_from  = LOD,
    values_from = n,
    values_fill = 0
  )
#count_values <- count_values %>%select(-responder)
count_matrix <- count_values %>%
  
  select(non_responder, responder) %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

rownames(count_matrix) <- c(count_values$Vaccine)
colnames(count_matrix) <- c("Non_responder", "Responder")

#############################fischer test per vaccine###################################


pval_df <- data.frame(
  Vaccine = character(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

n <- 0

while ((2 + n) <= nrow(count_matrix)) {
  
  sub_mat <- count_matrix[(1 + n):(2 + n), , drop = FALSE]
  vaccine <- rownames(sub_mat)[1]   # assuming both rows belong to same vaccine
  
  p_val <- fisher.test(sub_mat)$p.value
  
  pval_df <- rbind(
    pval_df,
    data.frame(Vaccine = vaccine, p_value = p_val)
  )
  
  n <- n + 2
}

pval_df<-pval_df%>% mutate(
  p.label = paste0("p = ", signif(p_value, 2))
)



df_ranges <-count_values  %>%select(-non_responder)%>%
  group_by(Vaccine) %>%
  summarise(
    x = 2,   
    y_min = 25,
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
df_annotate$Vaccine <- factor(df_annotate$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))


count_values$Vaccine <- factor(count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
#####################histogram###############################

ggplot(count_values, aes(x = months_new, y = non_responder_perc, fill = months_new)) +
  scale_x_discrete(labels = time_period_labels) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.8) +
  facet_wrap(~ Vaccine) +
  scale_fill_manual(values = colours, labels = time_period_labels) +
  geom_text(
    aes(label = paste0(non_responder_perc, "%","(n=",non_responder," )")),
    #aes(label = non_responder),
    vjust = -0.3,
    size = 8,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders (%)",
    size=45,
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

ggsave(file.path(output_dir, "Figure_1D.png"),  width = 12, height = 12, dpi = 900, bg = "white")

