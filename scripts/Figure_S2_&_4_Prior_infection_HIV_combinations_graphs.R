# =============================================================================
# Figures S4 and S5 - D614G neutralization by prior infection and HIV status.
# Produces pooled and vaccine-faceted plots, including analyses excluding
# people with HIV, and non-responder summaries.
# Output:       outputs/figures/Figure_S4A.png, Figure_S4B.png, Figure_S4C.png,
#               Figure_S5A.png, Figure_S5B.png, and the additional
#               Figure_S2B_Histogram_non_responders_in_combined_Prior_infection_facet.png.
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
#install.packages(ggbeeswarm)
## Import packages

#####################################load packages#############################################################
pacman::p_load(patchwork,ggbeeswarm,psych,tidyr,dplyr, ggplot2, ggthemes, grid, rstatix, ggpubr,vioplot)
######################### Set working directory#################################################################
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

###################################Extract data(I/O files)########################################################
dat<-read.csv(master_data_file()) # no prior-infectionly i would used the merged_data_3 however seems like this script uses this dataset
dat$HIV <- dplyr::recode(dat$HIV, "PLWH" = "PWH", "HIV -" = "PWoH")

#########################rename vaccine names###########################################################
dat <- dat %>% mutate(Vaccine = if_else(Vaccine == "Pfizer","BNT162b2",
                                        if_else(Vaccine == "Sinovac", "CoronaVac",
                                                if_else(Vaccine=="Johnson & Johnson","Ad26.COV2.S",
                                                        if_else(Vaccine=="AstraZeneca","ChAdOx1-S",Vaccine)))))

## Select relevant columns
#select(Vaccine, D614G,cov_q18_covid_diagno,cov_18c_whendiagnosis,) %>%

###############################################functions##############################
#Theme to generate Publication quality figures 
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
      axis.text.x = element_text(face = "bold",angle = 0,vjust = 1,hjust = 0.5,size=22,colour = "black"),
      axis.text.y = element_text(face = "bold",size=26,color = "black"),
      strip.text.x = element_text(
        size = 28, color = "black", face = "bold",vjust = 1),
      strip.text.y = element_text(size = 20, color = "black", face = "bold.italic"),
      strip.background.x = element_rect(color="black", fill="white", size=2, linetype="solid"),
      axis.line = element_line(colour = "black",size=1),
      axis.ticks = element_line(),
      axis.text = element_text(size = 35, face = "bold"),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "top",#changed to be in top
      legend.direction = "horizontal",
      legend.key.size = unit(0.8, "cm"),#changed
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title = element_text(face = "bold.italic"),
      legend.text = element_text(face="bold",size=25),
      plot.margin = unit(c(10, 5, 5, 5), "mm"),
      strip.background = element_rect(colour = "white", fill = "white"),
      strip.text = element_text(face = "bold")
    )
}
#Theme to generate Publication quality figures 
theme_Publication2 <- function(base_size = 14, base_family = "helvetica",face = "bold") {
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = rel(2.2), hjust = 0.5,vjust = 5),
      text = element_text(face="bold",colour = "black"),
      panel.background = element_rect(fill = "white",colour = NA),
      plot.background = element_rect(fill = "white",colour = NA),
      panel.border = element_rect(colour = NA),
      axis.title = element_text(face = "bold", size = rel(2)),
      axis.title.y = element_text(size=50,face="bold",angle = 90, vjust = 2),
      axis.title.x = element_text(size=50,vjust = -0.5,color = "black"),
      axis.text.x = element_text(size=35,face = "bold",angle = 0,vjust = 1,hjust = 0.5,color = "black"),
      axis.text.y = element_text(size=45,face = "bold",color = "black"),
      axis.line = element_line(colour = "black",size=1.8),
      axis.ticks = element_line(size=1.3),
      axis.text = element_text(size = 35, face = "bold"),
      panel.grid.major = element_line(colour = "#f0f0f0"),
      panel.grid.minor = element_blank(),
      legend.key = element_rect(colour = NA),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.key.size = unit(1, "cm"),
      legend.margin = margin(0, 0, 0, 0, unit = "cm"),
      legend.title = element_text(face = "bold.italic"),
      legend.text = element_text(face="bold",size=20),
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


comm <- function (dat,column_name,name,response,answer_true,answer_false,data1)  #this function creates a new column for the purpose of highlighting a certain condition and thereafter coloring it red
{
  ## Choose what legend label you want this positive value displayed as e.g. "PLWH"
  legend_lab <- "Yes"
  # Add an empty column using mutate
  dat <- dat %>%  
    mutate( 
      # Creates a new column 'new_column' filled with NA values
      highlighted=ifelse(dat[[column_name]] >= response,answer_true,answer_false),#yes =1, no=0, FOR OTHER HEALTH CONDITIONS SWAP RESPONSE FROM YES TO NO
      # Replace NA values in the "highlight" column with "Normal"
      highlighted = ifelse(is.na(highlighted), answer_true, highlighted),
      #create new column for result
      highlight = highlighted,
      #create a new column to store the vaccine and the yes condition
      dat2=ifelse(highlight==answer_true,Vaccine,name) 
    )
  
  return(dat)
  
}
decimal <- function(data, column) {
  data <- data %>%
    mutate(
      label = paste0("p = ", formatC(round({{ column }} + 1e-10, 2), format = "f", digits = 2))
    )
  return(data)
}
#create a new column months which combines the <3months and >3months 
dat$months_new <- ifelse(dat$months == "<3months", "<3months", ">3months")#(data,column name,namechange,answer in excel,new column name)

########################prior-infection######################################

#create a new column months which combines the <3months and >3months 
## Choose what legend label you want this positive value displayed as e.g. "PLWH"
legend_lab <- "Yes"

# Add an empty column using mutate
dat <- dat %>%  mutate(highlighted = NA) 
# Creates a new column 'new_column' filled with NA values
dat$highlighted<- ifelse(dat$cov_q18_covid_diagno == "Yes"& dat$cov_18c_whendiagnosis=="Before Vaccination","yes","no")

# Replace NA values in the "highlight" column with "no"
dat <- dat %>%
  mutate(highlighted = ifelse(is.na(highlighted), "no", highlighted))
#create new column for result
dat <- dat %>%  mutate(highlight = highlighted) 

#create a new column to store the vaccine name to replace the no in the highlight column and the yes condition whih is prior infection, so it replaces the "Yes"-->"Prior-infection"
dat<-dat%>%
  mutate(dat2=ifelse(dat$highlight=="no","no prior-infection","prior-infection"))
dat <- dat %>%
  filter(!(dat2 == "no prior-infection" & cov_q18_covid_diagno %in% "Yes"))
#create a new column months which combines the <3months and >3months 
dat$months_new <- ifelse(dat$months == "<3months", "<3months", ">3months")
#create acolumn called shape_group which replaces the prior infection+ PLWH--> prior_hiv for triangle shape, and prior-infection+PLWH-->"prior_nohiv" for a circle
dat <- dat %>%
  mutate(
    shape_group = case_when(
      dat2 == "prior-infection" & HIV == "PWH" ~ "prior_hiv",      # triangle
      dat2 == "prior-infection" & HIV != "PWH" ~ "prior_nohiv",    # circle
      dat2 == "no prior-infection" & HIV == "PWH" ~ "no prior_hiv",      # triangle
      dat2 == "no prior-infection" & HIV != "PWH" ~ "no prior_nohiv",    # circle
      TRUE ~ "other"                            # default
    )
  )
dat <- dat %>% #CREATING THIS TO MAKE A COLUMN FOR GEOM_POINT TO PLOT A RED STROKE COLOUR TRIANGLE
  mutate(
    PLWH_colour_group = case_when(
      dat2 == "prior-infection" & HIV == "PWH" ~ "prior_hiv",      # triangle
      dat2 == "prior-infection" & HIV != "PWH" ~ "prior_nohiv",    # circle
      dat2 == "prior-infection" & HIV == "PWH"& vl_result_copies>0 ~ "pHIV_VIRALLOAD",    # circle
      dat2 == "no prior-infection" & HIV == "PWH" ~ "no prior_hiv",      # triangle
      dat2 == "no prior-infection" & HIV != "PWH" ~ "no prior_nohiv",    # circle
      dat2 == "no prior-infection" & HIV == "PWH"& vl_result_copies>0 ~ "npHIV_VIRALLOAD",    # circle
      
      TRUE ~ "other"                            # default
    )
  )
########################Colours#####################################################

## Choose colors for the colouring of the graph
colours <- c("prior-infection"="red","ChAdOx1-S" = "grey", "Ad26.COV2.S" = "grey","CoronaVac"="grey","BNT162b2"="grey")
colours2 <- c("no prior-infection" = "#C38C3C","prior-infection" = "#C33CB6")

##############data preprocessing###########################################
df <- dat %>% select(Vaccine,D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,HIV,cov_19a_i_otherspec_health,shape_group,dat2) # select relevant groups


fvalue<- df%>%filter(df$months_new !="6months") #this is for changing the months
non_responders<- fvalue%>%filter(fvalue$D614G <= 10) #putting the neutralizers into the non-responders category

#fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)

#fvalue<-df%>%filter(D614G>0)

fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac")) # adding levels to the vaccines so that BNT162b2 appears first

df_long <- fvalue %>%
  pivot_longer(
    cols = D614G,  # Columns to combine
    names_to = "FRNT50_VALUE_TYPE",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )


## Calculate n values per vaccine
n_values <- df_long %>%            
  group_by(Vaccine) %>%
  summarise(
    n = length(Vaccine)
  )
## Generate x-tick labels
x_tick_labs <- c()
for(i in 1:nrow(n_values)){
  x_tick_labs <- c(x_tick_labs, 
                   paste0(gsub(" \\(", "\n(", n_values$Vaccine[i]), " \n(n =", n_values$n[i], ")"))
}


##FRNT50_VALUE_TYPE="BNT162b2"
# Generate legend labels with text in brackets on a new line
legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis

df_long<- df_long%>% mutate(x_value=ifelse(df_long$dat2=="prior-infection","prior-infection","no prior-infection"))

df_long$x_value <- factor(df_long$x_value, levels = c("no prior-infection","prior-infection"))



################################geom means########################################
geom_means <- df_long %>%
  group_by(Vaccine, x_value) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )

column <- "x_value"
reference <- "no prior-infection"
# Define reference and compute reciprocal fold changes
geom_means <- geom_means %>%
  group_by(Vaccine) %>%
  mutate(
    Ref_mean = Geometric_mean[!!sym(column) == reference],
    Fold_change_raw = Geometric_mean / Ref_mean,
    Fold_change = if_else(Fold_change_raw < 1, 1 / Fold_change_raw, Fold_change_raw),
    Fold_change_label = ifelse(!!sym(column) == reference,
                               trimws(formatC(Geometric_mean, digits = 3, format = "fg")),
                               paste0(trimws(formatC(Geometric_mean, digits = 3, format = "fg")),
                                      sprintf(" (%.2fx)", Fold_change)))
  ) %>%
  ungroup()


# Merge the calculated ymin and ymax back into the original df_long
df_long <- df_long %>%
  left_join(geom_means %>% select(x_value, Vaccine, ymin, ymax), 
            by = c("x_value", "Vaccine"))


########################################GRAPH PLOTTING#####################
# Perform pairwise Wilcoxon tests to determine statistical significance between groups
stat.test <- df_long %>%
  group_by(Vaccine)%>%
  wilcox_test(FRNT50_Value ~ x_value, ref.group = "no prior-infection") 

stat.test <-decimal(stat.test,p)
#stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2)) 
#############################Segment data ###########################################
# Use the same GMTs and counts for the plotted segments and annotations.
set_gmt_segment <- function(segments, means) {
  segments %>%
    left_join(select(means, Vaccine, x_value, Geometric_mean), by = c("Vaccine", "x_value")) %>%
    mutate(y = Geometric_mean, yend = Geometric_mean)
}

set_gmt_annotation <- function(annotations, means, points) {
  group_counts <- points %>%
    count(Vaccine, x_value, name = "sample_count")
  annotations %>%
    left_join(select(means, Vaccine, x_value, Fold_change_label), by = c("Vaccine", "x_value")) %>%
    left_join(group_counts, by = c("Vaccine", "x_value")) %>%
    mutate(label = if_else(y == 1, paste0("(n= ", sample_count, ")"), Fold_change_label))
}

geom_segment_data <- data.frame(
  x =c((1.11-0.038),(1.11-0.038),(1.11-0.038),(1.11-0.038)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((0.89+0.04),(0.89+0.04),(0.89+0.04),(0.89+0.04)),
  x_value=c("no prior-infection"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data_2 <- data.frame(
  x =c((2.11-0.05),(2.11-0.05),(2.1-0.05),(2.1-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((1.9+0.04),(1.9+0.04),(1.9+0.04),(1.9+0.04)),
  x_value=c("prior-infection"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)

#Set correct factor levels for geom_segment_data
geom_segment_data$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
#geom_segment_data$FRNT50_VALUE_TYPE <- factor(geom_segment$FRNT50_VALUE_TYPE, levels = c("<HIV -", "PLWH"))

#Set correct factor levels for geom_segment_data
geom_segment_data_2$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))


#########################BNT162b2###############################################################
annotation_df <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  Vaccine = "BNT162b2",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")  # specify FRNT50 type
)
#Set correct factor levels for geom_segment_data
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$x_value <- factor(annotation_df$x_value, levels =  c("no prior-infection","prior-infection"))
########################Ad26.COV2.S################################################
annotation_df_1 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  Vaccine = "Ad26.COV2.S",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_1$Vaccine <- factor(annotation_df_1$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_1$x_value <- factor(annotation_df_1$x_value, levels =  c("no prior-infection","prior-infection"))
#######################ChAdOx1-S####################################
annotation_df_2 <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  Vaccine = "ChAdOx1-S",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_2$Vaccine <- factor(annotation_df_2$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_2$x_value <- factor(annotation_df_2$x_value, levels =  c("no prior-infection","prior-infection"))
########################CoronaVac###############################################################
annotation_df_3 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  Vaccine = "CoronaVac",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_3$Vaccine <- factor(annotation_df_3$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_3$x_value <- factor(annotation_df_3$x_value, levels =  c("no prior-infection","prior-infection"))




geom_segment_data <- set_gmt_segment(geom_segment_data, geom_means)
geom_segment_data_2 <- set_gmt_segment(geom_segment_data_2, geom_means)
annotation_df <- set_gmt_annotation(annotation_df, geom_means, df_long)
annotation_df_1 <- set_gmt_annotation(annotation_df_1, geom_means, df_long)
annotation_df_2 <- set_gmt_annotation(annotation_df_2, geom_means, df_long)
annotation_df_3 <- set_gmt_annotation(annotation_df_3, geom_means, df_long)

# Create a combined group variable
df_long <- df_long %>%
  mutate(group_legend = case_when(
    shape_group == "prior_hiv" ~ "Prior infection (PWH)",
    shape_group == "prior_nohiv" ~ "Prior infection (PWoH)",
    shape_group == "no prior_hiv" ~ "no Prior infection (PWH)",
    shape_group == "no prior_nohiv" ~ "no Prior infection (PWoH)",
    x_value == "no prior-infection" ~ "no prior-infection",
    TRUE ~ "Other"
  ))


################################plotting the graph##############################################
ggplot(df_long, aes(x = x_value, y = FRNT50_Value)) +
geom_quasirandom(
  aes(fill = group_legend, shape = group_legend),
  width = 0.2, size = 8, alpha = 0.8, stroke = 0.8, color = "black"
) +
  facet_wrap(~ Vaccine) +
  labs(
    title = NULL,
    x = "Vaccine and Prior-infection",
    y = bquote(bold("FRNT"[50]*"")), # this subscripts the text in  [50]
    colour=NULL
  ) +
  scale_y_continuous(
    trans = "log10",
    limits = c(1,400000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000),# creates breaks on the graph
    labels = scientific
  ) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication() +  
  scale_shape_manual(
    values = c(
      "no prior-infection" = 21,
      "Prior infection (PWoH)" = 21,
      "Prior infection (PWH)" = 24,
      "no Prior infection (PWoH)" = 21,
      "no Prior infection (PWH)" = 24,
      "Other" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "no Prior infection (PWoH)" = "#C38C3C",
      "no Prior infection (PWH)" = "#C38C3C",
      "Prior infection (PWoH)" = "#C33CB6",
      "Prior infection (PWH)" = "#C33CB6",
      "Other" = "grey80"
    )
  )+
  theme(
    legend.position = "top",
    legend.text = element_text(face = "bold", size = 25),
    legend.key.size = unit(0.8, "cm"),
    legend.spacing.x = unit(0.25, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    legend.title = element_blank()
  )+
  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 12, stroke = 0.5)
    ),
    shape = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 12)
    )
  )+
  geom_errorbar(
    data = geom_means,
    aes(x = x_value, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.37,
    linewidth=1.6,
    size = 1.6,
    color = "gray20"
  )+
 #this overides the size of the legend circles+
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
  stat_pvalue_manual(stat.test, label = "label", tip.length = 0.03, 
                     hjust = 0.55, vjust = 0.05,y.position = 5.2, size=8,  bracket.size = 0.9,
                     fontface="bold")


#saving the plots
ggsave(file.path(output_dir, "Figure_S5B.png"),  width = 14.5, height = 13, dpi = 900, bg = "white")

#####################histogram###############################

#####################histogram###############################

###############################frequency plots#############################################################################################

df_long <- df_long %>%
  mutate(
    LOD = 
      ifelse(FRNT50_Value <= 10, "non_responder", "responder")
  )


## Calculate n values per vaccine
count_values <- df_long %>%
  group_by(Vaccine, dat2,LOD,.drop = FALSE) %>%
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
    y_min = 30,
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



############Plotting histogram####################################
#ggplot(count_values, aes(x = dat2, weight = count, fill = response_status))
ggplot(count_values, aes(x = dat2, y = non_responder_perc, fill = dat2))+
  geom_bar(stat = "identity", color = "black", linewidth = 0.8) +
  facet_wrap(~ Vaccine) +
  scale_fill_manual(values = colours2)+
  geom_text(
    aes(label = paste0(non_responder_perc, "%","(n=",non_responder," )")),
    vjust = -0.3,
    size = 8,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders",
    size=30,
    fill = NULL
  ) +
  theme_Publication() +
  # theme_minimal() +
  theme(axis.text.x = element_text(size=22,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=26), axis.title = element_text(size = 30))+# Set axis titles to 14pt
  geom_label(
    data = df_annotate,
    aes(x = x, y = y, label =p.label),
    inherit.aes = FALSE,
    hjust = 2,
    vjust = 0.8,
    size = 8,
    fontface = "bold",
    color = "black",
    fill = "white",
    label.size = 0,                 # set to 0 for no border
    label.padding = unit(0.25, "lines")
  )


#saving the plots
ggsave(file.path(output_dir, "Figure_S2B_Histogram_non_responders_in_combined_Prior_infection_facet.png"),  width = 13, height = 16, dpi = 900, bg = "white")





####################################plot version 2##########################

##############data preprocessing###########################################
df <- dat %>% select(Vaccine,D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,HIV,cov_19a_i_otherspec_health,shape_group,dat2) # select relevant groups


fvalue<- df%>%filter(months_new !="6months") #this is for changing the months
non_responders<- fvalue%>%filter(fvalue$D614G <= 10) #putting the neutralizers into the non-responders category

#fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)

#fvalue<-df%>%filter(D614G>0)

fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac")) # adding levels to the vaccines so that BNT162b2 appears first

df_long <- fvalue %>%
  pivot_longer(
    cols = D614G,  # Columns to combine
    names_to = "FRNT50_VALUE_TYPE",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )



##FRNT50_VALUE_TYPE="BNT162b2"
# Generate legend labels with text in brackets on a new line
legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis

df_long<- df_long%>% mutate(x_value=ifelse(df_long$dat2=="prior-infection","prior-infection","no prior-infection"))

df_long$x_value <- factor(df_long$x_value, levels = c("no prior-infection","prior-infection"))


## Calculate n values per vaccine
n_values <- df_long %>%            
  group_by(x_value) %>%
  summarise(
    n = length(x_value)
  )
## Generate x-tick labels
x_tick_labs <- c()
for(i in 1:nrow(n_values)){
  x_tick_labs <- c(x_tick_labs, 
                   paste0(gsub(" \\(", "\n(", n_values$x_value[i]), " \n(n =", n_values$n[i], ")"))
}


################################geom means########################################
geom_means <- df_long %>%
  group_by(x_value) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )

column <- "x_value"
reference <- "no prior-infection"
# Report the inverse when the prior-infection GMT is below the reference GMT.
geom_means <- geom_means %>%
  # group_by(Vaccine) %>%
  mutate(
    Ref_mean = Geometric_mean[!!sym(column) == reference],
    Fold_change_raw = Geometric_mean / Ref_mean,
    Fold_change = if_else(Fold_change_raw < 1, 1 / Fold_change_raw, Fold_change_raw),
    Fold_change_label = ifelse(!!sym(column) == reference,
                               paste0(round(Geometric_mean,0)),
                               paste0(round(Geometric_mean,0), sprintf(" (%.2fx)", Fold_change)))
  ) %>%
  ungroup()

df_long <- df_long %>%
  left_join(geom_means %>% select(x_value, ymin, ymax), 
            by = c("x_value"))


## Choose colors
#colours <- c("PLWH" = "#E64600", "HIV -" = "#00A0E6")

########################################GRAPH PLOTTING#####################
# Perform pairwise Wilcoxon tests to determine statistical significance between groups
stat.test <- df_long %>%
  #group_by(Vaccine)%>%
  wilcox_test(FRNT50_Value ~ x_value, ref.group = "no prior-infection") 

stat.test <-decimal(stat.test,p)
#stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2)) #created a column that rounds up 
geom_segment_data <- data.frame(
  x =c(1.07,
       (1.075+1)
  ), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c(0.92,(0.925+1)),
  FRNT50_VALUE_TYPE=c("D614G"), x_value=c("no prior-infection", "prior-infection")
) %>%
  left_join(select(geom_means, x_value, Geometric_mean), by = "x_value") %>%
  mutate(y = Geometric_mean, yend = Geometric_mean)



# Create a combined group variable
df_long <- df_long %>%
  mutate(group_legend = case_when(
    shape_group == "prior_hiv" ~ "Prior infection (PWH)",
    shape_group == "prior_nohiv" ~ "Prior infection (PWoH)",
    shape_group == "no prior_hiv" ~ "no Prior infection (PWH)",
    shape_group == "no prior_nohiv" ~ "no Prior infection (PWoH)",
    x_value == "no prior-infection" ~ "no prior-infection",
    TRUE ~ "Other"
  ))
stat.test <-decimal(stat.test,p)
#stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))


################################plotting the graph##############################################
p3<-ggplot(df_long, aes(x = x_value, y = FRNT50_Value)) +
  geom_quasirandom(
    aes(fill = group_legend, shape = group_legend),
    width = 0.2, size = 18, alpha = 0.75, stroke = 3, color = "black",na.rm = TRUE
  )+
  
  # geom_quasirandom( aes(fill = group_legend, shape = group_legend),stroke=2.5,width = 0.2, shape = 21,size = 18,alpha = 0.75,color="black", na.rm = TRUE) +
# geom_quasirandom(
#   aes(fill = group_legend, shape = group_legend),
#   width = 0.15, size = 18, alpha = 0.8, stroke = 2, color = "black"
# ) +
  # facet_wrap(~ Vaccine) +
  labs(
    title = NULL,
    x = NULL,
    y = bquote(bold("FRNT"[50]*"")), # this subscripts the text in  [50]
    colour=NULL
  ) +
  scale_y_continuous(
    trans = "log10",
    limits = c(1,400000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000),# creates breaks on the graph
    labels = scientific
  )+
  scale_x_discrete(
    labels = x_tick_labs
  )+
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication2() + 
  scale_shape_manual(
    values = c(
      "no prior-infection" = 21,
      "Prior infection (PWoH)" = 21,
      "Prior infection (PWH)" = 24,
      "no Prior infection (PWoH)" = 21,
      "no Prior infection (PWH)" = 24,
      "Other" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "no Prior infection (PWoH)" = "#C38C3C",
      "no Prior infection (PWH)" = "#C38C3C",
      "Prior infection (PWoH)" = "#C33CB6",
      "Prior infection (PWH)" = "#C33CB6",
      "Other" = "grey80"
    )
  ) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 30),
    legend.key.size = unit(0.45, "cm"),
    legend.spacing.x = unit(0.25, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    legend.title = element_blank()
  )+
  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 18)
    ),
    shape = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 18)
    )
  )+
  geom_errorbar(
    data = geom_means,
    aes(x = x_value, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.25,
    linewidth=4.5,
    size = 4.5,
    color = "gray20"
  )+
  ###################################Modify the geom_segment call###########################
# Modify the geom_segment call
geom_segment(
  data = geom_segment_data,
  aes(x = x, xend = xend, y = y, yend = yend),
  position = position_dodge(width = 1),
  color = "black", size = 5.5
)+ 
  stat_pvalue_manual(
    stat.test,
    label = "label", 
    tip.length = 0.03,
    bracket.size = 0.9,
    step.increase = 0.07,
    y.position = 5,
    size=14,
    fontface="bold"
    
  )+
  geom_text(
    data = geom_means,
    aes(x = x_value, y = 30000, label = Fold_change_label),
    inherit.aes = FALSE, size = 14, fontface = "bold"
  )


#####################histogram###############################
###############################frequency plots#############################################################################################

f<-df_long%>%filter(df_long$FRNT50_Value <=10)

f2<-df_long%>%filter(df_long$FRNT50_Value >10)
all_vaccines <- c(
  "Ad26.COV2.S",
  "ChAdOx1-S",
  "CoronaVac",
  "BNT162b2"  # example zero-count vaccine
)
f$Vaccine <- factor(f$Vaccine, levels = all_vaccines)
f2$Vaccine <- factor(f2$Vaccine, levels = all_vaccines)

## Calculate n values per vaccine
Count_values <- f %>%
  group_by(dat2, .drop = FALSE) %>%
  summarise(
    non_responders = length(dat2),
    .groups = "drop"
  )
## Calculate n values per vaccine
Count_values_2 <- f2 %>%
  group_by(dat2, .drop = FALSE) %>%
  summarise(
    responders = length(dat2),
    .groups = "drop"
  )

Count_values <- Count_values %>%
  left_join(
    Count_values_2,
    by = "dat2"
  )


Count_values <- Count_values %>%
  mutate(
    non_responders = as.numeric(non_responders),
    responders     = as.numeric(responders)
  )
#########creating a total column and then getting percentages
Count_values <- Count_values |>
  mutate(row_total = non_responders + responders)
Count_values <- Count_values |>
  mutate(
    non_responder_perc = signif(100 * non_responders / row_total, 2)
  )

# Count_values$Vaccine <- factor(Count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))





# contingency table
contingency_table <- as.data.frame(Count_values)
contingency_table <- as.matrix(
  Count_values %>%
    select(non_responders, responders) %>%
    mutate(across(everything(), as.numeric))
)
rownames(contingency_table) <- Count_values$Vaccine
colnames(contingency_table) <- c("Non_responder", "Responder")
freq_stat_test<-fisher.test(contingency_table)

fisher_res <- fisher.test(contingency_table)

p_val <- fisher_res$p.value

p_val_lab <- paste0("p = ", signif(p_val, 3))

#stat_test_data3$p_label <- paste0("p = ", signif( stat_test_data3$p2, 2))

###############Histogram###########################

p2<-ggplot(Count_values, aes(x = dat2, y = non_responder_perc, fill =dat2))+
  geom_bar(stat = "identity", color = "black", linewidth = 1.5) +
  scale_fill_manual(values = colours2) +
  guides(fill = "none") + 
  scale_y_continuous(
    limits = c(0, 22)
  ) +
  geom_text(
    #  stat = "count",
    aes(label = paste0(non_responder_perc, "%","(n=",non_responders," )")),
    #aes(label = paste0(after_stat(count), "%")),
    vjust = -0.3,
    size = 16,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders (%)"
  ) +
  theme_Publication2() +
  # theme_minimal() +
  theme(axis.text.x = element_text(size=35,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=35), axis.title = element_text(size = 35))+
  # theme_minimal() +
  # theme(axis.text.x = element_text(size=25,angle = 0, hjust = 0.3),axis.text.y = element_text(size=25), axis.title = element_text(size = 25))+  # Set axis titles to 14pt
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = p_val_lab,
    hjust = 2.1,
    vjust = 1.5,
    size = 14,fontface="bold"
  )

p3 / p2 + plot_layout(heights = c(4, 1.5))


#saving the plots
ggsave(file.path(output_dir, "Figure_S5A.png"),  width = 26, height = 30, dpi = 600, bg = "white")



#################################version 2 b

##############data preprocessing###########################################
df <- dat %>% select(Vaccine,D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,HIV,cov_19a_i_otherspec_health,shape_group,dat2) # select relevant groups


fvalue<- df%>%filter(months_new !="6months",HIV!="PWH") #this is for changing the months
non_responders<- fvalue%>%filter(fvalue$D614G <= 10) #putting the neutralizers into the non-responders category

#fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)

#fvalue<-df%>%filter(D614G>0)

fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac")) # adding levels to the vaccines so that BNT162b2 appears first

df_long <- fvalue %>%
  pivot_longer(
    cols = D614G,  # Columns to combine
    names_to = "FRNT50_VALUE_TYPE",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )


##FRNT50_VALUE_TYPE="BNT162b2"
# Generate legend labels with text in brackets on a new line
legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis

df_long<- df_long%>% mutate(x_value=ifelse(df_long$dat2=="prior-infection","prior-infection","no prior-infection"))

df_long$x_value <- factor(df_long$x_value, levels = c("no prior-infection","prior-infection"))


## Calculate n values per vaccine
n_values <- df_long %>%            
  group_by(x_value) %>%
  summarise(
    n = length(x_value)
  )
## Generate x-tick labels
x_tick_labs <- c()
for(i in 1:nrow(n_values)){
  x_tick_labs <- c(x_tick_labs, 
                   paste0(gsub(" \\(", "\n(", n_values$x_value[i]), " \n(n =", n_values$n[i], ")"))
}

################################geom means########################################
geom_means <- df_long %>%
  group_by(x_value) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )

column <- "x_value"
reference <- "no prior-infection"
# Report the inverse when the prior-infection GMT is below the reference GMT.
geom_means <- geom_means %>%
  # group_by(Vaccine) %>%
  mutate(
    Ref_mean = Geometric_mean[!!sym(column) == reference],
    Fold_change_raw = Geometric_mean / Ref_mean,
    Fold_change = if_else(Fold_change_raw < 1, 1 / Fold_change_raw, Fold_change_raw),
    Fold_change_label = ifelse(!!sym(column) == reference,
                               paste0(round(Geometric_mean,0)),
                               paste0(round(Geometric_mean,0), sprintf(" (%.2fx)", Fold_change)))
  ) %>%
  ungroup()

df_long <- df_long %>%
  left_join(geom_means %>% select(x_value, ymin, ymax), 
            by = c("x_value"))


## Choose colors
#colours <- c("PLWH" = "#E64600", "HIV -" = "#00A0E6")

########################################GRAPH PLOTTING#####################
# Perform pairwise Wilcoxon tests to determine statistical significance between groups
stat.test <- df_long %>%
  #group_by(Vaccine)%>%
  wilcox_test(FRNT50_Value ~ x_value, ref.group = "no prior-infection") 

stat.test <-decimal(stat.test,p)
#stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2)) #created a column that rounds up 
geom_segment_data <- data.frame(
  x =c(1.07,
       (1.075+1)
  ), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c(0.92,(0.925+1)),
  FRNT50_VALUE_TYPE=c("D614G"), x_value=c("no prior-infection", "prior-infection")
) %>%
  left_join(select(geom_means, x_value, Geometric_mean), by = "x_value") %>%
  mutate(y = Geometric_mean, yend = Geometric_mean)

# geom_segment_data <- data.frame(
#   x =c(1.1,
#        (1.11+1)
#   ), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
#   xend = c(0.89,(0.89+1)),
#   y =  c(149, 150),    # Ensure this is of the same length as x
#   yend =  c(149, 150),
#   FRNT50_VALUE_TYPE=c("D614G"), x_value=c("no Prior infection (HIV-)","Prior infection (HIV-)")
# )


# Create a combined group variable
df_long <- df_long %>%
  mutate(group_legend = case_when(
    shape_group == "prior_nohiv" ~ "Prior infection (PWoH)",
    shape_group == "no prior_nohiv" ~ "no Prior infection (PWoH)",
    x_value == "no prior-infection" ~ "no prior-infection",
    TRUE ~ "Other"
  ))
###############################frequency plots#############################################################################################

f<-df_long%>%filter(df_long$FRNT50_Value <=10)

f2<-df_long%>%filter(df_long$FRNT50_Value >10)
all_vaccines <- c(
  "Ad26.COV2.S",
  "ChAdOx1-S",
  "CoronaVac",
  "BNT162b2"  # example zero-count vaccine
)
f$Vaccine <- factor(f$Vaccine, levels = all_vaccines)
f2$Vaccine <- factor(f2$Vaccine, levels = all_vaccines)

## Calculate n values per vaccine
Count_values <- f %>%
  group_by(dat2, .drop = FALSE) %>%
  summarise(
    non_responders = length(dat2),
    .groups = "drop"
  )
## Calculate n values per vaccine
Count_values_2 <- f2 %>%
  group_by(dat2, .drop = FALSE) %>%
  summarise(
    responders = length(dat2),
    .groups = "drop"
  )

Count_values <- Count_values %>%
  left_join(
    Count_values_2,
    by = "dat2"
  )
Count_values <- Count_values %>%
  mutate(
    non_responders = as.numeric(non_responders),
    responders     = as.numeric(responders)
  )
#########creating a total column and then getting percentages
Count_values <- Count_values |>
  mutate(row_total = non_responders + responders)
Count_values <- Count_values |>
  mutate(
    non_responder_perc = signif(100 * non_responders / row_total, 2)
  )
# Count_values$Vaccine <- factor(Count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))



###############stats for frquency table#####################
##using fichers exact test


# contingency table
contingency_table <- as.data.frame(Count_values)
contingency_table <- as.matrix(
  Count_values %>%
    select(non_responders, responders) %>%
    mutate(across(everything(), as.numeric))
)
rownames(contingency_table) <- Count_values$dat2
colnames(contingency_table) <- c("Non_responder", "Responder")
freq_stat_test<-fisher.test(contingency_table)

fisher_res <- fisher.test(contingency_table)

p_val <- fisher_res$p.value

p_val_lab <- paste0("p = ", signif(p_val, 2))


stat.test <-decimal(stat.test,p)
#stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))



#stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))


################################plotting the graph##############################################
p5<-ggplot(df_long, aes(x = x_value, y = FRNT50_Value)) +
  geom_quasirandom( aes(fill = group_legend, shape = group_legend),stroke=3,width = 0.2, shape = 21,size = 18,alpha = 0.75,color="black", na.rm = TRUE) +
  # geom_jitter(
  #   aes(fill = group_legend),
  #   width = 0.15,     # controls horizontal spread
  #   height = 0,
  #   shape = 21,
  #   size = 18,
  #   stroke = 1,
  #   alpha = 0.9,
  #   color = "black"
  # )+
  labs(
    title = NULL,
    x = NULL,
    y = bquote(bold("FRNT"[50]*"")), # this subscripts the text in  [50]
    colour=NULL
  ) +
  scale_y_continuous(
    trans = "log10",
    limits = c(1,400000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000),# creates breaks on the graph
    labels = scientific
  )+
  scale_x_discrete(
    labels = x_tick_labs
  )+
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication2() + 
  scale_shape_manual(
    values = c(
      "no prior-infection" = 21,
      "Prior infection (PWoH)" = 21,
      "Prior infection (PWH)" = 24,
      "no Prior infection (PWoH)" = 21,
      "no Prior infection (PWH)" = 24,
      "Other" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "no Prior infection (PWoH)" = "#C38C3C",
      "no Prior infection (PWH)" = "#C38C3C",
      "Prior infection (PWoH)" = "#C33CB6",
      "Prior infection (PWH)" = "#C33CB6",
      "Other" = "grey80"
    )
  ) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 30),
    legend.key.size = unit(0.45, "cm"),
    legend.spacing.x = unit(0.25, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    legend.title = element_blank()
  )+
  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 18)
    ),
    shape = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 18)
    )
  )+
  geom_errorbar(
    data = geom_means,
    aes(x = x_value, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.25,
    size = 4.5,
    color = "gray20"
  )+#this overides the size of the legend circles+
  ###################################Modify the geom_segment call###########################
# Modify the geom_segment call
geom_segment(
  data = geom_segment_data,
  aes(x = x, xend = xend, y = y, yend = yend),
  position = position_dodge(width = 1),
  color = "black", size = 5.5
)+ 
  stat_pvalue_manual(
    stat.test,
    label = "label", 
    tip.length = 0.03,
    bracket.size = 0.9,
    step.increase = 0.07,
    y.position = 5,
    size=14,
    fontface="bold"
    
  )+
  geom_text(
    data = geom_means,
    aes(x = x_value, y = 30000, label = Fold_change_label),
    inherit.aes = FALSE, size = 14, fontface = "bold"
  )


p6<-ggplot(Count_values, aes(x = dat2, y = non_responder_perc, fill =dat2))+
  geom_bar(stat = "identity", color = "black", linewidth = 1.5) +
  scale_fill_manual(values = colours2) +
  guides(fill = "none") + 
  scale_y_continuous(
    limits = c(0, 22)
  ) +
  geom_text(
    #  stat = "count",
    aes(label = paste0(non_responder_perc, "%","(n=",non_responders," )")),
    #aes(label = paste0(after_stat(count), "%")),
    vjust = -0.3,
    size = 16,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders (%)"
  ) +
  theme_Publication2() +
  # theme_minimal() +
  theme(axis.text.x = element_text(size=35,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=35), axis.title = element_text(size = 30,vjust=10))+
  # theme_minimal() +
  # theme(axis.text.x = element_text(size=25,angle = 0, hjust = 0.3),axis.text.y = element_text(size=25), axis.title = element_text(size = 25))+  # Set axis titles to 14pt
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = p_val_lab,
    hjust = 2.1,
    vjust = 1.5,
    size = 14,fontface="bold"
  )


p5 / p6 + plot_layout(heights = c(4, 1.5))


#saving the plots
ggsave(file.path(output_dir, "Figure_S4A.png"),  width = 24, height = 30, dpi = 900, bg = "white")

#####################################VERSION 3a##################################################




##############data preprocessing###########################################
df <- dat %>% select(Vaccine,D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,HIV,cov_19a_i_otherspec_health,shape_group,dat2) # select relevant groups


fvalue<- df%>%filter(months_new !="6months",HIV!="PWH") #this is for changing the months
non_responders<- fvalue%>%filter(fvalue$D614G <= 10) #putting the neutralizers into the non-responders category

#fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)

#fvalue<-df%>%filter(D614G>0)

fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac")) # adding levels to the vaccines so that BNT162b2 appears first

df_long <- fvalue %>%
  pivot_longer(
    cols = D614G,  # Columns to combine
    names_to = "FRNT50_VALUE_TYPE",              # New column for virus types
    values_to = "FRNT50_Value"            # Combined values under one column
  )


## Calculate n values per vaccine
n_values <- df_long %>%            
  group_by(Vaccine) %>%
  summarise(
    n = length(Vaccine)
  )
## Generate x-tick labels
x_tick_labs <- c()
for(i in 1:nrow(n_values)){
  x_tick_labs <- c(x_tick_labs, 
                   paste0(gsub(" \\(", "\n(", n_values$Vaccine[i]), " \n(n =", n_values$n[i], ")"))
}


##FRNT50_VALUE_TYPE="BNT162b2"
# Generate legend labels with text in brackets on a new line
legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis

df_long<- df_long%>% mutate(x_value=ifelse(df_long$dat2=="prior-infection","prior-infection","no prior-infection"))

df_long$x_value <- factor(df_long$x_value, levels = c("no prior-infection","prior-infection"))



################################geom means########################################
geom_means <- df_long %>%
  group_by(Vaccine, x_value) %>%
  summarise(
    Geometric_mean = exp(mean(log(FRNT50_Value))),
    ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
    ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
    .groups = 'drop'  # Avoid warning about grouped data
  )

column <- "x_value"
reference <- "no prior-infection"
# Define reference and compute reciprocal fold changes
geom_means <- geom_means %>%
  group_by(Vaccine) %>%
  mutate(
    Ref_mean = Geometric_mean[!!sym(column) == reference],
    Fold_change_raw = Geometric_mean / Ref_mean,
    Fold_change = if_else(Fold_change_raw < 1, 1 / Fold_change_raw, Fold_change_raw),
    Fold_change_label = ifelse(!!sym(column) == reference,
                               trimws(formatC(Geometric_mean, digits = 3, format = "fg")),
                               paste0(trimws(formatC(Geometric_mean, digits = 3, format = "fg")),
                                      sprintf(" (%.2fx)", Fold_change)))
  ) %>%
  ungroup()
# Define reference group ("HIV -" per vaccine)
# reference <- geom_means %>%
#   filter(Vaccine == "BNT162b2") %>%
#   select(Vaccine, Ref_mean = Geometric_mean)
# 
# # Join and compute fold change
# geom_means_fc <- geom_means %>%
#   left_join(reference, by = "Vaccine") %>%
#   mutate(
#     Fold_change = Geometric_mean / Ref_mean,
#     Fold_change_label = paste0(round(Fold_change, 2), "x")
#   )
# 
# print(geom_means_fc)

# Merge the calculated ymin and ymax back into the original df_long
df_long <- df_long %>%
  left_join(geom_means %>% select(x_value, Vaccine, ymin, ymax), 
            by = c("x_value", "Vaccine"))


## Choose colors
#colours <- c("PLWH" = "#E64600", "HIV -" = "#00A0E6")

########################################GRAPH PLOTTING#####################
# Perform pairwise Wilcoxon tests to determine statistical significance between groups
stat.test <- df_long %>%
  group_by(Vaccine)%>%
  wilcox_test(FRNT50_Value ~ x_value, ref.group = "no prior-infection") 

stat.test <-decimal(stat.test,p)
#stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2)) #created a column that rounds up the P column
# Convert p-values to scientific notation
#stat.test <- stat.test%>%


# ### Add positioning
# stat.test <- stat.test %>%
#   add_xy_position(x = "no prior-infection", dodge = 3, y.trans = log10, step.increase = 0.3)
# stat.test <- stat.test %>%
#   add_xy_position(x = "no prior-infection", dodge = 0.75, y.trans = log10, step.increase = 0.5)
# 

#############################Segment data ###########################################
geom_segment_data <- data.frame(
  x =c((1.11-0.038),(1.11-0.038),(1.11-0.038),(1.11-0.038)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((0.89+0.04),(0.89+0.04),(0.89+0.04),(0.89+0.04)),
  x_value=c("no prior-infection"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)
geom_segment_data_2 <- data.frame(
  x =c((2.11-0.05),(2.11-0.05),(2.1-0.05),(2.1-0.05)), # remmeber to concatenate the graph points[eg. c(0.1,0.2,0.3)]
  xend = c((1.9+0.04),(1.9+0.04),(1.9+0.04),(1.9+0.04)),
  x_value=c("prior-infection"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac")
)

#Set correct factor levels for geom_segment_data
geom_segment_data$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
#geom_segment_data$FRNT50_VALUE_TYPE <- factor(geom_segment$FRNT50_VALUE_TYPE, levels = c("<HIV -", "PLWH"))

#Set correct factor levels for geom_segment_data
geom_segment_data_2$Vaccine <- factor(geom_segment_data$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))


#########################BNT162b2###############################################################
annotation_df <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  Vaccine = "BNT162b2",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")  # specify FRNT50 type
)
#Set correct factor levels for geom_segment_data
annotation_df$Vaccine <- factor(annotation_df$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df$x_value <- factor(annotation_df$x_value, levels =  c("no prior-infection","prior-infection"))
########################Ad26.COV2.S################################################
annotation_df_1 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  Vaccine = "Ad26.COV2.S",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_1$Vaccine <- factor(annotation_df_1$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_1$x_value <- factor(annotation_df_1$x_value, levels =  c("no prior-infection","prior-infection"))
#######################ChAdOx1-S####################################
annotation_df_2 <- data.frame(
  x = c(1, 1.3,2,2.3),                        # x positions for each annotation
  y = c(55000,1,55000,1),                # y positions for each annotation
  Vaccine = "ChAdOx1-S",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_2$Vaccine <- factor(annotation_df_2$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_2$x_value <- factor(annotation_df_2$x_value, levels =  c("no prior-infection","prior-infection"))
########################CoronaVac###############################################################
annotation_df_3 <- data.frame(
  x = c(1, 1.3,2,2.3),                       # x positions for each annotation
  y = c(55000,1,55000,1),               # y positions for each annotation
  Vaccine = "CoronaVac",            # specify vaccine facet (change as needed)
  x_value = c("no prior-infection", "no prior-infection","prior-infection", "prior-infection")
)
#Set correct factor levels for geom_segment_data
annotation_df_3$Vaccine <- factor(annotation_df_3$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
annotation_df_3$x_value <- factor(annotation_df_3$x_value, levels =  c("no prior-infection","prior-infection"))



geom_segment_data <- set_gmt_segment(geom_segment_data, geom_means)
geom_segment_data_2 <- set_gmt_segment(geom_segment_data_2, geom_means)
annotation_df <- set_gmt_annotation(annotation_df, geom_means, df_long)
annotation_df_1 <- set_gmt_annotation(annotation_df_1, geom_means, df_long)
annotation_df_2 <- set_gmt_annotation(annotation_df_2, geom_means, df_long)
annotation_df_3 <- set_gmt_annotation(annotation_df_3, geom_means, df_long)

# Create a combined group variable
df_long <- df_long %>%
  mutate(group_legend = case_when(
    shape_group == "prior_hiv" ~ "Prior infection (PWH)",
    shape_group == "prior_nohiv" ~ "Prior infection (PWoH)",
    shape_group == "no prior_hiv" ~ "no Prior infection (PWH)",
    shape_group == "no prior_nohiv" ~ "no Prior infection (PWoH)",
    x_value == "no prior-infection" ~ "no prior-infection",
    TRUE ~ "Other"
  ))



###############stats for frquency table#####################
##using fichers exact test


# freq_stat_test<-fisher.test(contingency_table)
# 
# fisher_res <- fisher.test(contingency_table)
# 
# p_val <- fisher_res$p.value
# 
# p_val_lab <- paste0("Fisher's exact p = ", signif(p_val, 2))
# 
# 
# stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))
# 


################################plotting the graph##############################################
#stat.test$p_label <- paste0("p = ", signif(stat.test$p2, 2))
stat.test <-decimal(stat.test,p)

ggplot(df_long, aes(x = x_value, y = FRNT50_Value)) +
  geom_quasirandom(
    aes(fill =  group_legend, shape = group_legend),
    width = 0.2, size = 8, alpha = 0.8, stroke = 0.8, color = "black"
  ) +
  # geom_jitter(
  #   aes(fill = dat2, name=NULL),
  #   width = 0.15,     # controls horizontal spread
  #   height = 0,
  #   shape = 21,
  #   size = 8,
  #   stroke = 1,
  #   alpha = 0.9,
  #   color = "black"
  # )+
  facet_wrap(~ Vaccine) +
  labs(
    title = NULL,
    x = "Vaccine and Prior-infection",
    y = bquote(bold("FRNT"[50]*"")), # this subscripts the text in  [50]
    colour=NULL,
    fill = NULL,    # <-- removes fill legend title
    shape = NULL
  ) +
  scale_y_continuous(
    trans = "log10",
    limits = c(1,400000), # sets the graph limit of y axis to a (min,max)
    breaks=c(1,10,100,1000,10000,100000),# creates breaks on the graph
    labels = scientific
  ) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  theme_Publication() +  
  
  scale_shape_manual(
    values = c(
      "no prior-infection" = 21,
      "Prior infection (PWoH)" = 21,
      "Prior infection (PWH)" = 24,
      "no Prior infection (PWoH)" = 21,
      "no Prior infection (PWH)" = 24,
      "Other" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "no Prior infection (PWoH)" = "#C38C3C",
      "no Prior infection (PWH)" = "#C38C3C",
      "Prior infection (PWoH)" = "#C33CB6",
      "Prior infection (PWH)" = "#C33CB6",
      "Other" = "grey80"
    )
  )+
  
  # 
  # 
  # scale_fill_manual(
  #   values = colours2,name=NULL)+
   guides(fill = guide_legend(override.aes = list(size = 12, stroke = 0.5)),
          shape = guide_legend(override.aes = list(size = 12)))+
  geom_errorbar(
    data = geom_means,
    aes(x = x_value, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.37,
    linewidth=1.6,
    size = 1.6,
    color = "gray20"
  )+
  guides(fill = guide_legend(override.aes = list(size = 12, stroke = 0.5)),
         shape = guide_legend(override.aes = list(size = 12)))+
  geom_errorbar(
    data = geom_means,
    aes(x = x_value, y = Geometric_mean, ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.75),
    width = 0.37,
    size = 1.6,
    color = "gray20"
  )+
  guides(  fill = guide_legend(override.aes = list(size = 12, stroke = 0.5)),
           shape = guide_legend(override.aes = list(size = 12))) + #this overides the size of the legend circles+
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
  stat_pvalue_manual(stat.test, label = "label", tip.length = 0.03, 
                     hjust = 0.55, vjust = -0.25,,y.position = 5.2, size=8,  bracket.size = 0.9,
                     fontface="bold")

#saving the plots
ggsave(file.path(output_dir, "Figure_S4B.png"), width = 14.5, height = 13, dpi = 900, bg = "white")

# Count_long <- Count_values %>%
#   pivot_longer(
#     cols = c(prior_infection, no_prior_infection),
#     names_to = "response_status",
#     values_to = "count"
#   )

#####################histogram###############################

###############################frequency plots#############################################################################################

df_long <- df_long %>%
  mutate(
    LOD = 
      ifelse(FRNT50_Value <= 10, "non_responder", "responder")
  )


## Calculate n values per vaccine
count_values <- df_long %>%
  group_by(Vaccine, dat2,LOD,.drop = FALSE) %>%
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
    y_min = 30,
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



############Plotting histogram####################################
#ggplot(count_values, aes(x = dat2, weight = count, fill = response_status))
ggplot(count_values, aes(x = dat2, y = non_responder_perc, fill = dat2))+
  geom_bar(stat = "identity", color = "black", linewidth = 0.8) +
  facet_wrap(~ Vaccine) +
  scale_fill_manual(values = colours2)+
  geom_text(
    aes(label = paste0(non_responder_perc, "%","(n=",non_responder," )")),,
    vjust = -0.3,
    size = 8,
    fontface = "bold"
  ) +
  labs(
    x = NULL,
    y = "Freq. non-responders (%)",
    size=30,
    fill = NULL
  ) +
  theme_Publication() +
  # theme_minimal() +
  theme(axis.text.x = element_text(size=22,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=26), axis.title = element_text(size = 30))+  # Set axis titles to 14pt
  geom_label(
    data = df_annotate,
    aes(x = x, y = y, label =p.label),
    inherit.aes = FALSE,
    hjust = 2,
    vjust = 0.8,
    size = 8,
    fontface = "bold",
    color = "black",
    fill = "white",
    label.size = 0,                 # set to 0 for no border
    label.padding = unit(0.25, "lines")
  )


#saving the plots
ggsave(file.path(output_dir, "Figure_S4C.png"),  width = 13, height = 14, dpi = 900, bg = "white")
