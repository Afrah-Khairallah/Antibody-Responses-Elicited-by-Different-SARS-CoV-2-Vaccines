# =============================================================================
# Figure 1A-B - D614G neutralization by vaccine and time since vaccination.
# Plots titers and non-responder frequencies for the two recorded time groups.
# Output:       outputs/figures/Figure_1A.png and Figure_1B.png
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
  #install.packages(ggbeeswarm)
  ## Import packages
  pacman::p_load(ggbeeswarm,psych,tidyr,dplyr, ggplot2, ggthemes, grid, rstatix, ggpubr,vioplot,patchwork)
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
  # Select relevant columns
  dat <- dat %>%
    
    #select(Vaccine, D614G,cov_q18_covid_diagno,cov_18c_whendiagnosis,) %>%
    mutate(Vaccine = if_else(Vaccine == "Pfizer","BNT162b2",
                             if_else(Vaccine == "Sinovac", "CoronaVac",
                                     if_else(Vaccine=="Johnson & Johnson","Ad26.COV2.S",
                                             if_else(Vaccine=="AstraZeneca","ChAdOx1-S",Vaccine)))))
  #######################################functions#############################################
  
  #######################################functions#############################################
  #Theme to generate Publication quality figures 
  theme_Publication <- function(base_size = 14, base_family = "helvetica",face = "bold") {
    theme_foundation(base_size = base_size, base_family = base_family) +
      theme(
        plot.title = element_text(face = "bold", size = rel(2.2), hjust = 0.5,vjust = 5),
        text = element_text(face = "bold", colour = "black"),
        panel.background = element_rect(fill = "white",colour = NA),
        plot.background = element_rect(fill = "white",colour = NA),
        panel.border = element_rect(colour = NA),
        axis.title = element_text(face = "bold", size = rel(2)),
        axis.title.y = element_text(size=50,face="bold",angle = 90, vjust = 2),
        axis.title.x = element_text(size=50,vjust = -0.5),
        axis.text.x = element_text(size=35,face = "bold",angle = 0,vjust = 1,hjust = 0.5,colour = "black"),
        axis.text.y = element_text(size=45,face = "bold",colour = "black"),
        axis.line = element_line(colour = "black",size=1.8),
        axis.ticks = element_line(size=1.3),
        axis.text = element_text(size = 35, face = "bold",colour = "black"),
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
  
  decimal <- function(data, column) {
    data <- data %>%
      mutate(
        label = paste0("p = ", formatC(round({{ column }} + 1e-10, 2), format = "f", digits = 2))
      )
    return(data)
  }
  
  # Geom <- function(data, column) {
  #   data <- data %>%
  #     mutate(
  #       label = paste0("p = ", sprintf("%.2f", {{ column }}))
  #     )
  #   return(data)
  # }
  
  ####################################################################################################
  ## Choose what legend label you want this positive value displayed as e.g. "PLWH"
  legend_lab <- "Yes"
  
  # Add an empty column using mutate
  dat <- dat %>%  mutate(highlighted = NA) 
  
  # Creates a new column 'new_column' filled with NA values
  dat$highlighted<- ifelse(dat$cov_q18_covid_diagno == "Yes"& dat$cov_18c_whendiagnosis=="Before Vaccination","yes","no")
  # Replace NA values in the "highlight" column with "Normal"
  dat <- dat %>%
    mutate(highlighted = ifelse(is.na(highlighted), "no", highlighted))
  #create new column for result
  dat <- dat %>%  mutate(highlight = highlighted) 
  
  #create a new column to store the vaccine and the yes condition
  dat<-dat%>%
    mutate(dat2=ifelse(dat$highlight=="no",dat$Vaccine,"prior-infection"))
  #create a new column months which combines the <3months and >3months 
  
  dat$months_new <- ifelse(dat$months == "<3months", "<3months", ">3months")
  
  
  
  
  #########################lESS 3MONTHS######################################################
  
  ############################################selecting relevant columns###########################################
  df <- dat %>% select(Vaccine, D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,dat2)
  
  fvalue<- df%>%filter(df$months_new =="<3months")
  #fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)
  
  #fvalue<-df%>%filter(D614G>0)
  #######level
  fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
  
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
  x_tick_labs_2 <- gsub(" \\(", "\n(", n_values$Vaccine)
  
  ################################geom means########################################
  geom_means <- df_long %>%
    group_by(FRNT50_VALUE_TYPE, Vaccine) %>%
    summarise(
      Geometric_mean = exp(mean(log(FRNT50_Value))),
      ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
      ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
      .groups = 'drop'  # Avoid warning about grouped data
    )
  
  column <- "Vaccine"
  reference <- "BNT162b2"
  
  
  
  # Define reference and compute reciprocal fold changes
  geom_means <- geom_means %>%
    group_by(FRNT50_VALUE_TYPE) %>%
    mutate(
      Ref_mean = Geometric_mean[!!sym(column) == reference],
      Fold_change_raw = Geometric_mean / Ref_mean,
      Fold_change = ifelse(Fold_change_raw < 1, 1/Fold_change_raw, Fold_change_raw),
      Fold_change_label = ifelse(!!sym(column) == reference,
                                 paste0(round(Geometric_mean,0)),
                                 paste0(round(Geometric_mean,0)," (",round(Fold_change,2),"x)"))
    ) %>%
    ungroup()
  
  
  #ymax back into the original df_long
  df_long <- df_long %>%
    left_join(geom_means %>% select(FRNT50_VALUE_TYPE, Vaccine, ymin, ymax), 
              by = c("FRNT50_VALUE_TYPE", "Vaccine"))
  
  
  ## Choose colors
  colours <- c("BNT162b2"="#4355BC",
               "Ad26.COV2.S" = "#4DB291",
               "ChAdOx1-S" = "#B24D6E", 
               "CoronaVac"="#BCAA43",
               "prior-infection"="red")
  ## Choose colors
  colours2 <- c(
               "BNT162b2"="#4355BC",
               "Ad26.COV2.S" = "#4DB291",
               "ChAdOx1-S" = "#B24D6E", 
               "CoronaVac"="#BCAA43")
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
    group_by(Vaccine, .drop = FALSE) %>%
    summarise(
      non_responders = length(Vaccine),
      .groups = "drop"
    )
  ## Calculate n values per vaccine
  Count_values_2 <- f2 %>%
    group_by(Vaccine, .drop = FALSE) %>%
    summarise(
      responders = length(Vaccine),
      .groups = "drop"
    )
  
  Count_values <- Count_values %>%
    left_join(
      Count_values_2,
      by = "Vaccine"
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
  Count_values$Vaccine <- factor(Count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
  
  ###############stats for frquency table#####################
  ##using fichers exact test
  
  
  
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
    
  ########################################GRAPH PLOTTING#####################
  ## Significance
  stat.test <- df_long %>%
  group_by(FRNT50_VALUE_TYPE) %>%
  wilcox_test(
    FRNT50_Value ~ Vaccine,
    ref.group = "BNT162b2",
    paired = FALSE,
    p.adjust.method = "holm"
  )
  #stat.test <- df_long %>%
    #group_by(FRNT50_VALUE_TYPE)%>%
    #wilcox_test(FRNT50_Value ~ Vaccine, ref.group = "BNT162b2") 
  
  # Convert p-values to scientific notation
  #stat.test <- stat.test %>%
  #stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2))
  decimal(stat.test,p)
  
  
  #created a column that rounds up the P column
  
  ### Add positioning
  stat.test <- stat.test %>%
    add_xy_position(x = "Vaccine", dodge = 3, y.trans = log10, step.increase = 0.3)
  stat.test <- stat.test %>%
    mutate(stars = case_when(
      p <= 0.001  ~ "***",   # Highly significant
      p <= 0.01   ~ "**",    # Significant
      p <= 0.05   ~ "*",     # Marginally significant
      TRUE        ~ "ns"     # Not significant
    ))
  
  
  
  
  
  ######################
  stat_test_dataframe<-  data.frame(stat.test)
  
  
  stat_test_data3 <- stat_test_dataframe %>%
    filter(FRNT50_VALUE_TYPE == "D614G")
  
  # Specify a condition for filtering
  # geom_segment(
  #  data = geom_means,
  
  geom_segment_data <- data.frame(
    x =c(1.1,
         (1.11+1),
         (1.11+2),
         (1.09+3)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
    xend = c(0.89,(0.89+1),(0.89+2),(0.88+3)),
    y =  c(430 , 152, 130,93.5),    # Ensure this is of the same length as x
    yend =  c(430, 152, 130,93.5),
    FRNT50_VALUE_TYPE=c("D614G"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S",
                                                   "CoronaVac")
  )
  
  #Ensure this is of the same length as xend
  ##FRNT50_VALUE_TYPE="BNT162b2"
  ##)
  # Generate legend labels with text in brackets on a new line
  legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis
  
  stat_test_data3<-decimal(stat_test_data3,p)
  
  
  #stat_test_data3$p <- paste0("p = ", decimal(stat_test_data3,p))
  
  
  
  #stat_test_data3$p_label <- paste0("p = ", signif( stat_test_data3$p2, 2))
  
  # Create the faceted scatter plot
  p1<-ggplot(df_long, aes(x = Vaccine, y = FRNT50_Value)) +
    # Main layer with all points from df_long
    geom_jitter(
      aes(fill = dat2,name = NULL, shape = Vaccine),
      width = 0.2,     # controls horizontal spread
      #height = 0,
      size = 8,
      stroke = 3,
      alpha = 0.75,
      color = "black", na.rm = TRUE
    )+
    scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
    # geom_quasirandom(aes(fill=dat2),width = 0.2, shape = 21,size = 14,alpha = 0.75, na.rm = TRUE) +
    labs(
      title = NULL,
      x = NULL,
      y = bquote(bold("FRNT") [bold(50)] * ""),
      fill=NULL
      
    ) +
    scale_y_continuous(
      trans = "log10",
      breaks=c(1,10,100,1000,10000,100000),
      labels = scientific,
    ) +
    scale_x_discrete(labels = x_tick_labs)+
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    theme_Publication() +
    geom_errorbar(
      data = geom_means,
      aes(x = Vaccine, y = Geometric_mean, ymin = ymin, ymax = ymax),
      position = position_dodge(width = 0.75),
      width = 0.35,
      size = 4.5,
      color = "gray20"
    )+
    # Modify the geom_segment call
    geom_segment(
      data = geom_segment_data,
      aes(x = x, xend = xend, y = y, yend = yend),
      position = position_dodge(width = 0.75),
      color = "black", size = 5.5
    )+
    # Fill colours
    scale_fill_manual(values=colours, 
                      breaks=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac","prior-infection"),
                      labels=legend_labels) +
    scale_colour_manual(values=colours,
                        breaks = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac", "prior-infection"),
                        labels = legend_labels)+
    stat_pvalue_manual(
      stat_test_data3,
      label = "label",
      tip.length = 0.03,
      bracket.size = 0.9,
      step.increase = 0.07,
      y.position = 5,
      size=14,
      fontface="bold"
      
    )+
    annotate("text", x = c(1,2,3,4), y = c(30000,30000,30000,30000) , 
             label = paste(c("430","  152 (2.83x)","  130 (3.32x)","  93.5 (4.6x)")),size=14,fontface="bold")
  
  
  p3<-ggplot(df_long, aes(x = Vaccine, y = FRNT50_Value)) +
    # Main layer with all points from df_long
    # geom_jitter(
    #   aes(fill = dat2),
    #   width = 0.15,     # controls horizontal spread
    #   height = 0,
    #   shape = 21,
    #   size = 18,
    #   stroke = 1,
    #   alpha = 0.9,
    #   color = "black"
    # )+
    geom_quasirandom(aes(fill=dat2, shape = Vaccine),width = 0.2,size = 18, stroke = 3.0,alpha = 0.75, na.rm = TRUE) +
    labs(
      title = NULL,
      x = NULL,
      y = bquote(bold("\nFRNT") [bold(50)] * ""),
      fill=NULL
      
    ) +
    scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
    scale_y_continuous(
      trans = "log10",
      breaks=c(1,10,100,1000,10000,100000),
      labels = scientific,
    ) +
    guides(fill = "none") +
    scale_x_discrete(labels = x_tick_labs)+
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    theme_Publication() +
    geom_errorbar(
      data = geom_means,
      aes(x = Vaccine, y = Geometric_mean, ymin = ymin, ymax = ymax),
      position = position_dodge(width = 0.75),
      width = 0.35,
      size = 4.5,
      color = "gray20"
    )+
    # Modify the geom_segment call
    geom_segment(
      data = geom_segment_data,
      aes(x = x, xend = xend, y = y, yend = yend),
      position = position_dodge(width = 0.75),
      color = "black", size = 5.5
    )+
    # Fill colours
    scale_fill_manual(values=colours, 
                      breaks=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac","prior-infection"),
                      labels=legend_labels) +
    scale_colour_manual(values=colours,
                        breaks = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac", "prior-infection"),
                        labels = legend_labels)+
    stat_pvalue_manual(
      stat_test_data3,
      label = "label",
      tip.length = 0.03,
      bracket.size = 0.9,
      step.increase = 0.07,
      y.position = 5,
      size=14,
      fontface="bold"
      
    )+
    annotate("text", x = c(1,2,3,4), y = c(30000,30000,30000,30000) , 
             label = paste(c("430","  152 (2.83x)","  130 (3.32x)","  93.5 (4.6x)")),size=14,fontface="bold")
  
  
  
  #####################histogram###############################
  p2<-ggplot(Count_values, aes(x = Vaccine, y = non_responder_perc, fill =Vaccine)) +
    geom_bar(stat = "identity", color = "black", linewidth = 1.5) +
    scale_fill_manual(values = colours) +
    guides(fill = "none") +
    scale_y_continuous(
      limits = c(0, 22)
    ) +
    scale_x_discrete(labels = x_tick_labs_2)+
    geom_text(
      #  stat = "count",
      aes(label = paste0(non_responder_perc, "%","(n=",non_responders," )")),
      #aes(label = paste0(after_stat(count), "%")),
      vjust = -0.3,
      size = 16,
      fontface = "bold"
    )+
    labs(
      x = NULL,
      y = "Freq. non-responders"
    ) +
    theme_Publication() +
    theme(axis.text.x = element_text(size=35,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=45), axis.title = element_text(size = 40))+
    # theme_minimal() +
    # theme(axis.text.x = element_text(size=25,angle = 0, hjust = 0.3),axis.text.y = element_text(size=25), axis.title = element_text(size = 25))+  # Set axis titles to 14pt
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = p_val_lab,
      hjust = 1.1,
      vjust = 1.5,
      size = 14,fontface="bold"
    )
  
  p3 / p2 + plot_layout(heights = c(4, 1.5))
  
  #p3/p2 + plot_layout(heights = c(4, 1.5))
  
  ## Save plot
  ggsave(file.path(output_dir, "Figure_1A.png"), width = 26, height = 27, dpi = 900, bg = "white")
  
  
  
  ################GREATER THAN 3 MONTHS#######################################################
  
  ############################################selecting relevant columns###########################################
  df <- dat %>% select(Vaccine, D614G,months_new,cov_q18_covid_diagno,cov_18c_whendiagnosis,dat2)
  
  fvalue<- df%>%filter(df$months_new ==">3months")
  #fvalue_2<-fvalue%>%filter(fvalue$highlighted>0)
  
  #fvalue<-df%>%filter(D614G>0)
  #######level
  fvalue$Vaccine <- factor(fvalue$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
  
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
  
  
  ################################geom means########################################
  geom_means <- df_long %>%
    group_by(FRNT50_VALUE_TYPE, Vaccine) %>%
    summarise(
      Geometric_mean = exp(mean(log(FRNT50_Value))),
      ymin = exp(mean(log(FRNT50_Value)) - sd(log(FRNT50_Value))),
      ymax = exp(mean(log(FRNT50_Value)) + sd(log(FRNT50_Value))),
      .groups = 'drop'  # Avoid warning about grouped data
    )
  column <- "Vaccine"
  reference <- "BNT162b2"
  # Define reference and compute reciprocal fold changes
  geom_means <- geom_means %>%
    group_by(FRNT50_VALUE_TYPE) %>%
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
    left_join(geom_means %>% select(FRNT50_VALUE_TYPE, Vaccine, ymin, ymax), 
              by = c("FRNT50_VALUE_TYPE", "Vaccine"))
  
  
  ## Choose colors
  colours <- c("BNT162b2"="#4355BC",
               "Ad26.COV2.S" = "#4DB291",
               "ChAdOx1-S" = "#B24D6E", 
               "CoronaVac"="#BCAA43",
               "prior-infection"="red")
  ########################################GRAPH PLOTTING#####################
  ## Significance
  stat.test <- df_long %>%
    group_by(FRNT50_VALUE_TYPE)%>%
    wilcox_test(FRNT50_Value ~ Vaccine, ref.group = "BNT162b2") 
  
  # Convert p-values to scientific notation
  #stat.test <- stat.test %>%
  
  
  stat.test<-decimal(stat.test,p)
  #stat.test <- stat.test%>% mutate(p2= round(p,2),label=paste0("p -",nsmall=2)) #created a column that rounds up the P column
  
  ### Add positioning
  stat.test <- stat.test %>%
    add_xy_position(x = "Vaccine", dodge = 3, y.trans = log10, step.increase = 0.3)
  stat.test <- stat.test %>%
    mutate(stars = case_when(
      p <= 0.001  ~ "***",   # Highly significant
      p <= 0.01   ~ "**",    # Significant
      p <= 0.05   ~ "*",     # Marginally significant
      TRUE        ~ "ns"     # Not significant
    ))
  
  
  # Perform pairwise Wilcoxon tests to determine statistical significance between groups
  #stat_test <- df_long %>%
  # group_by(Vaccine) %>%
  # wilcox_test(FRNT50_Value ~ FRNT50_VALUE_TYPE) %>%
  # adjust_pvalue(method = "bonferroni") %>%
  # add_significance()
  
  # Add y.position column for plotting p-values
  # Set the y.position manually for each comparison
  # Adjust the values depending on your data range
  #stat_test <- stat_test %>%
  # mutate(y.position = case_when(
  #  Vaccine == "ChAdOx1-S" ~ 1000,  # Adjust this value to a suitable y-axis position
  # Vaccine == "BNT162b2" ~ 1000,       # Adjust this value to a suitable y-axis position
  #TRUE ~ 1000                       # Default value, adjust as needed
  #))
  ######################
  stat_test_dataframe<-  data.frame(stat.test)
  
  
  stat_test_data3 <- stat_test_dataframe %>%
    filter(FRNT50_VALUE_TYPE == "D614G")
  
  # Specify a condition for filtering
  # geom_segment(
  #  data = geom_means,
  
  geom_segment_data <- data.frame(
    x =c(1.1,
         (1.11+1),
         (1.11+2),
         (1.09+3)), # remember to concatenate the graph points[eg. c(0.1,0.2,0.3)]
    xend = c(0.89,(0.89+1),(0.89+2),(0.88+3)),
    y =  c(85.7  , 190, 149,151),    # Ensure this is of the same length as x
    yend =  c(85.7 , 190, 149,151),
    FRNT50_VALUE_TYPE=c("D614G"), Vaccine=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S",
                                                   "CoronaVac")
  )
  
  #Ensure this is of the same length as xend
  ##FRNT50_VALUE_TYPE="BNT162b2"
  ##)
  # Generate legend labels with text in brackets on a new line
  legend_labels <- gsub(" \\(", "\n(", names(colours))  # Add newline before opening parenthesis
  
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
    group_by(Vaccine, .drop = FALSE) %>%
    summarise(
      non_responders = length(Vaccine),
      .groups = "drop"
    )
  ## Calculate n values per vaccine
  Count_values_2 <- f2 %>%
    group_by(Vaccine, .drop = FALSE) %>%
    summarise(
      responders = length(Vaccine),
      .groups = "drop"
    )
  
  Count_values <- Count_values %>%
    left_join(
      Count_values_2,
      by = "Vaccine"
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
  
  Count_values$Vaccine <- factor(Count_values$Vaccine, levels = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac"))
  
  ###############stats for frquency table#####################
  ##using fichers exact test
  
  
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
  stat_test_data3<-decimal(stat_test_data3,p)
  
  
  # Create the faceted scatter plot
  p4<-ggplot(df_long, aes(x = Vaccine, y = FRNT50_Value)) +
    # Main layer with all points from df_long
    geom_quasirandom(aes(fill=dat2, shape = Vaccine),width = 0.2,size = 14, stroke = 3.0,alpha = 0.75, na.rm = TRUE) +
    labs(
      title = NULL,
      x = NULL,
      y = bquote(bold("FRNT") [bold(50)] * ""),
      fill=NULL
      
    ) +
    scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
    scale_y_continuous(
      trans = "log10",
      breaks=c(1,10,100,1000,10000,100000),
      labels = scientific,
    ) +
    scale_x_discrete(labels = x_tick_labs)+
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    theme_Publication() +
    geom_errorbar(
      data = geom_means,
      aes(x = Vaccine, y = Geometric_mean, ymin = ymin, ymax = ymax),
      position = position_dodge(width = 0.75),
      width = 0.35,
      size = 4.5,
      color = "gray20"
    )+
    # Modify the geom_segment call
    geom_segment(
      data = geom_segment_data,
      aes(x = x, xend = xend, y = y, yend = yend),
      position = position_dodge(width = 0.75),
      color = "black", size = 5.5
    )+
    # Fill colours
    scale_fill_manual(values=colours, 
                      breaks=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac","prior-infection"),
                      labels=legend_labels) +
    scale_colour_manual(values=colours,
                        breaks = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac", "prior-infection"),
                        labels = legend_labels)+
    stat_pvalue_manual(
      stat_test_data3,
      label = "label",
      tip.length = 0.03,
      bracket.size = 0.9,
      step.increase = 0.07,
      y.position = 5,
      size=14,
      fontface="bold"
      
    )+
    annotate("text", x = c(1,2,3,4), y = c(30000,30000,30000,30000) , 
             label = paste(c("85.7","  190 (2.21x)","  149 (1.74x)","  151 (1.76x)")),size=14,fontface="bold")
  
  
  
  p6<-ggplot(df_long, aes(x = Vaccine, y = FRNT50_Value)) +
    # Main layer with all points from df_long
    # geom_jitter(
    #   aes(fill = dat2),
    #   width = 0.15,     # controls horizontal spread
    #   height = 0,
    #   shape = 21,
    #   size = 18,
    #   stroke = 1,
    #   alpha = 0.9,
    #   color = "black"
    # )+
    geom_quasirandom(aes(fill=dat2, shape = Vaccine),width = 0.2,size = 18, stroke = 3.0,alpha = 0.75, na.rm = TRUE) +
    labs(
      title = NULL,
      x = NULL,
      y = bquote(bold("FRNT") [bold(50)] * ""),
      fill=NULL
      
    ) +
    scale_shape_manual(values = c("BNT162b2" = 21, "Ad26.COV2.S" = 24, "ChAdOx1-S" = 22, "CoronaVac" = 23), guide = "none") +
    scale_y_continuous(
      trans = "log10",
      breaks=c(1,10,100,1000,10000,100000),
      labels = scientific,
    ) +
    guides(fill = "none") +
    scale_x_discrete(labels = x_tick_labs)+
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    theme_Publication() +
    geom_errorbar(
      data = geom_means,
      aes(x = Vaccine, y = Geometric_mean, ymin = ymin, ymax = ymax),
      position = position_dodge(width = 0.75),
      width = 0.35,
      size = 4.5,
      color = "gray20"
    )+
    # Modify the geom_segment call
    geom_segment(
      data = geom_segment_data,
      aes(x = x, xend = xend, y = y, yend = yend),
      position = position_dodge(width = 0.75),
      color = "black", size = 5.5
    )+
    # Fill colours
    scale_fill_manual(values=colours, 
                      breaks=c("BNT162b2","Ad26.COV2.S","ChAdOx1-S","CoronaVac","prior-infection"),
                      labels=legend_labels) +
    scale_colour_manual(values=colours,
                        breaks = c("BNT162b2", "Ad26.COV2.S", "ChAdOx1-S", "CoronaVac", "prior-infection"),
                        labels = legend_labels)+
    stat_pvalue_manual(
      stat_test_data3,
      label = "label",
      tip.length = 0.03,
      bracket.size = 0.9,
      step.increase = 0.07,
      y.position = 5,
      size=14,
      fontface="bold"
      
    )+
    annotate("text", x = c(1,2,3,4), y = c(30000,30000,30000,30000) , 
             label = paste(c("85.7","  190 (2.21x)","  149 (1.74x)","  151 (1.76x)")),size=14,fontface="bold")
  
  p5<-ggplot(Count_values, aes(x = Vaccine, y = non_responder_perc, fill =Vaccine)) +
    # geom_bar(stat = "identity") +
    geom_bar(stat = "identity", color = "black", linewidth = 1.5) +
    scale_fill_manual(values = colours) +
    guides(fill = "none") + 
    scale_y_continuous(
      limits = c(0, 22)
    ) +
    scale_x_discrete(labels = x_tick_labs_2)+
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
      y = "Freq. non-responders"
    ) +
    theme_Publication() +
    # theme_minimal() +
    theme(axis.text.x = element_text(size=35,angle = 0, hjust = 0.3,face="bold"),axis.text.y = element_text(size=45), axis.title = element_text(size = 35))+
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
  
  p6/p5 + plot_layout(heights = c(4, 1.5))
  
  
   
  
  ## Save plot
  ggsave(file.path(output_dir, "Figure_1B.png"), width = 26, height = 27, dpi = 900, bg = "white")
  #################
