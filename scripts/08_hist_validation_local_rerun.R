
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

  # install and load packages
  list.of.packages <- c(
       "caret",
       "rstudioapi",
       "yaml",
       "terra",
       "sf",
       "ggplot2",
       "dplyr",
       #"tidyr",
       "readr",
       "purrr",
       "tibble",
       "stringr",
       "forcats",
       #  "hrbrthemes",
       "viridis",
       "gridExtra",
       "keras",
       "lwgeom",
       "extrafont",
       "RColorBrewer",
       "pROC",
       "lhs",
       "ROSE",
       "PRROC"
     )
  
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) {
          install.packages(new.packages, dep=TRUE)
        }
invisible(lapply(list.of.packages, library, character.only = TRUE))
    
set.seed(345)
options(scipen=999)
getwd()
##############################################
library(showtext)
showtext_auto()

# Add the Times New Roman font manually
font_add("Times New Roman", 
         regular = "C:/Windows/Fonts/times.ttf", 
         bold = "C:/Windows/Fonts/timesbd.ttf", 
         italic = "C:/Windows/Fonts/timesi.ttf", 
         bolditalic = "C:/Windows/Fonts/timesbi.ttf")

##############################################

# paths from config file
setwd(dirname(getActiveDocumentContext()$path))
data_paths <- yaml.load_file("config.yml")
path_out <- data_paths$output_validation_plots
if(!dir.exists(path_out)) dir.create(path_out, recursive = TRUE)

slopeunits <- read.csv(data_paths$slopeunits_pred_nogeom)
slopeunits_1 <- slopeunits %>% filter(georisk_landslide == 1)
slopeunits_updated <- slopeunits %>% filter(new_georisk_landslide)
rm(slopeunits)

  
hist_ypred <- ggplot(slopeunits_1, aes(x = pred)) +
           geom_histogram(bins = 30, col = "#933164", fill = "#9b2964", closed = "left", aes(y=..count..)) +
           #geom_density() +
           theme_minimal(base_family = "Times New Roman") +
           ggtitle(paste("Predictions for Original LfU Landslides")) +
           xlab("Estimated Susceptibility") +
           ylab("Count") +
           theme(legend.position = "none", 
                             plot.title = element_text(face = "bold", size = 98, hjust = 0.9), 
                             axis.title.x = element_text(vjust=0, size = 95, face = "italic"),
                             axis.title.y = element_text(vjust=2, size = 95, face = "italic"),
                             axis.text = element_text(size = 90),
                             panel.grid.major = element_blank(), 
                             panel.grid.minor = element_blank())
           #annotate("text", x = min(slopeunits_1$pred), y = -0.25, label = paste("Min:", round(min(slopeunits_1$pred), 2)), color = "black", size = 6, family = "Times New Roman")+ 
           #annotate("text", x = mean(slopeunits_1$pred), y = -0.25, label = paste("Mean:", round(mean(slopeunits_1$pred), 2)), color = "black", size = 6, family = "Times New Roman") +
           #annotate("text", x = max(slopeunits_1$pred), y = -0.25, label = paste("Max:", round(max(slopeunits_1$pred), 2)), color = "black", size = 6, family = "Times New Roman") 
print(hist_ypred) 
ggsave(paste0(path_out, "histogram_ypred_Bavaria_small.png"), dpi = 500, width = 12, height = 8, units = "cm")
    
    


hist_ypred_update <- ggplot(slopeunits_updated, aes(x = pred)) +
  geom_histogram(bins = 50, col = "#fbba1f", fill = "#fca108", closed = "left", aes(y=..count..)) +
  #geom_density() +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Predicted Susceptibility for Updated LfU Landslides")) +
  xlab("Predicted Susceptibility") +
  ylab("Count") +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 70, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 64, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 64, face = "italic"),
        axis.text = element_text(size = 60),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))+
  annotate("text", x = min(slopeunits_updated$pred)+0.03, y = -3, label = paste("Min:", round(min(slopeunits_updated$pred), 2)), color = "black", size = 22, family = "Times New Roman")+ 
  annotate("text", x = mean(slopeunits_updated$pred), y = -3, label = paste("Mean:", round(mean(slopeunits_updated$pred), 2)), color = "black", size = 22, family = "Times New Roman") +
  annotate("text", x = max(slopeunits_updated$pred)-0.03, y = -3, label = paste("Max:", round(max(slopeunits_updated$pred), 2)), color = "black", size = 22, family = "Times New Roman") 
print(hist_ypred_update) 
ggsave(paste0(path_out, "histogram_ypred_validation_Bavaria_orange.png"), dpi = 500, width = 12, height = 8, units = "cm")



#######
# boxplots

# function to adjust variable names
prep_features <- function(x) {
  feature <- substr(x, 5, nchar(x))
  feature <- ifelse(grepl("^[0-9]", feature), substr(feature, 3, nchar(feature)), feature)
  feature <- gsub("_", " ", feature)
  
  if(grepl("^soil BR", feature)){
    feature <- gsub("^.{8}", "", feature)
    feature <- gsub("2 Bodenregionen der ueberregionalen Flusslandschaften", "soil: supraregional river landscapes", feature)
    feature <- gsub("3 Bodenregionen der Jungmoraenenlandschaften", "soil: young moraine landscapes", feature)
    feature <- gsub("4 Bodenregionen der Altmoraenenlandschaften", "soil: old moraine landscapes", feature)
    feature <- gsub("5 Bodenregionen der Deckenschotterplatten und Tertiaerhuegellaender im Alpenvorland", "soil: blanket gravel plates and tertiary hills in the Alpine foothills", feature)
    feature <- gsub("6 Bodenregionen der Loess und Sandloesslandschaften", "soil: loess and sandy loess landscapes", feature)
    feature <- gsub("7 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen Sedimentgesteinen im Wechsel mit Loess", "soil: mountain and hilly landscapes with a high proportion of non-metamorphic sedimentary rocks alternating with loess", feature)
    feature <- gsub("8 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen carbonatischen Gesteinen", "soil: mountain and hilly landscapes with a high proportion of non-metamorphic carbonate rocks", feature)
    feature <- gsub("9 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen Sand Schluff Ton und Mergelgesteinen", "soil: mountain and hill countries with a high proportion of non-metamorphic sand silt clay and marl rocks", feature)
    feature <- gsub("10 Bodenregionen der Berg und Huegellaender mit hohem Anteil an Magmatiten und Metamorphiten", "soil: mountain and hill countries with a high proportion of igneous and metamorphic rocks", feature)
    feature <- gsub("11 Bodenregionen der Berg und Huegellaender mit hohem Anteil an Ton und Schluffschiefern", "soil: mountain and hilly countries with a high proportion of clay and silty shales", feature)
    feature <- gsub("12 Bodenregionen der Alpen", "soil: Alps", feature)
    feature <- gsub("Anthropogen ueberpraegte Boeden", "soil: anthropogenically overprinted soils", feature)
    feature <- gsub("Gewaesser", "soil: water", feature)
  } 
  if (grepl("^landcover", feature) & nchar(feature) > 10) {
    feature <- gsub("landcover", "landcover:", feature)
    feature <- substr(feature, 1, nchar(feature) - 5)
    feature <- tolower(feature)  
  }
  feature <- gsub("geological units 6cat LF", "geological units: mixture of unconsolidated and consolidated rocks", feature)
  feature <- gsub("geological units 6cat L", "geological units: unconsolidated rocks", feature)
  feature <- gsub("geological units 6cat F", "geological units: consolidated rocks", feature)
  feature <- gsub("geological units 6cat V", "geological units: variable rocks", feature)
  feature <- gsub("geological units 6cat n", "geological units: unknown", feature)
  feature <- gsub("geological units 6cat W", "geological units: water", feature)
  
  feature <- gsub("geochemical rock type durch Auff U 00FC llung anthropogen ver U 00E4 ndert", "geochemical rock type: anthropogenically modified by filling", feature)
  feature <- gsub("geochemical rock type karbonatisch", "geochemical rock type: carbonate", feature)
  feature <- gsub("geochemical rock type silikatisch karbonatisch", "geochemical rock type: siliceous carbonate", feature)
  feature <- gsub("geochemical rock type silikatisch mit organischen Anteilen", "geochemical rock type: silicate with organic components", feature)
  feature <- gsub("geochemical rock type silikatisch", "geochemical rock type: siliceous", feature)
  feature <- gsub("geochemical rock type sulfatisch", "geochemical rock type: sulphatic", feature)
  feature <- gsub("geochemical rock type halitisch", "geochemical rock type: halitic", feature)
  feature <- gsub("geochemical rock type Gew U 00E4 sser", "geochemical rock type: water", feature)
  feature <- gsub("permeability gering 1E 7 1E 5 ", "permeability: low (1e^-7 - 1e^-5)", feature)
  feature <- gsub("permeability gering 1E 7 1E 5 ", "permeability: low (1e^-7 - 1e^-5)", feature)
  feature <- gsub("permeability gering bis U 00E4 u U 00DF erst gering 1E 5 ", "permeability: low to extremely low (< 1e^-5)", feature)
  feature <- gsub("permeability m U 00E4 U 00DF ig 1E 5 1E 4 ", "permeability: moderate (1e^-5 - 1e^-4)", feature)
  feature <- gsub("permeability m U 00E4 U 00DF ig bis gering 1E 6 1E 4 ", "permeability: moderate to low (1e^-6 - 1e^-4)", feature)
  feature <- gsub("permeability mittel bis m c3 a4 c3 9f ig 1E 5 1E 3 ", "permeability: medium (1e^-4 - 1e^-3)", feature) # correcting minor naming error
  feature <- gsub("permeability mittel bis m U 00E4 U 00DF ig 1E 5 1E 3 ", " permeability: medium to moderate (1e^-5 - 1e^-3)", feature)
  feature <- gsub("permeability sehr gering 1E 9 1E 7 ", "permeability: very low (1e^-9 - 1e^-7)", feature)
  feature <- gsub("permeability stark variabel", "permeability: highly variable", feature)
  feature <- gsub("permeability hoch 1E 3 1E 2 ", "permeability: high (1e^-3 - 1e^-2)", feature)
  feature <- gsub("permeability Gew U 00E4 sser", "permeability: water", feature)
  feature <- gsub("permeability U 00E4 u U 00DF erst gering 1E 9 ", "permeability: extremely low (< 1e^-9)", feature)
  
  return(feature)
}




num_covariates <- c("D01_elevation_mean","D04_slope_mean","D04_slope_sd","E19_permeability_m_U_00E4_U_00DF_ig_bis_gering_1E_6_1E_4_")

box_covariates <- sapply(num_covariates, prep_features)
i = 1

covar <- num_covariates[i]
vec_covar <- as.numeric(slopeunits[[covar]])


mean_0 <- mean(vec_covar[slopeunits$old_new_landslide == 0])
mean_1 <- mean(vec_covar[slopeunits$old_new_landslide == 1])
mean_2 <- mean(vec_covar[slopeunits$old_new_landslide == 2])

violin_plot <- ggplot(slopeunits, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1, alpha = 0.5) 

# add labels, title, colors etc to the plot
violin_plot <- violin_plot +  
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
  ylab(str_to_title(box_covariates[i])) +
  scale_x_discrete(breaks=c("0","1","2"),
                   labels=c("No landslide", "Old landslide", "New landslide")) +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 115, hjust = 0.5), 
        axis.title.x = element_blank(),          
        axis.text.x = element_text(vjust=2, size = 100, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 100, face = "italic"),
        axis.text.y = element_text(size = 90)) +
  scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
  annotate("text", x = 1.45, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 28, family = "Times New Roman")+ 
  annotate("text", x = 2.35, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 28, family = "Times New Roman") +
  annotate("text", x = 3.2, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 28, family = "Times New Roman") 

ggsave(paste0(path_out, "boxplot_validation_small_", covar, ".png"), dpi = 500, width = 16, height = 15, units = "cm")
#print(violin_plot)



i = 2

covar <- num_covariates[i]
vec_covar <- as.numeric(slopeunits[[covar]])


mean_0 <- mean(vec_covar[slopeunits$old_new_landslide == 0])
mean_1 <- mean(vec_covar[slopeunits$old_new_landslide == 1])
mean_2 <- mean(vec_covar[slopeunits$old_new_landslide == 2])

violin_plot <- ggplot(slopeunits, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1, alpha = 0.5) 

# add labels, title, colors etc to the plot
violin_plot <- violin_plot +  
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
  ylab(str_to_title(box_covariates[i])) +
  scale_x_discrete(breaks=c("0","1","2"),
                   labels=c("No landslide", "Old landslide", "New landslide")) +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 115, hjust = 0.5), 
        axis.title.x = element_blank(),          
        axis.text.x = element_text(vjust=2, size = 100, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 100, face = "italic"),
        axis.text.y = element_text(size = 90)) +
  scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
  annotate("text", x = 1.45, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 28, family = "Times New Roman")+ 
  annotate("text", x = 2.4, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 28, family = "Times New Roman") +
  annotate("text", x = 3.32, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 28, family = "Times New Roman") 

ggsave(paste0(path_out, "boxplot_validation_small_", covar, ".png"), dpi = 500, width = 16, height = 15, units = "cm")
#print(violin_plot)





i = 3

covar <- num_covariates[i]
vec_covar <- as.numeric(slopeunits[[covar]])


mean_0 <- mean(vec_covar[slopeunits$old_new_landslide == 0])
mean_1 <- mean(vec_covar[slopeunits$old_new_landslide == 1])
mean_2 <- mean(vec_covar[slopeunits$old_new_landslide == 2])

violin_plot <- ggplot(slopeunits, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1, alpha = 0.5) 

# add labels, title, colors etc to the plot
violin_plot <- violin_plot +  
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
  ylab(str_to_title(box_covariates[i])) +
  scale_x_discrete(breaks=c("0","1","2"),
                   labels=c("No landslide", "Old landslide", "New landslide")) +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 115, hjust = 0.5), 
        axis.title.x = element_blank(),          
        axis.text.x = element_text(vjust=2, size = 100, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 100, face = "italic"),
        axis.text.y = element_text(size = 90)) +
  scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
  annotate("text", x = 1.45, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 28, family = "Times New Roman")+ 
  annotate("text", x = 2.4, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 28, family = "Times New Roman") +
  annotate("text", x = 3.32, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 28, family = "Times New Roman") 

ggsave(paste0(path_out, "boxplot_validation_small_", covar, ".png"), dpi = 500, width = 16, height = 15, units = "cm")
#print(violin_plot)




i = 4

covar <- num_covariates[i]
vec_covar <- as.numeric(slopeunits[[covar]])


mean_0 <- mean(vec_covar[slopeunits$old_new_landslide == 0])
mean_1 <- mean(vec_covar[slopeunits$old_new_landslide == 1])
mean_2 <- mean(vec_covar[slopeunits$old_new_landslide == 2])

violin_plot <- ggplot(slopeunits, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1, alpha = 0.5) 

# add labels, title, colors etc to the plot
violin_plot <- violin_plot +  
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Violin Plot for Permeability: Moderate To Low")) +
  ylab(paste("Coverage of Permeability: Moderate To Low")) +
  scale_x_discrete(breaks=c("0","1","2"),
                   labels=c("No landslide", "Old landslide", "New landslide")) +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 115, hjust = 0.9), 
        axis.title.x = element_blank(),          
        axis.text.x = element_text(vjust=2, size = 100, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 100, face = "italic"),
        axis.text.y = element_text(size = 90)) +
  scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
  annotate("text", x = 1.45, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 28, family = "Times New Roman")+ 
  annotate("text", x = 2.4, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 28, family = "Times New Roman") +
  annotate("text", x = 3.32, y = max(slopeunits[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 28, family = "Times New Roman") 

ggsave(paste0(path_out, "boxplot_validation_small_", covar, ".png"), dpi = 500, width = 16, height = 15, units = "cm")
#print(violin_plot)