
##########   MERGE AND CLEAN SLOPEUNITS WITH COVARIATES   ##################

############################################################################
##########   LAST CHANGES:        29.05.2024                 ###############
##########   EDITOR:              Veronika Buchauer          ###############
############################################################################
##########   A)  SETUP    ##################################################
#########################################################################{{{

rm(list = ls())

# clear the PROJ_LIB from env_variables before doing library(rgdal)
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# install and load packages
list.of.packages <- c(
  "rstudioapi",
  "yaml",
  "terra",
  "sf",
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "purrr",
  "tibble",
  "stringr",
  "forcats",
  "units",
  "whitebox", 
  "stars",
  "starsExtra",
  "gdalUtilities",
  "exactextractr",
  "reshape2",
  "tictoc",
  "XML",
  "ggcorrplot",
  #  "hrbrthemes",
  "viridis",
  "grid",
  "gridExtra", 
  "spdep",
  "lwgeom",
  "extrafont"
)

new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]

if(length(new.packages)) {
  install.packages(new.packages, dep=TRUE)
}
invisible(lapply(list.of.packages, library, character.only = TRUE))


# set seed
set.seed(345)

# prevents scientific notation in strings
options(scipen=999)

getwd()

# once load fonts for plots
font_import(prompt = FALSE)
loadfonts(device = "win")
fonts()


#########################################################################}}}
##########   B)  Import, clean, merge GPKG from single admin districts #####
#########################################################################{{{

# set paths 
setwd(dirname(getActiveDocumentContext()$path))
data_paths <- yaml.load_file("config.yml")
current_directory <- paste0(getwd(),'/')
path_slopeunits_cov <- paste0(data_paths$data_drive, data_paths$slopeunits_with_covariates)
path_alkis <- data_paths$alkis_boundaries_prep


path_out <- paste0(data_paths$data_drive, data_paths$output_ML_models)
path_tmp <- paste0(data_paths$data_drive, data_paths$output_ML_models_tmp)

# import shapes of Bavaria and Regierungsbezirke
alkis_regierungsbezirke <- st_read(path_alkis, layer = "alkis_regierungsbezirke")

alkis_bayern <- st_read(path_alkis, layer = "alkis_bayern")
alkis_bayern <- alkis_bayern[, !grepl("pop|age|youth|income", names(alkis_bayern))]


#-----
area_of_interest <- "Niederbayern"
slopeunits_Niederbayern <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Oberbayern"
slopeunits_Oberbayern <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Schwaben"
slopeunits_Schwaben <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Oberpfalz"
slopeunits_Oberpfalz <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Oberfranken"
slopeunits_Oberfranken <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Mittelfranken"
slopeunits_Mittelfranken <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))

area_of_interest <- "Unterfranken"
slopeunits_Unterfranken <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))
#-----
if(!file.exists(paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria.gpkg"))){
  
  # loop the cleaning of NAs over all AOIs and merge them together
  aois <- c("Oberfranken", "Unterfranken", "Mittelfranken", "Schwaben", "Oberbayern", "Oberpfalz", "Niederbayern")


  # Create an empty data frame with the desired number of variables
  slopeunits_empty <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_Mittelfranken.gpkg"))
  slopeunits <- slopeunits_empty[0, ]


  for(area_of_interest in aois){
    # import slopeunits and aoi
    slopeunits_aoi <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))
    aoi_geom <- alkis_regierungsbezirke[alkis_regierungsbezirke$bezirkname == area_of_interest, !grepl("pop|age|youth|income", names(alkis_regierungsbezirke))][1,]
  
  
    # Schwaben, Oberfranken and Unterfranken dont have variable E21_soil_BGL_13_2_Abbauflaechen_..., because no polygon has this soil type
    # set this variable as NA in those 3 districts to have same variables in all districts for cbind
    if(area_of_interest %in% c("Schwaben", "Unterfranken", "Oberfranken")) {
      slopeunits_aoi <- slopeunits_aoi %>% mutate(E21_soil_BGL_13_2_Abbauflaechen_der_Massenrohstoffe_einschlie_c3_9f_lich_rekultivierter_Flaechen = 0)
      # rearrange the columns 
      slopeunits_aoi <- slopeunits_aoi[, names(slopeunits)]
    }
    
    # discard slopeunits that are outside the district border and have NAs due to smaller covariate maps than the DEM
    # slopeunits that are outside district border
    slopeunits_outside <- st_difference(slopeunits_aoi, st_union(aoi_geom))
    # filter for missings in covariates (except for E24_precipitation)
    slopeunits_NA <- slopeunits_outside %>% filter(rowSums(is.na(select(., matches("[D][0-9]{2}")))) > 0 |
                                                     rowSums(is.na(select(., matches("E18|E19|E20|E21|E22|E23")))) > 0 )
    slopeunits_aoi <- slopeunits_aoi %>% filter(!(SU_ID %in% slopeunits_NA$SU_ID))
    
    # handle missings of E24_precipitation within the border, try to fill them with mean value of neighbors because values do not vary greatly between the neighbours
    # Step 1: Identify neighboring polygons
    nb_spdep <- poly2nb(slopeunits_aoi, queen = TRUE)  # Define neighbors based on queen contiguity
    listw <- nb2listw(nb_spdep, style = "W", zero.policy = TRUE)  # Convert to listw object
    
    # use a for loop for polygons where neighbors are also NAs, iteratively fill up 
    while(anyNA(slopeunits_aoi$E24_precipitation_mean)){
      # Step 2: Calculate mean precipitation value of neighboring polygons
      mean_precip <- sapply(1:length(nb_spdep), function(i) {
        if(is.na(slopeunits_aoi$E24_precipitation_mean[i])) {
          neighbors <- listw$neighbours[[i]]
          if(length(neighbors) >0){
            weights <- listw$weights[[i]]
            values <- slopeunits_aoi$E24_precipitation_mean[neighbors]
            if(all(is.na(values))) {
              NA # assign NA if all neighboring values are NA
            } else {
              sum(weights * values, na.rm = TRUE) / sum(weights[!is.na(values)])
            }
          } else {
            NA # assign NA if slopeunit has no neighbors
          }
        } else {
          slopeunits_aoi$E24_precipitation_mean[i]
        }
      })
      
      # Step 3: Assign calculated mean precipitation value to missing values in the target polygon
      slopeunits_aoi$E24_precipitation_mean <-  mean_precip
    }
    
    # handle missings of E25_rainfall_erosivity within the border, try to fill them with mean value of neighbors because values do not vary greatly between the neighbours
    # Step 1: Use neighboring polygons calculated above
    # use a for loop for polygons where neighbors are also NAs, iteratively fill up 
    while(anyNA(slopeunits_aoi$E25_rainfall_erosivity_mean)){
      # Step 2: Calculate mean precipitation value of neighboring polygons
      mean_precip <- sapply(1:length(nb_spdep), function(i) {
        if(is.na(slopeunits_aoi$E25_rainfall_erosivity_mean[i])) {
          neighbors <- listw$neighbours[[i]]
          if(length(neighbors) >0){
            weights <- listw$weights[[i]]
            values <- slopeunits_aoi$E25_rainfall_erosivity_mean[neighbors]
            if(all(is.na(values))) {
              NA # assign NA if all neighboring values are NA
            } else {
              sum(weights * values, na.rm = TRUE) / sum(weights[!is.na(values)])
            }
          } else {
            NA # assign NA if slopeunit has no neighbors
          }
        } else {
          slopeunits_aoi$E25_rainfall_erosivity_mean[i]
        }
      })
      
      # Step 3: Assign calculated mean precipitation value to missing values in the target polygon
      slopeunits_aoi$E25_rainfall_erosivity_mean <-  mean_precip
    }
    
    # see which variables still have missings, only show columns with missing values
    missing_summary <- sapply(select(slopeunits_aoi, -c(3:38)), function(x) any(is.na(x)))
    columns_with_missing <- colnames(select(slopeunits_aoi, -c(3:38)))[missing_summary]
    if(length(columns_with_missing)) {
      stop("there are ", length(columns_with_missing), " variables with missing values. They are: \n",
           columns_with_missing, "\n Please handle missings in data preparation.")
    } else {
      cat("no covariates with missings \n")
    }
    
    slopeunits <- rbind(slopeunits, slopeunits_aoi)
  }
  
  ## clean slopeunits ID
  slopeunits$SU_ID <- gsub("^[0-9]{2}", "", slopeunits$SU_ID)
  
  # Only keep variables that are not always 0 or NA
  is_not_always_zero_or_na <- function(column) {
    if(is.numeric(column)) {
      return(any(!is.na(column) & column != 0))
    } else {
      return(any(!is.na(column)))
    }
  }
  slopeunits <- slopeunits[, sapply(slopeunits, is_not_always_zero_or_na)]
  
  # see which variables dont variate, subset to keep columns with non-zero standard deviation
  numeric_cols <- sapply(slopeunits, is.numeric)
  numeric_data <- as.data.frame(slopeunits)[, numeric_cols]
  sd_columns <- sapply(numeric_data, sd, na.rm = TRUE)
  cols_no_variation <- names(sd_columns)[sd_columns == 0]
  slopeunits <- slopeunits[, !(names(slopeunits) %in% cols_no_variation)]
  

  # build a variable if slopeunit contains a to be modelled landslide of type: 
  # Earth flow; Flow; Flow slide, slope type debris flow; Complex landslide; Creep; Debris Flow; Rotational landslide; Slide; Sagging; Translational landslide
  slopeunits_subset <- subset(as.data.frame(slopeunits), select = c(Earth_flow, Flow_general, Flow_uncertain, Flow_slide_slope_type_debris_flow, Complex_landslide, Creep, Debris_Flow, Rotational_landslide, Slide_general, Slide_uncertain, Sagging, Translational_landslide))
  georisk_rowsum <- rowSums(!is.na(slopeunits_subset), na.rm=TRUE)
  slopeunits <- slopeunits %>%
    mutate(georisk_landslide = if_else(georisk_rowsum > 0, 1, 0))

  # filter out identical slopeunits 
  slopeunits$geom_string <- lwgeom::st_astext(slopeunits$geom)
  slopeunits <- slopeunits %>%
    group_by(geom_string) %>%
    slice(1) %>%
    ungroup() %>%
    select(-geom_string)
  
  # drop single slopeunit that has outlier of D07_profile_curvature and lays outside Bavarian border
  slopeunits <- slopeunits %>% filter(SU_ID != "97970054798")
  

    #slopeunits$D06_plan_curvature_mean[slopeunits$SU_ID == "96960017513"] <- Unterfranken_trim$D06_plan_curvature_mean[Unterfranken_trim$SU_ID == "96960017513"]
    #slopeunits$D06_plan_curvature_mean[slopeunits$SU_ID == "97970035159"] <- Schwaben_trim$D06_plan_curvature_mean[Schwaben_trim$SU_ID == "97970035159"]
    #slopeunits$D06_plan_curvature_sd[slopeunits$SU_ID == "96960017513"] <- Unterfranken_trim$D06_plan_curvature_sd[Unterfranken_trim$SU_ID == "96960017513"]
    #slopeunits$D06_plan_curvature_sd[slopeunits$SU_ID == "97970035159"] <- Schwaben_trim$D06_plan_curvature_sd[Schwaben_trim$SU_ID == "97970035159"]


  # save slopeunits for all Bavaria in a GPKG
  st_write(slopeunits, paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria.gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)
  
} else {
  cat("slopeunits are already cleaned and exported to slopeunits_with_covariates_Bavaria.gpkg \n")
}

#########################################################################}}}
##########   C)  Descriptive statistics               ######################
#########################################################################{{{
slopeunits <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria.gpkg"))

# get names of numeric variables
num_covariates <- grepl("^D[0-9]{2}|^E18|^E22|^E23|^E24|^E25", names(slopeunits))
num_covariates <- names(slopeunits)[num_covariates]
covar <- num_covariates[2]

# plot a violin plot with t-test results for every numeric variable
for(covar in num_covariates) {
  # calculate the t-test
  ttest <- t.test(slopeunits[[covar]]~slopeunits$georisk_landslide, alternative = "two.sided")
  

  # build violin plot with boxplot inside
  violin_plot <- ggplot(slopeunits, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1)
   #stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "black")
  
  # add labels, title, colors etc to the plot
  plottitle <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
  plottitle[length(plottitle)] <- toupper(plottitle[length(plottitle)])
  plottitle <- paste(plottitle, collapse = " ")
  
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Frutiger 45 Light") +
    ggtitle(paste("Violin Plot for", plottitle)) +
    xlab("Past Landslide in Slope Unit") +
    ylab(plottitle) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 19, hjust = 0.5), 
          axis.title.x = element_text(vjust=0, size = 17, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 17, face = "italic")) +
    scale_fill_manual(values = c("#666666","#b9c8d2")) +
    # add information from ttest
    annotate("text", x = 0.75, y = max(slopeunits[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 5.6, family = "Frutiger 45 Light") +
    annotate("text", x = 2.25, y = max(slopeunits[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 5.6, family = "Frutiger 45 Light") +
    annotate("text", x = 1.5, y = max(slopeunits[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 5.6, family = "Frutiger 45 Light")
  
  print(violin_plot)
  
  #ggplot(slopeunits, aes(sample=.data[[covar]])) +
  #  stat_qq() + stat_qq_line()
}


##################################################

# plot end export plots for some covariates with interesting differences in the groups
num_covariates_plot <- c("D01_elevation_mean", "D01_elevation_sd", "D04_slope_mean", "D04_slope_sd", "D08_ruggedness_measure_mean", "D09_LS_factor_mean", "E24_precipitation_mean")
covar <- num_covariates_plot[2]

for(covar in num_covariates_plot) {
  # calculate the t-test
  ttest <- t.test(slopeunits[[covar]]~slopeunits$georisk_landslide, alternative = "two.sided")
  
  
  # build violin plot with boxplot inside
  violin_plot <- ggplot(slopeunits, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1)
  #stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "black")
  
  # add labels, title, colors etc to the plot
  plottitle <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
  plottitle[length(plottitle)] <- toupper(plottitle[length(plottitle)])
  plottitle <- paste(plottitle, collapse = " ")
  
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Frutiger 45 Light") +
    ggtitle(paste("Violin Plot for", plottitle)) +
    xlab("Past Landslide in Slope Unit") +
    ylab(plottitle) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 19, hjust = 0.5), 
          axis.title.x = element_text(vjust=0, size = 17, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 17, face = "italic")) +
    scale_fill_manual(values = c("#666666","#b9c8d2")) +
    # add information from ttest
    annotate("text", x = 0.75, y = max(slopeunits[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 5.6, family = "Frutiger 45 Light") +
    annotate("text", x = 2.25, y = max(slopeunits[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 5.6, family = "Frutiger 45 Light") +
    annotate("text", x = 1.5, y = max(slopeunits[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 5.6, family = "Frutiger 45 Light")
  
  print(violin_plot)
  ggsave(paste0(path_out, "violinplot_", covar, ".png"), dpi = "retina", width = 16, height = 12, units = "cm")

}

### comnined plot for poster ###

covar <- "D04_slope_mean"
# calculate the t-test
ttest <- t.test(slopeunits[[covar]]~slopeunits$georisk_landslide, alternative = "two.sided")


# build violin plot with boxplot inside
violin_plot_slope_mean <- ggplot(slopeunits, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1)
#stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "black")

# add labels, title, colors etc to the plot
plottitle <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
plottitle[length(plottitle)] <- toupper(plottitle[length(plottitle)])
plottitle <- paste(plottitle, collapse = " ")

violin_plot_slope_mean <- violin_plot_slope_mean +  
  theme_minimal(base_family = "Frutiger 45 Light") +
  #ggtitle(paste("Violin Plot for", plottitle)) +
  xlab("Past Landslide in Slope Unit") +
  ylab(plottitle) +
  theme(legend.position = "none", 
        #plot.title = element_text(face = "bold", size = 19, hjust = 0.5), 
        plot.title = element_blank(),
        axis.title.x = element_text(vjust=0, size = 17, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 17, face = "italic")) +
  scale_fill_manual(values = c("#666666","#b9c8d2")) +
  # add information from ttest
  annotate("text", x = 0.65, y = max(slopeunits[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 5.3, family = "Frutiger 45 Light") +
  annotate("text", x = 2.25, y = max(slopeunits[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 5.3, family = "Frutiger 45 Light") +
  annotate("text", x = 1.5, y = max(slopeunits[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 5.3, family = "Frutiger 45 Light")


covar <- "D04_slope_sd"
# calculate the t-test
ttest <- t.test(slopeunits[[covar]]~slopeunits$georisk_landslide, alternative = "two.sided")


# build violin plot with boxplot inside
violin_plot_slope_sd <- ggplot(slopeunits, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
  geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_boxplot(width = 0.1)
#stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "black")

# add labels, title, colors etc to the plot
plottitle <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
plottitle[length(plottitle)] <- toupper(plottitle[length(plottitle)])
plottitle <- paste(plottitle, collapse = " ")

violin_plot_slope_sd <- violin_plot_slope_sd +  
  theme_minimal(base_family = "Frutiger 45 Light") +
  #ggtitle(paste("Violin Plot for", plottitle)) +
  xlab("Past Landslide in Slope Unit") +
  ylab(plottitle) +
  theme(legend.position = "none", 
        #plot.title = element_text(face = "bold", size = 19, hjust = 0.5), 
        plot.title = element_blank(), 
        axis.title.x = element_text(vjust=0, size = 17, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 17, face = "italic")) +
  scale_fill_manual(values = c("#666666","#b9c8d2")) +
  # add information from ttest
  annotate("text", x = 0.65, y = max(slopeunits[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 5.3, family = "Frutiger 45 Light") +
  annotate("text", x = 2.25, y = max(slopeunits[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 5.3, family = "Frutiger 45 Light") +
  annotate("text", x = 1.5, y = max(slopeunits[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 5.3, family = "Frutiger 45 Light")


plots_arranged <- grid.arrange(violin_plot_slope_mean, violin_plot_slope_sd, ncol=2, top = textGrob(expression(bold("Violin Plot Showing Diffenrences in Features")), gp = gpar(fontsize = 19, fontfamily ="Frutiger 45 Light")))
ggsave(paste0(path_out, "violinplot_slope_mean_sd.png"), plot = plots_arranged, dpi = "retina", width = 30, height = 15, units = "cm")
