
########### DATA PREPARATION ADMINISTRATIVE BOUNDARIES ###########

##################################################################
####### LAST CHANGES:        08.08.2026             ##############
####### AUTHOR:              Veronika Buchauer      ##############
##################################################################
# Extracts the border of Bavaria and the seven administrative regions
# (Regierungsbezirke) from the ALKIS administrative units. They are used
# to crop the DEM and run the slope unit delineation and feature extraction
# per region (03-06) and to crop the slope units to Bavaria (07).


##### A)    SETUP           ######################################
rm(list = ls())

# clear the PROJ_LIB from env_variables before doing library(rgdal)
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# Load libraries, check if need to install
list.of.packages <- c("sf", "rstudioapi", "yaml", "tidyverse")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

lapply(list.of.packages, library, character.only = TRUE)

# set working path, works only in interactive setup
setwd(dirname(getActiveDocumentContext()$path))  
getwd()

# Read the config file
data_paths <- yaml.load_file("config.yml")

# check used R version
if (R.version.string != "R version 4.3.2 (2023-10-31 ucrt)") {
  warning("Other R version than from Author is used. Please change to version 4.3.2 \n")
}

# set seed
set.seed(345)



##### B) BAVARIA AND REGIERUNGSBEZIRKE ###########################
alkis <- st_read(data_paths$alkis_shape)
alkis <- alkis %>% rename(mun_code = ags)
table(alkis$art)

alkis_bayern <- alkis %>% 
  dplyr::filter(art == "Bundesland")

# region names from the official region code (as used in 04-06)
region_names <- c("091" = "Oberbayern", "092" = "Niederbayern", "093" = "Oberpfalz",
                  "094" = "Oberfranken", "095" = "Mittelfranken", "096" = "Unterfranken",
                  "097" = "Schwaben")

alkis_regierungsbezirke <- alkis %>% 
  dplyr::filter(art == "Regierungsbezirk") %>%
  dplyr::mutate(bezirkname = unname(region_names[mun_code]))
stopifnot(nrow(alkis_regierungsbezirke) == 7, !anyNA(alkis_regierungsbezirke$bezirkname))


##### C) EXPORT GEOPACKAGE      ##################################
st_write(alkis_bayern, data_paths$alkis_boundaries_prep, layer = "alkis_bayern", driver = "GPKG", overwrite = TRUE, append = FALSE)
st_write(alkis_regierungsbezirke, data_paths$alkis_boundaries_prep, layer = "alkis_regierungsbezirke", driver = "GPKG", append = TRUE)

