########### DATA PREPARATION GEORISK OBJECTS #####################

##################################################################
####### LAST CHANGES:        09.02.2024             ##############
####### AUTHOR:              Veronika Buchauer      ##############
##################################################################


##### A)    SETUP           ######################################
rm(list = ls())

# clear the PROJ_LIB from env_variables before doing library(rgdal)
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# Load libraries, check if need to install
list.of.packages <- c("terra", "sf","rstudioapi","base","yaml", "tidyverse")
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



##### B) MERGE GEORISK OBJECTS WITH DEPOSITION & TEARING EDGE ####
georisk_objects_shp <- st_read(data_paths$georisk_objects)
georisk_tearoff_shp <- st_read(data_paths$georisk_tearoff)
georisk_depos_shp <- st_read(data_paths$georisk_depos)

# translate the categories in HPTBEWPROZ (according to glossary https://www.lfu.bayern.de/geologie/massenbewegungen/glossar/index.htm)
georisk_objects_shp$HPTBEWPROZ <- gsub(pattern = "Bachschwinde (Ponor)", replacement = "Clefts/holes", x = georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Bergsturz (>1.000.000 m³ und hochdynamisch)", replacement = "Rock collapse (> 1.000.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Doline", replacement = "Sink hole/doline", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Erd-, Schutt- oder Blockstrom", replacement = "Earth flow", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Erdfall", replacement = "Sinkhole collapse", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz (10 - 1.000.000 m³)", replacement = "Block fall/Cliff fall (10 - 1.000.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, groß (10.000 - 100.000 cbm)", replacement = "Block fall/Cliff fall, big (10.000 - 100.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, klein (100 - 1.000 cbm)", replacement = "Block fall/Cliff fall, small (100 - 1.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, klein", replacement = "Block fall/Cliff fall, small", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, mittel (1.000 - 10.000 cbm)", replacement = "Block fall/Cliff fall, medium (1.000 - 10.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, sehr groß (100.000 - 1.000.000 cbm)", replacement = "Block fall/Cliff fall, very big (100.000 - 1.000.000 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Felssturz, sehr klein (10 - 100 cbm)", replacement = "Block fall/Cliff fall, very small (10 - 100 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Fließprozess, allgemein", replacement = "Flow, general", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Fließprozess, unsicher", replacement = "Flow, uncertain", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Hanganbruch", replacement = "Flow slide, slope type debris flow", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Karsthöhle", replacement = "Karst cave", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("kombinierte Rutschung", replacement = "Complex landslide", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Kriechhang", replacement = "Creep", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Murgang", replacement = "Debris Flow", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Rotationsrutschung", replacement = "Rotational landslide", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Rutschprozess, allgemein", replacement = "Slide, general", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Rutschprozess, unsicher", replacement = "Slide, uncertain", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Senkungsmulde", replacement = "Depression/hollow", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Steinschlag, groß (0,6 - 10 cbm)", replacement = "Debris fall/Rock fall, big (0,6 - 10 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Steinschlag, klein (0,0 - 0,1cbm)", replacement = "Debris fall/Rock fall, small (0,0 - 0,1 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Steinschlag, mittel (0,1 - 0,6 cbm)", replacement = "Debris fall/Rock fall, medium (0,1 - 0,6 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Steinschlag/Blockschlag (0 - 10 m³)", replacement = "Debris fall/Boulder fall (0 - 10 cbm)", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Sturzprozess, allgemein", replacement = "Fall, general", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Sturzprozess, unsicher", replacement = "Fall, uncertain", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Subrosion, allgemein", replacement = "Subrosion, general", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Subrosion, unsicher", replacement = "Subrosion, uncertain", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Talzuschub", replacement = "Sagging", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Translationsrutschung", replacement = "Translational landslide", georisk_objects_shp$HPTBEWPROZ, fixed = T)
georisk_objects_shp$HPTBEWPROZ <- gsub("Zerreißung", replacement = "Rupture", georisk_objects_shp$HPTBEWPROZ, fixed = T)

# recode NAs 
georisk_objects_shp$ZEIT <- gsub("keine Angaben möglich", NA, georisk_objects_shp$ZEIT)


# merge with tearoff and deposits
georisk_objects_df <- georisk_objects_shp %>% as.data.frame() %>% select(-geometry)

georisk_tearoff_merge <- georisk_tearoff_shp %>%
        dplyr::left_join(georisk_objects_df, by = "OBJEKTID")

georisk_depos_merge <- georisk_depos_shp %>%
        dplyr::left_join(georisk_objects_df, by = "OBJEKTID")


##### C) NASA LANDSLIDE INVENTORY ################################ 
NASA <- st_read(data_paths$NASA_inventory, layer = "nasa_coolr_reports_point")

NASA_bavaria <- NASA[NASA$div_name == "Bayern",]
NASA_bavaria <- NASA_bavaria[!(is.na(NASA_bavaria$div_name)),]

#st_write(NASA_bavaria, "data_prep/NASA_landslide_inventory_bavaria.gpkg", driver = "GPKG", overwrite = TRUE)

# Manually checked, which objects from NASA_bavaria are not in GEORISK_object inventory
events_to_merge <- c(13304, 13747, 11308, 14644, 13752, 13693, 13731)
NASA_bavaria_merge <- NASA_bavaria %>% 
        dplyr::filter(ev_id %in% events_to_merge) %>%
        dplyr::rename(OBJEKTID = ev_id, OBJEKTNAME = ev_title, ZEIT = ev_date, AUFNAHME = sub_date, HPTBEWPROZ = ls_cat, BILD = photo_link, TEXTLINK = src_link, geometry = shape) %>%
        dplyr::mutate(AUFNGRAD = "Grunddaten erfasst") %>%
        dplyr::select(OBJEKTID, OBJEKTNAME, ZEIT, AUFNAHME, AUFNGRAD, HPTBEWPROZ, BILD, TEXTLINK, geometry) %>%
        dplyr::mutate(HPTBEWPROZ = if_else(HPTBEWPROZ == "translational slide", "Translational landslide", HPTBEWPROZ)) %>%
        dplyr::mutate(HPTBEWPROZ = if_else(HPTBEWPROZ == "rock_fall", "Debris fall/Boulder fall (0 - 10 cbm)", HPTBEWPROZ)) %>%
        dplyr::mutate(HPTBEWPROZ = if_else(HPTBEWPROZ == "landslide", "Flow, general", HPTBEWPROZ)) %>%
        dplyr::mutate(HPTBEWPROZ = if_else(HPTBEWPROZ == "mudslide", "Debris Flow", HPTBEWPROZ)) %>%
        dplyr::mutate(HPTBEWPROZ = if_else(HPTBEWPROZ == "debris_flow", "Debris Flow", HPTBEWPROZ))

# change CRS of NASA_bavaria from WGS84 to UTM32
NASA_bavaria_merge <- st_transform(NASA_bavaria_merge, crs = st_crs("EPSG:25832"))

# merge to GEORISK objects
georisk_objects <- rbind(georisk_objects_shp, NASA_bavaria_merge)


##### D) EXPORT GEOPACKAGES ###################################### 
st_write(georisk_objects, data_paths$georisk_objects_prep, layer = "GEORISK_Objekte_mNASA", driver = "GPKG", overwrite = TRUE, append = FALSE)
st_write(georisk_tearoff_merge, data_paths$georisk_objects_prep, layer = "GEORISK_Anbruch", driver = "GPKG", append = TRUE)
st_write(georisk_depos_merge, data_paths$georisk_objects_prep, layer = "GEORISK_Ablagerung", driver = "GPKG", append = TRUE)


