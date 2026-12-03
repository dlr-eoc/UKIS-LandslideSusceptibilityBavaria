
##########   CALCULATION OF COVARIATES FROM WBT   ##########################

############################################################################
##########   LAST CHANGES:        21.05.2024                 ###############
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
  "gridExtra"
)


invisible(lapply(list.of.packages, library, character.only = TRUE))

# set seed
set.seed(345)

# prevents scientific notation in strings
options(scipen=999)

getwd()

#########################################################################}}}
##########   B)  Import and prepare database            ####################
#########################################################################{{{

# set input and output paths and documents
# Read the config file
data_paths <- yaml.load_file("config.yml")
current_directory <- data_paths$docker$root
path_dem_5m <- data_paths$docker$DEM_5m
path_alkis <- data_paths$docker$alkis
path_watercourse_detailed <- data_paths$docker$watercourse_detailed_vec
path_watercourse_rough <- data_paths$docker$watercourse_rough_vec
path_faults <- data_paths$docker$faults_vec
path_lakes <- data_paths$docker$lakes_vec
path_huek250 <- data_paths$docker$huek250
path_dIGK25 <- data_paths$docker$dIGK25
path_buek200 <- data_paths$docker$buek200
path_landcover <- data_paths$docker$landcover
path_rainfall_erosivity <- data_paths$docker$rainfall_erosivity_4km
path_precipitation <- data_paths$docker$precipitation
path_rslopeunits <- data_paths$docker$rslopeunits_out
path_dem_tmp <- data_paths$docker$dem_tmp
path_georisk <- data_paths$docker$georisk_objects_prep

path_out <- data_paths$docker$whiteboxtools
path_tmp <- data_paths$docker$whiteboxtools_tmp


# set terra options
terraOptions(tempdir = path_tmp)


#########################################################################}}}
##########   B)  Initialize WhiteboxTools               ####################
#########################################################################{{{

# used whitebox version: WhiteboxTools v2.3.0 (c) Dr. John Lindsay 2017-2023
# check version via
# whitebox::wbt_version()
# If you don't have it installed, install via
# install.packages("whitebox")
# whitebox::install_whitebox()
# For more details, see   https://www.whiteboxgeo.com/manual/wbt_book/r_interface.html
#                         https://www.youtube.com/watch?v=cv33vkpwta0

# library(whitebox)


#########################################################################}}}
##########   C)  setup loop over all AOIs                         ##########
#########################################################################{{{
cat("start section C) \n")
#### select the aoi or multiple aois to loop through ####
aois <- c("Oberfranken", "Unterfranken", "Mittelfranken", "Schwaben", "Oberbayern", "Oberpfalz", "Niederbayern")
aois <- c("Schwaben")
resol <- 5

for(area_of_interest in aois){
  # if covariates for slopeunits already exist for an aoi, jump to the next region
  if(file.exists(paste0(path_out, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))) {
    cat("GPKG with slopeunits and their covariates for area", area_of_interest, "already exists, jump to next administrative district \n")
    next
  }

#########################################################################}}}
##########   D)  Crop the DEM to the AOI with 5km overlap         ##########
#########################################################################{{{
cat("start section D) \n")  
# load DEM
dem_cog_5m <- rast(path_dem_5m)
dem <- dem_cog_5m
  
# crop the DEM to the aoi
if(area_of_interest == "Bayern"){
  alkis_bayern <- vect(path_alkis, layer = "alkis_bayern")
  aoi_geom <- alkis_bayern[, !grepl("pop|age|youth|income", names(alkis_bayern))]
} else {
  alkis_bayern <- vect(path_alkis, layer = "alkis_regierungsbezirke")
  aoi_geom <- alkis_bayern[alkis_bayern$bezirkname == area_of_interest, !grepl("pop|age|youth|income", names(alkis_bayern))]
}
aoi_geom_buffered <- buffer(aoi_geom, width = 5000)
  
dem <- terra::crop(dem, aoi_geom_buffered, snap = "in")
dem <- terra::mask(dem, aoi_geom_buffered, filename=paste0(path_dem_tmp, "DEM_5m_", area_of_interest, ".tif"), overwrite=TRUE)

  
#########################################################################}}}
##########   E)  set unique IDs, discard slope units at border, merge with GEORISK objects ##########
#########################################################################{{{
cat("start section E) \n")
if(!file.exists(paste0(path_rslopeunits, "rslopeunits_admindistrict_", area_of_interest, "_prep.gpkg"))){
  # give unique ID 
  slopeunits <- st_read(paste0(path_rslopeunits, "rslopeunits_admindiscrict_", area_of_interest, ".gpkg"), 
                        layer = paste0("rslopeunits_admindiscrict_", area_of_interest, "_clean"), quiet = TRUE)
  slopeunits$SU_ID <- as.numeric(paste0(aoi_geom$mun_code[1], sprintf("%07g",slopeunits$SU_ID)))
  
  # use all slope units laying within the aoi
  aoi_buffered_sf <- st_as_sf(aoi_geom_buffered)
  aoi_buffered_outline <- st_cast(aoi_buffered_sf, "LINESTRING")
  slopeunits_touch_border <- st_intersects(slopeunits, aoi_buffered_outline, sparse = F)
  # add a variable indicating it the slope unit touches the boundary (value=1)
  slopeunits$touches_border <- rowSums(slopeunits_touch_border, na.rm = TRUE)
  slopeunits <- slopeunits %>% filter(touches_border == 0)
  slopeunits <- subset(slopeunits, select = -c(touches_border))
  
  
  # load the georisk objects
  GEORISK <- st_read(path_georisk, layer ="GEORISK_Objekte_mNASA", quiet = TRUE)
  if(crs(GEORISK) != crs(slopeunits)){
    stop("CRS of GEORISK objects and slopeunits are not the same")
  }

  # convert date of the observations from NASA
  GEORISK <- GEORISK %>%
    mutate(AUFNAHME = if_else(AUFNAHME > 2023, 
                            as.numeric(format(as.POSIXct(AUFNAHME, origin="1970-01-01"), "%Y")), 
                            AUFNAHME))
  GEORISK <- GEORISK %>%
    mutate(ZEIT = if_else(str_detect(ZEIT, "^\\d{10}$"), 
                        as.character(format(as.POSIXct(as.numeric(ZEIT), origin="1970-01-01"), "%Y")), 
                        ZEIT))
  GEORISK <- GEORISK %>% 
    mutate(ZEIT = if_else(ZEIT == "2015", "2011-2015", ZEIT)) %>%
    mutate(ZEIT = if_else(ZEIT %in% c("2018", "2019"), "2016-2020", ZEIT))

  # build temporary variable ZEIT_cat to filter by newest event
  GEORISK <- GEORISK %>%
    mutate(ZEIT_cat = gsub("\\D", "", ZEIT)) %>%
    mutate(ZEIT_cat = as.numeric(substr(ZEIT_cat, nchar(ZEIT_cat) - 3, nchar(ZEIT_cat)))) %>%
    mutate(ZEIT_cat = if_else(is.na(ZEIT_cat), 1000, ZEIT_cat))


  # Perform spatial join
  joined_data <- st_join(slopeunits, GEORISK)

  # Group by slopeunit and HPTBEWPROZ, then use newest event in each group
  summary_data <- joined_data %>% 
    dplyr::group_by(SU_ID, HPTBEWPROZ) %>%
    dplyr::summarize(newest = max(ZEIT_cat))

  # Pivot the table to get one column for each HPTBEWPROZ category
  pivot_data <- summary_data %>%
    pivot_wider(names_from = HPTBEWPROZ, values_from = newest, values_fill = NA)
  pivot_data <- pivot_data[,names(pivot_data) != "NA"]

  pivot_subset <- subset(as.data.frame(pivot_data), select = -c(SU_ID, geom))
  pivot_rowsum <- rowSums(pivot_subset, na.rm=TRUE)
  pivot_data <- pivot_data %>%
    mutate(georisk_object = if_else(pivot_rowsum > 0, 1, 0))
    names(pivot_data) <- gsub("[[:punct:][:space:]]+", "_", names(pivot_data))

  # recategorize the time of event
  pivot_data <- pivot_data %>%
    mutate(across(-c(SU_ID, geom), ~ case_when(
    . == 1000 ~ "keine Angabe",
    . == 1800 ~ "älter als 1800",
    . == 1900 ~ "1800-1900",
    . == 2000 ~ "1901-2000",
    . == 2005 ~ "2001-2005",
    . == 2010 ~ "2006-2010",
    . == 2015 ~ "2011-2015",
    . == 2020 ~ "2016-2020",
    . == 2025 ~ "2021-2025",
    TRUE ~ as.character(.)
    )))

  # add the empty columns for the rest of the georisk object categories
  categories <- unique(GEORISK$HPTBEWPROZ)
  categories_df <- data.frame(matrix(NA, nrow = nrow(pivot_data), ncol = length(categories)))
  colnames(categories_df) <- categories
  names(categories_df) <- gsub("[[:punct:][:space:]]+", "_", names(categories_df))
  new_cols <- setdiff(names(categories_df), names(pivot_data))
  categories_df <- categories_df[,new_cols, drop = FALSE]
  pivot_data <- cbind(pivot_data, categories_df)

  # Merge the pivoted data with the original slopeunits object
  slopeunits <- cbind(slopeunits, pivot_data)
  slopeunits <- slopeunits %>% select(-c(SU_ID.1,geom.1))
 
  st_write(slopeunits, paste0(path_rslopeunits, "rslopeunits_admindistrict_", area_of_interest, "_prep.gpkg"), driver = "GPKG", append = FALSE, overwrite = TRUE,
           layer = paste0("rslopeunits_admindistrict_", area_of_interest, "_clean"))
  cat("slopeunits for", area_of_interest, "successfully generated \n")
  
} else {
  slopeunits <- st_read(paste0(path_rslopeunits, "rslopeunits_admindistrict_", area_of_interest, "_prep.gpkg"),
           layer = paste0("rslopeunits_admindistrict_", area_of_interest, "_clean"), quiet = TRUE)
  cat("slopeunits for", area_of_interest, "already exist, dont calculate again \n")  
}

  
#########################################################################}}}
##########   F)  rasterize stream network, faults and lakes       ##########
#########################################################################{{{
cat("start section F) \n")
# Create an empty raster with the desired resolution and extent
extent <- ext(dem)
ras <- rast(extent = extent, resolution = resol, crs =  terra::crs(dem))

if(!file.exists(paste0(path_tmp, "C_faults_", area_of_interest, "_", resol, "m.tif"))){
  
  # importing stream network detailed, rasterize it
  stream_detailed_vec <- vect(path_watercourse_detailed)
  stream_detailed_vec <- terra::project(stream_detailed_vec, terra::crs(dem))
  # Rasterize the stream network onto the empty raster
  stream_detailed_raster <- rasterize(stream_detailed_vec, ras, field = 1, fun = "count", background = 0)
  writeRaster(stream_detailed_raster, paste0(path_tmp, "C_watercourse_detailed_", area_of_interest, "_", resol, "m.tif"), overwrite = TRUE)
  
  # importing stream network rough, rasterize it
  stream_rough_vec <- vect(path_watercourse_rough, layer = "HY_P_Watercourse_DE")
  stream_rough_vec <- terra::project(stream_rough_vec, terra::crs(dem))
  stream_rough_crop <- terra::crop(stream_rough_vec,dem)
  # Rasterize the stream network onto the empty raster
  stream_rough_raster <- rasterize(stream_rough_crop, ras, field = 1, fun = "count", background = 0)
  writeRaster(stream_rough_raster, paste0(path_tmp, "C_watercourse_rough_", area_of_interest, "_", resol, "m.tif"), overwrite = TRUE)
  
  # importing lakes, rasterize it
  lakes_vec <- vect(path_lakes)
  lakes_vec <- terra::project(lakes_vec, terra::crs(dem))
  # Rasterize the stream network onto the empty raster
  lakes_raster <- rasterize(lakes_vec, ras, field = 1, fun = "count", background = 0)
  writeRaster(lakes_raster, paste0(path_tmp, "C_lakes_", area_of_interest, "_", resol, "m.tif"), overwrite = TRUE)
  
  # importing faults, rasterize it
  faults_vec <- vect(path_faults)
  faults_vec <- terra::project(faults_vec, terra::crs(dem))
  faults_crop <- terra::crop(faults_vec,dem)
  # Rasterize the stream network onto the empty raster
  faults_raster <- rasterize(faults_vec, ras, field = 1, fun = "count", background = 0)
  writeRaster(faults_raster, paste0(path_tmp, "C_faults_", area_of_interest, "_", resol, "m.tif"), overwrite = TRUE)
  
  cat("\nC rasters of streams, lakes and faults for", area_of_interest,  "generated successfully \n")
} else {
  cat("\nC rasters of streams, lakes and faults for", area_of_interest, "already exist, dont calculate again \n")
}


#########################################################################}}}
##########   G)  Calculate WBT covariates    ###############################
#########################################################################{{{
# Based on the Whitebox package
# Source: https://jblindsay.github.io/ghrg/Whitebox/Help/FlowTools.html
#         https://www.whiteboxgeo.com/manual/wbt_book/available_tools/hydrological_analysis.html#Fd8FlowAccumulation
cat("start section G) \n")
if(!file.exists(paste0(path_tmp, "D03_flow_accum_D8_sca_", area_of_interest,".tif"))){
  # 0. fill missings
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#FillMissingData
   wbt_fill_missing_data(
    input = dem,
    output = paste0(path_tmp, "D00_DEM_noNA_", area_of_interest, ".tif"),
    filter = 500,
    weight = 2,
    no_edges = TRUE,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 1. Elevation, fill depressions
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/hydrological_analysis.html#FillDepressions
  wbt_fill_depressions(
    dem = paste0(path_tmp, "D00_DEM_noNA_", area_of_interest, ".tif"),
    output = paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    fix_flats = TRUE,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 2. d8
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/hydrological_analysis.html#D8Pointer
  wbt_d8_pointer(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_tmp, "D02_flow_dir_D8_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 3. flow accumulation 
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/hydrological_analysis.html#D8FlowAccumulation
  # cells output
  wbt_d8_flow_accumulation(
    input=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D03_flow_accum_D8_cells_", area_of_interest,".tif"),
    out_type = "cells",
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # sca output
  wbt_d8_flow_accumulation(
    input=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_tmp, "D03_flow_accum_D8_sca_", area_of_interest,".tif"),
    out_type = "specific contributing area",
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  cat("D01-D03 elevation, flow direction and flow accumulation for", area_of_interest,  "generated successfully \n")
} else {
  cat("D01-D03 elevation, flow direction and flow accumulation for", area_of_interest, "already exist, dont calculate again \n")
}


if(!file.exists(paste0(path_out, "D07_profile_curvature_", area_of_interest, ".tif"))){
  # 4. Slope (degree units)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#Slope
  wbt_slope(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D04_slope_", area_of_interest, ".tif"),
    zfactor = NULL,
    units = "degrees",
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 5. Aspect
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#Aspect
  wbt_aspect(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D05_asp_", area_of_interest, ".tif"),
    zfactor = NULL,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 6. Plan curvature
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#PlanCurvature
  wbt_plan_curvature(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D06_plan_curvature_", area_of_interest, ".tif"),
    log = FALSE,
    zfactor = NULL,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 7. Profile curvature
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#ProfileCurvature
  wbt_profile_curvature(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D07_profile_curvature_", area_of_interest, ".tif"),
    log = FALSE,
    zfactor = NULL,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  cat("D04-D07 slope, aspect and curvature for", area_of_interest,  "generated successfully \n")
} else {
  cat("D04-D07 slope, aspect and curvature for", area_of_interest, "already exist, dont calculate again \n")
}


if(!file.exists(paste0(path_out, "D12_downslope_distance_gradient_", area_of_interest, ".tif"))){
  # 8. Vector Ruggedness Measure (VRM)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#RuggednessIndex
  wbt_ruggedness_index(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D08_ruggedness_measure_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 9. Length-slope factor (LS-factor)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#sedimenttransportindex
  wbt_sediment_transport_index(
    sca=paste0(path_tmp, "D03_flow_accum_D8_sca_", area_of_interest,".tif"),
    slope=paste0(path_out, "D04_slope_", area_of_interest, ".tif"),
    output=paste0(path_out, "D09_LS_factor_", area_of_interest, ".tif"),
    sca_exponent = 0.4, #maybe change?
    slope_exponent = 1.3, #maybe change?
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 10. Stream power index (SPI)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#StreamPowerIndex
  wbt_stream_power_index(
    sca=paste0(path_tmp, "D03_flow_accum_D8_sca_", area_of_interest,".tif"),
    slope=paste0(path_out, "D04_slope_", area_of_interest, ".tif"),
    output=paste0(path_out, "D10_stream_power_index_", area_of_interest, ".tif"),
    exponent = 1, #maybe change?
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 11. Topographic wetness index (TWI)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#WetnessIndex
  wbt_wetness_index(
    sca=paste0(path_tmp, "D03_flow_accum_D8_sca_", area_of_interest,".tif"),
    slope=paste0(path_out, "D04_slope_", area_of_interest, ".tif"),
    output=paste0(path_out, "D11_topo_wetness_index_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 12. Downslope distance gradient (DDG)
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html?highlight=Downslope%20distance%20gradient#downslopeindex 
  wbt_downslope_index(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D12_downslope_distance_gradient_", area_of_interest, ".tif"),
    drop = 2, # maybe change?
    out_type = "tangent", # maybe change?
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  cat("D08-D12 VRM, LS-factor, SPI, TWI and DDG for", area_of_interest,  "generated successfully \n")
} else {
  cat("D08-D12 VRM, LS-factor, SPI, TWI and DDG for", area_of_interest, "already exist, dont calculate again \n")
}


if(!file.exists(paste0(path_out, "D15_distance_faults_", area_of_interest, ".tif"))){
  # 13. Distance from stream
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/gis_analysis_distance_tools.html#EuclideanDistance
  # with detailed stream network
  wbt_euclidean_distance(
    input=paste0(path_tmp, "C_watercourse_detailed_", area_of_interest, "_", resol, "m.tif"),
    output=paste0(path_out, "D13_distance_stream_detailed_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # with rough stream network
  wbt_euclidean_distance(
    input=paste0(path_tmp, "C_watercourse_rough_", area_of_interest, "_", resol, "m.tif"),
    output=paste0(path_out, "D13_distance_stream_rough_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 14. distance to lakes
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/gis_analysis_distance_tools.html#EuclideanDistance
  wbt_euclidean_distance(
    input=paste0(path_tmp, "C_lakes_", area_of_interest, "_", resol, "m.tif"),
    output=paste0(path_out, "D14_distance_lakes_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # 15. Distance from faults
  #euclidean distance from the closes fault, faults (=structural lines, Geological map (dGK25))
  wbt_euclidean_distance(
    input=paste0(path_tmp, "C_faults_", area_of_interest, "_", resol, "m.tif"),
    output=paste0(path_out, "D15_distance_faults_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  cat("D13-D15 Euclidean distances to streams, lakes and faults for", area_of_interest,  "generated successfully \n")
} else {
  cat("D13-D15 Euclidean distances to streams, lakes and faults for", area_of_interest, "already exist, dont calculate again \n")
}


if(!file.exists(paste0(path_out, "D16_3_terrain_relief_variance_", area_of_interest, ".tif"))){
  # 16. Terrain Relief Intensity, Range, and Variance
  #gravitational potential energy across the landscape. These are 
  #(1) the average difference between the elevation of a grid-cell and those included in a neighbourhood within a diameter of 1km, 
  #(2) the range min-max, and 
  #(3) the variance within the diameter
  #https://doi.org/10.1016/j.geomorph.2012.11.005
  #https://doi.org/10.1016/j.enggeo.2021.106288
  
  # (1) https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#difffrommeanelev
  # difference between the elevation of the grid-cell and the mean elevation of the neighborhood == (1)
  filtersize <- 1000 / res(dem)
  wbt_diff_from_mean_elev(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_out, "D16_1_terrain_relief_intensity_", area_of_interest, ".tif"),
    filterx = filtersize[1]+1,
    filtery = filtersize[2]+1,
    verbose_mode = FALSE)
  
  # (3) possible with var = ((DEV)^(-1)* DIFF) ^2
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/geomorphometric_analysis.html#devfrommeanelev
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/mathand_stats_tools.html#Reciprocal
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/mathand_stats_tools.html#Multiply
  # https://www.whiteboxgeo.com/manual/wbt_book/available_tools/mathand_stats_tools.html#Power
  # (I checked that D16_1_terrain_relief_intensity is never == 0 so calculations work)
  wbt_dev_from_mean_elev(
    dem=paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"),
    output=paste0(path_tmp, "D16_3_dev_from_mean_elev_", area_of_interest, ".tif"),
    filterx = filtersize[1]+1,
    filtery = filtersize[2]+1,
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # round the deviation and difference from mean so we dont get the problem of dividing by 0 (round to positive 0.0001, negative sign can be ignored do to squaring afterwards)
  r_input <- rast(paste0(path_tmp, "D16_3_dev_from_mean_elev_", area_of_interest, ".tif"))
  ifel(test=r_input>-0.00001 & r_input<0.00001,yes=0.00001, no=r_input, filename=paste0(path_tmp, "D16_3_dev_from_mean_elev_trunc_", area_of_interest, ".tif"), overwrite = TRUE)
  
  # get reciprocal
  wbt_reciprocal(
    input=paste0(path_tmp, "D16_3_dev_from_mean_elev_trunc_", area_of_interest, ".tif"),
    output=paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # multiply with result of (1) terrain relief intensity
  wbt_multiply(
    input1=paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_", area_of_interest, ".tif"),
    input2=paste0(path_out, "D16_1_terrain_relief_intensity_", area_of_interest, ".tif"),
    output=paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_multi_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  # to the power of 2
  wbt_power(
    input1=paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_multi_", area_of_interest, ".tif"),
    input2=2,
    output=paste0(path_out, "D16_3_terrain_relief_variance_", area_of_interest, ".tif"),
    verbose_mode = FALSE,
    compress_rasters = TRUE)
  
  file.remove(paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_multi_", area_of_interest, ".tif"))
  file.remove(paste0(path_tmp, "D16_3_dev_from_mean_elev_recip_", area_of_interest, ".tif"))
  file.remove(paste0(path_tmp,"D16_3_dev_from_mean_elev_trunc_",area_of_interest,".tif"))
  file.remove(paste0(path_tmp,"D16_3_dev_from_mean_elev_",area_of_interest,".tif"))
  
  cat("D16_1+D16_3 Terrain relief intensity and variance for", area_of_interest, "generated successfully \n")
} else {
  cat("D16_1+D16_3 Terrain relief intensity and variance for", area_of_interest, "already exist, dont calculate again \n")
}

#########################################################################}}}
##########   H)  Prepare further covariates    #############################
#########################################################################{{{

# 18. Convergence index
if(!file.exists(paste0(path_out, "E18_convergence_index_", area_of_interest, ".tif"))){
  aspect_stars <- read_stars(paste0(path_out, "D05_asp_", area_of_interest, ".tif"), proxy = FALSE)
  convergence_index_raster <- starsExtra::CI(aspect_stars, k = 3, na.rm = FALSE)
  write_stars(convergence_index_raster, paste0(path_out, "E18_convergence_index_", area_of_interest, ".tif"))
  cat("E18 convergence index for", area_of_interest, "generated successfully \n")
} else {
  cat("E18 convergence index for", area_of_interest, "already exists, dont calculate again \n")
}


# 19. Lithology HUEK250: landslide events are closely associated with the lithological settings of a particular area
  HUEK250 <- vect(path_huek250)
  ## lithology
  table(HUEK250$Litho)
  
  ## geochemical rock type
  table(HUEK250$GC_bez)
  
  ## permeability
  table(HUEK250$kf_bez)
  # recode permeability to more usefull classes
  HUEK250$kf_bez_rec <- ifelse(HUEK250$kf_bez %in% c("äußerst gering (<1E-9)", "sehr gering (>1E-9 - 1E-7)", "gering (>1E-7 - 1E-5)"), "gering bis äußerst gering (<1E-5)", HUEK250$kf_bez)
  HUEK250$kf_bez_rec <- ifelse(HUEK250$kf_bez %in% c("mittel (>1E-4 - 1E-3)", "mäßig (>1E-5 - 1E-4)"), "mittel bis mäßig (>1E-5 - 1E-3)", HUEK250$kf_bez)
   
  # save categories of lithology, rock type and permeability for exact_extract later
  lithology_legend <- unique(HUEK250$Litho)
  lithology_legend <- gsub("[[:punct:][:space:]]+", "_", lithology_legend)  
  gc_rock_type_legend <- unique(HUEK250$GC_bez)
  gc_rock_type_legend <- gsub("[[:punct:][:space:]]+", "_", gc_rock_type_legend)
  permeability_legend <- unique(HUEK250$kf_bez_rec)
  permeability_legend <- gsub("[[:punct:][:space:]]+", "_", permeability_legend)

if(!file.exists(paste0(path_out, "E19_lithology_HUEK250_", area_of_interest, ".gpkg"))){  
  #crop HUEK250 to shape of aoi    
  HUEK250crop <- terra::crop(HUEK250,ext(ras))      
  writeVector(HUEK250crop, paste0(path_out, "E19_lithology_HUEK250_", area_of_interest, ".gpkg"), overwrite = TRUE)
  cat("E19 lithology HUEK250 for", area_of_interest, "generated successfully \n")
} else {
  cat("E19_lithology_HUEK250 for", area_of_interest, "already exists, dont calculate again \n")
}
  

# 20. geological units dIGK25: soil formation, subsoil, water flow, the distribution of usable loose and solid rocks, the possible range of environmental damage and the protective function of the subsoil
## geological units
dIGK25 <- vect(path_dIGK25)

# recode to 6 categories
dIGK25$bgt_6cat <- sub(",.*", "", dIGK25$bgt_kurz)
dIGK25$bgt_6cat <- ifelse(substr(dIGK25$bgt_6cat, 1, 1) == "n", "n", dIGK25$bgt_6cat)

# recode to 16 categories
dIGK25$bgt_16cat <- NA
dIGK25$bgt_16cat <- ifelse(grepl("F,h", dIGK25$bgt_kurz), "F,h", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("F,mh", dIGK25$bgt_kurz), "F,mh", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("F,mm", dIGK25$bgt_kurz), "F,mm", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("L,a", dIGK25$bgt_kurz), "L,a", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("L,b", dIGK25$bgt_kurz), "L,b", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("L,n", dIGK25$bgt_kurz), "L,n", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("L,o", dIGK25$bgt_kurz), "L,o", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,i", dIGK25$bgt_kurz), "LF,i", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,n", dIGK25$bgt_kurz), "LF,n", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,S", dIGK25$bgt_kurz), "LF,S", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("^n", dIGK25$bgt_kurz), "n", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("V,F", dIGK25$bgt_kurz), "V,F", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("V,K", dIGK25$bgt_kurz), "V,K", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("V,l", dIGK25$bgt_kurz), "V,l", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("V,V", dIGK25$bgt_kurz), "V,V", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,K", dIGK25$bgt_kurz), "LF,K", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,l", dIGK25$bgt_kurz), "LF,l", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("LF,V", dIGK25$bgt_kurz), "LF,V", dIGK25$bgt_16cat)
dIGK25$bgt_16cat <- ifelse(grepl("^W", dIGK25$bgt_kurz), "W", dIGK25$bgt_16cat)

# save categories of geological units for exact_extract later
bgt_legend <- unique(dIGK25$bgt_kurz) 
bgt_legend <- gsub("[[:punct:][:space:]]+", "_", bgt_legend)
bgt6_legend <- unique(dIGK25$bgt_6cat)
bgt6_legend <- gsub("[[:punct:][:space:]]+", "_", bgt6_legend) 
bgt16_legend <- unique(dIGK25$bgt_16cat)
bgt16_legend <- gsub("[[:punct:][:space:]]+", "_", bgt16_legend)

if(!file.exists(paste0(path_out, "E20_geological_units_dIGK25_", area_of_interest, ".gpkg"))){       
  dIGK25crop <- terra::crop(dIGK25,ext(ras))
  writeVector(dIGK25crop, paste0(path_out, "E20_geological_units_dIGK25_", area_of_interest, ".gpkg"), overwrite = TRUE)
  cat("E20 geological units dIGK25 for", area_of_interest, "generated successfully \n")
} else {
    cat("E20_geological_units_dIGK25 for", area_of_interest, "already exists, dont calculate again \n")
}

# 21. soil: maps that depict geological or soil type units are used as proxies for the prevailing subsurface characteristics
# use Bodengrosslandschaften (BGL) and Bodenregionen (BR) as variable
BGL_legend <- c("0.0" = "0.0 Gewaesser",
         "2.1" = "2.1 Auen und Niederterrassen", 
         "2.2" = "2.2 Hochflutlehm-, Terrassensand- und Flussschottergebiete", 
         "3.3" = "3.3 Schwaebisch Bayerische Jungmoraenengebiete",
         "4.4" = "4.4 Schwaebisch Bayerische Altmoraenenlandschaft",
         "5.1" = "5.1 Deckenschotterplatten im Alpenvorland",
         "5.2" = "5.2 Tertiaerhuegellaender im Alpenvorland",
         "6.2" = "6.2 Loessboerden",
         "6.3" = "6.3 Loesslandschaften des Berglandes (Becken, Talweitungen, Senken, Berglandhaenge und Loesshuegellaender)",
         "7.1" = "7.1 hoher Anteil an carbonatischen Gesteinen",
         "7.2" = "7.2 hoher Anteil an silikatischen Gesteinen", 
         "7.3" = "7.3 hoher Anteil an Loess",
         "8.2" = "8.2 hoher Anteil an carbonatischen Gesteinen", 
         "8.4" = "8.4 hoher Anteil an Kalkgesteinen, regional im Wechsel mit Loesslehm und anderen Decksedimenten",
         "9.1" = "9.1 hoher Anteil an Sand-, Schluff- und Tongesteinen, haeufig im Wechsel mit Loess",
         "9.2" = "9.2 hoher Anteil an Sand-, Schluff- und Tongesteinen", 
         "9.3" = "9.3 hoher Anteil an Ton- und Schluffgesteinen", 
         "9.4" = "9.4 hoher Anteil an Sand- und Mergelgesteinen, stellenweise im Wechsel mit Loesslehm",
         "10.1" = "10.1 basische bis intermediaere Vulkanite, z.T. wechselnd mit Loesslehm",
         "10.2" = "10.2 hohem Anteil an sauren bis intermediaeren Magmatiten und Metamorphiten",
         "11.1" = "11.1 Ton- und Schluffschiefer mit wechselnden Anteilen an Grauwacke, Kalkstein, Sandstein und Quarzit; z.T. wechselnd mit Loesslehm",
         "11.2" = "11.2 hohe Anteile an Quarzit, Grauwacke, Sandsteine und Konglomerat sowie Ton- und Schluffschiefern", 
         "12.1" = "12.1 Flysch- und Molassegesteine der Voralpen", 
         "12.2" = "12.2 Carbonatgesteine des Kalkalpins und des Helvetikums", 
         "12.3" = "12.3 Kiesel-, Sand- und Mergelgesteine des Kalkalpins und des Helvetikums",
         "13.1" = "13.1 Anthropogen ueberpraegte Boeden in Stadtgebieten",
         "13.2" = "13.2 Abbauflaechen der Massenrohstoffe, einschließlich rekultivierter Flaechen")
  BGL_legend_ws <- gsub("[[:punct:][:space:]]+", "_", BGL_legend)

# source: https://geoportal.bgr.de/mapapps/resources/apps/geoportal/index.html?lang=de#/geoviewer?metadataId=0f71e68f-8c83-4371-8842-1a26abed1854 (Geoportal BGR BÜK200 Legende)
# source: https://www.bgr.bund.de/DE/Themen/Boden/Produkte/Karten/Downloads/BGL5000.pdf?__blob=publicationFile&v=3
# source: https://geoportal.bgr.de/mapapps/resources/apps/geoportal/index.html?lang=de#/datasets/portal/3DEFD3F0-0269-4582-AB42-87D6C196ABB4 (PDF with Legend Stuttgart Nord)
 
# recategorize to Bodenregionen BR with less values: https://www.bgr.bund.de/DE/Themen/Boden/Produkte/Karten/Downloads/BGL5000.pdf?__blob=publicationFile&v=3
BR_legend <- c("0" = "Gewaesser",
         "2" = "2 Bodenregionen der (ueberregionalen) Flusslandschaften",
         "3" = "3 Bodenregionen der Jungmoraenenlandschaften",
         "4" = "4 Bodenregionen der Altmoraenenlandschaften",
         "5" = "5 Bodenregionen der Deckenschotterplatten und Tertiaerhuegellaender im Alpenvorland",
         "6" = "6 Bodenregionen der Loess- und Sandloesslandschaften",
         "7" = "7 Bodenregionen der Berg- und Huegellaender  mit hohem Anteil an nichtmetamorphen Sedimentgesteinen im Wechsel mit Loess",
         "8" = "8 Bodenregionen der Berg- und Huegellaender mit hohem Anteil an nichtmetamorphen carbonatischen Gesteinen",
         "9" = "9 Bodenregionen der Berg- und Huegellaender mit hohem Anteil an nichtmetamorphen Sand-, Schluff-, Ton- und Mergelgesteinen",
         "10" = "10 Bodenregionen der Berg- und Huegellaender mit hohem Anteil an Magmatiten und Metamorphiten",
         "11" = "11 Bodenregionen der Berg- und Huegellaender mit hohem Anteil an Ton- und Schluffschiefern",
         "12" = "12 Bodenregionen der Alpen",
         "13" = "Anthropogen ueberpraegte Boeden")
BR_legend_ws <- gsub("[[:punct:][:space:]]+", "_", BR_legend)

 
if(!file.exists(paste0(path_out, "E21_soil_BUEK200_", area_of_interest, ".gpkg"))){
  BUEK200 <- vect(path_buek200)
  #length(unique(BUEK200$BGL))
  BUEK200$BGL_text <- NA
  # Use the named vector to replace BGL values with corresponding text values
  BUEK200$BGL_text <- BGL_legend[as.character(BUEK200$BGL)]

  # recategorize to Bodenregionen BR with less values: https://www.bgr.bund.de/DE/Themen/Boden/Produkte/Karten/Downloads/BGL5000.pdf?__blob=publicationFile&v=3
  BUEK200$BR <- gsub("\\..*", "", BUEK200$BGL)
  BUEK200$BR_text <- BR_legend[as.character(BUEK200$BR)]

  BUEK200crop <- terra::crop(BUEK200,ext(ras))
  writeVector(BUEK200crop, paste0(path_out, "E21_soil_BUEK200_", area_of_interest, ".gpkg"), overwrite = TRUE)
  cat("E21 soil BUEK200 for", area_of_interest, "generated successfully \n")
} else {
  cat("E21_soil_BUEK200_", area_of_interest, ".gpkg already exists, dont calculate again \n")
}


# 23. land cover: informs about the land cover present, it can also be included as distance to land cover
if(!file.exists(paste0(path_out, "E23_landcover_bavaria.tif"))){
  EOC_landcover <- rast(paste0(path_landcover))
  EOC_landcover <- terra::crop(terra::project(EOC_landcover, terra::crs(dem), method = "near"), dem_cog_5m)
  writeRaster(EOC_landcover, paste0(path_out, "E23_landcover_bavaria.tif"), overwrite = TRUE)
  cat("E23_landcover_bavaria.tif generated successfully \n")
} else {
  cat("E23_landcover_bavaria.tif already exists, dont calculate again \n")
}


# 24. Precipitation: sums of precipitation in mm
# datasets for  1931-2020, 2021, 2022 and 2023 -> accumulate rainfall over all years
if(!file.exists(paste0(path_out, "E24_precipitation_cum_bavaria.tif"))){
  precip_2020_germany <- rast(paste0(path_precipitation, "pr_hyras_1_1931_2020_v5-0_de.nc"))
  precip_2020_germany_cum <- app(precip_2020_germany, sum)
  precip_2020_cum <- terra::crop(terra::project(precip_2020_germany_cum, terra::crs(dem)), dem_cog_5m)

  precip_2021_germany <- rast(paste0(path_precipitation, "pr_hyras_1_2021_v5-0_de.nc"))
  precip_2021_cum <- app(precip_2021_germany, sum)
  precip_2021_cum <- terra::crop(terra::project(precip_2021_cum, terra::crs(dem)), dem_cog_5m)

  precip_2022_germany <- rast(paste0(path_precipitation, "pr_hyras_1_2022_v5-0_de.nc"))
  precip_2022_cum <- app(precip_2022_germany, sum)
  precip_2022_cum <- terra::crop(terra::project(precip_2022_cum, terra::crs(dem)), dem_cog_5m)

  precip_2023_germany <- rast(paste0(path_precipitation, "pr_hyras_1_2023_v5-0_de.nc"))
  precip_2023_cum <- app(precip_2023_germany, sum)
  precip_2023_cum <- terra::crop(terra::project(precip_2023_cum, terra::crs(dem)), dem_cog_5m)

  precip <- sum(precip_2020_cum, precip_2021_cum, precip_2022_cum, precip_2023_cum)
  writeRaster(precip, paste0(path_out, "E24_precipitation_cum_bavaria.tif"), overwrite = TRUE)
  cat("E24_precipitation_cum_bavaria.tif generated successfully \n")
} else {
    cat("E24_precipitation_cum_bavaria.tif already exists, dont calculate again \n")
}


# 25. Rainfall erosivity: soil erosion due to rainfall. calcuated as the USLE R factor (Universal Soil Loss Equation)
# 4km resolution .tif works fine
if(!file.exists(paste0(path_out, "E25_rainfall_erosivity_bavaria.tif"))){
  rainfall_erosivity <- rast(path_rainfall_erosivity)
  rainfall_erosivity <- terra::project(rainfall_erosivity, terra::crs(dem))
  rainfall_erosivity <- terra::crop(rainfall_erosivity, dem_cog_5m)
  writeRaster(rainfall_erosivity, paste0(path_out, "E25_rainfall_erosivity_bavaria.tif"), overwrite = TRUE)
  cat("E25_rainfall_erosivity_bavaria.tif generated successfully \n")
} else {
    cat("E25_rainfall_erosivity_bavaria.tif already exists, dont calculate again \n")
}


### clean outliers in D06_plan_curvature ###  
if(area_of_interest %in% c("Schwaben", "Unterfranken")){    
  if(!file.exists(paste0(path_out, "D06_plan_curvature_", area_of_interest, "_trim.tif"))){
    D06_raster <- rast(paste0(path_out, "D06_plan_curvature_", area_of_interest, ".tif"))
    D06_raster[D06_raster > 10000] <- NA
    D06_raster[D06_raster < -10000] <- NA 
    writeRaster(D06_raster, paste0(path_out, "D06_plan_curvature_", area_of_interest, "_trim.tif"), overwrite = TRUE)
    cat("D06 plan curvature for", area_of_interest, "cleaned from outliers. Trimmed raster generated successfully \n")
  } else { 
    cat("D06 plan curvature for", area_of_interest, "already cleaned, dont trim again \n")
  } 
} 



#########################################################################}}}
##########   I)  exactextract functions to get covariates   ################
#########################################################################{{{
cat("start section I) \n")
# function area-weighted mean per polygon (using the size of the pixel covered by the polygon "coverage_fraction")
extract_mean  <-  function(raster, polygon, field, ras_name){
  polygon$id_tmp <- as.data.frame(polygon)[,field]
  v.exact <- exactextractr::exact_extract(raster, polygon, weights = 'area', include_cols = 'id_tmp', max_cells_in_memory=3e+10)
  x <- do.call("rbind",v.exact)
  x[, paste0(ras_name,"_mean")] <- x[, "value"]
  x_mean <- x %>%
    dplyr::group_by(id_tmp)%>%
    dplyr::summarise_at(paste0(ras_name,"_mean"), mean, na.rm = TRUE)
  
  polygon <- polygon %>% 
    left_join(x_mean, by = "id_tmp")
  rm(x,v.exact,x_mean)
  return(polygon)
}  

# function area-weighted SD per polygon (using the size of the pixel covered by the polygon "coverage_fraction")
extract_sd  <-  function(raster, polygon, field, ras_name){
  polygon$id_tmp <- as.data.frame(polygon)[,field]
  v.exact <- exactextractr::exact_extract(raster, polygon, weights = 'area', include_cols = 'id_tmp', max_cells_in_memory=3e+10)
  x <- do.call("rbind",v.exact)
  x[, paste0(ras_name,"_sd")] <- x[, "value"]
  x_sd <- x %>%
    dplyr::group_by(id_tmp)%>%
    dplyr::summarise_at(paste0(ras_name,"_sd"), sd, na.rm = TRUE)
  
  polygon <- polygon %>% 
    left_join(x_sd, by = "id_tmp")
  rm(x,v.exact,x_sd)
  return(polygon)
}

# function for the percentage of a category per slope unit
extract_percent  <-  function(raster, polygon, field, covar_name, list_categories){
  polygon$id_tmp <- as.data.frame(polygon)[,field]
  polygon$area_su <- as.numeric(st_area(polygon)) # su area
  
  v.exact <- exactextractr::exact_extract(raster, polygon, include_cols = 'id_tmp', max_cells_in_memory=3e+10)
  x <- do.call("rbind",v.exact)
  x[, covar_name] <- x[, "value"]
  x[, paste0(covar_name,"_area")] <- x[, "coverage_fraction"] * 100
  # get weigthed are for each category
  x_per <- x %>%
    dplyr::group_by_("id_tmp", covar_name)%>%
    dplyr::summarise_at( paste0(covar_name,"_area"), sum, na.rm = TRUE)
  x_per <- as.data.frame(x_per)
  x_per$cat <- as.factor(x_per[,covar_name])
  x_area_per <- dcast(x_per[,c("id_tmp","cat",paste0(covar_name,"_area"))], id_tmp ~ cat, fill=0) 
  
  # join and calculate percentage
  polygon <- polygon %>% 
    left_join(x_area_per, by = "id_tmp")
  
  for (categ in 1:nrow(list_categories)){
    categ_num <- list_categories$value[categ]
    categ_name <- list_categories$category[categ]
    
    if (length(as.data.frame(polygon)[,categ_num]) > 0){
      polygon[, paste0(covar_name, "_", as.character(categ_name),"_perc")] <- as.data.frame(polygon)[,as.character(categ_num)] / as.data.frame(polygon)[,"area_su"]
    }
  }
  polygon <- polygon[,!(names(polygon) %in% list_categories)]
  
  rm(x,v.exact,x_per)
  return(polygon)
}

# function for the percentage of a category per slope unit
extract_percent_vect  <-  function(cat_vect, polygon, field, covar_name, cat_field){
  polygon$id_tmp <- as.data.frame(polygon)[,field]
  polygon$area_su <- as.numeric(st_area(polygon)) # su area
  
  covar_vect_su <- st_intersection(cat_vect[,c(cat_field)], polygon[,c("id_tmp","area_su")])
  covar_vect_su[,paste0(covar_name,"_area")] <- as.numeric(st_area(covar_vect_su))
  covar_vect_su[,"categ"] <- paste0(covar_name, as.data.frame(covar_vect_su)[,c(cat_field)])
  
  covar_vect_su_stat <- as.data.frame(covar_vect_su) %>% 
    dplyr::group_by_("id_tmp", "categ", "area_su") %>% 
    dplyr::summarise_at(paste0(covar_name,"_area"), sum, na.rm = TRUE)
  
  covar_vect_su_stat[,paste0(covar_name,"_perc")] <- as.data.frame(covar_vect_su_stat)[,paste0(covar_name,"_area")] / as.data.frame(covar_vect_su_stat)[,"area_su"]
  
  covar_vect_su_perc <- dcast(covar_vect_su_stat[,c("id_tmp","categ", paste0(covar_name,"_perc"))], id_tmp ~ categ, fill=0) 
    
    names(covar_vect_su_perc) <- gsub("[[:punct:][:space:]]+", "_", names(covar_vect_su_perc))
  
  polygon <- polygon %>% 
    left_join(covar_vect_su_perc, by = "id_tmp")
  
  rm(covar_vect_su,covar_vect_su_perc,covar_vect_su_stat)
  return(polygon)
}

  
    
#########################################################################}}}
##########   J)  use extract functions, merge covariates to 1 GPKG  ########
#########################################################################{{{ 
cat("start section J) \n")
if(!file.exists(paste0(path_out, "slopeunits_with_covariates_", area_of_interest, ".gpkg"))){
  
  #----------------------------------------------------
  # 1 - Call function for numerical raster covariates
  #----------------------------------------------------
  cat("Call function for numerical raster covariates (40) \n")

  # D01_elevation
  covar_num <- rast(paste0(path_out, "D01_DEM_filled_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D01_elevation")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D01_elevation")
  # D03_flow_accum
  covar_num <- rast(paste0(path_out, "D03_flow_accum_D8_cells_", area_of_interest,".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D03_flow_accum")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D03_flow_accum")
  # D04_slope
  covar_num <- rast(paste0(path_out, "D04_slope_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D04_slope")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D04_slope")
  # D05_aspect
  covar_num <- rast(paste0(path_out, "D05_asp_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D05_aspect")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D05_aspect")
  # D06_plan_curvature
  covar_num <- rast(paste0(path_out, "D06_plan_curvature_", area_of_interest, "_trim.tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D06_plan_curvature")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D06_plan_curvature")
  # D07_profile_curvature
  covar_num <- rast(paste0(path_out, "D07_profile_curvature_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D07_profile_curvature")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D07_profile_curvature")
  # D08_ruggedness_measure
  covar_num <- rast(paste0(path_out, "D08_ruggedness_measure_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D08_ruggedness_measure")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D08_ruggedness_measure")
  # D09_LS_factor
  covar_num <- rast(paste0(path_out, "D09_LS_factor_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D09_LS_factor")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D09_LS_factor")
  # D10_stream_power_index
  covar_num <- rast(paste0(path_out, "D10_stream_power_index_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D10_stream_power_index")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D10_stream_power_index")
  # D11_topo_wetness_index
  covar_num <- rast(paste0(path_out, "D11_topo_wetness_index_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D11_topo_wetness_index")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D11_topo_wetness_index")
  cat("20 of 40 numerical covariates done \n")
  # D12_downslope_distance_gradient
  covar_num <- rast(paste0(path_out, "D12_downslope_distance_gradient_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D12_downslope_distance_gradient")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D12_downslope_distance_gradient")
  # D13_distance_stream_detailed
  covar_num <- rast(paste0(path_out, "D13_distance_stream_detailed_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D13_distance_stream_detailed")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D13_distance_stream_detailed")
  # D13_distance_stream_rough
  covar_num <- rast(paste0(path_out, "D13_distance_stream_rough_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D13_distance_stream_rough")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D13_distance_stream_rough")
  # D14_distance_lakes
  covar_num <- rast(paste0(path_out, "D14_distance_lakes_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D14_distance_lakes")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D14_distance_lakes")
  # D15_distance_faults
  covar_num <- rast(paste0(path_out, "D15_distance_faults_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D15_distance_faults")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D15_distance_faults")
  # D16_1_terrain_relief_intensity
  covar_num <- rast(paste0(path_out, "D16_1_terrain_relief_intensity_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D16_1_terrain_relief_intensity")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D16_1_terrain_relief_intensity")
  # D16_3_terrain_relief_variance
  covar_num <- rast(paste0(path_out, "D16_3_terrain_relief_variance_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "D16_3_terrain_relief_variance")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "D16_3_terrain_relief_variance")
  # E18_convergence_index
  covar_num <- rast(paste0(path_out, "E18_convergence_index_", area_of_interest, ".tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "E18_convergence_index")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "E18_convergence_index")
  # E22_slopeunit_size
  slopeunits$E22_slopeunit_size <- slopeunits$area_m2
 # E24_precipitation
  covar_num <- rast(paste0(path_out, "E24_precipitation_cum_bavaria.tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "E24_precipitation")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "E24_precipitation")
    # sloepunits laying completely within one grid cell of the precipitation raster have sd = NA, recode as 0
    slopeunits <- slopeunits %>% mutate(E24_precipitation_sd = ifelse(is.na(E24_precipitation_sd), 0, E24_precipitation_sd))
  # E25_rainfall_erosivity
  covar_num <- rast(paste0(path_out, "E25_rainfall_erosivity_bavaria.tif"))
  slopeunits <- extract_mean(covar_num, slopeunits, "SU_ID", "E25_rainfall_erosivity")
  slopeunits <- extract_sd(covar_num, slopeunits, "SU_ID", "E25_rainfall_erosivity")
    # sloepunits laying completely within one grid cell of the rainfall erosivity raster have sd = NA, recode as 0
    slopeunits <- slopeunits %>% mutate(E25_rainfall_erosivity_sd = ifelse(is.na(E25_rainfall_erosivity_sd), 0, E25_rainfall_erosivity_sd))
  
  #----------------------------------------------------
  # 2 - Call function for categorical raster covariates
  #----------------------------------------------------

  cat("Call function for categorical raster covariates (1) \n")
  # E23_landcover
  covar_cat <- rast(paste0(path_out, "E23_landcover_bavaria.tif"))
  list_categories <- data.frame(
    value = c(0:7),
    category = c("NoData", "Artificial Land", "Open Soil", "High Seasonal Vegetation", 
               "High Perennial Vegetation", "Low Seasonal Vegetation", 
               "Low Perennial Vegetation", "Water")
  )

  slopeunits <- extract_percent(covar_cat, slopeunits, "SU_ID", "E23_landcover_",list_categories)
  slopeunits <- slopeunits[,!(names(slopeunits) %in% c("1","2","3","4","5","6","7"))]
  
  slopeunits_backup <- slopeunits
  #----------------------------------------------------
  # 3 - Call function for categorical vector covariates
  #----------------------------------------------------

  cat("Call function for categorical vector covariates (8) \n")
  # E19_lithology
  covar_vec <- st_read(paste0(path_out, "E19_lithology_HUEK250_", area_of_interest, ".gpkg"), quiet = TRUE)
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E19_lithology_", "Litho")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(lithology_legend)))
  colnames(temp_df) <- paste0("E19_lithology_", lithology_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)

  # E19_geochemical_rock_type
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E19_geochemical_rock_type_", "GC_bez")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(gc_rock_type_legend)))
  colnames(temp_df) <- paste0("E19_geochemical_rock_type_", gc_rock_type_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)

  # E19_permeability
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E19_permeability_", "kf_bez_rec")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(permeability_legend)))
  colnames(temp_df) <- paste0("E19_permeability_", permeability_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)

    # HUEK250 map for E19 covariates has overlapping geometries that cant be quickly fixed, so divide by 2 to get values [0,1] instead of [0,2]
    slopeunits <- slopeunits %>% mutate_at(vars(starts_with("E19_")), ~ . / 2)

  # E20_geological_units
  covar_vec <- st_read(paste0(path_out, "E20_geological_units_dIGK25_", area_of_interest, ".gpkg"), quiet = TRUE)
  ## 34 categories
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E20_geological_units_34cat_", "bgt_kurz")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(bgt_legend)))
  colnames(temp_df) <- paste0("E20_geological_units_34cat_", bgt_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)
  ## 6 categories
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E20_geological_units_6cat_", "bgt_6cat")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(bgt6_legend)))
  colnames(temp_df) <- paste0("E20_geological_units_6cat_", bgt6_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)
  ## 16 categories
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E20_geological_units_16cat_", "bgt_16cat")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(bgt16_legend)))
  colnames(temp_df) <- paste0("E20_geological_units_16cat_", bgt16_legend)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)

  # E21_soil
  covar_vec <- st_read(paste0(path_out, "E21_soil_BUEK200_", area_of_interest, ".gpkg"), quiet = TRUE)
  ## Bodengrosslandschaften
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E21_soil_BGL_", "BGL_text")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(BGL_legend_ws)))
  colnames(temp_df) <- paste0("E21_soil_BGL_", BGL_legend_ws)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)
  
  ## Bodenregionen
  slopeunits <- extract_percent_vect(covar_vec, slopeunits, "SU_ID", "E21_soil_BR_", "BR_text")
  temp_df <- data.frame(matrix(0, nrow = nrow(slopeunits), ncol = length(BR_legend_ws)))
  colnames(temp_df) <- paste0("E21_soil_BR_", BR_legend_ws)
  new_cols <- setdiff(names(temp_df), names(slopeunits))
  temp_df <- temp_df[,new_cols, drop = FALSE]
  slopeunits <- cbind(slopeunits, temp_df)
  
  
  #----------------------------------------------------
  # clean up and export slopeunits with covariates
  #----------------------------------------------------
  
  # remove tmp variables from  slopeunits dataframe, rename covariates consistantly
  slopeunits <- slopeunits %>% select(-c(id_tmp,area_su))
  names(slopeunits) <- gsub("ä", "ae", names(slopeunits), ignore.case = TRUE)
  names(slopeunits) <- gsub("ö", "oe", names(slopeunits), ignore.case = TRUE)
  names(slopeunits) <- gsub("ü", "ue", names(slopeunits), ignore.case = TRUE)
  names(slopeunits) <- gsub("ß", "ss", names(slopeunits))
  names(slopeunits) <- gsub("[[:punct:][:space:]]+", "_", names(slopeunits))
  names(slopeunits) <- gsub("__", "_", names(slopeunits))
  slopeunits <- slopeunits[, c("SU_ID","georisk_object", setdiff(names(slopeunits), c("SU_ID","georisk_object")))]
  
  cat("writing slopeunits as gpkg \n")  
  readr::write_csv(slopeunits, paste0(path_out, "slopeunits_with_covariates_", area_of_interest, ".csv"))
  st_write(slopeunits, paste0(path_out, "slopeunits_with_covariates_", area_of_interest, ".gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)
  
  
  cat("slopeunits with its covariates for", area_of_interest, "sucessfully calculated \n\n")
} else {
  cat("slopeunits with its covariates for", area_of_interest, "already exist. dont calculated again \n\n")
}

# end of for loop through all aois
}
