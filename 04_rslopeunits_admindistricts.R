#########################################################################{{{
#
# MODULE:	r.slopeunits for GRASS 7
# AUTHOR(S):    Ivan Marchesini, Massimiliano Alvioli
# PURPOSE:	To create a raster layer of slope units 
# COPYRIGHT: (C) 2004-2012 by the GRASS Development Team
#
#		This program is free software under the GNU General Public
#		License (>=v2). Read the file COPYING that comes with GRASS
#		for details.
#
#   Further Documentation: https://doi.org/10.5194/gmd-9-3975-2016
#
#   EDITS BY VERONIKA BUCHAUER and MARTA SAPENA: 
#         WE converted the Python code to R code, so we can run 
#         it for several DEM tiles.
#         We adjusted the cleaning methods, added a metadata.txt with 
#         used parameters, added option rmGRASSfolder, code to export
#         optional maps (areamap, circvarmap, slumapclean), 
#         added a SU_ID and area size to the cleaned slumap, remove 
#         artifacts by merging them with a neighbor.
#  The base functionality of the segmentation is still based on 
#  Alvioli, M., Marchesini, I., Reichenbach, P., Rossi, M., Ardizzone, F., Fiorucci, F., and Guzzetti, F.: 
#  Automatic delineation of geomorphological slope units with r.slopeunits v1.0 and their optimization for landslide susceptibility modeling, 
#  Geosci. Model Dev., 9, 3975–3991, https://doi.org/10.5194/gmd-9-3975-2016, 2016.
#
#########################################################################}}}
##########   A)  SETUP    ##################################################
#########################################################################{{{
rm(list = ls())

# install and load packages
list.of.packages <- c(
  "rstudioapi",
  "yaml",
  "rgrass",
  "terra",
  "sf",
  "tidyverse",
  "units",
  "whitebox"
)

new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]

if(length(new.packages)) {
  install.packages(new.packages, dep=TRUE)
}

lapply(list.of.packages, library, character.only = TRUE)

# set working path
setwd(dirname(getActiveDocumentContext()$path))  
getwd()
current_directory <- getwd()

# clear the PROJ_LIB from env_variables before doing library(rgdal)
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")
options(scipen=999) # prevents scientific notation in strings

# load yml file with data_paths
data_paths <- yaml.load_file("config.yml")
                                
# load DEMs and tiles for local run
path_alkis <- paste0(current_directory, "/", data_paths$alkis_boundaries_prep)
path_georisk <- paste0(current_directory, "/", data_paths$georisk_objects_prep)
setwd(data_paths$data_drive)
current_directory <- data_paths$data_drive
path_dem_5m <- data_paths$local$dem_5m
path_tiles1x1 <- data_paths$local$tiles_1x1
# create output folders
path_rslopeunits <- data_paths$local$rslopeunits_out
if(!dir.exists(paste0(current_directory, path_rslopeunits))) dir.create(paste0(current_directory, path_rslopeunits))
path_tmpDEM <- data_paths$local$dem_tmp
if(!dir.exists(paste0(current_directory, path_tmpDEM))) dir.create(paste0(current_directory, path_tmpDEM))


# load DEMs and tiles on HPC
path_dem_5m <- data_paths$hpc$dem_5m
path_alkis <- data_paths$hpc$alkis
path_tiles1x1 <- data_paths$hpc$tiles_1x1

# create output folders
path_rslopeunits <- data_paths$hpc$rslopeunits_out
if(!dir.exists(paste0(current_directory, path_rslopeunits))) dir.create(paste0(current_directory, path_rslopeunits))
path_tmpDEM <- data_paths$hpc$dem_tmp
if(!dir.exists(paste0(current_directory, path_tmpDEM))) dir.create(paste0(current_directory, path_tmpDEM))

# setup:
# needed in the current directory: 11_rslopeunits_admindistricts.R, config.yml
# in folder input: dem_5m, tiles_1x1, alkis_admin_boundaries
# make sure GRASS 7.8 is installed, hard code GRASSdir into rslopeunits function
# maybe rmGRASSfolder = TRUE will throw an error but until then slope units are already done and stored

#########################################################################}}}
##########   B)  load r.slopeunits function       ##########################
#########################################################################{{{

# Variables

#  demmap (required)
#  description: Input digital elevation model

#  slumap (required)
#  description: Output Slope Units layer (the main output)

#  thresh (required)
#  type: double
#  description: Initial threshold (m^2). Maximum size of exterior watershed basin. the ﬂow accumulation area (FA) threshold.
#  A low value of the contributing (FA) area t results in a dense hydrological network draining a large number of
#  small HBs, and a large value of t results in a reduced number of streams draining a smaller number of relatively large HBs.

#  areamin (required)
#  type: double
#  description: Minimum area (m^2) below which the slope unit is not further segmented. the minimum surface area for the SU.
#  in each iteration the SU_parent is split up into multiple candidate SU. If the average size of the candidate SU is > areamin, they are used, if < areamin they are discarded

#  cvmin (required)
#  type: double 
#  description: Minimum value of the circular variance (0.0-1.0) below which the slope unit is not further segmented. the minimum circular variance of terrain aspect within a slope unit.
#  a value of 0.1 of the circular variance represents grid cells all facing nearly in the same direction,
#  whereas a value of 0.6 represents more dispersed grid cells.
#  Small values of c result in more uniform HBs, and large values of c in less uniform HBs, in terms of terrain aspect.


#  rf (required)
#  type: integer
#  description: Factor used to iteratively reduce initial threshold: newthresh=thresh_i-thresh_i/reductionfactor.
#  The decrease of thres_i is faster for small values of r ≥ 2. Authors checked empirically that values of r > 10 lead to visually
#  better results, at least in their study area. This is due to the fact that a slow decrease of thresh_i allows for a better (ﬁner) control
#  on the subdivision of the parent half basin, HB_parent. On the other hand, a fast decrease obtained with r = 2 prevents the
#  algorithm from checking if intermediate values of ti produce a candidate SU. Thus, a slow decrease in thres_i results in a larger
#  number of iterations, which produce better results at the expenses of a longer computing time required to complete the iterations.

#  maxiteration (required)
#  type: integer 
#  description: maximum number of iteration to do before the procedure is in any case stopped.
#  the iterative procedure ends when the entire study area is subdivided into candidate SUs
#  that match the user requirements, in terms of minimum area and circular variance

#  plainsmap (optional)
#  description: Input raster map of alluvial_plains

#  slumapclean (optional)
#  description: Output Slope Units layer (the main output)

#  circvarmap (optional)
#  description: Output Circular Variance layer

#  areamap (optional)
#  description: Output Area layer; values in square meters

#  areamax (optional)
#  type: double
#  description: Maximum area (m^2) above which the slope unit is segmented irrespective of aspect

#  cleansize (optional)
#  description: Slope Units size to be removed, minimum possible size (planimetric area) for a slope unit

#  cleanmethod (optional)
#  description: if cleansize is set, choose the cleaning method (1,2 or 3). 
#  1: merges slope units with size < cleansize with their neighbors
#  2: cleans very narrow slope units and merges slope units with size < cleansize with their neighbors
#  3: more extensive cleaning, not available here (only Linux)

#  rmGRASSfolder (optional)
#  description: remove GRASS folder after all calculations. default is FALSE

#  metadata (optional)
#  description: generates a metadata.txt file documenting all used parameters. default is TRUE


cleanup <- function() {
  check_exi <- execGRASS('r.info',
                         flags = c('g','quiet'),
                         map = "slu_r",
                         intern = TRUE)[1]
  check_exi = as.integer(stringr::str_extract(check_exi, "\\d+"))
  
  if (!is.na(check_exi)) {
    cat("Removing temporary files\n")
    execGRASS("g.remove", flags=c("f", "quiet"), type="raster", pattern=c("slu_diversity*,slopeslutmp,aspectslutmp,maxacc_*,cvar_*,count_*,stddevslope_*,slu_r*,todo*"))
    execGRASS("g.remove", flags=c("f", "quiet"), type="raster", pattern=c("slu_clump,slu_count,aspect,seno,coseno,sumseno,sumcoseno,count,cvar"))
  }
  if (file.exists("MASK")) {
    execGRASS("g.remove", flags="f", type="raster", name="MASK")
  }
}

r.slopeunits <- function(out_path,demmap,slumap,thresh,areamin,cvmin,rf,maxiteration,plainsmap = NULL,slumapclean = NULL,circvarmap = NULL,areamap = NULL,areamax = NULL,cleansize = NULL, cleanmethod = NULL, rmGRASSfolder = FALSE, metadata = TRUE) {
  
  #########################
  ## set up grass session
  #########################
  start_time <- Sys.time()
  
  home = getwd()
  GRASSDir = "C:/Program Files/GRASS GIS 7.8"
  
  # GRASS folder to create the session and outputs
  if(dir.exists(file.path(getwd(),'GRASS')) == FALSE){
    dir.create(file.path(getwd(),'GRASS'))
  }
  
  GISDir = (file.path(getwd(),'GRASS'))
  loc = "Temp"
  
  ProjDir = file.path(GISDir,loc)
  PermDir = file.path(GISDir,loc,"PERMANENT")
  rastDir = file.path(GISDir,loc,"PERMANENT","cell")
  
  r = rast(demmap)# spatial frame object to set coordinate system
  # initialize grass
  initGRASS(
    gisBase = GRASSDir,
    gisDbase = GISDir,
    location = loc,
    mapset = "PERMANENT",
    SG = r,
    override = TRUE
  )
  
  setwd(PermDir)
  # initialize grass again with projection and working in the correct directory
  initGRASS(
    gisBase = GRASSDir,
    gisDbase = GISDir,
    location = loc,
    mapset = "PERMANENT",
    SG = r,
    override = TRUE
  )
  
  #########################
  ## start r.slopeunits
  #########################
  
  # variables and parameters
  dem <- demmap
  if (!is.null(plainsmap)) {
    plains <- plainsmap
  }
  slumap <- slumap
  circvarmap <- circvarmap
  areamap <- areamap
  areamap_init <- areamap
  th <- as.numeric(thresh)
  amin <- as.numeric(areamin)
  cvarmin <- as.numeric(cvmin)
  red <- as.integer(rf)
  maxiter <- as.integer(maxiteration)
  cleansize_init <- cleansize
  
  if (!is.null(cleansize)) {
    cleansize <- as.integer(cleansize)
    if (!is.null(slumapclean)) {
      slumapclean <- slumapclean
    } else {
      stop("When cleansize is provided, slumapclean is mandatory.")
    }
  }
  # import dem
  execGRASS("r.in.gdal",
            flags = c("overwrite", "o","quiet"),
            ignore.stderr= TRUE,
            input = dem,
            output = "dem_tile"
  )
  
  # set region, align and get parameters
  region <- execGRASS("g.region", 
                      flags="g", 
                      align = "dem_tile",
                      intern = TRUE)
  # resolution
  nsres <-as.numeric(gsub('nsres=','',region[grep('nsres', region)]))
  ewres <-as.numeric(gsub('ewres=','',region[grep('ewres', region)]))
  
  thc <- as.integer(th / (nsres * ewres))
  aminc <- as.integer(amin / (nsres * ewres))
  
  if (!is.null(areamax)) {
    # in square meters
    amax <- as.numeric(areamax)
    # in cells units
    amaxc <- as.integer(amax / (nsres * ewres))
  }
  
  # setting the mask on the DTM
  execGRASS("r.mask", flags = c("overwrite","quiet"), raster="dem_tile")
  
  # generating the aspect layer
  execGRASS("r.slope.aspect", elevation="dem_tile", aspect="aspectslutmp", flags = c("overwrite","quiet"))
  
  # printing something
  cat("Initial threshold (cells) is :", thc, "\n")
  cat("Initial minimum area (cells) is :", aminc, "\n")
  
  # calculating sin and cosin of the aspect layer
  execGRASS("r.mapcalc", expression="coseno = cos( aspectslutmp )", flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression="seno = sin( aspectslutmp )", flags = c("overwrite","quiet"))
  
  # setting counters and base layers for the next "while loop"
  counter <- 0
  last_counter <- counter - 1
  control <- 1
  # get number of cells
  i <- execGRASS('r.info',
                 flags = c('g','quiet'),
                 map = "dem_tile",
                 intern = TRUE)
  control_lastrun <- as.numeric(gsub('cells=','',i[grep('cells', i)]))
  
  execGRASS("r.mapcalc", expression="slu_r_0 = null()", flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression="cvar_0 = null()", flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression="count_0 = null()", flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression="slu_r_todo = 1", flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression="slu_r_todo_0 = 1", flags = c("overwrite","quiet"))
  
  #starting the loop. The loop stops when: there are no halfbasins extracted (control=0), 
  #OR the number of allowed iteration is exceeded (counter>maxiter) OR the threshold 
  #(cells) is greather/equal than the reduction factor (thc >= red) otherwise int(thc-thc/red) 
  #remains equal to thc
  while (control > 0 && counter < maxiter && thc >= red) {
    
    # generating the half-basins
    execGRASS("r.watershed", elevation="dem_tile", half_basin="slu_r_tmp", threshold=thc, flags = c("overwrite","quiet", "a", "b", "s"))
    
    if (!is.null(plainsmap)) {
      execGRASS("r.mapcalc", expression="slu_r = if(isnull(a), b, null())", a=plains, b="slu_r_tmp", flags = c("overwrite","quiet"))
    } else {
      execGRASS("g.copy", raster=c("slu_r_tmp", "slu_r"), flags = c("overwrite","quiet"))
    }
    
    execGRASS("r.mask", raster="slu_r_todo", flags = c("overwrite","quiet"))
    execGRASS("r.stats.zonal", base="slu_r", cover="coseno", method="count", output="count", flags = c("overwrite","quiet"))
    execGRASS("r.stats.zonal", base="slu_r", cover="coseno", method="sum", output="sumcoseno", flags = c("overwrite","quiet"))
    execGRASS("r.stats.zonal", base="slu_r", cover="seno", method="sum", output="sumseno", flags = c("overwrite","quiet"))
    
    #creating, for each half-basin, the layer where the circular variance is stored (cvar). 
    #Circular variance is 1-R/n, R is the magnitude of the vectorial sum of all the unit
    #vectors of the aspect layer in each polygon and n is the number of unit vectors (and
    #cells) involved in the sum
    execGRASS("r.mapcalc", expression="cvar = 1 - (sqrt((sumseno^2) + (sumcoseno^2)) / count)", flags = c("overwrite","quiet"))
    execGRASS("r.mask", flags = c("quiet","r"))
    
    #selecting half-basins where area is larger than the minimum area and the average
    #unit vector is smaller than the unit vector threshold  
    if (!is.null(areamax)) {
      execGRASS("r.mapcalc", expression=paste0("slu_r_todo = if((count > ",amaxc," || (count > ",aminc," && cvar > ",cvarmin,")), slu_r, null())"), flags = c("overwrite","quiet"))
      execGRASS("g.copy", raster=c("count", paste0("count_prova_", counter)), flags = c("overwrite","quiet"))
    } else {
      execGRASS("r.mapcalc", expression=paste0("slu_r_todo = if((count > ",aminc," && cvar > ",cvarmin,"), slu_r, null())"), flags = c("overwrite","quiet"))
    }
    
    #checking that there actually are half-basins with area greater than areamin
    #and circular variance greater than cvarmin. otherwise the loop exits
    s <- execGRASS("r.univar", map="slu_r_todo", flags = c("g","quiet"),intern = TRUE)
    kv <- strsplit(s, "\n")[[1]]
    
    if (kv > 1) {
      # increasing counter
      last_counter <- counter
      counter <- counter + 1
      # patching the current half-basins, cvar, and counter that were not selected
      # in the previous steps with those that come from the previous step of the loop
      execGRASS("g.copy", raster=paste0("slu_r_todo,slu_r_todo_", counter), flags = c("quiet"))
      execGRASS("r.mask", raster="slu_r_todo", flags = c("i","overwrite","quiet"))
      execGRASS("r.patch", input=c(paste0("slu_r_", last_counter), "slu_r"), output=paste0("slu_r_", counter), flags = c("overwrite","quiet"))
      execGRASS("g.copy", raster=c(paste0("slu_r_", counter), paste0("slu_r_prova_", counter)), flags = c("overwrite","quiet"))
      execGRASS("r.patch", input=c(paste0("cvar_", last_counter), "cvar"), output=paste0("cvar_", counter), flags = c("overwrite","quiet"))
      execGRASS("r.patch", input=c(paste0("count_", last_counter), "count"), output=paste0("count_", counter), flags = c("overwrite","quiet"))
      execGRASS("r.mask", flags = c("r","quiet"))
      
      # rejecting partition if average area of new half-basins is less than amin;
      # not effective on large areas if areamax is present
      # slu_r_"counter" is a raster of the already finished slope units
      # slu_r_todo_"counter" is a raster of the slope units that didnt hit the areamin or cvmin threshold and are further segmented
      # slu_r_diversity_"counter" is a raster containing for each not finished slope unit the diversity of values within the persisting SU (in %%)
      # slu_r_
      # todocount_"counter" is number of raster tiles (here 1x1m) in the not finished slopeunits of slu_r_todo_"counter"   
      if (counter > 0) {
        if (!is.null(areamax)) {
          if (counter == 1) {
            execGRASS("r.mapcalc", expression="count_prova_ = 1", flags = c("overwrite","quiet"))
          }
          execGRASS("r.mapcalc", expression=paste0("slu_r_large = if((count_prova_ > ",amaxc,"), 1, null())"), flags = c("overwrite","quiet"))
          execGRASS("r.mapcalc", expression=paste0("MASK = if(isnull(slu_r_large), if(isnull(",paste0("slu_r_", counter),"), if(isnull(",paste0("slu_r_", counter),"), null(), 1), null()), slu_r_large)"), flags = c("overwrite","quiet"))
          execGRASS("g.copy", raster=c("MASK", paste0("mask", counter)), flags = c("overwrite","quiet"))
        } else {
          execGRASS("r.mask", raster=paste0("slu_r_", counter), flags = c("quiet"))
        }
        
        z <- execGRASS("r.univar", map=paste0("slu_r_todo_", last_counter), flags = c("g","quiet"),intern = TRUE)
        kvz <- strsplit(z, "\n")[[1]]
        
        if (kvz > 1) {
          en <- as.integer(stringr::str_extract(kvz, "\\d+"))
          cat("Univar:", en, "\n")
          
          if (en > 0) {
            execGRASS("r.statistics", base=paste0("slu_r_todo_", last_counter), cover="slu_r", method="diversity", output=paste0("slu_diversity_", counter), flags = c("overwrite","quiet"))
            execGRASS("r.stats.zonal", base=paste0("slu_r_todo_", last_counter), cover="coseno", method="count", output=paste0("todocount_", counter), flags = c("overwrite","quiet"))
            execGRASS("r.mapcalc", expression=paste0("slu_r_test_",counter," =  todocount_",counter," / slu_diversity_",counter), flags = c("overwrite","quiet"))
            execGRASS("r.mapcalc", expression=paste0("slu_r_corr_",counter," = if((",paste0("slu_r_test_", counter)," <",aminc,"), ",paste0("slu_r_todo_", last_counter),", null())"), flags = c("overwrite","quiet"))
            execGRASS("r.mask", flags = c("r", "quiet"))
            execGRASS("r.patch", input=c(paste0("slu_r_corr_", counter), paste0("slu_r_", counter)), output=paste0("slu_r_", counter), flags = c("overwrite","quiet"))
          } else {
            execGRASS("r.mask", flags = c("r", "quiet"))
          }
        } else {
          execGRASS("r.mask", flags = c("r", "quiet"))
        }
        
        control <- as.integer(stringr::str_extract(kv, "\\d+"))
        thc <- as.integer(thc - thc / red)
        thhect <- thc * nsres * ewres / 10000
        cat("Threshold (hectars) is:", thhect, "\n")
        cat("No. of cells to be still classified as SLU is:", control, ". Loop done:", counter, "\n")
      } else {
        cat("Nothing to do, ready to write the outputs\n")
        control <- 0
      }
    } else {
      # exit the loop
      cat("Nothing to do, ready to write the outputs\n")
      control <- 0
    }
  }
  
  # depending on how the while loop is exited, the slu_r_$counter may have some small holes. Here we fill them.
  execGRASS("r.mapcalc", expression=paste0("slu_r_",counter," = if(isnull(",paste0("slu_r_", counter),"), slu_r, ",paste0("slu_r_", counter),")"), flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression=paste0("cvar_",counter," = ",paste0("cvar_", last_counter)), flags = c("overwrite","quiet"))
  execGRASS("r.mapcalc", expression=paste0("count_",counter," = ",paste0("count_", last_counter)), flags = c("overwrite","quiet"))
  
  # preparing the outputs
  execGRASS("r.mapcalc", expression=paste0("slumap_1 = ",paste0("slu_r_", counter)) , flags = c("overwrite","quiet"))
  
  # add areas where DEM exists, and SUs do not exist
  if (!is.null(plainsmap)) {
    execGRASS("r.mapcalc", expression=paste0("slumap_2 = if(isnull(slumap_1), if(isnull(",plains,"), if(isnull(dem_tile), null(), 1), null()), slumap_1)"), flags = c("overwrite","quiet"))
  } else {
    execGRASS("r.mapcalc", expression="slumap_2 = if(isnull(slumap_1), if(isnull(dem_tile), null(), 1), slumap_1)",  flags = c("overwrite","quiet"))
  }
  
  execGRASS("r.clump", input="slumap_2", output=slumap, flags = c("overwrite","quiet"))
  execGRASS("g.remove", type="raster", name=c("slumap_1", "slumap_2"), flags = c("f","quiet"))
  execGRASS("r.colors", map=paste0("slu_r_", counter), color="random", flags = c("quiet"))
  
  
  
  if (!is.null(circvarmap)) {
    execGRASS("r.mapcalc", expression=paste0(circvarmap," = cvar_",counter),  flags = c("overwrite","quiet"))
    
    execGRASS("r.to.vect",
              flags = c("overwrite","quiet"),
              input = circvarmap,
              output = paste0(circvarmap,"_vect"),
              type = "area")
    
    # export circvar map as polygons in Geopackage
    execGRASS("v.out.ogr",
              flags = c("overwrite","quiet"),
              ignore.stderr= TRUE,
              input = paste0(circvarmap,"_vect"),
              output = paste0(out_path,slumap,"_circvar.gpkg"),
              layer = paste0(circvarmap,"_vect"),
              format = "GPKG")
    
  }
  
  if (!is.null(areamap)) {
    execGRASS("r.mapcalc", expression=paste0(areamap," = count_",counter," * ",nsres," * ",ewres), flags = c("overwrite","quiet"))
    
    execGRASS("r.to.vect",
              flags = c("overwrite","quiet"),
              input = areamap,
              output = paste0(areamap_init,"_vect"),
              type = "area")
    
    # export area map as polygons in Geopackage
    execGRASS("v.out.ogr",
              flags = c("overwrite","quiet"),
              ignore.stderr= TRUE,
              input = paste0(areamap_init,"_vect"),
              output = paste0(out_path,slumap,"_area.gpkg"),
              layer = paste0(areamap_init,"_vect"),
              format = "GPKG")
  }
  
  if (!is.null(cleansize)) {
    if (is.null(cleanmethod)) {
      stop("Please define method for cleaning the slope units (1,2 or 3). \n")
    }
    else if (cleanmethod == 1) {
      cat(" -- we want QUICK cleaning of small-sized areas: METHOD 1 --\n")
      execGRASS("r.mask", raster="dem_tile", flags = c("overwrite","quiet"))
      areamap <- "areamap"
      execGRASS("r.clump", input=slumap, output="slu_clump", flags = c("overwrite","quiet"))
      execGRASS("r.stats.zonal", base="slu_clump", cover="slu_clump", method="count", output="slu_count", flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("areamap = slu_count * ",nsres," * ",ewres), flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("slu_r_clean = if((areamap > ",cleansize,"), ",slumap,", null())"), flags = c("overwrite","quiet"))
      #cleansize <- cleansize / (nsres * ewres)
      growdist <- as.integer((10 * cleansize / 3.14)^0.5)
      execGRASS("r.grow", input="slu_r_clean", output="slu_r_grow", radius=growdist, flags = c("overwrite","quiet"))
    }
    
    else if (cleanmethod == 2) {
      cat(" -- we want QUICK cleaning of small-sized areas and stripes: METHOD 2 --\n")
      # from method 1
      execGRASS("r.mask", raster="dem_tile", flags = c("overwrite","quiet"))
      areamap <- "areamap"
      execGRASS("r.clump", input=slumap, output="slu_clump", flags = c("overwrite","quiet"))
      execGRASS("r.stats.zonal", base="slu_clump", cover="slu_clump", method="count", output="slu_count", flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("areamap = slu_count * ",nsres," * ",ewres), flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("slu_r_clean = if((areamap > ",cleansize,"), ",slumap,", null())"), flags = c("overwrite","quiet"))
      #cleansize <- cleansize / (nsres * ewres)
      growdist <- as.integer((10 * cleansize / 3.14)^0.5)
      execGRASS("r.grow", input="slu_r_clean", output="slu_r_grow", radius=growdist, flags = c("overwrite","quiet"))
      # additional for method 2
      execGRASS("r.neighbors", input = "slu_r_grow", output = 'slu_diversity', method = 'diversity', size = 5, flags = c("overwrite", "quiet"))
      execGRASS("r.mapcalc", expression = "slu_diversity_nobordi = if((slu_diversity == 1),1,null())", flags = c("overwrite", "quiet"))
      execGRASS("r.grow", input = 'slu_diversity_nobordi', output = 'slu_diversity_nobordi_grow', radius = 1.01, flags = c("overwrite", "quiet"))
      execGRASS("r.mapcalc",expression = "slu_finale_nobordi = if(isnull(slu_diversity_nobordi_grow),null(), slu_r_grow)", flags = c("overwrite", "quiet"))
      execGRASS("r.grow", input = "slu_finale_nobordi", output = "slu_no_stripes", radius = 1000, flags = c("overwrite", "quiet"))
      execGRASS("r.mapcalc", expression="slu_r_grow = int(slu_no_stripes)", flags = c("overwrite", "quiet")) #here not sure if int() works or rather as.integer()
      execGRASS("g.remove", type = "raster", name = c("slu_diversity","slu_diversity_nobordi","slu_diversity_nobordi_grow","slu_finale_nobordi","slu_no_stripes"), flags = c("f", "quiet"))
      
      #--
      if (!is.null(plainsmap)) {
        execGRASS("r.mapcalc", expression=paste0(slumapclean, " = if(isnull(",plains,"), if(isnull(dem_tile), null(), int(slu_r_grow)), null())"), flags = c("overwrite","quiet"))
      } else {
        execGRASS("r.mapcalc", expression=paste0(slumapclean, " = if(isnull(dem_tile), null(), slu_r_grow)"), flags = c("overwrite","quiet"))
      }
      execGRASS("r.clump", input=slumapclean, output="slu_clump", flags = c("overwrite","quiet"))
      execGRASS("r.stats.zonal", base="slu_clump", cover="slu_clump", method="count", output="slu_count", flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("areamap = slu_count * ",nsres," * ",ewres), flags = c("overwrite","quiet"))
      execGRASS("r.mapcalc", expression=paste0("slu_r_clean = if((areamap > ",cleansize,"), ",slumapclean,", null())"), flags = c("overwrite","quiet"))
      execGRASS("r.grow", input="slu_r_clean", output="slu_r_grow", radius=growdist, flags = c("overwrite","quiet"))
    }
    
    else if (cleanmethod == 3) {
      cat(" -- Perform detailed cleaning of small-sized areas (slow): METHOD 3 --\n")
      ## cleanmethod runs via an external bash code, it needs Linux and will those not be used
      systeminfo <- Sys.info()["sysname"]
      if(systeminfo == "Windows"){
        stop("cleanmethod 3 is not availible in Windows, only in Linux. It uses an external bash code. \n Please use a different cleaning method. \n")
      } else if(systeminfo == "Linux") {
        warning("manually adjust the path to clean_method_3.sh")
        execGRASS("r.to.vect", input=slumap, output="slu_v_grow", type="area", flags = c("overwrite","quiet"))
        execGRASS("r.slope.aspect", elevation=dem, aspect="aspect_slu", flags = c("overwrite","quiet"))
        #os.system('data_path/clean_method_3.sh slu_v_grow vect2 %s' % cleansize)
        
        # applying method 2 at the end
        execGRASS("v.to.rast", input="vect2", output="rast2", use="cat", flags = c("overwrite","quiet"))
        execGRASS("r.neighbors", input="rast2", output="slu_diversity", method="diversity", size=5, flags = c("overwrite","quiet"))
        execGRASS("r.mapcalc", expression = "slu_diversity_nobordi = if((slu_diversity == 1),1,null())", flags = c("overwrite", "quiet"))
        execGRASS("r.grow", input="slu_diversity_nobordi", output="slu_diversity_nobordi_grow", radius=1.01, flags = c("overwrite","quiet"))
        execGRASS("r.mapcalc",expression = "slu_finale_nobordi = if(isnull(slu_diversity_nobordi_grow),null(), rast2)", flags = c("overwrite", "quiet"))
        execGRASS("r.grow", input="slu_finale_nobordi", output="slu_r_grow", radius=1000, flags = c("overwrite","quiet"))
        execGRASS("r.mapcalc", expression="rast2 = int(slu_r_grow)", flags = c("overwrite", "quiet")) #here not sure if int() works or rather as.integer()
        execGRASS("g.remove", type="raster", name="slu_diversity,slu_diversity_nobordi,slu_diversity_nobordi_grow,slu_finale_nobordi,rast2", flags = c("f","quiet"))
        execGRASS("g.remove", type="vector", name="slu_v_grow,vect2", flags = c("f","quiet"))
      }
    }
    
    if (!is.null(plainsmap)) {
      execGRASS("r.mapcalc", expression=paste0(slumapclean, " = if(isnull(",plains,"), if(isnull(dem_tile), null(), int(slu_r_grow)), null())"), flags = c("overwrite","quiet"))
    } else {
      execGRASS("r.mapcalc", expression=paste0(slumapclean, " = if(isnull(dem_tile), null(), slu_r_grow)"), flags = c("overwrite","quiet"))
    }
    
    execGRASS("r.to.vect",
              flags = c("overwrite","quiet"),
              input = slumapclean,
              output = paste0(slumapclean,"_vect"),
              type = "area")
    
    # export cleaned Slope Units as polygons in Geopackage
    execGRASS("v.out.ogr",
              flags = c("overwrite","quiet"),
              ignore.stderr= TRUE,
              input = paste0(slumapclean,"_vect"),
              output = paste0(out_path,slumap,"_clean.gpkg"),
              layer = paste0(slumapclean,"_vect"),
              format = "GPKG")
  }
  
  #convert raster slumap to vector
  execGRASS("r.to.vect",
            flags = c("overwrite","quiet"),
            input = slumap,
            output = paste0(slumap,"_vect"),
            type = "area")
  
  # export final Slope Units as polygons in Geopackage
  execGRASS("v.out.ogr",
            flags = c("overwrite","quiet"),
            ignore.stderr= TRUE,
            input = paste0(slumap,"_vect"),
            output = paste0(out_path,slumap,".gpkg"),
            layer = paste0(slumap,"_vect"),
            format = "GPKG")
  cat("Geopackage with slope units generated: ", out_path,slumap,".gpkg", "\n", sep = "")
  
  
  # merge the single optional output maps to one GPKG with multiple layers
  if(!is.null(circvarmap)) {
    export_cirvarmap <- st_read(paste0(out_path,slumap,"_circvar.gpkg"), quiet = TRUE)
    export_cirvarmap <- export_cirvarmap %>% rename(circvar = value) 
    st_write(export_cirvarmap, dsn = paste0(out_path,slumap,".gpkg"), layer = circvarmap, driver = "GPKG", append = TRUE, quiet = TRUE)
    file.remove(paste0(out_path,slumap,"_circvar.gpkg"))
  }
  if(!is.null(areamap_init)) {
    export_areamap <- st_read(paste0(out_path,slumap,"_area.gpkg"), quiet = TRUE)
    st_write(export_areamap, dsn = paste0(out_path,slumap,".gpkg"), layer = areamap_init, driver = "GPKG", append = TRUE, quiet = TRUE)
    file.remove(paste0(out_path,slumap,"_area.gpkg"))
  }
  if(!is.null(cleansize)) {
    export_slumapclean <- st_read(paste0(out_path,slumap,"_clean.gpkg"), quiet = TRUE)
    export_slumapclean$area_m2 <- as.numeric(st_area(export_slumapclean)) 
    export_slumapclean$SU_ID <- seq(1:nrow(export_slumapclean))
    
    # set the threshold size for artifacts to 100 m^2
    thresh_artifacts <- 100
    
    # get the artifacts and their neighbors
    artifacts <- export_slumapclean %>% filter(area_m2 <= thresh_artifacts)
    # if there are artifacts, clean them out by merging them to one of their neighbors
    if(nrow(artifacts) > 0){
      for (i in 1:nrow(artifacts)) {
        neighbors_artifacts <- st_touches(artifacts, export_slumapclean, sparse = FALSE)
        artifact <- artifacts[i, ]
        # get index of the artifact in export_slumapclean
        artifact_id <- artifacts$SU_ID[i]
        # get indices of the neighbors for i-th artifact
        neighbors_id <- export_slumapclean$SU_ID[which(neighbors_artifacts[i,])]
        neighbors_id <- neighbors_id[neighbors_id !=artifact_id]
        
        # check to only use SU that share a border on a side, not only on one point at a corner
        neighbors <- export_slumapclean[export_slumapclean$SU_ID %in% neighbors_id,]
        neighbors <- neighbors[as.numeric(st_length(st_intersection(artifact, neighbors))) >= 1, ]
        # select a neighbor to which artifact is merged
        neighbor <- neighbors[1,]
        neighbor_id <- neighbor$SU_ID
        # merge the two polygons
        slopeunits_merged <- artifact %>% 
          st_union(neighbor) %>%
          st_boundary() %>% 
          st_cast("POLYGON") %>%
          select(geom)
        
        # replace attributes with the values of the larger neighbor, update area size
        slopeunits_merged$cat <- neighbor$cat
        slopeunits_merged$value <- neighbor$SU_ID
        slopeunits_merged$area_m2 <- as.numeric(st_area(slopeunits_merged))
        slopeunits_merged$SU_ID <- neighbor$SU_ID
        
        # drop artifact and old version of neighbor
        export_slumapclean <- export_slumapclean %>% 
          filter(!(SU_ID %in% neighbor_id | SU_ID %in% artifact_id))
        
        # rbind merged slope unit to the sf
        export_slumapclean <- rbind(export_slumapclean, slopeunits_merged)
        
      }
    }
    
    # export
    st_write(export_slumapclean, dsn = paste0(out_path,slumap,".gpkg"), layer = slumapclean, driver = "GPKG", append = TRUE, quiet = TRUE)
    file.remove(paste0(out_path,slumap,"_clean.gpkg"))
  }
  
  
  # clear GRASS temp variables
  cleanup()
  
  # print computation time
  end_time <- Sys.time()
  comput_time <- end_time - start_time
  cat("Computing time of r.slopeunits:", round(comput_time, 2), attributes(comput_time)$units, "\n")
  
  # Metadata information, export in a txt file
  if(metadata){
    metadata <- c(
      paste("Date:", as.Date(start_time)),
      paste("Computation time:", round(comput_time, 2), attributes(comput_time)$units, "\n"),
      "mandatory parameters",
      paste("area of interest:", area_of_interest),
      paste("out_path:", out_path),
      paste("demmap:", demmap),
      paste("slumap: ", slumap, ".gpkg", sep = ""),
      paste("thresh:", thresh),
      paste("areamin:", areamin),
      paste("cvmin:", cvmin),
      paste("rf:", rf),
      paste("maxiteration:", maxiteration, "\n"),
      "optional parameters",
      paste("plainsmap:", plainsmap),
      paste("slumapclean: ", slumapclean),
      paste("circvarmap: ", circvarmap),
      paste("areamap:", areamap_init),
      paste("areamax:", areamax),
      paste("cleansize:", cleansize_init),
      paste("cleanmethod:", cleanmethod)
    )
    # Write metadata to a txt file
    writeLines(text = metadata, paste0(out_path, slumap, "_metadata.txt"))
    cat("Documentation file generated: ", slumap, "_metadata.txt", "\n", sep = "")
  }
  
  setwd(home)
  
  # remove GRASS folder if rmGRASSfolder = TRUE
  if(rmGRASSfolder){
    unlink(file.path(home, "GRASS"), recursive = TRUE)
    if (!file.exists(file.path(home, "GRASS"))) {
      cat("GRASS folder successfully deleted.\n")
    } else {
      cat("Error deleting GRASS folder.\n")
    }
  }
  
}


#########################################################################}}}
##########   C)  calculate rslopeunits       ###############################
#########################################################################{{{

# load data, check if they have the same crs
dem_cog_5m <- rast(path_dem_5m)
dem <- dem_cog_5m
alkis_regierungsbezirke <- vect(path_alkis, layer = "alkis_regierungsbezirke")
if(crs(alkis_regierungsbezirke)!=crs(dem)) stop("CRS of administrative districts and DEM are different")


#### select the aoi or multiple aois to loop through ####
aois <- c("Oberfranken", "Unterfranken", "Mittelfranken", "Schwaben", "Oberbayern", "Oberpfalz", "Niederbayern")

for(area_of_interest in aois){
  # if slopeunits already exist for an aoi, jump to the next region
  if(file.exists(paste0(path_rslopeunits, "rslopeunits_admindistrict_georisk_", area_of_interest, ".gpkg"))) {
    cat("slopeunits for area", area_of_interest, "already exist, jump to next administrative district \n")
    next
  }
  # crop the dem to the aoi
  aoi_geom <- alkis_regierungsbezirke[alkis_regierungsbezirke$bezirkname == area_of_interest, !grepl("pop|age|youth|income", names(alkis_regierungsbezirke))]
  aoi_geom_buffered <- buffer(aoi_geom, width = 5000)
  
  dem_i <- terra::crop(dem, aoi_geom_buffered, snap = "in")
  dem_i <- terra::mask(dem_i, aoi_geom_buffered, filename=paste0(path_tmpDEM, "DEM_5m_", area_of_interest, ".tif"), overwrite=TRUE)

  #### run function for the whole aoi with DEM resolution of 5m
 r.slopeunits(out_path = paste0(current_directory, "/", path_rslopeunits),
              demmap = paste0(current_directory, "/", path_tmpDEM, "DEM_5m_", area_of_interest, ".tif"),
              slumap = paste0("rslopeunits_admindiscrict_", area_of_interest),
              thresh = 2000000,
              areamin = 500000,
              cvmin = 0.2,
              rf = 5,
              maxiteration = 30,
              areamax = 3500000,
              cleansize = 30000,
              cleanmethod = 2,
              slumapclean = paste0("rslopeunits_admindiscrict_", area_of_interest, "_clean"),
              rmGRASSfolder = TRUE)


#########################################################################}}}
##########   D)  set unique IDs and discard slope units at border ##########
#########################################################################{{{
  # give unique ID 
  slopeunits <- st_read(paste0(path_rslopeunits, "rslopeunits_admindiscrict_", area_of_interest, ".gpkg"), 
                        layer = paste0("rslopeunits_admindiscrict_", area_of_interest, "_clean"))
  slopeunits$SU_ID <- as.numeric(paste0(aoi_geom$mun_code[1], sprintf("%07d",slopeunits$SU_ID)))
  
  # use all slope units laying within the aoi
  aoi_buffered_sf <- st_as_sf(aoi_geom_buffered)
  aoi_buffered_outline <- st_cast(aoi_buffered_sf, "LINESTRING")
  slopeunits_touch_border <- st_intersects(slopeunits, aoi_buffered_outline, sparse = F)
  # add a variable indicating it the slope unit touches the boundary (value=1)
  slopeunits$touches_border <- rowSums(slopeunits_touch_border, na.rm = TRUE)
  slopeunits <- slopeunits %>% filter(touches_border == 0)
  slopeunits <- subset(slopeunits, select = -c(touches_border))
  
  slopeunits <- st_make_valid(slopeunits)
  
  #one gap in slope units in Schwaben, because there is a hole in the DEM, will gap
  if(area_of_interest == "Schwaben"){
    # add field to dissolve all slope units, to look for gaps
    slopeunits$gaps_Schwaben <- 1
    slopeunits_dissolve <- slopeunits %>% group_by(gaps_Schwaben) %>% summarize()

    # now we fill in those gaps
    slopeunits_dis_all <-  slopeunits %>% group_by(gaps_Schwaben) %>% summarize() %>%
      st_cast("POLYGON") %>%  st_cast("LINESTRING") %>%
      st_cast("POLYGON") %>% summarize()

    # the difference between both gives the polygons of the gaps
    slopeunits_gaps <- st_difference(slopeunits_dis_all, slopeunits_dissolve)
    slopeunits_gaps <- st_cast(slopeunits_gaps, "POLYGON")
    
    slopeunits_gaps_bavaria <- st_within(slopeunits_gaps, st_as_sf(alkis_regierungsbezirke), sparse = F)
    slopeunits_gaps$in_bavaria <- rowSums(slopeunits_gaps_bavaria, na.rm = TRUE)
    slopeunits_gaps <- slopeunits_gaps %>% filter(in_bavaria != 0)
    slopeunits_gaps <- subset(slopeunits_gaps, select = -c(in_bavaria))
    
    slopeunits_gaps$cat <- NA
    slopeunits_gaps$value <- NA
    slopeunits_gaps$area_m2 <- as.numeric(st_area(slopeunits_gaps))
    slopeunits_gaps$SU_ID <- max(slopeunits$SU_ID) + 1
    slopeunits <- rbind(slopeunits, slopeunits_gaps)
    slopeunits <- subset(slopeunits, select = -c(gaps_Schwaben))
  }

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
  joined_data <- st_join(slopeunits, GEORISK, left = TRUE)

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
  slopeunits <- left_join(slopeunits, subset(as.data.frame(pivot_data), select = -geom), by = "SU_ID")


  st_write(slopeunits, paste0(path_rslopeunits, "rslopeunits_admindistrict_georisk_", area_of_interest, ".gpkg"), driver = "GPKG", append = FALSE, overwrite = TRUE,
         layer = paste0("rslopeunits_admindiscrict_", area_of_interest, "_clean"))
  rm("dem_i")
  
}


    
#########################################################################}}}
##########   E)  function for merging slope unit maps  #####################
#########################################################################{{{

# parameters: 
# 
#   input_slumaps:    list or vector of all single slope unit maps that 
#                     shall be joined (as GPKG from r.slopeunits)
#
#   use_slumapclean:  TRUE means that the cleaned slumaps from the input GPKG are used
#                     FALSE means that uncleaned slumaps in the input GPKG are used
#
#   tiles_bavaria:    data path to GPKG with all 1x1m tiles covering bavaria. also needed if DEM is 5m resolution
#
#   output_path:      path where output "rslopeunits_all.gpkg" is saved
#
#   n_border_tiles:   number of 1km tiles that are discarded at the border of the slumap.
#                     Is needed because slumaps near to the border (but not touching it) 
#                     are oftentimes different/wrong.
#                     when working with n_border_tiles = 0, in st_intersect of centroids 
#                     and existing slumaps, holes appear





merge_slopeunits <- function(input_slumaps, use_slumapclean, n_border_tiles, tiles_bavaria, output_path, mapnr = NULL){
  # load tiles for whole Bavaria and extract lon and lat grid number
  tiles_bavaria <- st_read(tiles_bavaria, quiet = TRUE)
  tiles_bavaria$id_lon <- substr(tiles_bavaria$id, 7, nchar(tiles_bavaria$id)-7)
  tiles_bavaria$id_lat <- substr(tiles_bavaria$id, 12, nchar(tiles_bavaria$id)-2)
  tiles_bavaria_border <- tiles_bavaria %>% st_union %>% st_boundary
  map_nr <- mapnr
  
  # generate empty slumap_all sf data frame
  slumap_all <- st_sf(cat = as.numeric(0),
                      value = as.numeric(0),
                      geometry = st_sfc(st_polygon()))
  slumap_all <- slumap_all [-1,] 
  
  used_tiles <- c()
  
  for(i in 1:length(input_slumaps)){
    mapi <- input_slumaps[[i]]
    # if cleaned slumaps shall be used: get layer name and load this layer, otherwise use uncleaned slumap
    if(use_slumapclean){
      slumap_layers <- st_layers(mapi)$name
      index_clean <- grep("clean", slumap_layers)
      clean_slumap <- slumap_layers[index_clean]
      slumap_i_big <- st_read(mapi, layer = clean_slumap, quiet = TRUE)
      slumap_i_big <- st_make_valid(slumap_i_big)
    } else {
      slumap_layers <- st_layers(mapi)$name
      index_unclean <- grep("vect", slumap_layers)
      unclean_slumap <- slumap_layers[index_unclean]
      slumap_i_big <- st_read(mapi, layer = unclean_slumap, quiet = TRUE)
      slumap_i_big <- st_make_valid(slumap_i_big)
    }
    
    # tiles for which area the slumap was calculated
    tiles_crop <- st_collection_extract(st_crop(tiles_bavaria, slumap_i_big), "POLYGON")
    # boundary of the area with calculated slumap as a linestring
    #tiles_boundary <-  tiles_crop %>% summarize() %>%  st_cast("LINESTRING")
    tiles_boundary <-  tiles_crop %>% st_bbox() %>% st_as_sfc() %>% st_cast("LINESTRING")
    
    # extract tile IDs, that are not at the border of the slumap 
    id_lon_noborders <- tiles_crop %>% 
      filter(id_lon > unique(sort(id_lon))[1:n_border_tiles][n_border_tiles], id_lon < unique(sort(id_lon, decreasing = TRUE))[1:n_border_tiles][n_border_tiles]) %>% 
      pull(id_lon)
    id_lat_noborders <- tiles_crop %>% 
      filter(id_lat > unique(sort(id_lat))[1:n_border_tiles][n_border_tiles], id_lat < unique(sort(id_lat, decreasing = TRUE))[1:n_border_tiles][n_border_tiles]) %>% 
      pull(id_lat)
    
    # add those tiles again, that are touching the Bavarian border
    tiles_at_border <- tiles_crop[st_touches(tiles_crop, tiles_bavaria_border, sparse = FALSE),]
    tiles_at_border <- tiles_at_border %>% filter(!(id %in% used_tiles))
    
    # mask of tiles without bordering tiles
    tiles_no_overlap <- tiles_crop %>%
      filter(id_lon %in% id_lon_noborders & id_lat %in% id_lat_noborders) %>%
      rbind(tiles_at_border) %>% 
      unique()
    used_tiles <- used_tiles %>% c(tiles_no_overlap$id)
    mask_noborder <- tiles_no_overlap %>% st_union()
    mask_noborder <- st_sf(geometry = mask_noborder)
    
    # use all slope units laying within the mask_noborder 
    pol_within <- st_within(slumap_i_big, mask_noborder, sparse = F)
    # add a variable indicating it the slope unit touches the boundary (value=1)
    slumap_i_big$within_mask <- rowSums(pol_within, na.rm = TRUE)
    slumap_i <- slumap_i_big %>% filter(within_mask != 0)
    
    # check if it works, can be deleted after setting up the function
    #plot(st_geometry(mask_noborder), col = "transparent", border = "red")
    #plot(st_geometry(slumap_i), col = "blue", add = TRUE)
    
    # check which of these slope units are already in slumap_all
    st_crs(slumap_all) <- st_crs(slumap_i)
    # lets use the centroids (inside the polygon)
    slumap_i_cnt <- st_point_on_surface(slumap_i)
    #plot(st_geometry(slumap_i_cnt), pch = 1, col = 'black', add = TRUE)
    
    # intersection slope units and centroids
    pol_intersect <- st_intersects(slumap_i_cnt, slumap_all, sparse = F)
    # add a field into the Slope units map with the ones that intersect 
    slumap_all$intersects <- colSums(pol_intersect, na.rm = TRUE)
    slumap_i$intersects <- rowSums(pol_intersect, na.rm = TRUE)
    slumap_i$intersects_gap <- NA
    
    # filter slumap using only the slope units that dont intersect with slumap_all
    slumap_nooverlap <- slumap_i %>% filter(intersects == 0)
    
    # add new slope units to slumap_all with rbind
    slumap_all <- rbind(slumap_all, slumap_nooverlap)
    
    ### Find slope units in the "gaps" of the merge dataset ###
    # add field to dissolve all slope units, to look for gaps
    slumap_all$ident <- 1
    slumap_dissolve <- slumap_all %>% group_by(ident) %>% summarize()
    #plot(st_geometry(slumap_dissolve), col="red")
    
    # now we fill in those gaps
    slumap_all_dis_all <-  slumap_all %>% group_by(ident) %>% summarize() %>%
      st_cast("POLYGON") %>%  st_cast("LINESTRING") %>%
      st_cast("POLYGON") %>% summarize()
    # plot(st_geometry(slumap_all_dis_all), col="red")
    
    # the difference between both gives the polygons of the gaps
    slumap_gaps <- st_difference(slumap_all_dis_all, slumap_dissolve)
    #plot(st_geometry(slumap_gaps), col="blue", add = TRUE)
    
    # get the centroids (inside the polygons) of the added slope unit map
    slumap_i_cnt <- st_point_on_surface(slumap_i_big)
    #plot(st_geometry(slumap_i_cnt), add = TRUE)
    
    # intersection of gaps and centroids
    slumap_i_intersect <- st_intersects(slumap_gaps, slumap_i_cnt, sparse = F)
    #slumap_i_intersect <- st_within(slumap_gaps, slumap_i_cnt, sparse = F)
    
    # add a field into the slumap with the ones that intersect (value=1)
    if(length(slumap_i_intersect) == 0){
      slumap_i_big$intersects_gap <- 0
    } else {
      slumap_i_big$intersects_gap <- colSums(slumap_i_intersect, na.rm = TRUE)
    }
    slumap_i_big$intersects <- NA
    slumap_i_fillgaps <- slumap_i_big %>% filter(intersects_gap != 0)
    #plot(st_geometry(slumap_i_fillgaps), add = TRUE, col = "yellow")
    
    # add the slope units that fill the gaps to the slumap_all
    slumap_all <- subset(slumap_all, select = -c(ident))
    slumap_all$intersects_gap <- NA
    slumap_all <- rbind(slumap_all, slumap_i_fillgaps)
    
    cat("Added SU:", nrow(slumap_nooverlap) + nrow(slumap_i_big[slumap_i_big$intersects_gap,]), "\n")
    cat("Added slope unit map:", i, "of", length(input_slumaps), "\n")
    #plot(st_geometry(slumap_all), col = "orange")
  }
  slumap_all$SU_ID_merged <- c(1:nrow(slumap_all))
  slumap_all <- subset(slumap_all, select = -c(SU_ID, within_mask, intersects, intersects_gap))
  assign(paste0("slumap_all", map_nr), slumap_all, envir = .GlobalEnv)
  
  # export final maps
  st_write(slumap_all, paste0(output_path, "rslopeunits_all", map_nr,".gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)
  if(file.exists(paste0(output_path, "rslopeunits_all.gpkg"))){
    cat("rslopeunits_all.gpkg successfully generated and saved in folder", output_path, "\n")
  }
  
}

# get input maps and sort them with ascending tile number 
input_slumaps_list <- list.files(paste0(current_directory, "/", path_rslopeunits), "admindistrict.*\\.gpkg$", full.names = TRUE)

# initiate parallel and run merge function
starttime <- Sys.time()

ncore <- parallel::detectCores()
cl = makeCluster(ncore)
doParallel::registerDoParallel(cl)
foreach (i = 1:length(input_slumaps_list),
         .packages = list.of.packages,
         .export = c("data_paths", "path_dem_5m"),
         .errorhandling = "stop",
         .verbose = TRUE
)%dopar%{
  input_slumap_i <- input_slumaps_list[[i]]
  merge_slopeunits(input_slumaps = input_slumap_i, 
                   use_slumapclean = TRUE, 
                   n_border_tiles = 1, 
                   tiles_bavaria = path_tiles1x1, 
                   output_path = paste0(current_directory))
}

# stop parallel clusters
stopCluster(cl)
endtime <- Sys.time()
endtime - starttime 

