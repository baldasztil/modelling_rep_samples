# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for re-sampling the environmental layers to a common 10km2 raster

library(terra)
library(tidyverse)


#layer_names <- list.files("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/wc2.1/30s/",
                #          full.names = T)

#environment <- terra::rast(layer_names)

#names(environment) <- gsub("wc2.1_30s_|Present.Surface.", "", names(environment

default_rast <- rast("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/default_raster_10km2.tif")

#environment_adj <- environment %>% 
 # project("ESRI:54012", mask = T) %>% 
  #resample(y = default_rast, method = "average", threads = TRUE)


#writeRaster(environment_adj, 
 #           filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/wc2.1/10km/climate_elevation_stack.tif", NAflag = 9999)


layer_names <- list.files("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/", full.names = T)
soil <- terra::rast(layer_names)
names(soil) <- gsub(".*/(.*?)_soil_.*", "\\1", layer_names)  

soil_adj <- soil %>% 
  project("ESRI:54012", mask = T) %>% 
  resample(y = default_rast, method = "average", threads = TRUE)
  
  
writeRaster(soil_adj, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/soil_stack_10km2.tif", NAflag = 9999)