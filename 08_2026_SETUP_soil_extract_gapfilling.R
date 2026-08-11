# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for extracting and gapfilling the soil data 

################################################################################
### SETUP AND DATA IMPORT
library(terra)
library(geodata)
library(tidyverse)

soil_variables <- c( "bdod",
                     "cfvo"	,
                     "nitrogen"	,
                     "phh2o"	,
                     "sand"	,
                     "silt"	,
                     "clay"	,
                     "soc")

path <- "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/"



default_rast <- rast("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/default_raster_10km2.tif")


################################################################################
### EXTRACTION AND GAPFILLING

for (i in soil_variables) {
  
  first <- soil_world(var=i, depth=5, path = path)
  second <- soil_world(var=i, depth=15, path = path)
  third <- soil_world(var=i, depth=30, path = path)
  fourth <- soil_world(var=i, depth=60, path = path)
  
  #weights <- c( 5/60, 10/ 60, 15/ 60, 30/60)
  
  raster_comb <- c(first, second, third, fourth)
  #average_condition <- weighted.mean(raster_comb, weights)
  average_condition <- mean(raster_comb, na.rm = T)
  names(average_condition) <- i

  filled_average_condition <- focal(average_condition, w=41, fun=mean, na.policy="only", na.rm=T) %>% 
    project("ESRI:54012", mask = T) %>% 
    resample(y = default_rast, method = "average", threads = TRUE)

  
  #average_condition_agg <- resample(average_condition, layers$wc2.1_5m_bio_1, method = "average")
  
  writeRaster(filled_average_condition,filename = paste0("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/", i, "_soil_0_60cm_10km_gapfilled.tif"), 
              overwrite=TRUE)
  
}


