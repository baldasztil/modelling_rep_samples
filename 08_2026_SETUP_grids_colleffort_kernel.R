# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating collection densities based on GBIF collection data
# using a kernel density estimator

################################################################################
### SETUP AND DATA IMPORT
library(sf)
library(tidyverse)
library(data.table)
library(terra)
library(MASS)
library(arrow)

biaslayer <- function(occs_df,longitude, latitude, raster_mold){
  rbias <- raster_mold
  ll_ras <- raster::rasterize(occs_df[,c(longitude,latitude)],
                              raster_mold, 1)
  no_na <- which(!is.na(raster_mold[]))

  ll_rasIDs <- which(raster::getValues(ll_ras) %in% 1)
  occ_T <- sp::coordinates(ll_ras)[ll_rasIDs,]

  dens <- MASS::kde2d(occ_T[,1], occ_T[,2],
                      n = c(ncol(ll_ras),
                            nrow(ll_ras)), 
                      h = 10000, 
                      lims = as.vector(ext(raster_mold)))
  biasLayer <- raster::raster(dens)
  if(!all(dim(biasLayer)[1:2] == dim(raster_mold)[1:2]))
    rbias <- raster::resample(biasLayer,raster_mold)
  else{
    rbias[no_na] <- biasLayer[no_na]
  }
  names(rbias) <- "BiasLayer"

  return(rbias)
}


x <- "/mnt/shared/projects/rbge/gbif_analysis/gbif_data/"

gbif_data <- open_dataset(
  sources = x,
  format = "parquet"
)

empty_raster <- raster::raster("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/default_raster_10km2.tif")



################################################################################
### CALCULATION

data <- gbif_data %>% 
  dplyr::select(lon,lat) %>% 
  collect() %>% 
  vect(geom = c("lon", "lat"), crs = "+proj=longlat +datum=WGS84 +no_defs") %>% 
  project("ESRI:54012")  %>% 
  as.data.frame(., geom = "xy")
  


gc()
  
kernel_bias_raster <- biaslayer(data, "x", "y", empty_raster)


writeRaster(kernel_bias_raster, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/collection_bias_30s.tif", overwrite = T)