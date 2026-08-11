library(terra)
library(whitebox)
library(tidyverse)
library(flowdem)
# if you get an error, try running this again, or do it via the RStudio menu "Session - Set Working Directory - To Source File Location"

setwd("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/")

default_rast <- rast("/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/default_raster_10km2.tif")

elevation <- rast("environmental_data/wc2.1/30s/wc2.1_30s_elev.tif")

#Breach DEM, that is, resolve depression by "carving" through obstacles
dem_breach <- breach(elevation)


#Use fill with epsilon on breached DEM to resolve flats and ensure drainage
dem_breach_fill_eps <- fill(elevation, epsilon = TRUE)

#Get flow directions using the filled DEM
dem_dir <- dirs(dem_breach_fill_eps, mode="d8")

#Get flow accumulation
dem_acc <- accum(dem_dir, mode="d8")


slope_rad_fill <- terrain(dem_breach_fill_eps, v="slope", neighbors=8, unit="radians") 
min_slope <- as.vector(values(slope_rad_fill))
slope_rad_fill[slope_rad_fill == 0] <- min(min_slope[which(min_slope > 0)])



twi_flowdem <- log(dem_acc / tan(slope_rad_fill))


twi_raster <- twi_flowdem %>% 
  project("ESRI:54012", mask = T) %>% 
  resample(y = default_rast, method = "average", threads = FALSE)

writeRaster(twi_raster, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/twi_10km2.tif", 
            NAflag = 9999, 
            overwrite=TRUE)

rm(twi_raster)

tri_raster <- focal(elevation, w=3, fun=\(x) sum(abs(x[-5]-x[5]), na.rm = T)/8) %>% 
  project("ESRI:54012", mask = T) %>% 
  resample(y = default_rast, method = "average", threads = FALSE)


writeRaster(tri_raster, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/tri_10km2.tif", 
            NAflag = 9999, 
            overwrite=TRUE)

rm(tri_raster)


slope <- terrain(elevation, v="slope", neighbors=8, unit="degrees") %>% 
  project("ESRI:54012", mask = T) %>% 
  resample(y = default_rast, method = "average", threads = FALSE)

writeRaster(slope, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/slope_10km2.tif", 
            NAflag = 9999, 
            overwrite=TRUE)


rm(slope)

rough <- focal(elevation, w=3, fun=\(x) max(x, na.rm = T) - min(x, na.rm = T)) %>% 
    project("ESRI:54012", mask = T) %>% 
  resample(y = default_rast, method = "average", threads = FALSE)


writeRaster(rough, 
            filename = "/mnt/shared/projects/rbge/gbif_analysis/optimised_sdm/data/raster/environmental_data/soilgrid2.0/rough_10km2.tif", 
            NAflag = 9999, 
            overwrite=TRUE)

