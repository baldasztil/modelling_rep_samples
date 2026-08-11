# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating generating the distribution of species with not enough
# data for species distribution modelling or where the modelling failed for other reasons.



################################################################################
### SETUP AND DATA IMPORT

args <- commandArgs(trailingOnly = TRUE)
my_species <-  gsub("[^0-9]", "", args[1])
task_id <- gsub("[^0-9]", "", args[2])

print(args)

#my_species <- 3076799

# SETUP ####

# load required packages:
library(geodata)  # downloading data and maps
library(fuzzySim)  # cleaning and gridding data
library(sf)
library(data.table)
library(tidysdm)
library(tidyterra)
library(terra)
library(tidyverse)
library(stringr)
library(colorspace)


setwd("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/scripts/")




pop <- "pop_2000_adp"

# IMPORT SPECIES OCCURRENCE DATA ####
species_dir <- "/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/populations/pop_6000_adp/"



default_raster <- rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")
# collection bias 
bias_background_raster <- terra::rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/collection_bias_10km2.tif")



crs_proj <- crs(default_raster)


plants_full <- fread("../data/wcvp/wcvp_accepted_merged.txt") 
dist_native <- fread("../data/wcvp/dist_native.txt")

countries <- st_read(dsn ="../data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs_proj)
  
countries_sf <- 
  countries %>% 
  st_as_sf() 



output_data_folder_map <-  paste0("/exports/eddie/scratch/s2117440/", pop, "/output_pnp/map_range_redo/")
if (!file.exists(output_data_folder_map)) dir.create(output_data_folder_map) 

output_data_folder_range <-  paste0("/exports/eddie/scratch/s2117440/", pop, "/output_pnp/range/")
if (!file.exists(output_data_folder_range)) dir.create(output_data_folder_range) 






my_presences <- fread(paste0(species_dir, my_species, ".txt")) 
my_presences_csv <- fread(paste0(species_dir, my_species, ".txt")) 


#my_species <- "Gymnadenia nigra"
# the code below imports a sample dataset; you can place your own data in the course materials 'practicals/inputs' folder and change the path below accordingly
# 27854


# convert the table to a spatial object (like when you import a delimited text file into a GIS, you need to specify the names of the columns that contain the spatial coordinates (point geometry), and preferably also the geographic projection / coordinate reference system):
presences <- terra::vect(my_presences, geom = c("lon", "lat"), keepgeom = TRUE, crs = "EPSG:4326") %>% 
  project(crs_proj)


presences_sf <- presences %>% 
  st_as_sf() %>% 
  mutate(x = st_coordinates(.)[,1], 
         y = st_coordinates(.)[,2])


taxa <- unique(presences_sf$taxon_name)
# CHOOSING STUDY REGION BASED ON WCVP DISTRIBUTION ####




# get plant_name_id for species 
my_sp_wcvp <- plants_full %>% 
  dplyr::filter(plant_name_id == my_species)

# get distribution data 
my_sp_wcvp_dist <- dist_native %>% 
  dplyr::filter(plant_name_id %in% my_sp_wcvp$plant_name_id)


# subset all botanical countries to study region
study_region <- subset(countries, LEVEL3_COD %in%  my_sp_wcvp_dist$area_code_l3, NSE=TRUE)



study_region_sf <- 
  study_region %>% 
  st_as_sf()

# enlargen study area to bordering countries for predictions 
study_region_adj <- countries_sf %>% 
  st_filter(study_region_sf,  .predicate = st_intersects) %>%  
  vect()

study_region_adj_sf <- 
  study_region_adj %>% 
  st_as_sf()

if (is.empty(study_region_adj) == T) {
  study_region_adj <- study_region
}

# now import and cut (crop + mask) the variable maps to the extent of the modelling region:
layers_cut_study <- terra::crop(default_raster,  study_region, mask = TRUE)
bias_background_raster_crop <- crop(bias_background_raster, study_region_adj, mask = T)
#plot(layers_cut)



# DATA THINNING ####

# thinning step 
gridded_data_raw <- fuzzySim::gridRecords(rst = layers_cut_study, pres.coords = presences, plot = F, na.rm = F)




# extract presences and convert to sf
thinned_data <- gridded_data_raw %>% 
  na.omit(lyr.1)%>% 
  filter(presence == 1) %>%  
  sf::st_as_sf(coords = c("x", "y")) #%>% 
# sf::st_set_crs(4326) # if done before the mask it creates problems


# BUFFER AND BIAS LAYER SETUP ####

#buffer <- (sum(expanse(study_region, "km")) / 12321) / 100

# area of buffer ~ 200 cells around  each occurrence



# cords <- as.data.frame(crds(presences))
# 
# hull_outer <- chull(cords$x, cords$y)
# 
# extreme_points <- presences_sf[hull_outer, ]
# 
# presences_calc_buffer <- extreme_points %>% 
#   st_as_sf(coords = c("x", "y"))
# 
# 
# max_distance <- presences_calc_buffer %>% 
#   st_distance() %>% 
#   max() %>% 
#   as.numeric() %>% 
#   as.data.frame() %>% 
#   rename(dist = ".") %>% 
#   mutate(buffer_size_0.05 = dist / 20, 
#          buffer_size_0.1 = dist / 10, 
#          buffer_size_0.5 = dist / 2)
# 
# buffer <- max_distance$dist *2


#buffer <- 200000



#buffer <- sum(expanse(study_region_adj)) / 1000000 / 10

# create buffer 
# create mask and combine occurences to polygon
#mask <- sf::st_union(sf::st_buffer(thinned_data, buffer)) %>% 
 # st_set_crs(crs_proj) %>% 
 # st_as_sf() %>% 
  #st_convex_hull() %>% 
 # st_intersection(study_region_adj_sf) %>%  
  #vect() 


mask <- gridded_data_raw %>% 
  filter(presence == 1) %>%  
  #na.omit(lyr.1) %>%  
  vect(geom = c("x", "y"), crs = crs_proj)


#plot(study_region)
#plot(mask, add = T, col = "black")
#plot(presences, add = T, col = "red", alpha = 0.3)
algorithm <- "no_model"
buff_style <- "nobuff"

map <- ggplot() + 
  geom_spatraster(data = bias_background_raster_crop, aes(fill = collection_bias_10km2), ) +
  geom_spatvector(data = study_region_adj, aes(group = LEVEL3_COD), fill = "transparent", col = "black") +
  geom_spatvector(data = presences, aes(group = taxon_name), col = "#004a4c", alpha = 0.8, size = 1, stroke = 0) +
  scale_fill_continuous_sequential(palette = "Terrain" , na.value = "transparent") +
  geom_spatvector(data = mask, fill = "red", col = "red", lwd = 0.8) +
  geom_spatvector(data = study_region, aes(group = LEVEL3_COD), fill = "transparent", col = alpha("black", 0.5), lwd = 0.5) +
  labs(fill='Collection density') +
  theme_bw(base_size = 10)

ggsave(paste0(output_data_folder_map, my_species, "_", algorithm, "buffer_map_", buff_style, ".png"), map, 
 width = 10, height = 6.666, units = "in", dpi = 600)


sp_list <- terra::extract(default_raster, mask, cells = T, xy = T) %>% 
  mutate(plant_name_id = my_species, 
         plant_name_id_check = my_species,
         values = as.numeric("1")) %>% 
  dplyr::select(plant_name_id_check, x, y, cell_id = cell, plant_name_id )


fwrite(sp_list, paste0(output_data_folder_range, my_species, "_buffer_cells.txt"), append = F)






