# Ludwig Baldaszti / 08_2026

################################################################################
# This script is used to identify the cells with the highest 10% of diversity 
# in each sample 


################################################################################
### SETUP 

library(stringr)
library(data.table)
library(sf)
library(terra)
library(tidyverse)
library(tidyterra)
library(arrow)



options(scipen = 999)
pop <- "pop_6000"

calculate_quant <- function (div_col, df, q) {
  
 
  div <- df[[div_col]]  
  
  q9 <- quantile(div, probs = q, na.rm = T)
   
  
  diversity_modeled <- ifelse(div > q9, 1, 0)
  
  diversity_modeled
  
}


plot_folder <- paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/prop/")



div_dat <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_rem_prop.parquet"), 
  format = "parquet"
)


div_dat_imp <- div_dat %>% 
  collect()


raster_presence <-  rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")


values(raster_presence) <- NA
countries <- st_read(dsn ="/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs(raster_presence))

countries_sf <- countries %>% 
  st_as_sf()

extract_in_polygon <- terra::extract(raster_presence, countries, cell = T)

raster_presence[!extract_in_polygon$cell] <- 0
raster_presence[extract_in_polygon$cell] <- 1


################################################################################
### CALCULATE CENTRES OF DIVERSITY FOR EACH SAMPLE 



pops <- paste0("div_pop_", 1:10)
hotspot_names <- paste0("hotspot_pop", 1:10)

div_dat_full <- div_dat_imp %>%
  filter(if_any(c(pops), ~ !is.na(.)))
  


hotspot_comp <- as.data.frame(sapply(pops, FUN = calculate_quant, USE.NAMES = F, df = div_dat_full, q = 0.90))


names(hotspot_comp) <- hotspot_names
hotspot_comp$cell_id <- div_dat_full$cell_id
hotspot_comp$overlap <- rowSums(hotspot_comp[hotspot_names], na.rm = T)
hotspot_comp$id <- "id"


hotspot_overlap <- hotspot_comp %>% 
  filter(overlap > 0) %>% 
  group_by(overlap) %>% 
  summarise(n = n()) %>%  
  mutate(prop = n / sum(n) * 100)

hotspot_overlap
write.csv(hotspot_overlap, paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_overlap_stats.csv"))


hotspot_comp_div <- hotspot_comp %>% 
  left_join(div_dat_imp, by = "cell_id")  %>% 
  mutate(overlap = as.factor(overlap))
  



hotspot_comp_div_df <- div_dat_imp %>% 
  left_join(hotspot_comp, by = "cell_id") 
  


write_parquet(hotspot_comp_div_df, paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_hotspot_prop.parquet"))




