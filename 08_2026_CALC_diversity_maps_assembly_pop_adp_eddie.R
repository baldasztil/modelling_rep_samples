# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating the species richness statistics across all samples 
# at a given sample size


################################################################################
### SETUP AND DATA IMPORT

library(stringr)
library(data.table)
library(sf)
library(terra)
library(tidyverse)
library(tidyterra)
library(arrow)
library(matrixStats)
library(duckdb)




pop <- "pop_2000"
mult <- 2000


path_parquet_cells <- paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/pres_ab/", pop, "_adp_pnp_diversity_mapping.parquet")

path_output <- paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/")

#path_output <- paste0("/exports/eddie/scratch/s2117440/")


path_pop <-paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/optimised_pops/pop_data_full/",pop, "_adp_full.txt")


div_dat <- open_dataset(
  sources =path_parquet_cells,
  format = "parquet"
)

div_dat

raster_presence <-  rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")


shared_sp_frame <- fread(path_pop)

length(unique(shared_sp_frame$plant_name_id))


x <- cells(raster_presence)

all_cells <- as.data.frame(cells(raster_presence)) 

names(all_cells) <- "cell_id"


################################################################################
### CREATE DIVERSITY MAP FOR EACH SAMPLE 

for(i in 1:length(unique(shared_sp_frame$optim))) {
  
  species_extract <- shared_sp_frame %>% 
    filter(optim == i)
  
  n <- length(unique(species_extract$plant_name_id))
  
  
  diversity_modeled <- div_dat %>%
    filter(plant_name_id %in% species_extract$plant_name_id) %>% 
    to_duckdb() %>%
    dplyr::group_by(cell_id) %>% 
    dplyr::summarise(n_spec = n_distinct(plant_name_id) / n * mult) %>% 
    collect()
  
  
  new_col <- paste0("div_pop_", i)
  
  all_cells <- all_cells %>% 
    left_join(diversity_modeled, by = "cell_id")
  
  names(all_cells)[names(all_cells) == "n_spec"] <- new_col
  
  
  
}


cols <- grep("^div", names(all_cells), value = TRUE)

all_cells <- all_cells %>%
      mutate(across(all_of(cols), ~ if_else(if_any(all_of(cols), ~ !is.na(.)), 
                                        replace_na(., 0), 
                                        .)))
  
DT <- as.data.table(all_cells)


################################################################################
### CALCULATE DIVERSITY STATS ACROSS SAMPLES

# Convert to matrix 
M <- as.matrix(all_cells[, cols])

# Precompute reusable values
n <- rowSums(!is.na(M))

means  <- rowMeans(M, na.rm = TRUE)
sums   <- rowSums(M, na.rm = TRUE)
sds <- matrixStats::rowSds(M, na.rm = TRUE)

meds    <- matrixStats::rowMedians(M, na.rm = TRUE)
mins    <- matrixStats::rowMins(M, na.rm = TRUE)
maxs    <- matrixStats::rowMaxs(M, na.rm = TRUE)

mins[!is.finite(mins)] <- NA_real_
maxs[!is.finite(maxs)] <- NA_real_

se      <- sds / sqrt(n)
tvals   <- qt(0.975, df = n - 1)
ci_low  <- means - tvals * se
ci_high <- means + tvals * se
cv      <- sds / means

# Assign results back
DT[, `:=`(
  mean     = means,
  sum      = sums,
  sd       = sds,
  median   = meds,
  min      = mins,
  max      = maxs,
  se       = se,
  ci_lower = ci_low,
  ci_upper = ci_high,
  cv       = cv
)] %>% 
  mutate(across(everything(), ~ replace(., !is.finite(.), NA))) %>%
  mutate(sum = replace(sum, sum == 0, NA))

# remove values from cells in the great lakes in the US
great_lakes <- fread("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/great_lakes_id.txt")


DT[cell_id %in% great_lakes$cell_id, 2:ncol(DT)] <- NA

summary(DT)


################################################################################
### WRITE DATA  
write_parquet(DT, paste0(path_output, pop,  "_adp_pnp_diversity_stats_rem_prop.parquet"))

