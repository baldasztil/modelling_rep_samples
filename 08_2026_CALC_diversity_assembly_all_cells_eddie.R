# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating the overlap in the ranges of species within  
# the highest 10 %  across different samples


################################################################################
### SETUP

# load required packages:
library(geodata) 
library(fuzzySim)  
library(sf)
library(data.table)
library(tidysdm)
library(tidyterra)
library(terra)
library(tidyverse)
library(stringr)
library(colorspace)
library(arrow)  

setwd("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/scripts/")





pop <- "pop_6000_adp"

# all required species
population <- fread(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/optimised_pops/", pop,"_my_species.txt"))
print(paste("N species =", nrow(population)))

# species with SDM predictions
filepaths <- list.files(path = paste0("/exports/eddie/scratch/s2117440/",pop, "/output/pred/"), recursive = T, full.names = T)


filtered_filepaths <- filepaths[str_detect(filepaths, "predicted_cells.txt")]

# species with range calculations
filepaths2 <- list.files(path = paste0("/exports/eddie/scratch/s2117440/",pop, "/output/range/"), recursive = T, full.names = T)


print(paste("N files =", length(c(filtered_filepaths, filepaths2))))


# extract species ids
extracted_number <- regmatches(filtered_filepaths, regexpr("(?<=/)[0-9]+(?=[^/]*$)", filtered_filepaths, perl = TRUE))



names(filtered_filepaths) <- extracted_number

files <- lapply(c(filtered_filepaths, filepaths2), fread)

# make into full object
output_sdm <- rbindlist(files, idcol = "plant_name_id_check")


################################################################################
### EXTRACTION
# look up all of the species in the different data sources, as each species is 
# only modelled ones we look through all files to gather the data


poplookup <- "pop_2000"

div_dat <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", poplookup, "/pres_ab/"), 
  format = "parquet"
)


div_dat_imp1 <- div_dat %>%
    filter(plant_name_id %in% population$V1) %>%
    filter(!plant_name_id %in% output_sdm$plant_name_id) %>%
    collect()
    
    
poplookup <- "pop_4000"

div_dat <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", poplookup, "/pres_ab/"), 
  format = "parquet"
)



div_dat_imp2 <- div_dat %>%
    filter(plant_name_id %in% population$V1) %>%
    filter(!plant_name_id %in% output_sdm$plant_name_id) %>%
    collect()




div_dat_imp <- rbind(div_dat_imp1, div_dat_imp2)

print(paste("N old model =", length(unique(div_dat_imp$plant_name_id))))
    
output_sdm_full <- rbind(div_dat_imp, output_sdm)

str(output_sdm_full)

print(paste("N all =", length(unique(output_sdm_full$plant_name_id))))




# save as parquet file - this is the distirbution data for all species at sample size = pop
paste0("/exports/eddie/scratch/s2117440/", pop, "/output/", pop, "_diversity_mapping.txt")
write_parquet(output_sdm_full, paste0("/exports/eddie/scratch/s2117440/", pop, "/output/", pop, "_diversity_mapping_par.parquet"))






