# Ludwig Baldaszti / 08_2026

################################################################################
# This script is used to compare the correlation of the diversity patterns 
# to the original patterns when iteratively including species starting either
# from the rarest or most widespread species


################################################################################
### SETUP 
library(arrow)
library(tidyverse)
library(terra)
library(duckdb)
library(data.table)

calculate_quant <- function (div_col, df, q) {
  
  
  div <- df[[div_col]]  
  
  q9 <- quantile(div, probs = q, na.rm = F)
  
  
  diversity_modeled <- ifelse(div > q9, 1, 0)
  
  diversity_modeled
  
}

pop <- "pop_2000"



range_comp <- fread(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/comp_ranges_hot_nohot", pop, ".csv"))


hotspot_all <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_hotspot.parquet"), 
  format = "parquet"
)
hotspot_imp <- hotspot_all %>% 
  filter(overlap > 0)%>% 
  collect() 


dist_dat_all <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/pres_ab/", pop, "_adp_pnp_diversity_mapping.parquet"), 
  format = "parquet"
)

dist_dat <- dist_dat_all %>% 
  filter(cell_id %in% hotspot_imp$cell_id) %>% 
  collect()

species_ranges_rank <- range_comp %>%
  group_by(plant_name_id, n) %>%
  summarise() %>%
  ungroup()%>%
  arrange(n)







shared_sp_frame <- fread(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/optimised_pops/pop_data_full/",pop, "_adp_full.txt"))



optim_plants <- split(
  shared_sp_frame$plant_name_id,
  shared_sp_frame$optim
)



################################################################################
### Calculate correlations for each sample separately


for(x in 1:10) {
  
  
  target_col <- paste0("hotspot_pop", x)
  
  hotspots_target <- hotspot_imp %>% 
    filter(!!sym(target_col) > 0)
  
  optim_plants_sel <- optim_plants[[x]]
  

  
  species_ranges_rank <- range_comp %>%
    filter(plant_name_id %in% optim_plants_sel) %>% 
    group_by(plant_name_id, n) %>%
    summarise() %>%
    ungroup()%>%
    arrange(n)
  
  dist_dat <- dist_dat_all %>% 
    filter(plant_name_id %in% optim_plants_sel) %>% 
    collect()
  
  num_species <- c(1, seq(100, nrow(species_ranges_rank) + 100, 100))
  
  #num_species <- nrow(species_ranges_rank)
  
  results <- data.frame(n_species = num_species, 
                        
                        cor_rto_c = NA,
                        cor_cto_r = NA )
  
  
  

  for (i in 1:nrow(results)) {
    print(i)
    
    
    # Rare to common
    rare_ids <- species_ranges_rank %>% 
      arrange(n) %>% 
      slice(1:num_species[i]) %>% 
      pull(plant_name_id)
    
    species_data_r <- dist_dat %>%
      filter(plant_name_id %in% rare_ids) 
    # filter(cell_id %in% hotspot_imp$cell_id) %>% 
    # collect()
    
    richness_rto_c <- species_data_r %>%
      group_by(cell_id) %>%
      summarise(sub_richness = n_distinct(plant_name_id), .groups = 'drop') %>%
      replace_na(list(sub_richness = 0)) %>% 
      mutate(sub_hot = calculate_quant("sub_richness", q = 0.90, .))  #%>%
      #right_join(hotspots_target, by = "cell_id")
      
      
      

    
    
    results$cor_rto_c[i] <-length(intersect(richness_rto_c$cell_id, hotspots_target$cell_id)) / length(hotspots_target$cell_id)
    
    
    # Common to rare
    common_ids <- species_ranges_rank %>% 
      arrange(desc(n)) %>% 
      slice(1:num_species[i]) %>% 
      pull(plant_name_id)
    
    species_data_c <- dist_dat %>%
      filter(plant_name_id %in% common_ids) 
    
    richness_cto_r <- species_data_c %>%
      group_by(cell_id) %>%
      summarise(sub_richness = n_distinct(plant_name_id), .groups = 'drop') %>%
      #replace_na(list(sub_richness = 0)) %>% 
      mutate(sub_hot = calculate_quant("sub_richness", q = 0.90, .)) %>% 
      filter(sub_hot > 0)
    
  
    results$cor_cto_r[i] <-length(intersect(richness_cto_r$cell_id, hotspots_target$cell_id)) / length(hotspots_target$cell_id)
    
    # Ensure empty cells are counted
  } 
  
  fwrite(results, paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/", pop, "_hotspot_drivers_rare_common_pop_", x, ".csv"))
  
}

