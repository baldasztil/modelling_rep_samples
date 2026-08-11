# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating the overlap in the ranges of species within  
# the highest 10 %  across different samples

################################################################################
### SETUP

library(arrow)
library(tidyverse)
library(terra)
library(duckdb)
library(data.table)
library(proxyC)
library(Matrix)
library(future.apply)

set.seed(123)

#options(future.globals.maxSize= 4194304000)

options(future.globals.maxSize= 22891289600)

pairwise_comp_sample <- function(sp_vec, lookup, dens_mat) {
  
  species <- lookup %>% 
    filter(plant_name_id %in% sp_vec)
  
  
  cols <- species$sp_idx
  rows <- setdiff(1:nrow(dens_mat), species$sp_idx)  # rows from other samples
  
  # extract submatrix of cross-sample similarities
  cross_sim <- dens_mat[rows, cols, drop=FALSE]
  
  
  # max per column (species in sample x)
  max_sim <- apply(cross_sim, 2, max, na.rm=TRUE)
  
  stats <- summary_stats(max_sim)
  
  # store as row
  out_file <- data.table(t(stats)
  )
  
}

summary_stats <- function(x) {
  c(
    mean = mean(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE)
  )
}

sim_sp_dist <- function(sp, add_sor = "yes") {

  
  sp_dt <- data.table(plant_name_id = sp[[1]])
  species_ranges_ext <-  ranges_sp[sp_dt, on = "plant_name_id", nomatch = 0]
  

  sp_lookup_full <- data.table(
    sp_idx = frank(species_ranges_ext$plant_name_id, ties.method = "dense"), 
    plant_name_id = species_ranges_ext$plant_name_id, 
    cell_idx = frank(species_ranges_ext$cell_id, ties.method = "dense")
  ) 
  
  
  sp_lookup <- unique(sp_lookup_full[, .(sp_idx, plant_name_id)])
  
  # sparse species x cell matrix (presence/absence)
  community_sparse <- sparseMatrix(
    i = sp_lookup_full$sp_idx,
    j = sp_lookup_full$cell_idx,
    x = 1,
    dims = c(uniqueN(sp_lookup_full$sp_idx), uniqueN(sp_lookup_full$cell_idx))
  )
  
  
  # similarity matrix
  sp_sim <- simil(community_sparse, method = "jaccard", sparse = TRUE)
  

  dens_mat_jac <- as.matrix(sp_sim) 
  diag(dens_mat_jac)<- NA

  # For each species, mask species from the same sample
  samples <- names(optim_plants)
  
  out_file <- lapply(optim_plants, pairwise_comp_sample, lookup = sp_lookup, dens_mat = dens_mat_jac) %>% 
    rbindlist(idcol = "sample")
  
  out_file$method <- "jaccard"

  
  if(add_sor == "yes") {
    
    sp_sorensen <- 2 * sp_sim / (1 + sp_sim)
    
    dens_mat_sor <- as.matrix(sp_sorensen) 
    diag(dens_mat_sor)<- NA
    
    
    out_file_sor <- lapply(optim_plants, pairwise_comp_sample, lookup = sp_lookup, dens_mat = dens_mat_sor) %>% 
      rbindlist(idcol = "sample")
    
    out_file_sor$method <- "sorensen"
    
    out_file <- rbind(out_file, out_file_sor)
  }
  
  out_file$cell_id <- names(sp)
  
  
  return(out_file)
}

pop <- "pop_2000"

plot_folder <- paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/")



hots <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_hotspot.parquet"), 
  format = "parquet"
)


div_dat <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/pres_ab/", pop, "_adp_pnp_diversity_mapping.parquet"), 
  format = "parquet"
)


shared_sp_frame <- fread(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/optimised_pops/pop_data_full/",pop, "_adp_full.txt"))


optim_plants <- split(
  shared_sp_frame$plant_name_id,
  shared_sp_frame$optim
)



hots_sample <- hots %>%
  filter(!is.na(overlap)) %>% 
  filter(overlap == 10)  %>% 
  slice_sample(n = 1000)  %>% 
  collect()
  
ids <- unique(hots_sample$cell_id)

species_indiv <- div_dat %>% 
  #to_duckdb() %>% 
  filter(cell_id %in% ids) %>% 
  group_by(plant_name_id, cell_id) %>% 
  summarise() %>% 
  collect()


species_indiv_db <- species_indiv %>%
  select(plant_name_id) %>%
  distinct() %>%
  to_duckdb()


ranges_sp <- div_dat %>%
  to_duckdb() %>%
  inner_join(species_indiv_db, by = "plant_name_id") %>%
  collect() %>%
  setDT()
  


cell_ind <- split(species_indiv$plant_name_id, species_indiv$cell_id)

plan(multicore, workers = 10)

list_res <- future_lapply(seq_along(cell_ind), function(i) sim_sp_dist(cell_ind[i]), future.seed=TRUE)



str(list_res)

dat <- rbindlist(list_res, idcol = "id") 


write_csv(dat, paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_hotspot_species_similarity_10.csv"))

