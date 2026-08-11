# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for calculating multiple site dissimilarities at the cell level 
# using the species found across all samples at a given sample size (i.e. to what 
# extent do species overlap in each cell). 


################################################################################
### SETUP AND DATA IMPORT

library(arrow)
library(tidyverse)
library(terra)
library(duckdb)
library(betapart)
library(data.table)
library(furrr)
library(future.apply)


compute_beta_cell <- function(cell_data, index_family = "sor") {
  
  # setDT(cell_data)
  
  if(  n_distinct(cell_data$samp) <= 1 || n_distinct(cell_data$plant_name_id) <= 1){
    return(data.table(
      cell_id = cell_data$cell_id[1],
      beta_total = NA,
      turnover = NA,
      nestedness = NA
    ))
  }
  
  # Build presence/absence matrix
  community_matrix <- dcast(cell_data, samp ~ plant_name_id, 
                            fun.aggregate = length, value.var = "plant_name_id") %>% 
    .[, -c("samp")]
  
  
  # Compute beta diversity
  beta_res <- beta.multi(community_matrix, index.family = index_family)
  
  # Return results as one row
  return(data.table(
    cell_id = cell_data$cell_id[1],
    beta_total = beta_res$beta.SOR,
    turnover = beta_res$beta.SIM,
    nestedness = beta_res$beta.SNE
  ))
}



pop <- "pop_6000"

plot_folder <- paste0("/home/lbaldasz/projects/rbge/gbif_analysis/optimised_sdm/output/", pop, "/plots/pnp/")



hots <- open_dataset(
  sources = paste0("/home/lbaldasz/projects/rbge/gbif_analysis/optimised_sdm/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_hotspot.parquet"), 
  format = "parquet"
)



div_dat <- open_dataset(
  sources = paste0("/home/lbaldasz/projects/rbge/gbif_analysis/optimised_sdm/output/", pop, "/pres_ab/", pop, "_adp_pnp_diversity_mapping.parquet"), 
  format = "parquet"
)





shared_sp_frame <- fread(paste0("/home/lbaldasz/projects/rbge/gbif_analysis/optimised_sdm/data/optimised_pops/pop_data_full/",pop, "_adp_full.txt")) %>% 
  group_by(plant_name_id, optim) %>% 
  summarise() %>%  
  mutate(
    samp = LETTERS[as.integer((optim))]
  ) %>% 
  as.data.frame()

str(shared_sp_frame)

cells <- div_dat %>% 
  group_by(cell_id) %>% 
  summarise() %>% 
  collect()




chunk_size <- 500
#chunked_data <- split(cells_beta, ceiling(seq_along(cells_beta) / chunk_size))

groups <- cut(seq_along(cells$cell_id), breaks = chunk_size, labels = FALSE)
#chunked_data <- split(cells_beta, groups)
str(groups)


#rm(div_labeled, cells_beta)

plan(multicore, workers = 10)

print("we are here")

################################################################################
### CALCULATIONS

#1seq_along(chunked_data)
for (i in 1:chunk_size) {
  
  cell_filter <- cells$cell_id[groups == i]
  
  message(paste("Processing chunk:", i, "with", length(cell_filter), "cells"))
  
  cells_beta_chunk <- div_dat %>% 
    filter(cell_id %in% cell_filter) %>%

    #group_by(plant_name_id, cell_id) %>%
    #summarise() %>%
    left_join(
      shared_sp_frame,
      by = "plant_name_id"
    ) %>%
    collect() %>% 
    setDT()
    
  #print(str(cells_beta_chunk))
  
  chunked_data <- split(unique(cells_beta_chunk[, .(plant_name_id, samp, cell_id)]), by = "cell_id")

  
  #test <- compute_beta_cell(chunked_data[[1]])
  
  #print(test)
  

  
  chunk_results <- future_map(chunked_data, safely(compute_beta_cell))
  
  
  df <- rbindlist(
    lapply(chunk_results, function(x) x$result),
    fill = TRUE
  )  %>% 
  as.data.frame()
  
  
write_parquet(df, paste0("/home/lbaldasz/projects/rbge/gbif_analysis/optimised_sdm/output/", pop, "/diversity/beta/chunk_", i,"_", pop,  "_adp_pnp_turnover_diversity.parquet"))
  
  message(paste("Finished chunk", i, "of", length(chunked_data)))
  
  gc()
  
}

