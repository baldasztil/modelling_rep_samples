
# Ludwig Baldaszti / 08_2026


# Intro ------------------------------------------------------------------------
# This script extracts summary statistics from the optimised samples 
# an compares them against a random sample of species from the data

################################################################################
### SETUP AND DATA IMPORT
library(tidyverse)
library(data.table)
library(sf)
library(spmodel)
library(ape)
library(phyloregion)
library(GWmodel)
library(vegan)
library(GA)
library(hillR)
library(parallel)
library(doParallel)
library(foreach)
library(snow)
library(doRNG)
library(egg)
library(DescTools)
library(car)
library(ggpubr)
library(broom)

setwd("C:/Users/s2117440/OneDrive - Royal Botanic Garden Edinburgh/A_PhD/Chapters/Chapter1_UNEP_KEW/Projects/SubsamplingPlantBiodiversity")

tag_facet_manual <- function(
    p,
    facet_var = "continent",
    open = "(",
    close = ")",
    tag_pool = letters,
    hjust = -0.2,
    vjust = 1.2,
    fontface = 2,
    family = "",
    size = 4,
    colour = "black", 
    x = -Inf,
    y = Inf
) {
  
  gb  <- ggplot_build(p)
  lay <- gb$layout$layout
  
  # Extract facet variable from layout
  facet_vals <- lay[[facet_var]]
  
  tags <- data.frame(
    label = paste0("(", tag_pool[seq_len(nrow(lay))], ")"),
    x,
    y,
    facet_vals,
    stringsAsFactors = FALSE
  )
  
  names(tags)[4] <- facet_var  # ensure correct facet column name
  
  p +
    geom_text(
      data = tags,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      hjust = hjust,
      vjust = vjust,
      fontface = fontface,
      family = family,
      size = size,
      colour = colour
    ) 
}


extract_id <- function(file_path) {
  file_name <- tools::file_path_sans_ext(basename(file_path))
  parts <- strsplit(file_name, "_")[[1]]
  id <- paste(tail(parts, 2), collapse = "_")
  return(id)
}

quiet <- function (x, print_cat = TRUE, message = TRUE, warning = TRUE) 
{
  stopifnot(is.logical(print_cat) && length(print_cat) == 1)
  stopifnot(is.logical(message) && length(message) == 1)
  stopifnot(is.logical(warning) && length(warning) == 1)
  if (print_cat) 
    sink(tempfile(), type = "out")
  on.exit(if (print_cat) sink())
  if (warning && message) 
    invisible(force(suppressMessages(suppressWarnings(x))))
  else if (warning && !message) 
    invisible(suppressWarnings(force(x)))
  else if (!warning && message) 
    invisible(suppressMessages(force(x)))
  else invisible(force(x))
}
cor.gw <- function(rich_rel_shp) {
  
  bw <- try(quiet(bw.gwr(richness ~ richness_sample, data=rich_rel_shp,
                         adaptive = T, 
                         longlat = T)))
  
  if (!is.numeric(bw)) {
    bw <- bw_global
  }
  
  stats <- try(as.data.frame(gwss(rich_rel_shp, rich_rel_shp, 
                                  vars = c("richness", "richness_sample"),
                                  adaptive = T, bw = bw, longlat = T, quantile = T)$SDF))
  
  if (class(stats)[1]=="try-error") {
    error_data <- -10000
    return(error_data)
  }
  
  else {
    stats_total <-  cbind(stats, rich_rel_shp) %>% 
      dplyr::select(cor.sp_gwr = Spearman_rho_richness.richness_sample,
                    LEVEL3_COD, 
                    continent = LEVEL1_NAM) %>% 
      replace(is.na(.), 0) %>% 
      setDT()
    
    funs <- lst(mean, sd)
    
    global <- stats_total %>%  
      summarise(across(
        .cols = where(is.numeric), 
        .fns = list(mean = mean, sd = sd, med = median),  
        .names = "{col}_{fn}"
      )) %>% 
      mutate(
        dim = unique(rich_rel_shp$dim)) 
    return(global)
  }
}


subsampling.plants.check <- function(species, 
                                     names = plantlist_names_gbif_thresh, 
                                     dist_data = plantlist_dist_phylo_growth_gbif_thresh) {
  

  ids <- as.integer(species)
  unique_ids <- unique(as.integer(species))
  species_sample <- names[unique_ids,] 
  unique_names <- length(unique(species_sample$plant_name_id))
  
  
  dist <- dist_data %>% 
    filter(plant_name_id %in% species_sample$plant_name_id)
  
  
  dist_prop <- dist %>% 
    group_by(LEVEL3_COD) %>% 
    summarise(prop_sample = length(unique(plant_name_id)) / unique_names) %>%
    right_join(dist_prop_org, by = "LEVEL3_COD") %>% 
    replace(is.na(.), 0) %>% 
    mutate(prop_diff = prop_sample - prop_org) 
  
  
  subset_matrix <- dist.mat[ ,colnames(dist.mat) %in% dist$label]
  prune_tree <- try(match_phylo_comm(output_tree,subset_matrix))
  
  rich_rel_pd <- as.data.frame(PD(subset_matrix, prune_tree$phy)) %>% 
    mutate(LEVEL3_COD = rownames(.)) %>% 
    rename(diversity_phy = `PD(subset_matrix, prune_tree$phy)`)
  
  table_data_sample <- table(dist$LEVEL3_COD, dist$growth_form)
  rich_rel_fun <- as.data.frame(hill_taxa(table_data_sample, q = 1 ))
  rich_rel_fun$C <- rownames(rich_rel_fun)
  names(rich_rel_fun) <- c("diversity_fun", "LEVEL3_COD")
  
  
  table_data_sample <- table(dist$LEVEL3_COD, dist$family)
  rich_rel_tax <- as.data.frame(hill_taxa(table_data_sample, q = 1 ))
  rich_rel_tax$C <- rownames(rich_rel_tax)
  names(rich_rel_tax) <- c("diversity_tax", "LEVEL3_COD")
  
  
  rich_rel <- dist %>% 
    group_by(LEVEL3_COD) %>% 
    summarise(diversity_sp = length(unique(plant_name_id)))
  
  richness_rel <- rich_rel %>% 
    left_join(rich_rel_pd, by = "LEVEL3_COD") %>% 
    left_join(rich_rel_tax, by = "LEVEL3_COD") %>% 
    left_join(rich_rel_fun, by = "LEVEL3_COD")
  
  rich_rel_long <- richness_rel %>% 
    pivot_longer(cols = starts_with("diversity"),
                 names_to = "dim",
                 values_to = "richness_sample") 
  
  
  rich_rel <-  rich_rel_long %>% 
    right_join(rich_overall_bru
               , by = c("LEVEL3_COD", "dim")) %>%
    left_join(midpoints_red, by = c("LEVEL3_COD")) %>% 
    replace(is.na(.), 0) %>%
    group_by(dim) %>% 
    mutate(ranked_rich =369 - abs(rank(richness)), 
           ranked_rich_sample = 369 - abs(rank(richness_sample)), 
           rankdiff = ranked_rich - ranked_rich_sample) %>%  
    st_sf()  
  
  rankdiffs_cont <- rich_rel %>% 
    filter(dim %in% c("diversity_sp", "diversity_phy")) %>% 
    filter(!LEVEL1_NAM == "Antarctica")  %>%  # new 
    group_by(LEVEL1_NAM, dim) %>% 
    summarise(mean = mean(abs(rankdiff), na.rm = T), 
              max = max(abs(rankdiff), na.rm = T))
  
  
  top30_rich <- rich_rel %>% 
    filter(dim %in% c("diversity_sp", "diversity_phy")) %>% 
    filter(ranked_rich <= 0.3*368) 
  
  rich_rel_shp <- lapply(split(rich_rel,rich_rel$dim), FUN = function(x) {
    as(x, "Spatial")
  }
  )
  
  correlation <- try(lapply(rich_rel_shp, cor.gw) %>% 
                       rbindlist()) 
  
  if (class(correlation)[1] =="try-error")  {
    global_er <- -1000 
    return(global_er)
  } else 
    
    
  cor_mean <- sum(correlation$cor.sp_gwr_mean[correlation$dim %in% c("diversity_sp", "diversity_phy")], na.rm = TRUE) #/ 1.9
  
  cor_sd   <- sum(correlation$cor.sp_gwr_sd[correlation$dim %in% c("diversity_sp", "diversity_phy")], na.rm = TRUE) 
  
  rank_mean <- (max(abs(rankdiffs_cont$mean)) / 368) + (mean(abs(rankdiffs_cont$mean)) / 368)
  rank_max  <- (mean(abs(rankdiffs_cont$max)) / 368) + (max(abs(rankdiffs_cont$max)) / 368)
  
  coverage  <- (max(abs(top30_rich$rankdiff)) / 368) + (mean(abs(top30_rich$rankdiff)) / 368)
  
  ratio_dev <- abs(1 - ((nrow(dist) / nrow(species_sample)) / 
                          (nrow(dist_native) / nrow(plantlist_names))))
  
  props <- sum(abs(dist_prop$prop_diff))
  
  
  div_sp <- correlation[correlation$dim == "diversity_sp",]$cor.sp_gwr_mean 
  div_phy <- correlation[correlation$dim == "diversity_phy",]$cor.sp_gwr_mean 
  div_fun <- correlation[correlation$dim == "diversity_fun",]$cor.sp_gwr_mean 
  div_tax <- correlation[correlation$dim == "diversity_tax",]$cor.sp_gwr_mean 
  
  
  pen <- cbind(cor_sd, rank_mean, 
               rank_max, coverage, ratio_dev, props)
  
  
  penalty_component_scaled <- 1 - (1 / (1 + abs(pen)))
  
  
  penalty_score <- sum(penalty_component_scaled)
  
  
  #penalty_component_scaled <- abs(pen) / (1 + abs(pen))
  # 
  # penalty <- (
  #   
  #   1.0 * cor_sd + 
  #     1.0 * rank_mean +
  #     1.0 * rank_max +
  #     1.0 * coverage +
  #     1.0 * ratio_dev +
  #     1.0 * props
  # )
  # 
  # penalty_score <- 2* (1 - (1 / (1 + abs(penalty))))
  # penalty_score
  
  combined_score <-  cor_mean - penalty_score
  
  score <- cbind(combined_score, div_sp, div_phy, div_tax, div_fun, cor_sd, rank_mean, 
                 rank_max, coverage, ratio_dev, props) %>% 
    as.data.frame()
  
  return(score)
  
}

mapping.optimised.subsample <- function(species_sample,  
                                        names = plantlist_names_gbif_thresh, 
                                        dist_data = plantlist_dist_phylo_growth_gbif_thresh) {
  
  species_sample <- names[species_sample,]
  
  
  dist <- dist_data %>% 
    filter(plant_name_id %in% species_sample$plant_name_id)
  
  
  distances <- dist %>% group_by(plant_name_id) %>% 
    summarise(count = n())
  
  
  subset_matrix <- dist.mat[ ,colnames(dist.mat) %in% dist$label]
  prune_tree <- try(match_phylo_comm(output_tree,subset_matrix))
  
  rich_rel_pd <- as.data.frame(PD(subset_matrix, prune_tree$phy)) %>%
    mutate(LEVEL3_COD = rownames(.)) %>%
    rename(diversity_phy = `PD(subset_matrix, prune_tree$phy)`)
  
  table_data_sample <- table(dist$LEVEL3_COD, dist$growth_form)
  rich_rel_fun <- as.data.frame(hill_taxa(table_data_sample, q = 1 ))
  rich_rel_fun$C <- rownames(rich_rel_fun)
  names(rich_rel_fun) <- c("diversity_fun", "LEVEL3_COD")
  
  
  table_data_sample <- table(dist$LEVEL3_COD, dist$family)
  rich_rel_tax <- as.data.frame(hill_taxa(table_data_sample, q = 1 ))
  rich_rel_tax$C <- rownames(rich_rel_tax)
  names(rich_rel_tax) <- c("diversity_tax", "LEVEL3_COD")
  
  
  rich_rel_sp <- dist %>%
    group_by(LEVEL3_COD) %>% 
    summarise(diversity_sp = length(unique(plant_name_id)))
  
  richness_rel <- rich_rel_sp %>% 
    left_join(rich_rel_pd, by = "LEVEL3_COD") %>% 
    left_join(rich_rel_tax, by = "LEVEL3_COD") %>% 
    left_join(rich_rel_fun, by = "LEVEL3_COD") 
  
  rich_rel_long <- richness_rel  %>%
    pivot_longer(cols = starts_with("diversity"),
                 names_to = "dim",
                 values_to = "richness_sample") %>% 
    right_join(rich_overall_bru
               , by = c("LEVEL3_COD", "dim"))  %>% 
    replace(is.na(.), 0)   %>% 
    group_by(dim) %>% 
    mutate(richness_sample_scaled = min_max_norm(richness_sample)) 
  
  
  tdwg_3_ext <-  tdwg_3 %>% 
    left_join(rich_rel_sp,  by = "LEVEL3_COD")
  
  print(ggplot() +
          geom_sf(tdwg_3_ext,  mapping = aes(fill = diversity_sp)) +
          scale_fill_viridis_c())
  
  return(rich_rel_long)
  #ggsave()
}

min_max_norm <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

################################################################################
### DATA IMPORT

capped_prop <- 1

dist_native <- fread("data/dist_native.txt") 

dist_gbif <- fread("data/dist_sdm_tdwg_gbif.txt") 



model_index <- fread("data/dist_sdm_10_25.txt") %>% 
  filter(unique_geo_records >= 3)



plants_full_raw <- fread("data/wcvp_accepted_merged.txt")
output_tree <- read.tree("data/output_tree_20012024.tre")


tdwg_3 <- st_read(dsn ="data/wgsrpd-master/level3") %>% 
  filter(!LEVEL3_COD == "BOU")

midpoints_red <- st_read(dsn ="data/wgsrpd-master/level3_midpoints")

continent_names <- tdwg_3 %>% 
  dplyr::select(LEVEL1_NAM, LEVEL3_COD) %>% 
  st_drop_geometry()

growth <- fread("data/growth_forms_nnet.txt") %>% 
  dplyr::select(growth_form, plant_name_id)

plants_full <- plants_full_raw %>% 
  left_join(growth, by = "plant_name_id")


continent_names_vec <- unique(continent_names$LEVEL1_NAM)

################################################################################
### DATA MANIPULATION

plantlist_names <- plants_full %>%  
  dplyr::select(plant_name_id, taxon_rank, family, taxon_name, growth_form, 
                geographic_area)

plantlist_names_gbif <- plants_full %>%  
  dplyr::select(plant_name_id, taxon_rank, family, taxon_name, growth_form, 
                geographic_area) %>%  
  filter(plant_name_id %in% dist_gbif$plant_name_id)


plantlist_dist_phylo_growth <- dist_native %>% 
  left_join(plantlist_names, by = "plant_name_id") %>% 
  dplyr::select(plant_name_id, taxon_name, LEVEL3_COD = area_code_l3, growth_form, family) %>% 
  mutate(label = gsub(" ", "_", taxon_name))

plantlist_dist_phylo_growth_gbif <- dist_gbif %>% 
  left_join(plantlist_names, by = "plant_name_id") %>% 
  dplyr::select(plant_name_id, taxon_name, LEVEL3_COD, growth_form, family) %>% 
  mutate(label = gsub(" ", "_", taxon_name))

dist.mat <- long2sparse(plantlist_dist_phylo_growth, 
                        grids = "LEVEL3_COD", 
                        species = "label")


table_data <- table(plantlist_dist_phylo_growth$LEVEL3_COD, plantlist_dist_phylo_growth$growth_form)
diversity_patterns_fun <- as.data.frame(hill_taxa(table_data, q = 1 )) 
diversity_patterns_fun$C <- rownames(diversity_patterns_fun)
names(diversity_patterns_fun) <- c("diversity_fun", "LEVEL3_COD")


table_data <- table(plantlist_dist_phylo_growth$LEVEL3_COD, plantlist_dist_phylo_growth$family)
diversity_patterns_tax <- as.data.frame(hill_taxa(table_data, q = 1 )) 
diversity_patterns_tax$C <- rownames(diversity_patterns_tax)
names(diversity_patterns_tax) <- c("diversity_tax", "LEVEL3_COD")



prune_tree <- match_phylo_comm(output_tree,dist.mat)
diversity_patterns_phy <- as.data.frame(PD(dist.mat, prune_tree$phy), 
                                        col.names =c("diversity")) %>% 
  mutate(LEVEL3_COD = rownames(.)) %>% 
  rename(diversity_phy = `PD(dist.mat, prune_tree$phy)`) 


diversity_patterns_rich <- plantlist_dist_phylo_growth %>% 
  group_by(LEVEL3_COD) %>% 
  summarise(diversity_sp = length(unique(plant_name_id))) 

diversity_patterns <- diversity_patterns_rich %>% 
  left_join(diversity_patterns_tax, by = "LEVEL3_COD") %>% 
  left_join(diversity_patterns_phy, by = "LEVEL3_COD") %>% 
  left_join(diversity_patterns_fun, by = "LEVEL3_COD") %>% 
  left_join(continent_names, by = "LEVEL3_COD") 

rich_patterns_long <- diversity_patterns %>% 
  pivot_longer(cols = starts_with("diversity"),
               names_to = "dim",
               values_to = "richness") %>% 
  group_by(dim) %>% 
  mutate(richness_scaled = min_max_norm(richness), 
         rich_rank = 369 - abs(rank(richness)))


rich_overall_bru <- rich_patterns_long


rich_overall_bru_mid <- rich_patterns_long %>% 
  left_join(midpoints_red, by = "LEVEL3_COD")  %>% 
  mutate(richness2 = richness) %>% 
  st_as_sf()

rich_overall_bru_shp <- rich_patterns_long %>% 
  left_join(tdwg_3, by = "LEVEL3_COD") %>% 
  st_as_sf()



rich_overall_bru_mid_shp_used <- rich_overall_bru_shp %>% 
  as("Spatial")

bw_global <- 368


################################################################################
### DATA MANIPULATION GBIF  (NEEDS TO FIT WITH DATA USED FOR OPTIMISATION)

number_counts <- dist_native %>% 
  group_by(plant_name_id) %>% 
  summarise(n_origin = length(unique(area_code_l3)))

dist_thresh_gbif_full <-  plantlist_dist_phylo_growth_gbif %>% 
  #mutate(threshold = case_when(records_total > 10 ~ "yes", TRUE ~ "no"))
  filter(plant_name_id %in% model_index$plant_name_id) 



plantlist_names_thresh_gbif_full <- plantlist_names_gbif %>% 
  #mutate(threshold = case_when(records_total > 10 ~ "yes", TRUE ~ "no"))
  filter(plant_name_id %in% model_index$plant_name_id) 


number_counts_prop_pres <- dist_thresh_gbif_full %>% 
  #filter(threshold == "yes") %>% 
  group_by(plant_name_id) %>% 
  summarise(n_gbif = length(unique(LEVEL3_COD))) %>% 
  left_join(number_counts, by = "plant_name_id") %>% 
  mutate(prop_present = n_gbif /n_origin) 


#quantile(number_counts_prop_pres$prop_present)
number_counts_capped <- number_counts_prop_pres %>% 
  filter(prop_present >= capped_prop)




plantlist_dist_phylo_growth_gbif_thresh <- plantlist_dist_phylo_growth_gbif %>% 
  filter(plant_name_id %in% number_counts_capped$plant_name_id)


plantlist_names_gbif_thresh <- plantlist_names_gbif %>% 
  filter(plant_name_id %in% number_counts_capped$plant_name_id) %>% 
  arrange(geographic_area) %>% 
  mutate(id = 1:n())

dist_prop_org <- dist_native  %>% 
  rename(LEVEL3_COD = area_code_l3) %>% 
  group_by(LEVEL3_COD) %>% 
  summarise(prop_org = length(unique(plant_name_id)) / 
              length(unique(plantlist_names$plant_name_id)))



setDT(plantlist_names_gbif_thresh)
setDT(plantlist_dist_phylo_growth_gbif_thresh)
setDT(rich_overall_bru)
setDT(midpoints_red) 


################################################################################
### DATA EXTRACTION 

#adapt path
final_folders <- list.dirs("C:/Users/s2117440/OneDrive - Royal Botanic Garden Edinburgh/A_PhD/Chapters/Chapter1_UNEP_KEW/Projects/SubsamplingPlantBiodiversity/output/optimised/use/", recursive = TRUE, full.names = TRUE)

#target_dirs <- final_folders[grepl("all_pops", final_folders)]

target_dirs <-  final_folders[grepl("pop", final_folders)]

files_to_import <- unlist(lapply(final_folders, base::list.files, full.names = TRUE))[-c(1,2,3)]


ids <- sapply(files_to_import, extract_id, USE.NAMES = F)



optimised_samples <- lapply(files_to_import, readRDS)


#optimised_samples1 <- lapply(files_to_import, readRDS)


xx <- optimised_samples[[1]]@bestSol
#saveRDS(frames, "corr_trials_frame.rds")


corr_list <- list()
sp_list <- list()

for(i in 1:length(optimised_samples)) {
  
  temp <- last(optimised_samples[[i]]@solution) 
  
  nrow(optimised_samples[[i]]@summary)
  
  
  corr_list[[i]] <- subsampling.plants.check(temp)
  corr_list[[i]]$id <- ids[i]
  corr_list[[i]]$sp <- length(temp)
  corr_list[[i]]$unique_sp <- length(unique(as.integer(temp)))
  corr_list[[i]]$iterations <- optimised_samples[[i]]@maxiter
  corr_list[[i]]$iterations_run <-   nrow(optimised_samples[[i]]@summary)
  
  
  sp_list[[i]] <- as.integer(temp)
  
}

corr_frame <- rbindlist(corr_list, idcol =  "optim")
corr_frame

################################################################################
### RANDOM SAMPLE GENERATION 
set.seed(123)
corr_list_rand <- list()
sp_list_rand <- list()

for(i in 1:length(optimised_samples)) {
  
  temp <- sample(1:nrow(plantlist_names_gbif_thresh), corr_frame$unique_sp[i])


  
  corr_list_rand[[i]] <- subsampling.plants.check(temp) #names = plantlist_names_thresh_gbif_full, dist_data = dist_thresh_gbif_full
  corr_list_rand[[i]]$id <- ids[i]
  corr_list_rand[[i]]$sp <- length(temp)
  corr_list_rand[[i]]$unique_sp <- length(unique(as.integer(temp)))

  
  
  sp_list_rand[[i]] <- as.integer(temp)
  
}


corr_frame_rand <- rbindlist(corr_list_rand, idcol =  "optim")
corr_frame_rand

corr_frame_rand$mode <- "random"
corr_frame$mode <- "optim"

corr_frame_full <- rbind(corr_frame, corr_frame_rand, fill = T) %>% 
  pivot_longer(cols = c(starts_with("div"), combined_score, cor_sd, coverage, 
                        rank_mean, rank_max, ratio_dev, props), 
               values_to = "div_cor", 
               names_to = "metric")

ggplot(corr_frame_full, aes(x = metric, y = div_cor, fill = mode)) +
  geom_boxplot(width = 0.5) +
  scale_fill_viridis_d() +
  theme_bw()

names(corr_frame_full)

#write.csv(corr_frame, "optimised_pops_combined_scores.csv")

x <- sp_list[[which.max((corr_frame$combined_score))]]


################################################################################
### COMPARISON 

div_frames_optim_d <- lapply(sp_list, mapping.optimised.subsample) %>% 
  rbindlist(., idcol = "samp_id")


rich_rel_optim <-  div_frames_optim_d %>% 
  group_by(dim, samp_id) %>% 
  mutate(ranked_rich =369 - abs(rank(richness)), 
         ranked_rich_sample = 369 - abs(rank(richness_sample)), 
         rankdiff = ranked_rich - ranked_rich_sample, 
         richdiff_scaled = richness_sample_scaled - richness_scaled, 
         richdiff_scaled2 = scale(richness_sample) - scale(richness)) %>% 
  ungroup() %>% 
  group_by(dim, LEVEL3_COD, LEVEL1_NAM) %>% 
  summarise(
    
    richness = mean(richness), 
    richness_scaled_m = mean(richness_scaled), 
    richness_sample = mean(richness_sample), 
    richness_scaled_sample_m = mean(richness_sample_scaled), 
    
    ranked_rich =mean(ranked_rich, na.rm = T), 
    ranked_rich_sample = mean(ranked_rich_sample, na.rm = T),
    
    rankdiff = mean(rankdiff, na.rm = T),
    
    richdiff_scaled = mean(richdiff_scaled, na.rm = T), 
    richdiff_scaled2 = mean(richdiff_scaled2, na.rm = T), 
    
    id = "Optimised representative sample") %>%
  left_join(tdwg_3, by = c("LEVEL3_COD"))  %>% 
  dplyr::select(-geometry)


div_frames_random_d <- lapply(sp_list_rand, mapping.optimised.subsample) %>% 
  rbindlist(., idcol = "samp_id")

rich_rel_random <-  div_frames_random_d %>% 
  group_by(dim, samp_id) %>% 
  mutate(ranked_rich =369 - abs(rank(richness)), 
         ranked_rich_sample = 369 - abs(rank(richness_sample)), 
         rankdiff = ranked_rich - ranked_rich_sample, 
         richdiff_scaled = richness_sample_scaled - richness_scaled, 
         richdiff_scaled2 = scale(richness_sample) - scale(richness)) %>% 
  ungroup() %>% 
  group_by(dim, LEVEL3_COD, LEVEL1_NAM) %>% 
  summarise(
    
    richness = mean(richness), 
    richness_scaled_m = mean(richness_scaled), 
    richness_sample = mean(richness_sample), 
    richness_scaled_sample_m = mean(richness_sample_scaled), 
    
    ranked_rich =mean(ranked_rich, na.rm = T), 
    ranked_rich_sample = mean(ranked_rich_sample, na.rm = T),
    
    rankdiff = mean(rankdiff, na.rm = T),
    
    richdiff_scaled = mean(richdiff_scaled), 
    richdiff_scaled2 = mean(richdiff_scaled2, na.rm = T), 
    
    id = "Non-optimised random sample") %>%
  left_join(tdwg_3, by = c("LEVEL3_COD"))  %>% 
  dplyr::select(-geometry)




eqearth_crs <- 3857

summary_stats_eq <- rbind(rich_rel_optim, rich_rel_random) %>% 
  filter(dim == "diversity_sp") %>% 
  left_join(tdwg_3 %>%  
              dplyr::select(LEVEL3_COD, geometry),
            by = c("LEVEL3_COD"))   %>% 
  st_as_sf() %>% 
  st_transform(crs = eqearth_crs)


################################################################################
### COMPARISON MAP

border <- st_graticule() |>
  st_bbox() |>
  st_as_sfc() |>
  st_transform(3857) |>
  st_segmentize(500000) |>
  st_transform(st_crs(eqearth_crs)) |>
  st_cast("POLYGON")

diversity_plot <- ggplot(summary_stats_eq) +
  geom_sf(data = border, fill = "white", color = "black", size = 0.2) +
  geom_sf(aes(fill = richdiff_scaled2), color = "black", size = 0.2) +
  scale_fill_gradient2(midpoint = 0, 
    name = "Scaled richness difference",
    breaks = pretty(summary_stats_eq$richdiff_scaled2, n = 10), 
    low = "#088BBEFF",
    high = "#FA6900FF", 
  ) +
  facet_grid(~id, switch = "y") +
  coord_sf(crs = eqearth_crs, expand = T) +
  theme_minimal(base_size = 10) +
  theme(
    # panel.spacing = unit(1, "cm"),  # or "cm", "mm", etc.
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    strip.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(color = "black", face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey85", size = 0.2),
    legend.position = "top",
    legend.box = "horizontal",
    axis.text = element_blank(),
    axis.ticks = element_blank()
    # strip.switch.pad.grid = unit(0.4, "cm") 
  ) +
  guides(fill = guide_colorbar(
    barwidth = 15,
    barheight = 0.6,
    title.position = "top"
  )) +
  labs(x = NULL, y = NULL)


(div_plot_tag <- tag_facet_manual(diversity_plot, facet_var = "id"))


################################################################################
### COMPARISON DATASET EXTRACTION


rich_rel_1dim <- summary_stats_eq %>% 
  filter(dim == "diversity_sp") %>% 
  filter(!LEVEL1_NAM.x == "ANTARCTICA")  
 
wide <- rich_rel_1dim %>%  dplyr::select(id, LEVEL3_NAM, LEVEL1_NAM.x, 
                                         richness, richness_sample, 
                                         richness_scaled_m, richness_scaled_sample_m, 
                                         ranked_rich, ranked_rich_sample) %>% 
  st_drop_geometry() %>% 
  mutate(
    id = case_when(
      id == "Non-optimised random sample" ~ "Non-opt.",
      id == "Optimised representative sample" ~ "Optimised",
      TRUE ~ id
    )
  ) %>%
  pivot_wider(
    id_cols = c(LEVEL3_NAM, LEVEL1_NAM.x),
    names_from = id,
    values_from = c(
      richness,
      richness_sample,
      richness_scaled_m,
      richness_scaled_sample_m,
      ranked_rich,
      ranked_rich_sample
    ),
    names_glue = "{.value}_{id}"
  )

### COMPARISON DATASET
write.csv(rich_rel_1dim %>%  dplyr::select(id, LEVEL3_NAM, LEVEL1_NAM.x, 
                                           richness, richness_sample, 
                                           richness_scaled_m, richness_scaled_sample_m, 
                                           ranked_rich, ranked_rich_sample) %>% 
            st_drop_geometry() %>% 
            mutate(
              id = case_when(
                id == "Non-optimised random sample" ~ "Non-opt.",
                id == "Optimised representative sample" ~ "Optimised",
                TRUE ~ id
              )
            ) %>%
            pivot_wider(
              id_cols = c(LEVEL3_NAM, LEVEL1_NAM.x),
              names_from = id,
              values_from = c(
                richness,
                richness_sample,
                richness_scaled_m,
                richness_scaled_sample_m,
                ranked_rich,
                ranked_rich_sample
              ),
              names_glue = "{.value}_{id}"
            ), 
          "comp_random_gbif_optim_rep_dataset.csv")


################################################################################
### COMPARISON CORRELATION MODELLING

models <- rich_rel_1dim %>%
  group_by(id) %>% 
  mutate(richness = as.numeric(scale(richness)),
       richness_sample = as.numeric(scale(richness_sample))) %>%
  group_by(id, LEVEL1_NAM.x) %>%
  nest() %>%
  mutate(
    
    model = map(data, ~ splm(ranked_rich ~ ranked_rich_sample, data = .x)),
    
    model2 = map(data, ~ splm(richness ~ richness_sample, 
                              data = .x, 
                              xcoord = lon, ycoord = lat, 
                               
                              spcov_type = "exponential")
    ),
    
    
    glance1 = map(model, glance),
    
    pseudo_splm_r2 = map_dbl(model2, ~ .x$pseudoR2[1]), 
    splm_coef = map_dbl(model2, ~ .x$coefficients$fixed[2]), 
    tidy1   = map(model2, tidy, conf.int = TRUE),
    

 
    cor = map_dbl(
      data,
      ~ cor(.x$ranked_rich, .x$ranked_rich_sample, use = "complete.obs")
    ),
    
 
    ccc = map(
      data,
      ~ CCC(.x$ranked_rich_sample, .x$ranked_rich)$rho.c
    ),
    

    rmse = map_dbl(
      data,
      ~ sqrt(mean((.x$ranked_rich - .x$ranked_rich_sample)^2, na.rm = TRUE))
    ),
    
    nrmse = map_dbl(
      data,
      ~ {
        r <- range(.x$ranked_rich, na.rm = TRUE)
        sqrt(mean((.x$ranked_rich - .x$ranked_rich_sample)^2, na.rm = TRUE)) /
          diff(r)
      }
    )
    
  )

stats_global <- models %>% 
  unnest(c(cor,ccc,rmse, nrmse, glance1)) %>% 
  dplyr::select(c(cor, CCC = est, rmse,  pseudo_splm_r2, splm_coef)) 

tidy_ci <- models$tidy1 %>%
  map_dfr(~ .x %>% 
            filter(term == "richness_sample") %>% 
            select(conf.low, conf.high, p.value)) %>% 
  mutate(sig = ifelse(conf.low < 1 & conf.high >1 , "  ", "*"))

stats_global <- cbind(stats_global, tidy_ci)





stats_global$

stats_global <- stats_global %>% 
  group_by(LEVEL1_NAM.x) %>% 
  mutate(
    label_text <-  paste0("italic(beta)[std]^'*' == '", 
                               sprintf("%.2f", splm_coef), 
                               sig, "'" ),
    y_pos = case_when(
    row_number() == 1 ~ 0.05,
    row_number() == 2 ~ 0.20,
    TRUE ~ NA 
  ))


################################################################################
### COMPARISON CORRELATION PLOTTING

plot_data <- models %>%
  ungroup() %>% 
  dplyr::select(LEVEL1_NAM.x, id, model2) %>% 
  mutate(augmented = map(model2, augment, se_fit  = T, interval = "confidence")) %>% 
  unnest(augmented)  %>% 
  mutate(
         
  conf_low  = .fitted - (1.96 *.se.fit),
         conf_high = .fitted + (1.96 *.se.fit)) %>%
  arrange(id, LEVEL1_NAM.x, .fitted) 


org_data <- rich_rel_1dim %>%
  group_by(id) %>% 
  mutate(richness = as.numeric(scale(richness)),
         richness_sample = as.numeric(scale(richness_sample)))

cor_1dim_scaled_p <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey10", lwd = 1.2) +
  geom_ribbon(data = plot_data, 
              aes(ymin = conf_low, ymax = conf_high, x = richness_sample, fill = id), 
              alpha = 0.15) +
  geom_line(data = plot_data, aes(y = .fitted, x = richness_sample, col = id),  
            size = 1, alpha = 0.6) +
  geom_point(data = org_data, 
             aes(y = (richness), x = (richness_sample), col = id), 
             alpha = 0.6, size = 2) +
  scale_colour_manual(values = pal) +
  scale_fill_manual(values = pal) +
  theme_classic() +
  facet_wrap(vars(LEVEL1_NAM.x), scales = "free", axes = "all", ncol = 4) + 
 # lims(x = c(-5.5,8), y = c(-5.5,8)) +
  theme(strip.background = element_blank(), 
        strip.placement = "outside",
        strip.text = element_text(face = "bold"), 
        legend.position = "bottom",
        legend.box = "horizontal", 
        axis.title.y = element_text(margin = margin(r = 0))
  ) +  
  labs(y = "Scaled richness reference", 
       x =  "Scaled mean richness sample", col = "Sample", fill = "Sample") +
  ggpp::geom_text_npc(data = stats_global, 
                aes(npcx = 0.95, 
                    npcy = y_pos,   # Now it uses the specific column
                    label = label_text, 
                    col = id),
                size = 3, 
                parse = TRUE) 
cor_1dim_scaled_p

(cor_1dim_scaled_p_tag <- tag_facet_manual(cor_1dim_scaled_p, 
                                           facet_var = "LEVEL1_NAM.x",  tag_pool = letters[-c(1,2)]))


combined_plot <- ggarrange(div_plot_tag,cor_1dim_scaled_p_tag, ncol = 1, widths = c(1,1), heights = c(1,1))

ggsave("map_corplot_facet_1dim_optvsrand_comb_scaled2_07_2026.png", combined_plot,height = 10, width = 10, dpi = 600)



