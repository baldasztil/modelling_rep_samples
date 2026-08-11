# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for modelling species using tidysdm or binary Maxent-ensembles
# based on the number of available occurrences
################################################################################
### SETUP 

args <- commandArgs(trailingOnly = TRUE)
my_species <-  gsub("[^0-9]", "", args[1])
task_id <- gsub("[^0-9]", "", args[2])

print(args)



setwd("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/scripts/")  


print(my_species)

sink_file_err <- file(paste0("../sdm_logs/",my_species,"_", task_id,"_err.log"), open = "wt")
sink(sink_file_err, type = "message")

sink_file_out <- file(paste0("../sdm_logs/",my_species,"_", task_id,"_out.log"), open = "wt")
sink(sink_file_out, type = "output")


library(data.table)
library(sf)
library(geodata)  
library(fuzzySim)  
library(tidyterra)
library(terra)
library(patchwork)
library(colorspace)
library(blockCV)
library(tidysdm)
library(flexsdm)




start <- Sys.time()

getwd()

source("function_random_boot.R")
source("esm_max_adp.R")


removing_patches <- function(pred_pres, study_area, algorithm) {
  
  if(algorithm == "flexsdm") {
    
 
  patch_pres <-  pred_pres
  
  patch_raster <- terra::patches(patch_pres, directions = 8)
  
  extract_in_polygon <- terra::extract(patch_raster, study_area, cell = T, touches = T) 
  
  patches_inside <- as.vector(na.omit(unique(extract_in_polygon$patches)))
  
  vals <- values(patch_raster)
  
  patches_inside_index <- which(vals %in% patches_inside)
  
  vals[!is.na(vals)] <- 0
  
  vals[patches_inside_index] <- 1
  
  vals[is.nan(vals)] <- NA

  values(patch_pres) <- vals
  
  names(patch_pres) <- "prediction"
  
  print(unique(vals))
  
  
  return((patch_pres))
  
  }
  
  if(algorithm == "tidysdm") {
    patch_pres <-  pred_pres
    
    vals_rast <- values(patch_pres)
    
    if(is.factor(patch_pres)) {
      
      lvl <- as.data.frame(levels(patch_pres)) 
      #vals_no <- vals_rast[!is.na(vals_rast)]
      vals_rast[vals_rast ==     lvl[lvl$class == "presence", ]$id] <- 1
      unique(vals_rast)
      vals_rast[vals_rast ==     lvl[lvl$class == "background", ]$id] <- NA
      unique(vals_rast)
      
      values(patch_pres) <- vals_rast
    }
    
    
    values(patch_pres) <- as.integer(values(patch_pres))
    
    patch_raster <- terra::patches(patch_pres, directions = 8)
    
    extract_in_polygon <- terra::extract(patch_raster, study_area, cell = T, touches = T) 
    
    patches_inside <- as.vector(na.omit(unique(extract_in_polygon$patches)))
    
    vals <- values(patch_raster)
    
    patches_inside_index <- which(vals %in% patches_inside)
    
    
    vals[!is.na(vals)] <- 0
    unique(vals)
    
    vals[patches_inside_index] <- 1
    
    unique(vals)
    
    vals[is.nan(vals)] <- NA
    
    
    
    values(patch_pres) <- vals
    names(patch_pres) <- "prediction"
    
    print(unique(vals))
    
    return((patch_pres)) 
  }
    
}




################################################################################
### OUTPUT DIRECTORIES

dataset_dir <- "/exports/eddie/scratch/s2117440/pop_6000_adp/"

dataset <- sub(".*/([^/]*)/[^/]*$", "\\1", dataset_dir)


output_data_folder <-  paste0(dataset_dir, "output/")
if (!file.exists(output_data_folder)) dir.create(output_data_folder) 

output_data_folder_map <-  paste0( output_data_folder, "/map/")
if (!file.exists(output_data_folder_map)) dir.create(output_data_folder_map) 

# 
output_data_folder_mod <-  paste0(output_data_folder,"/obs/")
if (!file.exists(output_data_folder_mod)) dir.create(output_data_folder_mod)

output_data_folder_pred <-  paste0(output_data_folder,  "/pred/")
if (!file.exists(output_data_folder_pred)) dir.create(output_data_folder_pred) 

output_data_folder_eval <-  paste0(output_data_folder, "/eval/")
if (!file.exists(output_data_folder_eval)) dir.create(output_data_folder_eval)




################################################################################
### DATA IMPORT

climate <- terra::rast("../data/10km2_modelling/climate_stack_10km2.tif")
climate
soil <- terra::rast("../data/10km2_modelling/soil_stack_10km2.tif")
soil
terrain <- terra::rast("../data/10km2_modelling/terrain_stack_10km2.tif")
terrain



layers <- c(climate, soil, terrain)




crs_proj <- crs(climate)

# collection bias 
bias_background_raster <- terra::rast("../data/10km2_modelling/collection_bias_10km2.tif")



countries <- st_read(dsn ="../data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs_proj)



################################################################################
### IMPORT SPECIES OCCURRENCE DATA 
  
species_dir <- "/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/populations/pop_6000_adp/"

my_presences <- fread(paste0(species_dir, my_species, ".txt")) 
my_presences_csv <- fread(paste0(species_dir, my_species, ".txt")) 



presences <- terra::vect(my_presences, geom = c("lon", "lat"), keepgeom = TRUE, crs = "EPSG:4326") %>% 
project(crs_proj)


presences_sf <- presences %>% 
st_as_sf() %>% 
mutate(x = st_coordinates(.)[,1], 
     y = st_coordinates(.)[,2])

str(presences_sf)

taxa <- unique(presences_sf$taxon_name)



################################################################################
### MODEL SETUP

### CHOOSING STUDY REGION BASED ON WCVP DISTRIBUTION ###



plants_full <- fread("../data/wcvp/wcvp_accepted_merged.txt") 
dist_native <- fread("../data/wcvp/dist_native.txt")

# get plant_name_id for species 
my_sp_wcvp <- plants_full %>% 
dplyr::filter(plant_name_id == my_species)

# get distribution data 
my_sp_wcvp_dist <- dist_native %>% 
dplyr::filter(plant_name_id %in% my_sp_wcvp$plant_name_id)


# subset all botanical countries to study region
study_region <- subset(countries, LEVEL3_COD %in%  my_sp_wcvp_dist$area_code_l3, NSE=TRUE)


countries_sf <- 
countries %>% 
st_as_sf() 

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

study_region_adj

if (is.empty(study_region_adj) == T) {
study_region_adj <- study_region
}

# now import and cut (crop + mask) the variable maps to the extent of the modelling region:
layers_cut <- terra::crop(layers,  study_region_adj, mask = TRUE)

layers_cut_study <- terra::crop(layers_cut,  study_region, mask = TRUE)




### DATA THINNING ####

# thinning step 
gridded_data_raw <- fuzzySim::gridRecords(rst = layers_cut_study$bio_1, pres.coords = presences, plot = TRUE)
table(gridded_data_raw$presence)



# extract presences and convert to sf
thinned_data <- gridded_data_raw %>% 
  filter(presence == 1) %>%  
  sf::st_as_sf(coords = c("x", "y")) #%>% 


### BUFFER AND BIAS LAYER SETUP ###


cords <- as.data.frame(crds(presences))

hull_outer <- chull(cords$x, cords$y)

extreme_points <- presences_sf[hull_outer, ]

presences_calc_buffer <- extreme_points %>% 
st_as_sf(coords = c("x", "y"))


max_distance <- presences_calc_buffer %>% 
  st_distance() %>% 
  max() %>% 
  as.numeric() %>% 
  as.data.frame() %>% 
  rename(dist = ".") %>% 
  mutate(buffer_size_0.05 = dist / 20, 
       buffer_size_0.1 = dist / 10, 
       buffer_size_0.5 = dist / 2)


#buffer <- max_distance$dist

buffer <- 200000



#buffer <- sum(expanse(study_region_adj)) / 1000000 / 10

# create buffer 
# create mask and combine occurences to polygon
mask <- sf::st_union(sf::st_buffer(thinned_data, buffer)) %>% 
  st_set_crs(crs_proj) %>% 
  st_as_sf() %>% 
  st_convex_hull() %>% 
  st_intersection(study_region_adj_sf) %>%  
  vect() 


if(sum(expanse(mask)) > sum(expanse(study_region))) {
mask <- study_region
}

if(sum(expanse(mask)) < sum(expanse(study_region)) / 100 ) {

ext <- ext(study_region)

# Determine buffer size (e.g., 1/10 of the width of the study region)
buffer <- ((ext$xmax - ext$xmin) / 100  + (ext$ymax - ext$ymin) / 100) / 2 
#buffer <- 100000
#buffer <- sum(expanse(study_region_adj)) / 1000000 / 10

# create buffer 
# create mask and combine occurences to polygon
mask <- sf::st_union(sf::st_buffer(thinned_data, buffer)) %>% 
  st_set_crs(crs_proj) %>% 
  st_as_sf() %>% 
  st_convex_hull() %>% 
  st_intersection(study_region_adj_sf) %>%  
  vect()
  }

plot(study_region_adj)
plot(mask, add = T, border = "darkgreen", lwd = 2)
points(presences_calc_buffer, col = "red", cex = 2)

# crop to study region and bias layers 
bias_background_raster_crop <- crop(bias_background_raster, study_region_adj, mask = T)

background_mask <- terra::crop(bias_background_raster_crop, mask, mask = T, touches = F)


# if buffered area to small use study region 
if (!length(cells(background_mask)) > 10 * nrow(thinned_data)) {
mask <- study_region
background_mask <- terra::mask(bias_background_raster_crop, study_region)

}

#  
# give NA values on land to tiny values so they are sample for pseudo-absences
extract_in_polygon <- terra::extract(background_mask, mask, cell = T) %>%
#filter(cell %in% cells_in_polygon) %>%
filter(is.na(collection_bias_10km2) | collection_bias_10km2 == 0)

background_mask[extract_in_polygon$cell] <- 1e-100



data <- gridded_data_raw %>% 
  filter(presence == 1)  %>% 
  st_as_sf(coords = c("x", "y")) %>% 
  st_set_crs(crs(climate)) %>% 
  mutate(x = st_coordinates(.)[,1], 
       y = st_coordinates(.)[,2]) %>% 
  dplyr::select(pr_ab = presence,x,y) %>% 
  st_drop_geometry() %>% 
  as_data_frame()



# write presences as file
fwrite(data, paste0(output_data_folder_mod,my_species, "_presences_grids.csv"))





################################################################################
### MODELLING



buff_style <- "200km"
n_occ <- c(10000)
names(n_occ) <- c("10000")
vars <- "pca"


### LAYER PREP ###

print(vars)

pca_climate <- correct_colinvar(terra::crop(climate,  study_region_adj, mask = TRUE), method = "pca")

names(pca_climate$env_layer) <- paste0("climate_", names(pca_climate$env_layer))


pca_soil <- correct_colinvar(terra::crop(soil,  study_region_adj, mask = TRUE), method = "pca")

names(pca_soil$env_layer) <- paste0("soil_", names(pca_soil$env_layer))


pca_terrain <- correct_colinvar(terra::crop(terrain,  study_region_adj, mask = TRUE), method = "pca")

names(pca_terrain$env_layer) <- paste0("terrain_", names(pca_terrain$env_layer))
print("pca done")


layers_env <- c(pca_climate$env_layer, pca_soil$env_layer, pca_terrain$env_layer) 




print(paste0("modelling with: ", names(n_occ), " background points and ", spatial, 
             " spatial predictor"))

layers_model_mask <- crop(layers_env, mask, mask = T)

layers_model_mask_inv <- mask(layers_env, mask, inverse = T)

### MODEL ###

if(nrow(data) < 25) {
  algorithm <- "flexsdm"
  
  
  # Repeated bootstrap
  sp_pa <- part_random_boot(
    data = data,
    pr_ab = "pr_ab",
    reps= 100, 
    prop = 0.8
  )
    
  backg_points_in <- flexsdm::sample_background(
    data = sp_pa,
    n = ceiling(n_occ * 0.75), #10*nrow(model_data)
    x = "x",
    y = "y",
    method = "biased",
    rlayer = layers_model_mask,
    rbias = background_mask,
    sp_name = NULL
  )
  
  
  backg_points_out <- sample_background(
    data = sp_pa,
    n = ceiling(n_occ * 0.25), #10*nrow(model_data)
    x = "x",
    y = "y",
    method = "biased",
    rlayer = layers_model_mask_inv,
    rbias = bias_background_raster_crop,
    sp_name = NULL
  )
  
  
  backg_points <- rbind(backg_points_in, backg_points_out)
  
  
  
  background_pa <- part_random_boot(
    data = backg_points,
    pr_ab = "pr_ab",
    reps= 100, 
    prop = 0.8
  )
  
  backg_points_vect <- backg_points %>% 
    vect(geom = c("x","y"), crs = crs_proj)
  
  print(names(layers_env))
  
  #layers_env <- subset(layers_cut, pca_variables)
  
  
  model_data <-
    sdm_extract(
      data = sp_pa,
      x = "x",
      y = "y",
      env_layer = layers_env
    )
  
  
  background_data <-
    sdm_extract(
      data = background_pa,
      x = "x",
      y = "y",
      env_layer = layers_env
    )
  
  climate_names <- names(layers_model_mask)
  
  full_data <- rbind(data, backg_points)
  
  
    
  emax <- try(esm_max_adp(
    data = model_data,
    response = "pr_ab",
    predictors = climate_names, 
    background = background_data,
    partition = ".part",
    thr = "max_sens_spec", 
    classes = "lqh", 
    regmult = 0.5
  ))
  
  if (class(emax) == "try-error") {
    print(paste0("model failed with",  emax))
  }
  
  emax_pred <- sdm_predict(
    models = emax,
    pred = layers_env, # c(subset(layers_cut,pca_variables),dist_spatial)
    con_thr = F,
    predict_area = study_region_adj, 
    thr = "max_sens_spec"
  )
  
  pred_cont_rast <- emax_pred[[1]][[1]]
  names(pred_cont_rast) <- "weighted_median"
    
  pred_pres <- mask(emax_pred[[1]]$max_sens_spec, emax_pred[[1]]$max_sens_spec, maskvalues=FALSE)
  
  
  pred_corrected <- removing_patches(pred_pres, study_region, "flexsdm")
  
  
  Mess_projection <- as.data.frame(layers_env)
  
  Mess_training <- full_data %>%  
    vect(geom = c("x", "y")) %>% 
    terra::extract(layers_env, ., ID = F)
  
  
  MESS <- tidysdm::extrapol_mess(layers_env, Mess_training)
  
  
  extrapolation <- as.data.frame(MESS)  %>% 
    filter(mess < 0 )
  
  MESS[MESS >  0] <- NA
  
  
  metrics_comb <- emax$performance
  metrics_comb$backg_points <- nrow(backg_points)
  metrics_comb$mess <-  1 - nrow(extrapolation) / length(cells(pred_cont_rast)) 
  
} else {

  algorithm <- "tidysdm"
  runs <- 10
  
  list_pres_bg <- list()
  
   
  for (bg_sampling in 1:runs) {
    
    
    backg_points_in <- sample_background(
      data = sp_pa,
      n = ceiling(n_occ*0.75), #10*nrow(model_data)
      x = "x",
      y = "y",
      method = "biased",
      rlayer = layers_model_mask,
      rbias = background_mask,
      sp_name = NULL
    )
    
    
    backg_points_out <- sample_background(
      data = sp_pa,
      n = ceiling(n_occ*0.25), #10*nrow(model_data)
      x = "x",
      y = "y",
      method = "biased",
      rlayer = layers_model_mask_inv,
      rbias = bias_background_raster_crop,
      sp_name = NULL
    )
    
    
    
    pr_ab_data <- rbind(backg_points_in, backg_points_out,data) %>% 
      mutate(class = factor(pr_ab, levels = c("1","0"))) %>% 
      mutate(class = recode(class, "0" = "background", "1" = "presence")) %>% 
      dplyr::select(x,y, class) %>% 
      vect(geom = c("x", "y"), crs = crs_proj)
    
    list_pres_bg[[bg_sampling]]  <- pr_ab_data
    
    }
  
  MESS_collect <- rast()
  
  
  print("MESS")
  
  for (mess in 1:runs) {
    
    Mess_training <-  list_pres_bg[[mess]]  %>%  
      terra::extract(layers_env, ., ID = F)
    
    
    MESS_temp <- tidysdm::extrapol_mess(layers_env, Mess_training)
    
    
    extrapolation <- as.data.frame(MESS_temp)  %>% 
      filter(mess < 0 )
    
    MESS_temp[MESS_temp >  0] <- NA
    names(MESS_temp) <- paste0("mess_run_", mess)
    
    MESS_collect <- c(MESS_collect, MESS_temp)
    
    }
  
  MESS <- mean(MESS_collect, na.rm = T)
  names(MESS) <- "mess"
  
  
  

  backg_points_vect <- list_pres_bg[[1]]  
  names(backg_points_vect) <- "pr_ab"
  # MODELLING ####
  
  
  # data setup
  
  sf::sf_use_s2(TRUE)
  
  
  
  
  
  pres_bg_models_comb <- list()
  for (run in 1:runs){
    
    print(paste0("Modelling run:",run))
  
  
 
    pres_bg <- list_pres_bg[[run]] %>% st_as_sf() %>%
      bind_cols(terra::extract(layers_env, list_pres_bg[[run]], ID = FALSE))
    

    pres_bg <- drop_na(pres_bg)
    
    
    vars_used <- names(layers_env)
    
 
    pres_bg <- pres_bg[,c("class", vars_used)]
    
    pres_bg %>% 
      check_sdm_presence(class)
    
   
    pres_bg_rec <- recipe(pres_bg, formula=class~.)
   
    pres_bg_rec$var_info
    

    
    pres_bg_models <-
      workflow_set(
        preproc = list(default = pres_bg_rec),
        models = list(
          
          # custom bart function 
          #bart <- sdm_spec_bart(),
          
          # the standard glm specs  (no params to tune)
          glm = sdm_spec_glm(),
          # the standard sdm specs (no params to tune)
          gam = sdm_spec_gam(),
          
          # rf specs with tuning
          # rf = sdm_spec_rf(),
          
          # boosted tree model (brt) specs with tuning
          #brt = sdm_spec_boost_tree(),
          
          # maxentn specs
          maxent = sdm_spec_maxent()
          
        ),
        
        cross = TRUE
      )  %>% 
      # set formula for gams
      update_workflow_model("default_gam",
                            spec = sdm_spec_gam(),
                            formula = gam_formula(pres_bg_rec)) %>%
      option_add(control = control_ensemble_grid())
    
    
    ecv <- cv_spatial_autocor(x = pres_bg,
                              column = "class" 
    )
    
     if(ecv$range > 200000) {
       ecv$range <- 200000
     }
    
   
    spatial_cv <- cv_spatial(
      x = pres_bg,
      column = "class", # the response column to balance the folds
      k = 5, # number of folds
      size =  ecv$range, # size of the blocks in metres
      selection = "random", # random blocks-to-fold
      iteration = 10000
    )
    
   
    pres_bg_cv <-   blockcv2rsample(spatial_cv, pres_bg) 
    
    
    # use the block CV folds to tune and assess the models:
    #set.seed(2305)
    
    pres_bg_models <- pres_bg_models %>% 
      workflow_map("tune_grid", resamples = pres_bg_cv, grid = 10, 
                   metrics =  sdm_metric_set(), verbose = TRUE)
    
    pres_bg_models_comb[[run]] <- pres_bg_models
  }
  
  
  ### Model evaluation
  print("evaluation")
  
  
  library(tune)
  
  BCI_TSS_all <- NULL
  
  
  for (run in 1:runs){
    
    
    
    PA_models <- pres_bg_models_comb[[run]]
    
    metrics <- collect_metrics(PA_models)
    BCI_TSS <- metrics[metrics$.metric %in% c("boyce_cont","tss_max"), ]
    
    BCI_TSS <- BCI_TSS %>% add_column(run = run)
    
    BCI_TSS_all <- bind_rows(BCI_TSS_all, BCI_TSS)
 
    }
  
  
  # write on file
  write.table(BCI_TSS_all, file=paste0(output_data_folder_eval, my_species, "BCI_TSS_all.csv"), 
              sep=";", row.names=TRUE)
  
  
  
  is_na_bci <- BCI_TSS_all %>% 
    filter(.metric == "boyce_cont") %>% 
    group_by(model) %>%
    summarise(mean = mean(mean, na.rm = T))
  
  thresh_metric <- "boyce_cont"
  
  if(any(is.na(is_na_bci$mean))) {
    
    thresh_metric <- "tss_max"
    
    }
  
  
  all_threshold_metric <- BCI_TSS_all %>% 
    filter(.metric == thresh_metric) 
  
  # Ensemble 

  
  final_ensemble <- repeat_ensemble()
  
  
  for (run in 1:runs){
    
    print(paste("run", run))
   
    PA_models <- pres_bg_models_comb[[run]]
    
    # make simple ensemble
    PA_ensemble <- try(simple_ensemble() %>%
                         add_member(PA_models, metric= thresh_metric))
    
    if(class(PA_ensemble)[1] == "try-error") {
      next }
    
    autoplot(PA_models)
    autoplot(PA_ensemble)
    
    # add simple ensemble to the run ensemble
    final_ensemble <- final_ensemble %>%
      add_repeat(PA_ensemble, metric= thresh_metric)
    }
  
  metrics_tidysdm <- collect_metrics(final_ensemble)
  
  
  
  #q9 <- quantile(metrics[metrics$.metric == "boyce_cont",]$mean, na.rm = T, probs = 0.9)
  
  
  ### Calibrate ensemble
  print("prediction")
  
  
  # calibrate
  final_ensemble_calib <- calib_class_thresh(final_ensemble,
                                             class_thresh = c("tss_max"), 
                                             metric_thresh = c("boyce_cont", 0)
  )
  
  
  
  # predict
  pred_pres <- predict_raster(final_ensemble_calib,  layers_env, type = "class",
                              class_thresh = c("tss_max"), 
                              metric_thresh = c("boyce_cont", 0), 
                              fun = "weighted_median")
  
  pred_cont_rast <- predict_raster(final_ensemble_calib,  layers_env,
                                   metric_thresh = c("boyce_cont", 0),
                                   fun = "weighted_median")
  
  
  pred_corrected <- removing_patches(pred_pres, study_region, "tidysdm")
  
  prev <- prevalence(obs = as.integer(values(pred_pres)))
  
  pred_fav_rast <- Fav(pred = pred_cont_rast, sample.preval = prev,  
                       method = "RBV", verbosity = 2)
  
  metrics_comb <-  metrics_tidysdm %>% 
    filter(mean > 0)
  
  metrics_comb$backg_points <- unlist(lapply(list_pres_bg, nrow)) %>% 
    mean(., na.rm = T) - nrow(data)
  
  metrics_comb$mess <- nrow(extrapolation) / length(cells(pred_cont_rast)) * 100

}

################################################################################
### MODEVAL SAVE

metrics_comb$plant_name_id <- my_species
metrics_comb$algorithm <- algorithm
metrics_comb$buffer <- buff_style
metrics_comb$buffer_size <- buffer
metrics_comb$vars <- vars
metrics_comb$specs <- paste0(names(n_occ),"_", spatial)
metrics_comb$n_pres <- nrow(data)


write.csv(metrics_comb, paste0(output_data_folder_eval, my_species,"_", buff_style, "_", vars,"_", algorithm, 
                               "_metrics.csv"))


################################################################################
### CREATE DISTRIBUTION MAPS BASED ON ORIGINAL RASTER

# bind to original raster 

default_rast <- rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")

pred_corrected_exd <- extend(pred_corrected, default_rast)


species_coords <- as.data.frame(xyFromCell(pred_corrected_exd, 1:ncell(pred_corrected_exd)))
species_coords$values <- as.numeric(values(pred_corrected_exd))
row_col <- cellFromXY(pred_corrected_exd, species_coords[, c("x", "y")])
species_coords$cell_id <- row_col

table(species_coords$values)


species_cells <- species_coords %>% 
  filter(values == 1) %>% 
  mutate(plant_name_id = my_species)

species_presences <- cellFromXY(pred_corrected_exd, st_coordinates(presences_sf))

print(paste0("Presences correct: ", 100*round(length(intersect(species_presences, species_cells$cell_id)) / nrow(data),3), "%"))


raster_presence <-  pred_corrected_exd




fwrite(species_cells, paste0(output_data_folder_pred, my_species,"_", buff_style, "_", vars,"_", algorithm, 
                             "_predicted_cells.txt"))
                             




values(raster_presence) <- as.factor(values(raster_presence))
values(pred_corrected) <- as.factor(values(pred_corrected))


################################################################################
### PLOT DISTRIBUTION

map <- ggplot() + 
  geom_spatraster(data = bias_background_raster_crop, aes(fill = collection_bias_10km2), ) +
  geom_spatvector(data = study_region_adj, aes(group = LEVEL3_COD), fill = "transparent", col = "black") +
  #geom_spatvector(data = backg_points_vect, aes(group = pr_ab), col = "darkred", alpha = 0.5, size = 0.7, stroke = 0) +
  geom_spatvector(data = presences, aes(group = taxon_name), col = "#004a4c", alpha = 0.8, size = 1, stroke = 0) +
  scale_fill_continuous_sequential(palette = "Terrain" , na.value = "transparent") +
  geom_spatvector(data = mask, aes(group = LEVEL3_COD), fill = "transparent", col = "grey13", lwd = 0.8) +
  geom_spatvector(data = study_region, aes(group = LEVEL3_COD), fill = "transparent", col = alpha("black", 0.5), lwd = 0.5) +
  labs(fill='Collection density') +
  theme_bw(base_size = 6)

pred <- ggplot() + 
  geom_spatvector(data = study_region_adj, aes(group = LEVEL3_COD), fill = "transparent", col = "black") +
  geom_spatvector(data = study_region, aes(group = LEVEL3_COD), fill = "transparent", col = alpha("black", 1), lwd = 1) +
  geom_spatraster(data = pred_corrected, aes(fill = prediction), alpha = 0.8, inherit.aes = F) +
  scale_fill_manual(values = c("1" = "#F28E2B","0" = "#01164e"), drop = F, na.translate = F) +
  labs(fill='Binary prediction') +
  theme_bw(base_size = 6)


pred_cont <- ggplot() + 
  geom_spatraster(data = pred_cont_rast, aes(fill = weighted_median), na.rm = T) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill='Suitability') +
  theme_bw(base_size = 6)


mess <- ggplot() + 
  geom_spatvector(data = study_region_adj, aes(group = LEVEL3_COD), fill = "black", col = "black") +
  geom_spatraster(data = MESS, aes(fill = mess)) +
  geom_spatvector(data = study_region, aes(group = LEVEL3_COD), fill = "transparent", col = alpha("white", 0.5), 
                  lwd = 0.5) +
  #geom_spatvector(data = presences, aes(group = taxon_name), col = "lavender", alpha = 0.8) +
  scale_fill_continuous_sequential(palette = "OrRd" , na.value = "transparent") +
  labs(fill='MESS score') +
  theme_bw(base_size = 6)
  


pred_world <- ggplot() + 
 geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", col = "black") +
  geom_spatvector(data = study_region_adj, aes(group = LEVEL3_COD), fill = "transparent", col = "darkgreen") +
  geom_spatvector(data = study_region, aes(group = LEVEL3_COD), fill = "transparent", col = alpha("darkgreen", 1), lwd = 1) +
  geom_spatraster(data = raster_presence, aes(fill = prediction), alpha = 1, inherit.aes = F, na.rm = T) +
  scale_fill_manual(values = c("1" = "#F28E2B","0" = "#01164e"),  drop = F, na.translate = F) +
  labs(fill='Binary prediction') +
  theme_bw(base_size = 6)


if(algorithm == "tidysdm") {
   
  #writeRaster(pred_fav_rast, paste0(output_data_folder_pred, my_species,"_", buff_style, "_", vars,"_", algorithm, 
                         # "_predicted_fav_raster.tif"))
  pred_fav <- ggplot() + 
    geom_spatraster(data = pred_fav_rast, aes(fill = weighted_median), alpha = 1, na.rm = T) +
    scale_fill_viridis_c(na.value = alpha("white", 0.01)) +
    labs(fill="Favourability") +
    theme_bw(base_size = 6)

  
  full_maps_sdm <- map + mess + pred_cont + pred_fav + pred + pred_world + plot_layout(ncol = 2, nrow = 3) + 
    plot_annotation(title = paste0("Ensemble (GAM + GLM + Maxent) model results for ", taxa), 
                    subtitle = paste0("modelling using a ", round(buffer / 1000), " km buffer size and ", names(n_occ),
                                      " background points and ", spatial, 
                                      " spatial predictor"))
                                      
                                      } else {
                                      
  full_maps_sdm <- map + mess + pred_cont + pred + pred_world + plot_layout(ncol = 2, nrow = 3) + 
    plot_annotation(title = paste0("Maxent ESM results for ", taxa), 
                    subtitle = paste0("modelling using a ", round(buffer / 1000), " km buffer size and ", names(n_occ),
                                      " background points and ", spatial, 
                                      " spatial predictor"))
}




ggsave(paste0(output_data_folder_map, my_species, "_", algorithm, "_full_maps_", buff_style, "_", vars, "_", 
        names(n_occ), spatial, ".png"), full_maps_sdm, 
 width = 15, height = 7, units = "in", dpi = 600)
 
 
################################################################################
### WRITE CONTINOUS PREDICTIONS

if(algorithm == "tidysdm") {
  rast <- c(pred_fav_rast, pred_cont_rast)
  
  names(rast) <- c("pred_favo", "pred_cont")
  

  pred_exd <- extend(rast, default_rast)
  
  
  species_coords <- as.data.frame(xyFromCell(pred_exd, 1:ncell(pred_exd)))
  species_coords_v <- cbind(values(pred_exd), species_coords)
  row_col <- cellFromXY(pred_exd, species_coords_v[, c("x", "y")])
  species_coords_v$cell_id <- row_col
  

  
  species_cells_cont <- species_coords_v %>% 
    filter(!is.na(pred_favo)) %>% 
    mutate(plant_name_id = my_species) 
    
    head(species_cells_cont)
  
} else {
  
  rast <- c(pred_cont_rast)
  names(rast) <- c("pred_cont")
  
  pred_exd <- extend(rast, default_rast)
  
  
  species_coords <- as.data.frame(xyFromCell(pred_exd, 1:ncell(pred_exd)))
  species_coords$pred_cont <- as.numeric(values(pred_exd))
  row_col <- cellFromXY(pred_exd, species_coords[, c("x", "y")])
  species_coords$cell_id <- row_col
  
  species_cells_cont <- species_coords %>% 
    filter(!is.na(pred_cont)) %>% 
    mutate(plant_name_id = my_species) 
  
}

 head(species_cells_cont)

fwrite(species_cells_cont, paste0(output_data_folder_pred, my_species,"_", buff_style, "_", vars,"_", algorithm, 
                             "predicted_cont_cells.txt"))




