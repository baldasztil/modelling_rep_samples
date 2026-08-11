
# Ludwig Baldaszti / 08_2026

################################################################################
# This script calculates the statistics of the different samples, 
# quantifies their correlations using spatial linear models and spatial correlation coefficients, 
# and maps variation across the samples and beta diversity 



################################################################################
### SETUP

library(stringr)
library(data.table)
library(sf)
library(terra)
library(tidyverse)
library(tidyterra)
library(patchwork)
library(colorspace)
library(arrow)
library(paletteer)
library(gridExtra)
library(grid)
library(dismo)
library(spmodel)
library(spdep)
library(ggpp)
#library(ggpubr)

get_lee_l <- function(col_a, col_b, w = listw, n = nrow(s)) {
    res <- lee(col_a, col_b, w, n = n)
    return(res$L)
}
  
get_upper_tri <- function(cormat){
  cormat[lower.tri(cormat)]<- NA
  return(cormat)
}
get_lower_tri<-function(cormat){
  cormat[upper.tri(cormat)] <- NA
  return(cormat)
}

################################################################################
### DATA IMPORT

raster_presence <-  rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")
#values(raster_presence)[!is.na(values(raster_presence))] <- 0


values(raster_presence) <- NA

countries <- st_read(dsn ="/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs(raster_presence))

cells <- as.data.frame(raster_presence, cell = T, xy = T, na.rm = F)


div_dat <- open_dataset(
  sources = "/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/pop_2000/diversity/pop_2000_adp_pnp_diversity_stats_rem.parquet", 
  format = "parquet"
)



div_dat_imp <- div_dat %>% 
  collect() %>% 
  filter(!is.na(mean)) %>% 
  mutate(mean_sqrt = sqrt(mean))


div_dat_imp$sample_size <- "2000 spp."
names(div_dat_imp) <-  paste0(names(div_dat_imp), "_2000")


div_dat <- open_dataset(
  sources = "/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/pop_4000/diversity/pop_4000_adp_pnp_diversity_stats_rem.parquet",
  format = "parquet"
)


div_dat_imp2 <- div_dat %>% 
  filter(cell_id %in% div_dat_imp$cell_id_2000) %>% 
  collect() %>% 
  mutate(mean_sqrt = sqrt(mean))

names(div_dat_imp2) <-  paste0(names(div_dat_imp2), "_4000")

div_dat_imp2$sample_size <- "4000 spp."


div_dat <- open_dataset(
  sources = "/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/pop_6000/diversity/pop_6000_adp_pnp_diversity_stats_rem.parquet", 
  format = "parquet"
)


div_dat_imp3 <- div_dat %>% 
  filter(cell_id %in% div_dat_imp$cell_id_2000) %>% 
  collect() %>% 
  mutate(mean_sqrt = sqrt(mean))

names(div_dat_imp3) <-  paste0(names(div_dat_imp3), "_6000")

div_dat_imp3$sample_size <- "6000 spp."



div_bind <- div_dat_imp %>% 
  left_join(div_dat_imp2, by = c("cell_id_2000" = "cell_id_4000")) %>% 
  left_join(div_dat_imp3, by = c("cell_id_2000" = "cell_id_6000")) %>% 
  left_join(cells, by = c("cell_id_2000" = "cell")) %>% 
  mutate(sd_mean_2000 = as.numeric(scale(mean_2000)), 
         sd_mean_4000 = as.numeric(scale(mean_4000)), 
         sd_mean_6000 = as.numeric(scale(mean_6000))) %>% 
  as.data.frame()  %>% 
  dplyr::select(-lyr.1) %>% 
  drop_na(.)

str(div_bind)

ss <- c("2000", "4000", "6000")
plotlist <- list()
plot_iter <- 1
#eckert4 <- "+proj=eck4 +lon_0=0 +ellps=WGS84 +units=m +no_defs"

border <- st_graticule() %>%   
  st_bbox() %>%   
  st_as_sfc() %>%   
  st_transform(3857) %>%   
  st_segmentize(500000) %>%   
  st_transform(crs(raster_presence)) %>%   
  st_cast("POLYGON")

options(scipen = 999)

################################################################################
### CALCULATION OF WITHIN AND ACROSS SAMPLE SIZE STATISTICS

for(i in 1:3) {
  
  
  ### CORRELATION ANALYSIS BETWEEN SAMPLE SIZES 
  
  pop <- ss[i]
  pop2 <- as.character(as.numeric(pop) + 2000)
  
  if(pop == "6000") {
    pop2 <- "2000"
  }
  
  
  means <- paste0("sd_mean_", c(pop, pop2))
  #sd_means <- paste0("sd_mean_", c(pop, pop2))
  
  values(raster_presence) <- NA
  raster_presence[div_bind$cell_id_2000] <- div_bind[, means[1]]
  r1_raster <- raster_presence
  
  values(raster_presence) <- NA
  raster_presence[div_bind$cell_id_2000] <- div_bind[, means[2]]
  r2_raster <- raster_presence
  
  r1_r2_raster <- c(r1_raster, r2_raster)
  names(r1_r2_raster) <- means
  
  set.seed(1234)
  s <- spatSample(r1_r2_raster, nrow(div_bind)* 0.1, as.raster=F, method = "random", cells = T, xy = T, exhaustive = T, na.rm = T) 
  print(paste0(nrow(s), " number of cells | iteration ", i))


  coords <- as.matrix(s[, c("x", "y")])
  nb <- knn2nb(knearneigh(coords, k = 8))
  listw <- nb2listw(nb, style = "W")
  
  lee_result <- lee(s[, means[1]], s[, means[2]], listw, n = nrow(s))
  
  stat_label <- paste0("italic(L) == ", sprintf(lee_result$L, fmt = '%#.2f'))
  
  
  
  
  form_str <- as.formula(paste0(means[2], "~",  means[1]))
  
  dat <- div_bind %>% 
   filter(cell_id_2000 %in% s$cell)
    
  model <- splm(form_str, 
       data = dat, 
       xcoord = x, 
       ycoord = y, 
       spcov_type = "exponential")
  

  sm <- summary(model)
  print(sm)
  ci <- confint(model)
  
  png(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", means[2], "_",  means[1], "splm_diag_plot_all.png"), res = 600, height = 10, width = 10,  units = "in")
  par(mfrow = c(2,2))
  plot(model)
  hist(model$residuals$response, xlab = "Residuals", main = "Histogram of the residuals")
  dev.off()

  ci_low <- as.data.frame(ci[means[1],1] )
  ci_high <- as.data.frame(ci[means[1],2])
  
   stat_label2 <- paste0(
    "italic(beta)[std]^'*' == '", sprintf("%.2f", model$coefficients$fixed[2]), "'",
    "~'[' * '", sprintf("%.2f", ci_low), "' * ',' ~ '", sprintf("%.2f", ci_high), "' * ']'"
  )
  
  pos <- max(s[, means[2]], na.rm = T)

  
  p1 <- ggplot() +
    geom_hex(data = div_bind,
             aes(x = (!!sym(paste0("sd_mean_", pop))) , y = (!!sym(paste0("sd_mean_", pop2)))), 
             bins = 100) +
    geom_abline(intercept = 0, slope = 1, col = "red", lty = 2) +
    theme_classic(base_size = 12) + 
    scale_fill_viridis_c(option = "D", na.value = "transparent",  limit = c(0,500000)) +
    ggpp::annotate("text_npc",
                   npcx = 0.1, npcy = 0.96,
             label = stat_label, size = 3, parse = T) +
    ggpp::annotate("text_npc",
              npcx = 0.05, npcy = 0.9,
             label = stat_label2, size = 3, parse = T) +
    labs(x = paste0("Scaled mean richness ", pop), y = paste0("Scaled mean richness ", pop2), fill = "Cell count")  +
    guides(fill = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))
  
  
  p1
  
  ### COEFFICIENT OF VARIATION AGAINST AVERAGE DIVERSITY AT EACH SAMPLE SIZE
  
  p2 <- ggplot(div_bind, aes(x = (!!sym(paste0("mean_", pop))) , y = (!!sym(paste0("cv_", pop))))) +
    geom_point(aes(col = (!!sym(paste0("mean_", pop))))) +
    theme_classic(base_size = 12) + 
    scale_color_viridis_c(option = "D",na.value = "transparent", n.breaks = 7,  limit = c(0,180)) +
    labs(x = paste0("Mean richness"), y = paste0("CV"), col = "Diversity") +
     guides(col = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))

    
  pop_layers <- paste0("div_pop_", 1:10)
  layers_p <- paste0(pop_layers,"_", pop)
  
  
  ### SPATIAL CORRELATION COEFFICENT ACROSS SAMPLES WITHIN EACH SAMPLE SIZE
  
  s_cells <- s %>% 
    left_join(div_bind, by = c("cell" = "cell_id_2000", "x", "y" ))
    
  div_matrix <- s_cells %>% 
    dplyr::select(all_of(layers_p)) %>% 
    scale(.) %>% 
    as.data.frame()


  n_cols <- ncol(div_matrix)
  div_dat_corrplot <- matrix(nrow = n_cols, ncol = n_cols)
  colnames(div_dat_corrplot) <- rownames(div_dat_corrplot) <- colnames(div_matrix)
  
  for (h in 1:n_cols) {
    for (j in 1:n_cols) {
      
      if (h == j ) {
        div_dat_corrplot[h, j] <- NA
        next
      }

      div_dat_corrplot[h, j] <- get_lee_l(div_matrix[[h]], div_matrix[[j]], listw)

    }
  }
  
  
  new_names <- paste0("pop", 1:10)


  colnames(div_dat_corrplot) <- rownames(div_dat_corrplot) <- new_names


  cor_matrix_tri <- get_lower_tri(div_dat_corrplot)
  diag(cor_matrix_tri) <- NA

  melted_cor_matrix <- reshape2::melt(cor_matrix_tri) %>% 
    mutate(
      Var1 = factor(Var1, levels = new_names),
      Var2 = factor(Var2, levels = new_names),
      value = round(value, digits = 2), 
      label = ifelse(!is.na(value), sprintf("%.2f", value), NA)
    )
  
  #cor_matrix_tri <- get_lower_tri(div_dat_corrplot)
  #diag(cor_matrix_tri) <- NA
  #melted_cor_matrix <- reshape2::melt(cor_matrix_tri)%>% 
   # mutate(value = round(value, digits = 2), 
    #       label = ifelse(!is.na(value), sprintf("%.2f", value), NA))
  

  melted_cor_matrix 
  
  p3 <- ggplot(data = melted_cor_matrix , aes(x = Var1, y = Var2)) +
    geom_tile(color = "white", aes(fill = value)) +
    geom_text(aes(label = label), size = 2.5) +
    scale_fill_viridis_c(direction = 1,option = "D",
                       limit = c(0.8,1), space = "Lab",
                         name="Correlation", na.value = "transparent") +
    theme_minimal(base_size = 12) +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), 
          panel.grid = element_blank(), 
          aspect.ratio = 1/1.5) +
    coord_fixed() +
     guides(fill = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))
  
  
  

  ### SPATIAL MAP OF COEFFICENT OF VARIATION FOR EACH SAMPLE SIZE

  layers_var <- paste0("cv_", pop)


  x <- div_bind[,layers_var]
  new_rast <- rast(raster_presence, nlyrs = 1)
  new_rast[div_bind$cell_id_2000] <- x
  names(new_rast) <- layers_var
  gc()
  
  print(new_rast) 
  
  p4 <- ggplot() +

    geom_spatraster(data = new_rast, aes(fill = !!sym(layers_var)), alpha = 1, na.rm = T,
                    maxcell = nrow(cells), show.legend = T) +
                    
    geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", 
                    col = "black", lwd = 0.05, alpha = 0.000001) +
    
    geom_sf(data = border, fill = "transparent", color = "black", size = 0.2)  +
    scale_fill_paletteer_c("grDevices::Viridis", na.value = "transparent", name  = "CV") +
    #coord_sf(crs = eqearth_crs) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "right",
     # legend.box = "horizontal",
      axis.text = element_blank(),
      axis.ticks = element_blank()
      #aspect.ratio = 1/2
      # strip.switch.pad.grid = unit(0.4, "cm")
    ) +
    #labs(subtitle = paste0("Sample size =", pop)) +
    guides(fill = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))
  
  ### OVERLAP OF SPECIES BETWEEN THE DIFFERENT SAMPLES AT EACH SAMPLE SIZE
  
  sp_list <- fread(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/optimised_pops/pop_data_full/pop_", pop, "_adp_full.txt")) %>% 
    group_by(optim, plant_name_id) %>% 
    summarise() %>% 
    #dplyr::select(optim, plant_name_id) %>% 
    mutate(value = 1) 
  
  com_mat <- as.data.frame.matrix(xtabs(~plant_name_id + optim, data = sp_list))
  
  
  species_occurrence <- rowSums(com_mat)
  occurrence_table <- (table(species_occurrence))
  
  occurrence_df <- data.frame(
    samples = 1:10,
    freq = as.integer(occurrence_table[as.character(1:10)])
  )
  
  occurrence_df$cumulative_species <- rev(cumsum(rev(occurrence_df$freq)))
  occurrence_df$prop <- occurrence_df$freq / sum(occurrence_df$freq)
  
  
  p5 <- ggplot(occurrence_df, aes(x = samples, y = prop, fill = prop)) +
    geom_col( width = 0.8) +
    scale_fill_paletteer_c("grDevices::Viridis", na.value = "transparent",
                           limits = c(0,1), name = "Proportion") +
    labs(
      x = "Number of samples",
      y = "Proportion of species"
    ) +
    scale_x_continuous(breaks = occurrence_df$samples) +
    scale_y_continuous(limits = c(0,1)) +
    theme_classic(base_size = 12) +
     guides(fill = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))
  
  
  ### SPATIAL PATTERNS OF SPECIES TURNOVER AT EACH SAMPLE SIZE
  
  beta_dat <- open_dataset(
    sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/pop_", 
                     pop, "/diversity/beta/"), 
    format = "parquet"
  )
  
  beta_dat_imp <- beta_dat %>% 
    #filter(cell_id %in% div_dat_imp$cell_id_2000) %>% 
    collect()
  
  
  new_rast <- rast(raster_presence, nlyrs = 1)
  new_rast[beta_dat_imp$cell_id] <- beta_dat_imp$turnover
  names(new_rast) <- "turnover"
  gc()
  
  
  p6 <- ggplot() +
    geom_spatraster(data = new_rast, aes(fill = turnover), alpha = 1, na.rm = T,
                    maxcell = nrow(cells), show.legend = T) +
    geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", col = "black", 
                    lwd = 0.05) +
    geom_sf(data = border, fill = "transparent", color = "black", size = 0.2)  +
    #paletteer::scale_fill_paletteer_c("ggthemes::Sunset-Sunrise Diverging", na.value = "transparent", breaks = breaks_pretty()) +
    scale_fill_paletteer_c("grDevices::Viridis", na.value = "transparent", name = "Turnover") +
    #coord_sf(crs = eqearth_crs) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "right",
     # legend.box = "horizontal",
      axis.text = element_blank(),
      axis.ticks = element_blank(), 
      aspect.ratio = 1.5
      # strip.switch.pad.grid = unit(0.4, "cm")
    ) +
    guides(fill = guide_colorbar(
      barwidth = 0.6,
      barheight = 5,
      title.position = "top"
    ))
  
  ### COMBINING PLOTS
  
  plotlist[[plot_iter]] <- p1 + theme(aspect.ratio = 0.75)
  plot_iter <- plot_iter + 1
  
  plotlist[[plot_iter]] <- p2 + theme( aspect.ratio = 0.75)
  plot_iter <- plot_iter + 1
  
  plotlist[[plot_iter]] <- p3 + theme( aspect.ratio = 0.75)
  plot_iter <- plot_iter + 1
  
  plotlist[[plot_iter]] <- p4  + theme( aspect.ratio = 0.1)
  plot_iter <- plot_iter + 1
  
  plotlist[[plot_iter]] <- p5 + theme( aspect.ratio = 0.75)
  plot_iter <- plot_iter + 1
  
  plotlist[[plot_iter]] <- p6 + theme( aspect.ratio = 0.1)
  plot_iter <- plot_iter + 1
  
}


library(patchwork)
library(cowplot)

combined_plot <- plot_grid(plotlist = plotlist, align = "vh", labels = "auto", ncol = 3, byrow = F) &
  plot_layout(guides = "collect", axes = "collect")

ggsave("combo_across_pops_random_all.png", combined_plot, width = 15.5, height = 17, dpi = 600, 
       units = "in")
