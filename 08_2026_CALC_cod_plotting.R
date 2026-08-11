# Ludwig Baldaszti / 08_2026

################################################################################
# This script is used to plot the cells with the highest 10% of diversity 
# in each sample and qunatify the correlation between species ricness and 
# stability using a GAM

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
library(scales)
library(mgcv)
library(gratia)
library(performance)
library(cowplot)
library(biscale)
library(gam.hp)
library(tidysdm)



pop <- "pop_6000"


hotspot_all <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_hotspot.parquet"), 
  format = "parquet"
)


hotspot_map <-  rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")
values(hotspot_map) <- NA

hotspot_comp <- hotspot_all %>% 
  filter(overlap > 0) %>% 
  collect()


################################################################################
### CALCULATE BIVARIATE MAP 


hotspot_comp <- hotspot_comp %>% 
  mutate(overlap = as.factor(overlap))

pal <- c("grey", paletteer::paletteer_d("ggsci::orange_material"))

br <- unique(as.numeric(hotspot_comp$overlap))


cell_xy <- as.data.frame(hotspot_map, xy = T, cell = T, na.rm = F)


border <- st_graticule() %>%   
  st_bbox() %>%   
  st_as_sfc() %>%   
  st_transform(3857) %>%   
  st_segmentize(500000) %>%   
  st_transform(st_crs(hotspot_map)) %>%   
  st_cast("POLYGON")
  


hotspot_map[hotspot_comp$cell_id] <- hotspot_comp$overlap

hotspot_map <- as.factor(hotspot_map)

countries <- st_read(dsn ="/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs(hotspot_map))


bi_map <- hotspot_comp[, c("mean", "cv", "overlap", "cell_id")] %>% 
  na.omit(.)  

bi_map$overlap <- as.numeric(bi_map$overlap)
df_bi <- bi_class(bi_map, x = mean, y = overlap, style = "equal", dim = 4)
df_bi$cell_id <- bi_map$cell_id



xy <- as.data.frame(hotspot_map, xy = TRUE, cell = TRUE, 
                    na.rm = FALSE)
df_bi_merge_all <- xy %>% 
  left_join(df_bi, by = c("cell" = "cell_id"))




table(df_bi_merge_all$bi_class)
x <- bi_pal("BlueOr")



values(hotspot_map) <- NA

values(hotspot_map) <- df_bi_merge_all$bi_class

hotspot_map





bi_map_g <- ggplot() +
  geom_sf(data = border, fill = "transparent", color = "black", size = 0.2)  +
  geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "white", col = "black", lwd = 0.1) +
  geom_spatraster(data = hotspot_map, aes(fill = lyr.1),na.rm = T, maxcell = 1000000000000) +
  #geom_raster(aes(x = x, y = y, fill = bi_class)) +
  bi_scale_fill(pal = "BlueOr",flip_axes = T,  dim = 4, na.value = "transparent") +
  #coord_sf(crs = eckert4) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none",
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(), 
        aspect.ratio = 1/1.5) 






break_vals <- bi_class_breaks(bi_map, x = mean, y = overlap, 
                              style = "equal", 
                              dim = 4, 
                              split = TRUE)

legend <- bi_legend(pal = "BlueOr",
                    flip_axes = TRUE, 
                    dim = 4,
                    xlab = "Higher diversity",
                    ylab = "Higher confidence",
                    breaks = break_vals,
                    size = 18)

gc()
ggsave(
  paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/hotspot_bivariate.png"), 
  cowplot::plot_grid(
    bi_map_g, legend,
    rel_widths = c(1, .5),
    nrow = 1
  ), width = 12, height = 7, dpi = 600
)

rm(bi_map_g)



################################################################################
### GAM MODELLING 

df_bi_merge <- df_bi_merge_all %>% 
  filter(!is.na(overlap))

df_bi_merge$log_mean <- log10(df_bi_merge$mean)



xx <- gam(data = df_bi_merge, log_mean ~ overlap + s(x,y, k = 1000), method = "REML")
summary(xx)
write_rds(xx, paste0("/exports/eddie/scratch/s2117440/", pop, "_gam_mod_gaus.rds"))



sm <- summary(xx)
sm

edf  <- round(sm$s.table[1, "edf"], 2)
pval <- signif(sm$s.table[1, "p-value"], 3)
r2   <- sprintf(sm$r.sq, fmt = '%#.2f')

lab <- paste0(
  "EDF = ", edf,
  "\nR² = ", r2,
  "\np = ", pval
)

lab <- bquote(italic(R)[adj]^2 == .(r2))


p_data <- data.frame(
  overlap = seq(min(df_bi_merge$overlap, na.rm = T), max(df_bi_merge$overlap, na.rm = T), length.out = 10000),
  x = mean(df_bi_merge$x), # Hold spatial position constant at the center
  y = mean(df_bi_merge$y)
)


# Get predictions and Standard Errors for the ribbon
preds <- predict(xx, newdata = p_data, se.fit = TRUE, type  = "response")
p_data$log_mean <- preds$fit
p_data$se <- preds$se.fit


axis_labels <- paste0((hotspot_overlap$overlap), "\n(", sprintf(hotspot_overlap$prop, fmt = '%#.1f'), "%)")

overlap_div_vio <- ggplot(df_bi_merge  %>%  na.omit(.)  , aes(x = (overlap), y = log_mean)) +
  geom_point(aes(color = bi_class), size = 3, alpha =1) +  
  geom_ribbon(data = p_data,
              aes(y = log_mean, ymin = log_mean - 1.96*se, ymax = log_mean + 1.96*se),
              alpha = 0.8, fill = "grey") +
  geom_line(data = p_data, aes(y = log_mean), lwd = 0.75, col = "black") +
  theme_classic(base_size = 20) +
  labs(x="Overlap (cell in top 10% in n samples)", y = "Log10 mean species richness")  +
  scale_x_continuous(labels = axis_labels, breaks = br) +
  bi_scale_color(pal = "BlueOr", flip_axes = T,  dim = 4, na.value = "transparent") +
  annotate("text",
           x = 1.75, y = 1.75,
           label = lab, size = 8) +
           theme(legend.position="none", aspect.ratio = 0.65) 


ggsave(
  paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/gam_plot_gaus.png"),
  overlap_div_vio ,  dpi = 300, width = 10, height =7
)


################################################################################
### MODEL EVALUATION 

gam.hp(xx, type = "adjR2")
tidy(xx)
glance(xx)


par(mfrow = c(2,2))
png(paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/gam_plot_diag_gaus.png"), res = 600, height = 10, width = 10,  units = "in")
appraise(xx)
dev.off()







spatial_effect <- draw(xx, rug = F) 
ggsave(
  paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/spatial_gam_smooth_gaus.png"), 
  spatial_effect, dpi = 300
)


