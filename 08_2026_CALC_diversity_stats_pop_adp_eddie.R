# Ludwig Baldaszti / 08_2026

################################################################################
# This script is for creating plots of the diversity maps

################################################################################
### SETUP AND DATA IMPORT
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
library(corrplot)
library(dismo)


pop <- "pop_2000"


plot_function <- function(name) {
  
  #cols <- c("#87cefa","#6495ed", "#345890", "#FFE16A", "#fcc200", "#ff8c00", "#ff4100", "#b22222", "#560319")
  #cols <- c("#87cefa","#6495ed", "#345890", "#FFE16A", "#fcc200", "#ff8c00", "#ff4100", "#b22222","#770737", "#702963", "#483248")
  cols <- c("#b0e0e6","#6495ED","#345890", "#FFE16A", "#fcc200", "#967117", "#ff4100", "#b22222","#8F1F09","#dda0dd", "#CC71F1",  "#9400D3")

 p <- ggplot() + 
    geom_spatraster(data = new_rast, aes(fill = !!sym(name)), alpha = 1, na.rm = T,
                    maxcell = length(cells(new_rast)) * 100, show.legend = T) +
    geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", col = "black", lwd = 0.05, alpha = 0.3) +
    #paletteer::scale_fill_paletteer_c("ggthemes::Sunset-Sunrise Diverging", na.value = "transparent", breaks = breaks_pretty()) +
    scale_fill_gradientn(colours = cols, na.value = "transparent") +
   #scale_fill_paletteer_c("grDevices::Plasma", na.value = "transparent") +
    #coord_sf(crs = eqearth_crs) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      axis.text = element_blank(),
      axis.ticks = element_blank()
      # strip.switch.pad.grid = unit(0.4, "cm") 
    ) +
    guides(fill = guide_colorbar(
      barwidth = 15,
      barheight = 0.6,
      title.position = "top"
    )) 
 
 
 p2 <- p + 
   geom_rect(
     aes(xmin = xmin_r, xmax = xmax_r, ymin = ymax_r, ymax = ymax_r + 300000 + h),
     fill = "black"
   ) +
   geom_text(
     aes(x = (xmin_r + xmax_r)/2, y = ymax_r + 300000 + h/2, label = toupper(name)),
     color = "white", fontface = "bold", size = 4
   ) + theme(
     legend.position = "bottom",
     legend.box = "horizontal",
     axis.text = element_blank(),
     axis.ticks = element_blank()
     # strip.switch.pad.grid = unit(0.4, "cm") 
   )  +
   labs(x = NULL, y = NULL, fill = name)
 
 p2
}



plot_folder <- paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/plots/pnp/prop/")



div_dat <- open_dataset(
  sources = paste0("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/output/", pop, "/diversity/", pop, "_adp_pnp_diversity_stats_rem_prop.parquet"), 
  format = "parquet"
)

div_dat_imp <- div_dat %>% 
  collect()

summary(div_dat_imp)

raster_presence <-  rast("/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/10km2_modelling/default_raster_10km2.tif")
#values(raster_presence)[!is.na(values(raster_presence))] <- 0


values(raster_presence) <- NA

countries <- st_read(dsn ="/exports/csce/eddie/geos/groups/subsampling_sdm_gbif/data/tdwg_level3/") %>% 
  as( "Spatial") %>% 
  vect()  %>% 
  project(crs(raster_presence))



extract_in_polygon <- terra::extract(raster_presence, countries, cell = T)

countries_sf <- countries %>% 
  st_as_sf() %>% 
  st_drop_geometry() %>% 
  dplyr::select(LEVEL3_NAM, LEVEL1_NAM) %>% 
  mutate(ID = seq_len(nrow(.))) %>% 
  right_join(., extract_in_polygon, by = "ID") 

#raster_presence[extract_in_polygon$cell] <- 0


################################################################################
###  div summary maps

var_layers <- c("sd", "se", "cv")
total_layers <- c("max", "sum", "min")
div_layers <- c("mean", "median", "ci_lower", "ci_upper")
#beta_layers <- c("beta_total", "turnover", "nestedness")


x <- div_dat_imp[, ..total_layers] %>%
  mutate(across(everything(), ~ replace(., is.infinite(.), NA))) %>%
  mutate(sum = replace(sum, sum == 0, NA))


#x <- div_dat_imp[, ..beta_layers] 

new_rast <- rast(raster_presence, nlyrs = ncol(x))
values(new_rast) <- (x)
names(new_rast) <- names(x)


eqearth_crs <- "+proj=eqearth"

ex <- ext(new_rast)
xmin_r <- xmin(new_rast)
xmax_r <- xmax(new_rast)
ymin_r <- ymin(new_rast)
ymax_r <- ymax(new_rast)
h <- 0.05 * (ex[4] - ex[3])

plot_list <- lapply(names(new_rast), plot_function)




ggsave(paste0(plot_folder, "maps_", pop, "_", paste0(names(new_rast), collapse = "_"), ".png"), 
      arrangeGrob(grobs = plot_list, ncol  = 3),
      width = 15, height = 7, dpi = 600)


x <- div_dat_imp[, ..div_layers] 


new_rast <- rast(raster_presence, nlyrs = ncol(x))
values(new_rast) <- (x)

new_rast <- ifel(new_rast < 0, 0, new_rast)

names(new_rast) <- names(x)


cols <- c("#b0e0e6","#6495ED","#345890", "#FFE16A", "#fcc200", "#967117", "#ff4100", "#b22222","#8F1F09","#dda0dd", "#CC71F1",  "#9400D3")

plot_list <-  ggplot() + 
  geom_spatraster(data = new_rast, alpha = 1, na.rm = T,
                  maxcell = length(cells(new_rast)), show.legend = T) + #length(cells(new_rast))
  geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", col = "black", lwd = 0.05) +
  scale_fill_gradientn(colours = cols, na.value = "transparent") +
  theme_minimal(base_size = 10) +
  theme(
    # panel.spacing = unit(1, "cm"),  # or "cm", "mm", etc.
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    strip.background = element_rect(fill = "black"),
    strip.text = element_text(color = "white", face = "bold", size = 6),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.2),
    legend.position = "bottom",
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
  facet_wrap(~lyr, ncol = 2)


lapply(names(new_rast), plot_function)



ggsave(paste0(plot_folder, "maps_", pop, "_", paste0(names(new_rast), collapse = "_"), ".png"), 
       plot_list,
       width = 15, height = 7, dpi = 1000)

rm(plot_list)

################################################################################
### individual population maps

pop_layers <- paste0("div_pop_", 1:10)
x <- div_dat_imp[, ..pop_layers] 
new_rast <- rast(raster_presence, nlyrs = ncol(x))
values(new_rast) <- (x)


names(new_rast) <- toupper(names(x))
gc()

div_plots <- ggplot() + 
  geom_spatraster(data = new_rast, alpha = 1, na.rm = T,
                  maxcell = length(cells(new_rast)), show.legend = T) + #length(cells(new_rast))
  geom_spatvector(data = countries, aes(group = LEVEL3_COD), fill = "transparent", col = "black", lwd = 0.05) +
  scale_fill_gradientn(colours = cols, na.value = "transparent") +
  # scale_fill_stepsn(
  #   colours = paletteer::paletteer_d("ggthemes::excel_Aspect", direction = -1),
  #   na.value = "transparent", 
  #   n = 5
  # ) +
  #coord_sf(crs = eqearth_crs, expand = T) +
  theme_minimal(base_size = 10) +
  theme(
    # panel.spacing = unit(1, "cm"),  # or "cm", "mm", etc.
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    strip.background = element_rect(fill = "black"),
    strip.text = element_text(color = "white", face = "bold", size = 6),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.2),
    legend.position = "bottom",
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
  facet_wrap(~lyr, ncol = 2)
gc()



ggsave(paste0(plot_folder, "maps_" , pop, "_coladj_cont_", paste0(names(new_rast), collapse = "_"), ".png"), 
       div_plots, 
       width = 15, height = 7, dpi = 1000)
       
       






