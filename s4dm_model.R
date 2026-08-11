s4dm_model <- function(
    presence,
    background,
    proj_env,
    raster_env,
    presence_method = NULL,
    background_method = NULL,
    ratio_method = NULL
) {
  

  
  if(is.null(ratio_method)){
    if(presence_method == "rangebagging") {
    
    rb <- max(0.5, 3 / nrow(presence))
    cat(rb)
      model <- fit_plug_and_play(
        presence = presence,
        background = background,
        presence_method = presence_method,
        background_method = background_method,
        p = rb
      )
      cat("fit done ")
      flush.console()
    } else {
      
    model <- fit_plug_and_play(
      presence = presence,
      background = background,
      presence_method = presence_method,
      background_method = background_method,
    ) 
    cat("fit done")
    flush.console()
    }
  
    cont_layer <- (project_plug_and_play(
      model,
      proj_env
    ))
    cat("model done ")
    flush.console()
    
    names_r <- c(paste0("bin_", presence_method, "_", background_method), 
                 paste0("con_",  presence_method, "_", background_method))
  }   else {
    
    model <- fit_density_ratio(
      presence = presence,
      background = background,
      method = ratio_method
    )
      cat("fit done ")
      flush.console()
    
    cont_layer <- project_density_ratio(
      model,
      proj_env
    )
    
    cat("model done ")
    flush.console()
     
    names_r <- c(paste0("bin_", ratio_method), 
                 paste0("con_", ratio_method))
    
  }
  
  out_raster <- raster_env[[1]]
  values(out_raster) <- NA
  names(out_raster) <- names_r[[2]]
  
  out_raster[env_data$cell] <- cont_layer 
  
  out_raster_binary <-
    as.factor(sdm_threshold(prediction_raster = out_raster,
                            occurrence_sf = pres_sf,
                            quantile = 0.05,
                            return_binary = TRUE))
  cat("treshold done ")
  flush.console()
  
  full_raster <- c(out_raster_binary, out_raster)
  names(full_raster) <- names_r
  
  return(full_raster)
}
