pooled_modeval_ecospat <- function(
    presence,
    background,
    presence_method = NULL,
    background_method = NULL,
    ratio_method = NULL
) {
  
  set.seed(1234)
  full_env <- rbind(
    pres_data_used,
    background_data_used
  )
  
  resp <- c(
    rep(1, nrow(pres_data_used)),
    rep(0, nrow(background_data_used))
  )
  
  N <- length(resp)
  
  
  B <- 5
  
  calib <- matrix(TRUE, nrow = N, ncol = B)
  preds <- matrix(NA,    nrow = N, ncol = B)
  
  rb <- max(0.5, 3 / nrow(pres_data_used))
  
  for(b in seq_len(B)){
    
  
    
   
    
    
    n_test <- nrow(pres_data_used) * 0.2
    n_test <- ifelse(n_test < 1, 1, n_test) 
    
    ## Bootstrap presences
    pres_idx <- sample(
      seq_len(nrow(pres_data_used)),
      size = n_test,
      replace = F
    )
    pres_idx
    
    backg_idx <- sample(
      seq_len(nrow(background_data_used)),
      size = nrow(background_data_used) * 0.2,
      replace = F
    )
    
    ## Map to full dataset rows
    calib_idx <- c(
      pres_idx,
      backg_idx + nrow(pres_data_used)  # background always used for calibration
    )
    length(which(calib_idx < 6))
    calib[calib_idx, b] <- FALSE
  }
  
  for(b in seq_len(B)){
    
    train_pres <- pres_data_used[
      calib[1:nrow(pres_data_used), b], 
    ]
    
    if(is.null(ratio_method)){
      if(presence_method == "rangebagging") {
        
        model <- fit_plug_and_play(
          presence = train_pres,
          background = background_data_used,
          presence_method = presence_method,
          background_method = background_method, 
          p = rb
        )
        
        preds[, b] <- (project_plug_and_play(
          model,
          full_env
        ))
        
      } else {
        model <- fit_plug_and_play(
          presence = train_pres,
          background = background_data_used,
          presence_method = presence_method,
          background_method = background_method,
        )
        
        preds[, b] <- (project_plug_and_play(
          model,
          full_env
        ))
      }
    }   else {
      
      model <- fit_density_ratio(
        presence = train_pres,
        background = background,
        method = ratio_method
      )
      
      preds[, b] <- project_density_ratio(
        model,
        full_env
      )
    }
  }
  
  out_file <- list (
    fit = preds, 
    calib = calib, 
    resp = resp
  )
  
  
  eval <- ecospat.poolingEvaluation(
    fit   = out_file[1],
    calib = out_file$calib,
    resp  = out_file$resp,
    metrics = c("SomersD","AUC","MaxTSS","MaxKappa", "Boyce") 
  )
  
  frame <- as.data.frame(eval$evaluations)
  
   frame$MaxTSS <- 
    ecospat.max.tss(Pred = scale_to_01(eval$fit[,2]), Sp.occ = eval$fit[,1])$max.TSS
  
  frame$MaxKappa <- 
    ecospat.max.kappa(Pred = scale_to_01(eval$fit[,2]), Sp.occ = eval$fit[,1])$max.Kappa
  
  
  frame$method <- ifelse(is.null(ratio_method), presence_method, ratio_method)
  
  
  return(frame)
}