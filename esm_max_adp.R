esm_max_adp <- function(data,
                    response,
                    predictors,
                    partition,
                    thr = NULL,
                    background = NULL,
                    clamp = TRUE,
                    classes = "default",
                    pred_type = "cloglog",
                    regmult = 2.5) {
  . <- part <- model <- TPR <- IMAE <- rnames <- thr_value <- n_presences <- n_absences <- AUC_mean <- pr_ab <- NULL
  variables <- dplyr::bind_rows(c(c = predictors))
  
  # N of predictor requirement
  if (length(predictors) <= 2) {
    stop("The 'esm_' family function should be used to build models with more than 2 predictors, use the 'fit_' or 'tune_' family functions instead")
  }
  
  # Formula
  formula1 <- utils::combn(variables, 2)
  nms <- apply(utils::combn(variables, 2), 2, function(x) paste(x, collapse = "_")) %>%
    paste0(".", .)
  
  # Fit models
  eval_esm <- list()
  list_esm <- list()
  pb <- utils::txtProgressBar(min = 0, max = ncol(formula1), style = 3)
  for (f in 1:ncol(formula1)) {
    suppressMessages(
      list_esm[[f]] <- fit_max(
        data = data,
        response = response,
        predictors = unlist(formula1[, f]),
        predictors_f = NULL,
        fit_formula = NULL,
        partition = partition,
        background = background,
        thr = thr,
        clamp = clamp,
        classes = classes,
        pred_type = pred_type,
        regmult = regmult
      )
    )
    utils::setTxtProgressBar(pb, which(1:ncol(formula1) == f))
  }
  close(pb)
  
  # Extract performance
  eval_esm <- lapply(list_esm, function(x) {
    x <- x$performance
    x$model <- "esm_max"
    x
  })
  names(eval_esm) <- nms
  eval_esm <- eval_esm %>%
    dplyr::bind_rows(., .id = "variables") %>%
    dplyr::filter(threshold != "lpt")
  
  # Calculate Somers' metric and remove small models with bad performance (AUC<0.5)
  mtrc <- eval_esm %>%
    dplyr::group_by(variables) %>%
    dplyr::distinct(AUC_mean) %>%
    dplyr::pull()
  D <- 2 * (mtrc - 0.5) # Somers'D
  filt <- D > 0
  
  if (sum(filt) == 0) {
    message("None bivariate model had Somer's D > 0.5. Try with another esm_* function. NA will be returned")
    return(NA)
  }
  
  # Filter data based on Somers<0.5
  D <- D[filt]
  list_esm <- list_esm[filt]
  nms <- nms[filt]
  
  # Perform weighted ensemble
  data_ens <- sapply(list_esm, function(x) {
    x["data_ens"]
  })
  
  data_ens <- mapply(function(x, cn) {
    colnames(x)[colnames(x) %in% "pred"] <- cn
    x
  }, data_ens, nms, SIMPLIFY = FALSE)
  
  data_ens <- lapply(data_ens, function(x) {
    x %>% dplyr::mutate(pr_ab = pr_ab %>%
                          as.character() %>%
                          as.double())
  })
  
  if (length(data_ens) > 1) {
    data_ens2 <-
      dplyr::inner_join(data_ens[[1]],
                        data_ens[[2]],
                        by = c("rnames", "replicates", "part", "pr_ab")
      )
    if (length(data_ens) > 2) {
      for (i in 3:length(data_ens)) {
        data_ens2 <-
          dplyr::inner_join(data_ens2,
                            data_ens[[i]],
                            by = c("rnames", "replicates", "part", "pr_ab")
          )
      }
    }
  } else {
    data_ens2 <- data_ens[[1]]
  }
  rm(data_ens)
  
  #### Extract predicted suitability of each model
  values <- data_ens2 %>%
    dplyr::select(dplyr::starts_with("."))
  
  #### Remove suitability values from data_ens2
  data_ens2 <- data_ens2 %>% dplyr::select(-dplyr::starts_with("."))
  
  pred <- mapply(function(x, v) {
    (x * v)
  }, values, D, SIMPLIFY = TRUE) %>%
    apply(., 1, function(x) {
      sum(x, na.rm = TRUE)
    }) / sum(D)
  
  pred_test <- dplyr::bind_cols(data_ens2, pred = pred) # This dataset will be use to calculate
  # esm peformance
  
  # Validate ensemble base on weighted average suitability, split data by
  # replicates and partition
  testlist <- pred_test %>% dplyr::distinct(replicates, part)
  replicates <- as.list(unique(pred_test$replicates))
  names(replicates) <- unique(pred_test$replicates)
  
  full_data <- rbind(model_data, background_data)

  resp <- full_data$pr_ab
  
  rep_names <- (pred_test %>%  distinct(replicates))
  fit_list <- list()
  calib_matrix <- as.data.frame(matrix(nrow = nrow(full_data), ncol = nrow(rep_names)))
  fit_matrix <- as.data.frame(matrix(nrow = nrow(full_data), ncol = nrow(rep_names)))
  
  
  for (r in 1:length(unique(pred_test$replicates))) {
    x0 <- pred_test %>% dplyr::filter(replicates == rep_names$replicates[r])
    
    mod_data <- full_data[which(full_data[,rep_names$replicates[r]] == "test")
                          , c(rep_names$replicates[r], "x", "y", "pr_ab")]
    test_data_pres <- mod_data[which(mod_data$pr_ab == 1), ]
    
    test_data_bg <- mod_data[which(mod_data$pr_ab == 0), ]
    
    test_data <- rbind(test_data_pres, test_data_bg)
    names(test_data)[4] <- "pr_ab_eval"
    
    test_data$pred <-  x0$pred
    
    full_data_test <- full_data %>% 
      left_join(test_data, by = c("x", "y")) %>% 
      mutate(calib =  ifelse(!is.na(pr_ab_eval), FALSE, TRUE)) %>% 
      dplyr::select(-starts_with(".part"))
    
    calib_matrix[,r] <-  full_data_test$calib
    
    fit_matrix[, r] <- as.matrix(full_data_test$pred)
  }
  fit_list[[1]] <- fit_matrix
  
  
  eval_final <- as.data.frame(
    ecospat::ecospat.poolingEvaluation(fit = fit_list, calib = calib_matrix, resp = resp, 
                                       metricToEnsemble = "SomersD")$evaluations) %>% 
    mutate(threshold = thr, 
           n_pres = nrow(data), 
           n_back = nrow(background))
  
  
  # Calculate final threshold
  threshold <- sdm_eval(
    p = pred_test$pred[pred_test$pr_ab == 1],
    a = pred_test$pred[pred_test$pr_ab == 0],
    thr = thr
  )
  
  # List of models used for prediction
  mod <- lapply(list_esm, function(x) x$mode)
  names(mod) <- D
  
  result <- list(
    esm_model = mod,
    predictors = variables,
    performance = dplyr::left_join(tibble(model = "esm_max", eval_final),
                                   threshold[1:2],
                                   by = "threshold"
    ) %>%
      dplyr::relocate(model, n_pres, n_back, threshold, thr_value)
  )
  
  return(result)
}
