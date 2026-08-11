part_random_boot <- function (data, pr_ab, reps, prop) {
  
    reps <- as.numeric(reps)
    prop <- as.numeric(prop)

    n_approx <- round(nrow(data) * prop)
    n_approx2 <- round(nrow(data) * (1 - prop))
    
    if(n_approx2 == 0) {
      n_approx2 <- 1
      n_approx <- n_approx - 1
    }
    
    data <- data %>% dplyr::mutate(IDBOOT = 1:nrow(data))
    for (i in 1:reps) {
      data2 <- data %>% dplyr::select({
        {
          pr_ab
        }
      }, "IDBOOT")
      
      data_train <- data2 %>% 
        dplyr::slice_sample(n = n_approx) %>% 
        dplyr::mutate(BOOT1 = "train")
      
      data_ttest <- data2 %>% 
        dplyr::filter(!IDBOOT %in% data_train$IDBOOT) %>% 
        dplyr::mutate(BOOT2 = "test")
      
      data2 <- dplyr::full_join(data_train, data_ttest, 
                                by = c(pr_ab, "IDBOOT")) %>% 
        dplyr::mutate(boot = paste(BOOT1, BOOT2, sep = "-")) %>% 
        dplyr::select(-BOOT1, -BOOT2) %>% 
        dplyr::mutate(boot = gsub(paste(c("-NA", "NA-"), collapse = "|"), "", boot))
      
      data <- dplyr::left_join(data, data2, by = c(pr_ab, "IDBOOT"))
      colnames(data)[colnames(data) == "boot"] <- paste0(".part",  i)
    }
    data$IDBOOT <- NULL
  return(dplyr::tibble(data))
}
