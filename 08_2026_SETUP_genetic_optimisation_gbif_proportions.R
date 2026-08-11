# Ludwig Baldaszti / 08_2026


# Intro ------------------------------------------------------------------------
# This script uses a genetic algorithm to optimise a sample of species 
# from GBIF to a given reference (World Checklist of Vascular Plants). Th

options(dplyr.summarise.inform = FALSE)

# Libraries --------------------------------------------------------------------
library(tidyverse)
library(data.table)
library(sf)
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

# Defining functions -----------------------------------------------------------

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
startParallel <- function(parallel = TRUE, ...)
{
  # Start parallel computing for GA package
  
  # check availability of parallel and doParallel (their dependencies, i.e. 
  # foreach and iterators, are specified as Depends on package DESCRIPTION file)
  if(!all(requireNamespace("parallel", quietly = TRUE),
          requireNamespace("doParallel", quietly = TRUE)))     
    stop("packages 'parallel' and 'doParallel' required for parallelization!")
  
  # if a cluster is provided as input argument use that cluster and exit
  if(any(class(parallel) == "cluster"))
  { cl <- parallel
  parallel <- TRUE
  attr(parallel, "type") <- foreach::getDoParName()
  attr(parallel, "cores") <- foreach::getDoParWorkers()
  attr(parallel, "cluster") <- cl
  return(parallel)
  }
  
  # set default parallel functionality depending on system OS:
  # - snow functionality on Windows OS
  # - multicore functionality on Unix-like systems (Unix/Linux & Mac OSX)
  parallelType <- if(.Platform$OS.type == "windows") 
    "snow" else "multicore"
  
  # get the current number of cores available
  numCores <- cores
  
  # set parameters for parallelization
  if(is.logical(parallel))
  { NULL }
  else if(is.numeric(parallel))
  { numCores <- as.integer(parallel)
  parallel <- TRUE }
  else if(is.character(parallel))
  { parallelType <- parallel
  parallel <- TRUE 
  }
  else parallel <- FALSE
  
  attr(parallel, "type") <- parallelType
  attr(parallel, "cores") <- numCores
  
  # start "parallel backend" if needed
  if(parallel)
  { 
    if(parallelType == "snow")
    { 
      # snow functionality on Unix-like systems & Windows
      cl <- parallel::makeCluster(numCores, type = "PSOCK")
      attr(parallel, "cluster") <- cl
      # export parent environment
      varlist <- ls(envir = parent.frame(), all.names = TRUE)
      varlist <- varlist[varlist != "..."]
      parallel::clusterExport(cl, varlist = varlist,
                              # envir = parent.env(environment())
                              envir = parent.frame() )
      # export global environment (workspace)
      parallel::clusterExport(cl, 
                              varlist = ls(envir = globalenv(), 
                                           all.names = TRUE),
                              envir = globalenv())
      # load current packages in workers
      pkgs <- .packages()
      lapply(pkgs, function(pkg) 
        parallel::clusterCall(cl, library, package = pkg, 
                              character.only = TRUE))
      #
      doParallel::registerDoParallel(cl, cores = numCores)
    }
    else if(parallelType == "multicore")
    { # multicore functionality on Unix-like systems
      cl <- parallel::makeCluster(numCores, type = "FORK")
      doParallel::registerDoParallel(cl, cores = numCores) 
      attr(parallel, "cluster") <- cl
    }
    else 
    { stop("Only 'snow' and 'multicore' clusters allowed!") }
  }
  
  return(parallel)
}

ga_adp <- function (type = c("binary", "real-valued", "permutation"), fitness, 
                    ..., lower, upper, nBits, population = gaControl(type)$population, 
                    selection = gaControl(type)$selection, crossover = gaControl(type)$crossover, 
                    mutation = gaControl(type)$mutation, popSize = 50, pcrossover = 0.8, 
                    pmutation = 0.1, elitism = base::max(1, round(popSize * 0.05)), 
                    updatePop = FALSE, postFitness = NULL, maxiter = 100, run = maxiter, 
                    maxFitness = Inf, names = NULL, suggestions = NULL, optim = FALSE, 
                    optimArgs = list(method = "L-BFGS-B", poptim = 0.05, pressel = 0.5, 
                                     control = list(fnscale = -1, maxit = 100)), keepBest = FALSE, 
                    parallel = FALSE, monitor = if (interactive()) gaMonitor else FALSE, 
                    seed = NULL) 
{
  call <- match.call()
  type <- match.arg(type, choices = eval(formals(ga)$type))
  if (!is.function(population)) 
    population <- get(population)
  if (!is.function(selection)) 
    selection <- get(selection)
  if (!is.function(crossover)) 
    crossover <- get(crossover)
  if (!is.function(mutation)) 
    mutation <- get(mutation)
  if (missing(fitness)) {
    stop("A fitness function must be provided")
  }
  if (!is.function(fitness)) {
    stop("A fitness function must be provided")
  }
  if (popSize < 10) {
    warning("The population size is less than 10.")
  }
  if (maxiter < 1) {
    stop("The maximum number of iterations must be at least 1.")
  }
  if (elitism > popSize) {
    stop("The elitism cannot be larger that population size.")
  }
  elitism <- as.integer(elitism)
  if (pcrossover < 0 | pcrossover > 1) {
    stop("Probability of crossover must be between 0 and 1.")
  }
  if (is.numeric(pmutation)) {
    if (pmutation < 0 | pmutation > 1) {
      stop("If numeric probability of mutation must be between 0 and 1.")
    }
    else if (!is.function(population)) {
      stop("pmutation must be a numeric value in (0,1) or a function.")
    }
  }
  callArgs <- list(...)
  if (any("min" %in% names(callArgs))) {
    lower <- callArgs$min
    callArgs$min <- NULL
    warning("'min' arg is deprecated. Use 'lower' instead.")
  }
  if (any("max" %in% names(callArgs))) {
    upper <- callArgs$max
    callArgs$max <- NULL
    warning("'max' arg is deprecated. Use 'upper' instead.")
  }
  if (missing(lower) & missing(upper) & missing(nBits)) {
    stop("A lower and upper range of values (for 'real-valued' or 'permutation' GA) or nBits (for 'binary' GA) must be provided!")
  }
  switch(type, binary = {
    nBits <- as.vector(nBits)[1]
    lower <- upper <- NA
    nvars <- nBits
    if (is.null(names)) names <- paste0("x", 1:nvars)
  }, `real-valued` = {
    lnames <- names(lower)
    unames <- names(upper)
    lower <- as.vector(lower)
    upper <- as.vector(upper)
    nBits <- NA
    if (length(lower) != length(upper)) stop("lower and upper must be vector of the same length!")
    nvars <- length(upper)
    if (is.null(names) & !is.null(lnames)) names <- lnames
    if (is.null(names) & !is.null(unames)) names <- unames
    if (is.null(names)) names <- paste0("x", 1:nvars)
  }, permutation = {
    lower <- as.vector(lower)[1]
    upper <- as.vector(upper)[1]
    nBits <- NA
    nvars <- length(seq.int(lower, upper))
    if (is.null(names)) names <- paste0("x", 1:nvars)
  })
  if (is.null(suggestions)) {
    suggestions <- matrix(nrow = 0, ncol = nvars)
  }
  else {
    if (is.vector(suggestions)) {
      if (nvars > 1) 
        suggestions <- matrix(suggestions, nrow = 1)
      else suggestions <- matrix(suggestions, ncol = 1)
    }
    else {
      suggestions <- as.matrix(suggestions)
    }
    if (nvars != ncol(suggestions)) 
      stop("Provided suggestions (ncol) matrix do not match number of variables of the problem!")
  }
  if (is.logical(monitor)) {
    if (monitor) 
      monitor <- gaMonitor
  }
  if (is.null(monitor)) 
    monitor <- FALSE
  if (optim) {
    optimArgs.default <- eval(formals(ga)$optimArgs)
    optimArgs.default$control[names(optimArgs$control)] <- optimArgs$control
    optimArgs$control <- NULL
    optimArgs.default[names(optimArgs)] <- optimArgs
    optimArgs <- optimArgs.default
    rm(optimArgs.default)
    if (any(optimArgs$method == c("L-BFGS-B", "Brent"))) {
      optimArgs$lower <- lower
      optimArgs$upper <- upper
    }
    else {
      optimArgs$lower <- -Inf
      optimArgs$upper <- Inf
    }
    optimArgs$poptim <- min(max(0, optimArgs$poptim), 1)
    optimArgs$pressel <- min(max(0, optimArgs$pressel), 1)
    optimArgs$control$maxit <- as.integer(optimArgs$control$maxit)
    if (is.null(optimArgs$control$fnscale)) 
      optimArgs$control$fnscale <- -1
    if (optimArgs$control$fnscale > 0) 
      optimArgs$control$fnscale <- -1 * optimArgs$control$fnscale
  }
  if (is.logical(parallel)) {
    if (parallel) {
      parallel <- startParallel(parallel)
      stopCluster <- TRUE
    }
    else {
      parallel <- stopCluster <- FALSE
    }
  }
  else {
    stopCluster <- if (inherits(parallel, "cluster")) 
      FALSE
    else TRUE
    parallel <- startParallel(parallel)
  }
  on.exit(if (parallel & stopCluster) stopParallel(attr(parallel, 
                                                        "cluster")))
  # `%DO%` <- if (parallel && requireNamespace("doRNG", quietly = TRUE)) 
  #   doRNG::`%dorng%`
  # if (parallel) 
  #   `%dopar%`
  # else `%do%`
  if (!is.null(seed)) 
    set.seed(seed)
  i. <- NULL
  fitnessSummary <- matrix(as.double(NA), nrow = maxiter, ncol = 6)
  colnames(fitnessSummary) <- names(gaSummary(rnorm(10)))
  bestSol <- if (keepBest) 
    vector(mode = "list", length = maxiter)
  else list()
  Fitness <- rep(NA, popSize)
  object <- new("ga", call = call, type = type, lower = lower, 
                upper = upper, nBits = nBits, names = if (is.null(names)) 
                  character()
                else names, popSize = popSize, iter = 0, run = 1, maxiter = maxiter, 
                suggestions = suggestions, population = matrix(), elitism = elitism, 
                pcrossover = pcrossover, pmutation = if (is.numeric(pmutation)) 
                  pmutation
                else NA, optim = optim, fitness = Fitness, summary = fitnessSummary, 
                bestSol = bestSol)
  if (maxiter == 0) 
    return(object)
  Pop <- matrix(as.double(NA), nrow = popSize, ncol = nvars)
  ng <- min(nrow(suggestions), popSize)
  if (ng > 0) {
    Pop[1:ng, ] <- suggestions
  }
  if (popSize > ng) {
    Pop[(ng + 1):popSize, ] <- population(object)[1:(popSize - 
                                                       ng), ]
  }
  object@population <- Pop
  for (iter in seq_len(maxiter)) {
    object@iter <- iter
    if (!parallel) {
      for (i in seq_len(popSize)) if (is.na(Fitness[i])) {
        fit <- do.call(fitness, c(list(Pop[i, ]), callArgs))
        if (updatePop) 
          Pop[i, ] <- attributes(fit)[[1]]
        Fitness[i] <- fit
      }
    }
    else {
      Fitness <- foreach(i. = seq_len(popSize), .combine = "c") %dorng%
        {
          if (is.na(Fitness[i.])) 
            do.call(fitness, c(list(Pop[i., ]), callArgs))
          else Fitness[i.]
        }
    }
    object@population <- Pop
    object@fitness <- Fitness
    if (optim & (type == "real-valued")) {
      if (optimArgs$poptim > runif(1)) {
        i <- sample(1:popSize, size = 1, prob = optimProbsel(Fitness, 
                                                             q = optimArgs$pressel))
        opt <- try(suppressWarnings(do.call(stats::optim, 
                                            c(list(fn = fitness, par = Pop[i, ], method = optimArgs$method, 
                                                   lower = optimArgs$lower, upper = optimArgs$upper, 
                                                   control = optimArgs$control), callArgs))), 
                   silent = TRUE)
        if (is.function(monitor)) {
          if (!inherits(opt, "try-error")) 
            cat("\b | Local search =", format(opt$value, 
                                              digits = getOption("digits")))
          else cat("\b |", opt[1])
          cat("\n")
        }
        if (!inherits(opt, "try-error")) {
          Pop[i, ] <- opt$par
          Fitness[i] <- opt$value
        }
        object@population <- Pop
        object@fitness <- Fitness
        fitnessSummary[iter, ] <- gaSummary(object@fitness)
        object@summary <- fitnessSummary
      }
    }
    if (keepBest) {
      object@bestSol[[iter]] <- matrix(Pop[which.max(Fitness), , drop = FALSE], nrow = 1) #unique(Pop[Fitness == max(Fitness, 
                                  #                        na.rm = TRUE), , drop = FALSE])                                            # CHANGED
    }
    if (is.function(postFitness)) {
      object <- do.call(postFitness, c(object, callArgs))
      Fitness <- object@fitness
      Pop <- object@population
    }
    fitnessSummary[iter, ] <- gaSummary(object@fitness)
    object@summary <- fitnessSummary
    if (is.function(monitor)) {
      monitor(object)
    }
    if (iter > 1) 
      object@run <- garun(fitnessSummary[seq(iter), 1])
    if (object@run >= run) 
      break
    if (max(Fitness, na.rm = TRUE) >= maxFitness) 
      break
    if (object@iter == maxiter) 
      break
    ord <- order(Fitness, decreasing = TRUE)
    PopSorted <- Pop[ord, , drop = FALSE]
    FitnessSorted <- Fitness[ord]
    if (is.function(selection)) {
      sel <- selection(object)
      Pop <- sel$population
      Fitness <- sel$fitness
    }
    else {
      sel <- sample(1:popSize, size = popSize, replace = TRUE)
      Pop <- object@population[sel, ]
      Fitness <- object@fitness[sel]
    }
    object@population <- Pop
    object@fitness <- Fitness
    if (is.function(crossover) & pcrossover > 0) {
      nmating <- floor(popSize/2)
      mating <- matrix(sample(1:(2 * nmating), size = (2 * 
                                                         nmating)), ncol = 2)
      for (i in seq_len(nmating)) {
        if (pcrossover > runif(1)) {
          parents <- mating[i, ]
          Crossover <- crossover(object, parents)
          Pop[parents, ] <- Crossover$children
          Fitness[parents] <- Crossover$fitness
        }
      }
      object@population <- Pop
      object@fitness <- Fitness
    }
    pm <- if (is.function(pmutation)) 
      pmutation(object)
    else pmutation
    if (is.function(mutation) & pm > 0) {
      for (i in seq_len(popSize)) {
        if (pm > runif(1)) {
          Mutation <- mutation(object, i)
          Pop[i, ] <- Mutation
          Fitness[i] <- NA
        }
      }
      object@population <- Pop
      object@fitness <- Fitness
    }
    if (elitism > 0) {
      ord <- order(object@fitness, na.last = TRUE)
      u <- which(!duplicated(PopSorted, margin = 1))
      Pop[ord[1:elitism], ] <- PopSorted[u[1:elitism], 
      ]
      Fitness[ord[1:elitism]] <- FitnessSorted[u[1:elitism]]
      object@population <- Pop
      object@fitness <- Fitness
    }
  }
  if (optim & (type == "real-valued")) {
    optimArgs$control$maxit <- rev(optimArgs$control$maxit)[1]
    i <- which.max(object@fitness)
    opt <- try(suppressWarnings(do.call(stats::optim, c(list(fn = fitness, 
                                                             par = object@population[i, ], method = optimArgs$method, 
                                                             lower = optimArgs$lower, upper = optimArgs$upper, 
                                                             control = optimArgs$control), callArgs))), silent = TRUE)
    if (is.function(monitor)) {
      if (!inherits(opt, "try-error")) 
        cat("\b | Final local search =", format(opt$value, 
                                                digits = getOption("digits")))
      else cat("\b |", opt[1])
    }
    if (!inherits(opt, "try-error")) {
      object@population[i, ] <- opt$par
      object@fitness[i] <- opt$value
    }
  }
  object@summary <- na.exclude(object@summary)
  attr(object@summary, "na.action") <- NULL
  object@fitnessValue <- max(object@fitness, na.rm = TRUE)
  valueAt <- which(object@fitness == object@fitnessValue)
  solution <- object@population[valueAt, , drop = FALSE]
  if (nrow(solution) > 1) {
    eps <- gaControl("eps")
    solution <- unique(round(solution/eps) * eps, margin = 1)
  }
  colnames(solution) <- parNames(object)
  object@solution <- solution
  if (keepBest) 
    object@bestSol <- object@bestSol[!sapply(object@bestSol, 
                                             is.null)]
  return(object)
}

setGeneric(name = "parNames", 
           def = function(object, ...) { standardGeneric("parNames") }
)
setMethod("parNames", "ga",
          function(object, ...)
          { 
            names <- object@names
            nvars <- ncol(object@population)
            if(length(names) == 0)
            { names <- paste("x", 1:nvars, sep = "") }
            return(names)
          })



subsampling.plants.solo.gbif <- function(species) {
  
  ids <- as.integer(species)
  unique_ids <- unique(as.integer(species))
  species_sample <- plantlist_names_gbif_thresh[unique_ids,] 
  unique_names <- length(unique(species_sample$plant_name_id))


  if (unique_names < lower_bound_sampling || unique_names > upper_bound_sampling) {
    return(-abs(unique_names - num_species_to_sample) / num_species_to_sample)
  }
  

  dist <- dist_gbif %>% 
    filter(plant_name_id %in% species_sample$plant_name_id)
  

  dist_prop <- dist %>% 
    group_by(LEVEL3_COD) %>% 
    summarise(
      prop_sample = length(unique(plant_name_id)) / unique_names) %>%
    right_join(dist_prop_org, by = "LEVEL3_COD") %>% 
    replace(is.na(.), 0) %>% 
    mutate(prop_diff = prop_sample - prop_org, 
           ranked_rich =369 - abs(rank(prop_org)), 
           ranked_rich_sample = 369 - abs(rank(prop_sample)), 
           rankdiff = ranked_rich - ranked_rich_sample)
  
  
  top30_rich <- dist_prop %>%
    filter(dim %in% c("diversity_sp")) %>%
    filter(rank_org <= 0.3*368)
  
  
  rankdiffs_cont <- dist_prop %>%
    filter(dim %in% c("diversity_sp")) %>%
    filter(!LEVEL1_NAM == "ANTARCTICA")  %>%  # new
    group_by(LEVEL1_NAM, dim) %>%
    summarise(mean = mean(abs(rankdiff), na.rm = T),
              max = max(abs(rankdiff), na.rm = T))
  
  

  
  props <- sum(abs(dist_prop$prop_diff))
  
  rank_mean <- (max(abs(rankdiffs_cont$mean)) / 368) + (mean(abs(rankdiffs_cont$mean)) / 368)
  rank_max  <- (mean(abs(rankdiffs_cont$max)) / 368) + (max(abs(rankdiffs_cont$max)) / 368)
  
  coverage  <- (max(abs(top30_rich$rankdiff)) / 368) + (mean(abs(top30_rich$rankdiff)) / 368)
  
  ratio_dev <- abs(1 - ((nrow(dist) / unique_names) /
                          (nrow(dist_native) / nrow(plantlist_names))))
  

  pen <- c(rank_mean, rank_max, coverage, ratio_dev)
  
  penalty_component_scaled <- 1 - (1 / (1 + abs(pen)))
  
  penalty_score <- sum(penalty_component_scaled)
  
  score <- 1 / (1 + abs(props)) - penalty_score


  
  return(score)
  
  
}

# change gbif here if needed
generate_initial_population <- function(object) {
  popSize <- popsize_initial
  num_species_available <- nrow(plantlist_names_gbif_thresh)
  num_species_to_sample <- num_species_to_sample
  initial_pop <- matrix(nrow = popSize, ncol = num_species_to_sample)
  for (i in 1:popSize) {
    # initial_pop[i, ] <- sample(plantlist_dist_phylo_growth_gbif_thresh$plant_name_id, num_species_to_sample)
     initial_pop[i, ] <- sample(1:num_species_available, num_species_to_sample)
  }
  return(initial_pop)
}



# Import data ------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
print(args)

capped_prop <- as.numeric(args[1])
record_limit <- as.numeric(args[2])
popsize <- as.numeric(args[3])
popsize_initial <- as.numeric(args[4])
num_species_to_sample <-  as.numeric(args[5])
cores <- as.numeric(args[6])  
sample_id <- as.numeric(sample(10000000, 1))


dataset_dir <- paste0("data/genetic_algorithm/", popsize,"_popn_", capped_prop, "_prop_", record_limit, "_urlim_", num_species_to_sample, "_gen_props_rankdiffscaled_taxfuniterationadp/")
if (!file.exists(dataset_dir)) dir.create(dataset_dir) 


output_data_folder_all <-  paste0(dataset_dir,  "all_pops/")
if (!file.exists(output_data_folder_all)) dir.create(output_data_folder_all)  


output_data_folder_fin <-  paste0(dataset_dir,  "final_pops/")
if (!file.exists(output_data_folder_fin)) dir.create(output_data_folder_fin)  


# Import data ------------------------------------------------------------------

dist_native <- fread("data/dist_native.txt") 


dist_gbif <- fread("data/dist_sdm_tdwg_gbif.txt") 

model_index <- fread("data/dist_sdm_10_25.txt") %>% 
  filter(unique_geo_records >= 3)


plants_full_raw <- fread("data/wcvp_accepted_merged.txt")

tdwg_3 <- st_read(dsn ="data/wgsrpd-master/level3") %>% 
  filter(!LEVEL3_COD == "BOU")

midpoints_red <- st_read(dsn ="data/wgsrpd-master/level3_midpoints")

continent_names <- tdwg_3 %>% 
  dplyr::select(LEVEL1_NAM, LEVEL3_COD) %>% 
  st_drop_geometry()


plants_full <- plants_full_raw %>% 
  left_join(growth, by = "plant_name_id")


continent_names_vec <- unique(continent_names$LEVEL1_NAM)



# adjust gbif data -------------------------------------------------------------

number_counts <- dist_native %>% 
  group_by(plant_name_id) %>% 
  summarise(n_origin = length(unique(area_code_l3)))


dist_thresh_gbif_full <- dist_gbif %>% 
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




plantlist_dist_phylo_growth_gbif_thresh <- dist_gbif %>% 
  filter(plant_name_id %in% number_counts_capped$plant_name_id)


plantlist_names_gbif_thresh <- plantlist_names_gbif %>% 
  filter(plant_name_id %in% number_counts_capped$plant_name_id) %>% 
  arrange(geographic_area) %>% 
  mutate(id = 1:n())


dist_prop_org <- dist_native  %>% 
  rename(LEVEL3_COD = area_code_l3, LEVEL1_NAM = continent_code_l1) %>% 
  group_by(LEVEL3_COD, LEVEL1_NAM) %>% 
  summarise(prop_org = length(unique(plant_name_id)) / 
              length(unique(plantlist_names$plant_name_id)), 
            dim = "diversity_sp") %>% 
  ungroup() %>% 
  mutate(rank_org = 369-rank(prop_org))
  


setDT(plantlist_names_gbif_thresh)
setDT(plantlist_dist_phylo_growth_gbif_thresh)
setDT(rich_overall_bru)
setDT(midpoints_red) 



# compare models ---------------------------------------------------------------
num_species_available <- length(unique(plantlist_names_gbif_thresh$plant_name_id))  # Total number of species available

lower_bound_sampling <- num_species_to_sample * 0.95
upper_bound_sampling <- num_species_to_sample * 1.05

# 
print(paste0("Species available for modelling: ", num_species_available))

# baseline test
subsampling.plants.solo.gbif(sample(plantlist_names_gbif_thresh$id, num_species_to_sample))

# Define lower and upper bounds
lower_bounds <- rep(100, num_species_to_sample)
upper_bounds <- rep(num_species_available, num_species_to_sample)


# Run GA without a custom initial population
start <- Sys.time()
ga_result <- ga_adp(
  type = "real-valued",
  fitness = subsampling.plants.solo.gbif,
  lower = lower_bounds,
  upper = upper_bounds,
  popSize = popsize,
  maxiter = num_species_to_sample * 0.5,
  crossover = gareal_spCrossover,
  mutation = gareal_nraMutation, 
  selection = gareal_tourSelection, 
  pmutation = 0.1, 
  pcrossover = 0.9,
  population = generate_initial_population,  
  elitism = max(1, round(popsize*0.1)), 
  keepBest = T,
  parallel = cores, 
  monitor = gaMonitor,
  seed = sample_id
)
Sys.time() - start
summary(ga_result)



best_species_indices <- unique(as.integer(ga_result@solution[1, ]))

best_species <- plantlist_names_gbif_thresh %>% 
  filter(id %in% best_species_indices)

write.csv(best_species, paste0(output_data_folder_fin, sample_id, "_", popsize,"popn_", capped_prop, "prop_", record_limit, "urlim_", num_species_to_sample, "final_population_ga_optim_result.csv"))



saveRDS(ga_result, paste0(output_data_folder_all, sample_id, "_", popsize,"popn_", capped_prop, "prop_", record_limit, "urlim_", 
                                         num_species_to_sample,
                                         "ga_optim_result.rds"))

