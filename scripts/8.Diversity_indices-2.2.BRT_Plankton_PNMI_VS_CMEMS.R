#
# Exploration between PNMI plankton diversity and CMEMS outputs
#
# (c) 2025 L Drago, GNU General Public License v3


#------------------------------------------
# 1. Setup ----
# ------------------------------------------

# Required libraries
source("scripts/lib_xgboost.R")
source("scripts/0.setup.R")
library("tidyverse")
library("caret")
library("MLmetrics")

# ------------------------------------------
# 2. Load and prepare data ----
# ------------------------------------------

### DIVERSITY

# PNMI diversity indices
zoo_diversity <- data.table::fread("results/zooplankton_diversity_indices.csv")
phyto_diversity <- data.table::fread("results/phytoplankton_diversity_indices.csv")
CMEMS_data <- data.table::fread("data/cmems/cmems_combined_data.csv")
SupTab1 <- read_csv("data/Supplementary_Table_1_processed.csv", col_types = cols(date = col_character())) %>%
  mutate(date = as.Date(date, format = "%d-%m-%Y"),
         station = ifelse(station == "DOUARNENEZ", "D1", station)) %>%
  left_join(stations_coord)  %>% # add coordinates
  left_join(bathymetry_data, by = "station") # add bathymetry

# Merge datasets by date and station
# for zoo
zoo_merged <- merge(CMEMS_data, zoo_diversity, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1) # add coordinates, bathymetry and seasonal info

# and phyto
aphiaID <- read_csv("data/1.data-2.1.aphiaID_phyto.csv")%>% arrange(class, taxon)
phyto_merged <- merge(CMEMS_data, phyto_diversity, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1)
phyto_surf_species <- phyto_merged %>%  filter(depth == "surface" & taxonomic_level == "species") %>% select(-depth, -taxonomic_level)
phyto_surf_genus <- phyto_merged %>%  filter(depth == "surface" & taxonomic_level == "genus") %>% select(-depth, -taxonomic_level)
phyto_bottom_species <- phyto_merged %>%  filter(depth == "bottom" & taxonomic_level == "species") %>% select(-depth, -taxonomic_level)
phyto_bottom_genus <- phyto_merged %>%  filter(depth == "bottom" & taxonomic_level == "genus") %>% select(-depth, -taxonomic_level)

# Select CMEMS variables that might influence plankton diversity
predictor_vars <- c("surface_temp", "surface_sal", "mixed_layer_thickness",
                    "po4", "si", "no3", "nh4",
                    "phyc", "zooc", "nppv",
                    "ph", "chl", "o2", "dissic") #,
#"lon", "lat", "bathymetry") # coordinates

# Diversity indices to model
zoo_indices <- c("Shannon", "Simpson", "Richness", "Evenness")
phyto_indices <- c("Shannon", "Simpson", "Richness", "Evenness")

### BIOMASS

load("data/1.1.4.biomass_per_station.Rdata")
# add CMEMS data to it
biomass_merged <- merge(biomass_per_station, CMEMS_data, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1)

### SIZE

load("data/1.data-3.ecotaxa_living.RData")
avg_major_per_sample <- ecotaxa %>%
  group_by(file, date, station) %>%
  summarise(mean_major = mean(major, na.rm = TRUE),
            mean_minor = mean(major, na.rm = TRUE),
            mean_biov = mean(major, na.rm = TRUE),
            mean_major_cop = mean(major[groups == "Copepoda"], na.rm = TRUE),
            log1p_mean_major_cop = log1p(mean_major_cop),
            median_major_cop = median(major[groups == "Copepoda"], na.rm = TRUE),
            log1p_median_major_cop = log1p(median_major_cop),
            mean_minor_cop = mean(minor[groups == "Copepoda"], na.rm = TRUE),
            mean_biov_cop = mean(vol_sph[groups == "Copepoda"], na.rm = TRUE),
            .groups = "drop")
size_merged <- merge(avg_major_per_sample, CMEMS_data, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1)

### ABUNDANCE

# zoo
load("data/1.data-3.ecotaxa_conc.RData")
total_conc_per_sample <- conc %>%
  mutate(year = as.integer(year)) %>%
  group_by(profile, transect, date, station, year, month, julian_day, season) %>%
  summarise(
    total_concentration = sum(conc_taxon, na.rm = TRUE),
    cop_concentration = sum(conc_taxon[groups == "Copepoda"], na.rm = TRUE),
    log_total_concentration = log1p(total_concentration),
    log_cop_concentration = log1p(cop_concentration),
    .groups = "drop"
  )
conc_merged <- merge(total_conc_per_sample, CMEMS_data, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1)

# phyto surface
phyto_conc <- read_csv("data/data_paper_phytoplankton_environment.csv")
phyto_conc_long <- phyto_conc %>%
  select(station, transect, lon, lat, date, year, month, julian_day,
         starts_with("surface_")) %>%
  # Convert to long format
  pivot_longer(
    cols = starts_with("surface_"),
    names_to = "taxon_col",
    values_to = "concentration"
  ) %>%
  unique() %>%
  # Remove "surface_" prefix to match with aphiaID
  mutate(taxon = str_remove(taxon_col, "^surface_"),
         taxon = str_replace_all(taxon, "_", " ")) %>%
  select(-taxon_col) %>%
  # add aphiaID
  left_join(aphiaID)  %>%
  # add column to identify belonging to Diatoms, Dinoflagellates, Nanoflagellates
  mutate(
    functional_group = case_when(
      class == "Dinophyceae" ~ "Dinoflagellates",
      phylum == "Heterokontophyta" & class == "Bacillariophyceae" ~ "Diatoms",
      taxon == "Undetermined_nanoflagellates" ~ "Nanoflagellates",
      class %in% c("Cryptophyceae", "Prymnesiophyceae", "Prasinophyceae") ~ "Nanoflagellates",
      TRUE ~ "Other"))

# sum by functional group
phyto_functional_groups <- phyto_conc_long %>%
  filter(!is.na(concentration), functional_group != "Other") %>%
  group_by(station, transect, lon, lat, date, year, month, julian_day, functional_group) %>%
  summarise(total_concentration = sum(concentration, na.rm = TRUE), .groups = "drop") %>%
  # Convert to wide format
  pivot_wider(names_from = functional_group,
              values_from = c(total_concentration),
              values_fill = 0)
# add env data
phyto_functional_groups_merged <- merge(phyto_functional_groups, CMEMS_data, by = c("date", "station"), all = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  left_join(SupTab1) %>%
  mutate(log_Diatoms = log1p(Diatoms),
         log_Dinoflagellates = log1p(Dinoflagellates),
         log_Nanoflagellates = log1p(Nanoflagellates)) %>%
  filter(log_Diatoms>0)

# Don't forget that some sampling was done only in B or only in D
size_merged %>%
  filter(transect %in% c("B", "D")) %>%
  mutate(year_season = paste0(year(date), "_", season)) %>%
  count(year_season, transect) %>%
  pivot_wider(names_from = transect, values_from = n, values_fill = 0) %>%
  filter(B == 0 | D == 0)

# ------------------------------------------
# 3. BRT functions for ZOOPLANKTON ----
# ------------------------------------------

# Process a single diversity index

# First do a selection of the best hyperparameters combination
process_diversity_index <- function(data, index, predictor_vars,
                                    best_params = NULL) {
  cat("\nProcessing", index, "\n")
  complete_data <- data %>%
    dplyr::select(all_of(c(predictor_vars, index, "date", "transect", "station", "season"))) %>%
    na.omit()

  # Save station and season for later plotting
  station_season <- complete_data %>% select(station, season, transect)

  # split into learn (80%), valid (10%), test (10%)
  set.seed(1)

  # create a year_season column for B and D
  bd_assignment <- complete_data %>%
    filter(transect %in% c("B", "D")) %>%
    distinct(year_season = paste0(year(date), "_", season)) %>%
    mutate(set = sample(c("learn", "valid", "test"), n(), replace = TRUE,
                        prob = c(0.8, 0.1, 0.1)))

  # check distribution for B and D transects
  cat("Distribution for B and D:\n")
  count(bd_assignment, set) %>%
    pivot_wider(names_from = set, values_from = n, values_fill = 0) %>%
    mutate(`% valid` = valid/(learn+valid+test)*100,
           `% test` = test/(learn+valid+test)*100) %>%
    print(width = Inf)

  # assign to all transects
  complete_data <- complete_data %>%
    mutate(year_season = paste0(year(date), "_", season)) %>%
    left_join(bd_assignment, by = "year_season") %>%
    mutate(set = if_else(transect %in% c("B", "D"), set,
                         sample(c("learn", "valid", "test"), n(), replace = TRUE,
                                prob = c(0.8, 0.1, 0.1)))) %>%
    select(-c("date":"year_season"))

  # Verify distribution for whole dataset
  cat("Distribution for whole dataset:\n")
  count(complete_data, set) %>%
    pivot_wider(names_from = set, values_from = n, values_fill = 0) %>%
    mutate(`% valid` = valid/(learn+valid+test)*100,
           `% test` = test/(learn+valid+test)*100) %>%
    print(width = Inf)

  # plot distribution
  plot_distribution <- ggplot(complete_data, aes(x = .data[[index]], fill = set, y = after_stat(density))) +
    geom_histogram(position = "identity", alpha = 0.45, bins = 30) +
    scale_fill_manual(values = c("learn" = "#4DAF4A", "valid" = "#377EB8", "test" = "#E41A1C")) +
    labs(title = paste(index, "distribution"), x = index, y = "Density") +
    theme_bw()
  print(plot_distribution)

  # Prepare matrices
  X <- complete_data %>% select(all_of(predictor_vars)) %>% as.matrix()
  y <- complete_data[[index]]
  learn_idx <- which(complete_data$set == "learn")
  valid_idx <- which(complete_data$set == "valid")
  Xl <- X[learn_idx,]
  yl <- y[learn_idx]
  Xv <- X[valid_idx,]
  yv <- y[valid_idx]

  # Define grid of hyperparameters
  grid <- crossing(
    eta = c(0.05, 0.1),
    max_depth = c(2, 4, 6),
    min_child_weight = c(5, 10, 20),
    lambda = c(10, 20),
    alpha = c(5, 10)
  )

  # Run grid search with CV on learning set only
  grid_results <- xgb_grid(grid,
                           data = Xl, label = yl,
                           nrounds = 200,
                           objective = "reg:squarederror"
  )

  # Plot CV results
  p_eval <- plot(grid_results, rstd = TRUE)
  print(p_eval)

  # If no params provided, stop here and return CV results
  if (is.null(best_params)) {
    cat("\n=== SELECT HYPERPARAMETERS ===\n")
    cat("Examine p_eval plot and grid_results, then re-run with best_params.\n")
    cat("Example: best_params = list(eta=0.1, max_depth=3, min_child_weight=10, lambda=10, alpha=5, trees=50)\n\n")

    cv_results <- grid_results[grid_results$set == "valid", ]
    cat("Top 5 models from CV:\n")
    print(cv_results %>% arrange(error) %>% head(5))

    return(list(
      grid_results = grid_results,
      plot_eval = p_eval,
      complete_data = complete_data,
      Xl = Xl, yl = yl, Xv = Xv, yv = yv, X = X, y = y
    ))
  }

  # Train model with selected parameters on learning set
  cat("\n=== Training model with selected parameters ===\n")
  print(best_params)

  model <- xgb_r(
    data = Xl,
    label = yl,
    objective = "reg:squarederror",
    repet = 10,
    eta = best_params$eta,
    max_depth = best_params$max_depth,
    min_child_weight = best_params$min_child_weight,
    lambda = best_params$lambda,
    alpha = best_params$alpha,
    nrounds = best_params$trees
  )

  # Make predictions
  complete_data$pred <- predict(model, newdata = X)
  pred_fig <- pred_plot(complete_data, index)

  # put back station and season info
  complete_data <- bind_cols(complete_data, station_season)

  # Evaluate model
  cat("\nModel performance:\n")
  perf <- pred_report(complete_data, index)

  # Performance by set
  perf_by_set <- complete_data %>%
    group_by(set) %>%
    summarise(
      n = n(),
      rmse = sqrt(mean((pred - .data[[index]])^2)),
      r2 = cor(pred, .data[[index]])^2,
      .groups = 'drop'
    )
  cat("\nPerformance by set:\n")
  print(perf_by_set)

  # Plot obs vs pred
  plot_pred_obs_station_season <- function(data, index_name) {
    r2_stats <- data %>%
      group_by(set) %>%
      summarise(cor_test = list(cor.test(.data[[index_name]], pred)),
                r2 = cor(.data[[index_name]], pred)^2,
                p_value = cor_test[[1]]$p.value, .groups = 'drop') %>%
      mutate(x = -Inf, y = Inf)

    ggplot(data, aes(x = .data[[index_name]], y = pred, color = station, shape = season)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
      geom_point(size = 2.5, alpha = 0.7) +
      geom_text(data = r2_stats, aes(x = -Inf, y = Inf,
                                     label = paste0("R² = ", round(r2, 2),
                                                    ", p = ", ifelse(p_value < 0.001, "<0.001", round(p_value, 3)))),
                hjust = -0.1, vjust = 1.5, inherit.aes = FALSE, size = 4, fontface = "bold") +
      facet_wrap(~ set) +
      labs(x = paste("Observed", index_name), y = paste("Predicted", index_name)) +
      theme_bw()
  }
  plot_obs_VS_pred <- plot_pred_obs_station_season(complete_data, index)
  print(plot_obs_VS_pred)

  # Variable importance
  imp <- xgbr.importance(model)
  p_imp <- plot(imp)
  print(p_imp)

  # Partial dependence
  p_partial <- partials(model, train = X, n = 6)
  print(p_partial)

  # Return results
  result_list <- list(
    model = model,
    grid_results = grid_results,
    best_params = best_params,
    plot_eval = p_eval,
    performance = perf,
    perf_by_set = perf_by_set,
    importance = imp,
    plot_importance = p_imp,
    plot_partial = p_partial,
    predictions = complete_data,
    plot_obs_VS_pred = plot_obs_VS_pred,
    pred_fig = pred_fig
  )
  names(result_list) <- paste0(index, "_", names(result_list))
  return(result_list)
}


###########
#### BIOMASS, SIZE, CONCENTRATION
###########

# BIOMASS

biomass_results <- process_diversity_index(data = biomass_merged, index = "biomass_concentration", predictor_vars = predictor_vars, year_selection = TRUE)
# BEFORE
#      set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#  1 valid   143 0.0202  4.02 0.662 0.05  2         10               10     5
# Model performance:
#   set RMSE  MAE    R2 R2_correl R2_correl_log
# 1 learn 3.39 2.18  40.3     45.73         37.19
# 2  test 2.91 2.33 -24.6      1.29          1.86

# NOW better
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
# 1 valid   123 0.0489  3.84 0.517 0.05  3         10               20     5
# Model performance:
# set RMSE  MAE    R2 R2_correl R2_correl_log
# 1 learn 3.14 2.02 41.64      51.9          43.7
# 2  test 3.91 2.57  9.67      14.6          15.9
biomass_results$biomass_concentration_plot_obs_VS_pred
biomass_results$biomass_concentration_performance
biomass_results$biomass_concentration_plot_eval
biomass_results$biomass_concentration_pred_fig
biomass_results$biomass_concentration_plot_distribution

# AVERAGE MAJOR

# all
size_results <- process_diversity_index(data = size_merged, index = "mean_major", predictor_vars = predictor_vars)
# BEFORE
#      set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   198 0.00391 0.363 0.0485 0.1   2         10               10     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.311 0.212 47.25      50.1          51.4
# 2  test 0.405 0.294  1.75      10.2          14.3
size_results$mean_major_plot_obs_VS_pred

# NOW better
#      set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
# 1 valid   299 0.00325 0.378 0.0650 0.1   3         10               20     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.298 0.198 54.66      57.9          60.6
# 2  test 0.324 0.238  4.98      22.2          24.1

# copepoda
size_results_cop <- process_diversity_index(data = size_merged, index = "mean_major_cop", predictor_vars = predictor_vars)
#     set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#  1 valid   200 0.00185 0.198 0.0196 0.1   2         10               10     5
# Model performance:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
#1 learn 0.175 0.119 41.5      45.7          45.9
#2  test 0.262 0.184 23.8      38.1          38.7
size_results_cop$mean_major_cop_plot_obs_VS_pred
size_results_cop$mean_major_cop_performance
size_results_cop$mean_major_cop_plot_eval
size_results_cop$mean_major_cop_pred_fig
size_results_cop$mean_major_cop_plot_partial
size_results_cop$mean_major_cop_plot_distribution
# NOW moins bon
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   300 0.00214 0.211 0.0200 0.1   3         10               10     5
# Model performance:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 0.173 0.123 56.8      59.6          58.3
# 2  test 0.149 0.115 -1.3      24.2          25.8


# AVERAGE MINOR

# all
minor_results <- process_diversity_index(data = size_merged, index = "mean_minor", predictor_vars = predictor_vars)
#   set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   198 0.00391 0.363 0.0485 0.1   2         10               10     5
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.311 0.212 47.25      50.1          51.4
# 2  test 0.405 0.294  1.75      10.2          14.3

# NOW
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   299 0.00325 0.378 0.0650 0.1   3         10               20     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.298 0.198 54.66      57.9          60.6
# 2  test 0.324 0.238  4.98      22.2          24.1
minor_results$mean_minor_plot_obs_VS_pred

# copepoda
minor_results_cop <- process_diversity_index(data = size_merged, index = "mean_minor_cop", predictor_vars = predictor_vars)
# set   trees     rstd  error     std eta   max_depth min_child_weight lambda alpha
#   1 valid   198 0.000385 0.0893 0.00888 0.1   2         20               10     5
# Model performance:
#   set   RMSE    MAE    R2 R2_correl R2_correl_log
# 1 learn 0.0864 0.0608 21.88        30          30.8
# 2  test 0.1211 0.0942  9.84        12          12.4

# NOW
# set   trees     rstd error     std eta   max_depth min_child_weight lambda alpha
# 1 valid   298 0.000539 0.101 0.00868 0.1   2         10               10     5
# Model performance mean_minor_cop:
#   set   RMSE    MAE     R2 R2_correl R2_correl_log
# 1 learn 0.0953 0.0695 25.724      35.2          35.6
# 2  test 0.0670 0.0519  0.838      26.7          26.5
minor_results_cop$mean_minor_cop_plot_partial
minor_results_cop$mean_minor_cop_plot_obs_VS_pred


# AVERAGE BIOVOLUME

# all
biov_results <- process_diversity_index(data = size_merged, index = "mean_biov", predictor_vars = predictor_vars)
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
# 1 valid   198 0.00391 0.363 0.0485 0.1   2         10               10     5
# set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.311 0.212 47.25      50.1          51.4
# 2  test 0.405 0.294  1.75      10.2          14.3

# NOW
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   299 0.00325 0.378 0.0650 0.1   3         10               20     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.298 0.198 54.66      57.9          60.6
# 2  test 0.324 0.238  4.98      22.2          24.1
biov_results$mean_biov_plot_distribution

# copepoda
biov_results_cop <- process_diversity_index(data = size_merged, index = "mean_biov_cop", predictor_vars = predictor_vars)
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   199 0.00247 0.244 0.0256 0.1   2         20               20     5
# Model performance:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 0.214 0.140 45.3      47.9          48.0
# 2  test 0.330 0.225 24.9      29.3          30.7
biov_results_cop$mean_biov_cop_plot_partial
biov_results_cop$mean_biov_cop_plot_obs_VS_pred

# NOW
# set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   300 0.00335 0.255 0.0217 0.1   3         10               10     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.203 0.140  63.1      65.5          64.2
# 2  test 0.190 0.146 -43.1      29.5          33.0


# TOTAL CONCENTRATION PER SAMPLE

# all
conc_results <- process_diversity_index(data = conc_merged, index = "total_concentration", predictor_vars = predictor_vars)
#   set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   200  78.9 5903. 1373. 0.05  2         10               20     5
# Model performance:
#     set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 4760 2992 61.8      64.5            NA
# 2  test 5364 3870 12.9      23.7          10.8

# NOW
# set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   223  112. 6060. 1062. 0.1   2         10               20     10
# Model performance:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 3967 2543 73.3      75.3         37.23
# 2  test 5351 3944 20.2      31.4          9.13
conc_results$total_concentration_plot_obs_VS_pred

conc_results_log <- process_diversity_index(data = conc_merged, index = "log_total_concentration", predictor_vars = predictor_vars)
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   200 0.0103  1.10 0.111 0.1   2         10               20     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.847 0.593 65.26      66.9         61.56
# 2  test 1.322 0.932 -8.63      10.0          8.71

# NOW
#   set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#  1 valid   225 0.0176  1.11 0.129 0.1   3         20               20     5
#Model performance log_total_concentration:
#  set  RMSE   MAE   R2 R2_correl R2_correl_log
#1 learn 0.737 0.521 73.0      75.2          70.9
#2  test 1.252 0.877 13.5      22.1          19.7

conc_results_cop <- process_diversity_index(data = conc_merged, index = "cop_concentration", predictor_vars = predictor_vars)
# set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   178  69.7 3491.  576. 0.1   2         20               20     10
# Model performance:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 2719 1767 60.8      63.6            NA
# 2  test 3416 2438 11.5      18.2            NA

# NOW
#   set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   267  120. 3574.  567. 0.05  3         10               20     5
# Model performance cop_concentration:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 2420 1574 69.7      73.0          46.1
# 2  test 2949 2233 22.1      28.3          18.0

###########
### DIVERSITY INDICES
###########

shannon_results <- process_diversity_index(zoo_merged, "Shannon", predictor_vars)
shannon_results$Shannon_plot_obs_VS_pred
shannon_results$Shannon_performance
shannon_results$Shannon_plot_eval
shannon_results$Shannon_pred_fig

# with 2018-2019 as test set
#.     learn  test `% test`
#   1   516   116     18.4
# performances
#set      RMSE  MAE   R2 R2_correl R2_correl_log
#1 learn 0.291 0.226 43.57     46.56         45.04
#2  test 0.321 0.247 -6.82      4.43          4.03

# 2016-2017
# learn  test `% test`
#  538    94     14.9
#     set RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.255 0.199  55.5     59.64        59.074
# 2  test 0.353 0.267 -16.8      1.11         0.665

# NOW
#   set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#   1 valid   273 0.00332 0.351 0.0173 0.1   3         10               20     5
# Model performance Shannon:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 0.275 0.215 47.2      51.3          50.5
# 2  test 0.301 0.230 30.8      32.3          29.6


richness_results <- process_diversity_index(zoo_merged, "Richness", predictor_vars)
#Best hyperparameters: eta = 0.05 max_depth = 3 min_child_weight = 5 lambda = 1 alpha = 1
#Model performance:
#  set RMSE  MAE   R2 R2_correl R2_correl_log
#1 learn 4.22 3.28 76.5      79.2          76.5
#2  test 6.21 4.73 40.5      42.1          43.7

# NOW
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   156 0.0792  6.08 0.373 0.1   3         10               10     5
# Model performance Richness:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 3.66 2.83 79.3      81.3          80.1
# 2  test 7.90 6.41 29.5      30.6          33.7

simpson_results <- process_diversity_index(zoo_merged, "Simpson", predictor_vars)
#Best hyperparameters: eta = 0.05 max_depth = 3 min_child_weight = 15 lambda = 10 alpha = 0.5
#Model performance:
#  set   RMSE    MAE   R2 R2_correl R2_correl_log
#1 learn 0.0909 0.0673 45.3      50.0          48.8
#2  test 0.1046 0.0784 18.6      19.8          18.6

# NOW
#   set   trees     rstd error     std eta   max_depth min_child_weight lambda alpha
# 1 valid   295 0.000283 0.114 0.00927 0.1   2         20               10     5
# Model performance Simpson:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 0.108 0.085 15.7      18.2          17.9
# 2  test 0.101 0.079 24.0      31.0          28.6


evenness_results <- process_diversity_index(zoo_merged, "Evenness", predictor_vars)
#Best hyperparameters: eta = 0.05 max_depth = 3 min_child_weight = 15 lambda = 10 alpha = 0.5
#Model performance:
#  set   RMSE    MAE    R2 R2_correl R2_correl_log
#1 learn 0.0800 0.0615 46.94      51.5          51.6
#2  test 0.0923 0.0695  7.77      12.1          11.4

# NOW
# set   trees     rstd error     std eta   max_depth min_child_weight lambda alpha
#   1 valid   291 0.000445 0.105 0.00505 0.1   3         20               10     5
# Model performance Evenness:
#   set   RMSE    MAE   R2 R2_correl R2_correl_log
# 1 learn 0.0997 0.0785 14.7      17.9          17.9
# 2  test 0.0945 0.0730 11.2      16.0          15.9

###########
### PHYTO CONCENTRATION
###########

nano_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "Nanoflagellates", predictor_vars = predictor_vars)
#   set   trees  rstd   error    std eta   max_depth min_child_weight lambda alpha
#   1 valid    26 3240. 215127. 78364. 0.1   2         10               10     5
# Model performance:
#   set   RMSE    MAE    R2 R2_correl R2_correl_log
# 1 learn 206978 111242 17.52      31.1          8.34
# 2  test 198147 127912  4.15       4.3         13.62

# NOW
#   set   trees  rstd   error    std eta   max_depth min_child_weight lambda alpha
#   1 valid    57 5409. 221999. 80913. 0.05  3         10               20     10
# Model performance Nanoflagellates:
#   set   RMSE    MAE    R2 R2_correl R2_correl_log
# 1 learn 204436 101941  25.4    41.963        13.148
# 2  test 173239 121418 -10.8     0.396         0.158

nano_log1p_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "log_Nanoflagellates", predictor_vars = predictor_vars)
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid    85 0.0401  2.62 0.432 0.1   2         10               20     10
# Model performance:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 2.22 1.33 30.7     42.08         36.54
# 2  test 3.10 1.76  4.0      4.97          4.59

# NOW
#   set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   265 0.0471  2.93 0.608 0.05  2         10               20     10
# Model performance log_Nanoflagellates:
#   set RMSE  MAE    R2 R2_correl R2_correl_log
# 1 learn 2.35 1.45  39.2     47.75         43.82
# 2  test 1.85 1.34 -21.1      7.52          3.53

dino_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "Dinoflagellates", predictor_vars = predictor_vars)
# Negative R2
# NOW
#   set   trees  rstd  error    std eta   max_depth min_child_weight lambda alpha
#   1 valid    73 1507. 75183. 32494. 0.05  2         20               20     5
# Model performance Dinoflagellates:
#   set  RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 74894 39605 18.4     25.72         27.06
# 2  test 62495 42699  9.5      9.83          4.79

dino_log1p_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "log_Dinoflagellates", predictor_vars = predictor_vars)
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   200 0.0214  1.63 0.248 0.1   2         20               20     10
# Model performance:
#   set RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn 1.27 0.926 53.8      58.6          50.6
# 2  test 1.44 1.055 21.6      29.5          30.6

# NOW
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   298 0.0279  1.49 0.224 0.05  3         10               20     5
# Model performance log_Dinoflagellates:
#   set RMSE   MAE   R2 R2_correl R2_correl_log
# 1 learn  1.0 0.722 66.6      71.5          62.1
# 2  test  1.9 1.357 21.5      22.0          15.2

diatoms_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "Diatoms", predictor_vars = predictor_vars)
# set   trees  rstd   error     std eta   max_depth min_child_weight lambda alpha
#   1 valid    23 4162. 327465. 115691. 0.1   2         20               20     10
# Model performance:
#   set   RMSE    MAE    R2 R2_correl R2_correl_log
# 1 learn 327255 165900 14.22     20.48          21.3
# 2  test 235223 126687  2.08      4.04          13.9

# NOW
# set   trees  rstd   error     std eta   max_depth min_child_weight lambda alpha
# 1 valid    31 2408. 330150. 125130. 0.1   3         20               20     5
# Model performance Diatoms:
#   set   RMSE    MAE    R2 R2_correl R2_correl_log
# 1 learn 313332 153126  25.4    36.007         17.74
# 2  test 196388 125174 -19.9     0.431          3.25

diatoms_log1p_results <- process_diversity_index(data = phyto_functional_groups_merged, index = "log_Diatoms", predictor_vars = predictor_vars)
#   set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   200 0.0342  2.21 0.107 0.1   2         10               10     5
# Model performance:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 1.50 1.18 62.0      67.7          65.7
# 2  test 2.11 1.67 18.2      19.5          17.6

#   set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid    94 0.0387  2.11 0.130 0.1   3         20               10     5
# Model performance log_Diatoms:
#   set RMSE  MAE    R2 R2_correl R2_correl_log
# 1 learn 1.52 1.21 58.23     63.56         60.84
# 2  test 2.63 2.10 -9.12      3.36          3.22


##############
# DIVERSITY INDEX FOR SURFACE
##############

# SPECIES

species_surf_results_shannon <- process_diversity_index(phyto_surf_species, "Shannon", predictor_vars = predictor_vars)
# negative R2
# Now still negative

species_surf_results_richness <- process_diversity_index(phyto_surf_species, "Richness", predictor_vars)
# set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   200 0.0810  7.59 0.657 0.1   2         20               20     10
# Model performance:
#   set RMSE  MAE    R2 R2_correl R2_correl_log
# 1 learn 5.36 4.25  64.2      68.1          61.9
# 2  test 6.42 5.15 -11.7      22.9          25.3
# overfitting right there !

# NOW
#   set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
#   1 valid   234 0.190  7.10 0.497 0.1   3         10               20     10
# Model performance Richness:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 3.49 2.69 82.7      85.7          80.9
# 2  test 8.14 6.56 15.8      19.4          21.9
# still overfitting

species_surf_results_simpson <- process_diversity_index(phyto_surf_species, "Simpson", predictor_vars)
# negative R2
# NOW same

species_surf_results_eveness <- process_diversity_index(phyto_surf_species, "Evenness", predictor_vars)
# negative R2
# NOW same

# GENUS
genus_surf_results_shannon <- process_diversity_index(phyto_surf_genus, "Shannon", predictor_vars = predictor_vars)
# negative R2
# NOW same

genus_surf_results_richness <- process_diversity_index(phyto_surf_genus, "Richness", predictor_vars)
#   set   trees  rstd error   std eta   max_depth min_child_weight lambda alpha
# 1 valid   197 0.104  6.61 0.444 0.1   2         10               10     5
# Model performance:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 4.26 3.36 68.1      72.5          68.4
# 2  test 5.78 4.58 13.2      21.4          22.4

# NOW
#   set   trees   rstd error   std eta   max_depth min_child_weight lambda alpha
#  1 valid   271 0.0809  6.14 0.380 0.05  3         20               10     5
# Model performance Richness:
#   set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 3.83 3.05 70.3      74.8          71.2
# 2  test 7.19 5.53 23.2      23.4          28.5

genus_surf_results_simpson <- process_diversity_index(phyto_surf_genus, "Simpson", predictor_vars)
#   set   trees    rstd error    std eta   max_depth min_child_weight lambda alpha
#  1 valid   200 0.00157 0.202 0.0140 0.1   2         20               20     5
# Model performance:
#   set  RMSE   MAE    R2 R2_correl R2_correl_log
# 1 learn 0.186 0.149 16.40     24.16          24.4
# 2  test 0.172 0.138  5.51      5.83           6.1

# NOW worse

genus_surf_results_eveness <- process_diversity_index(phyto_surf_genus, "Evenness", predictor_vars)
# bad
# Still bad




#### TWEAKS

# Only use the predictors that have a gain > 0.1
pred_selection <- shannon_results$importance %>%
  filter(Gain_mean > 0.1)
predictor_vars_selected <- as.character(unique(pred_selection$Feature))
# "surface_sal", "o2", "ph", "mixed_layer_thickness"

shannon_results_reduced <- process_diversity_index(zoo_merged, "Shannon", predictor_vars = predictor_vars_selected)
# previous results with all variables
#  set  RMSE   MAE   R2 R2_correl R2_correl_log
#1 learn 0.261 0.200 56.8      61.5          60.3
#2  test 0.317 0.246 23.4      26.1          23.6

# now with selected variables
# Best hyperparameters: eta = 0.05 max_depth = 3 min_child_weight = 5 lambda = 10 alpha = 0
#  set  RMSE   MAE   R2 R2_correl R2_correl_log
#1 learn 0.277 0.214 51.3      56.2          55.7
#2  test 0.323 0.255 20.4      22.4          20.8

# try with richness
pred_selection <- richness_results$importance %>%
  filter(Gain_mean > 0.075)
predictor_vars_selected <- as.character(unique(pred_selection$Feature))
# "mixed_layer_thickness", "ph", "surface_sal"

# results on all variables
#Best hyperparameters: eta = 0.05 max_depth = 3 min_child_weight = 5 lambda = 1 alpha = 1
#  set RMSE  MAE   R2 R2_correl R2_correl_log
#1 learn 4.22 3.28 76.5      79.2          76.5
#2  test 6.21 4.73 40.5      42.1          43.7

richness_results_reduced <- process_diversity_index(zoo_merged, "Richness", predictor_vars = predictor_vars_selected)
#Best hyperparameters: eta = 0.05 max_depth = 2 min_child_weight = 5 lambda = 10 alpha = 0
#  set RMSE  MAE   R2 R2_correl R2_correl_log
#1 learn 6.25 4.93 48.4      49.6          49.6
#2  test 6.65 5.13 31.6      32.0          34.8

# trial with top 5
pred_selection <- richness_results$importance[1:5,]
predictor_vars_selected <- as.character(unique(pred_selection$Feature))
richness_results_reduced <- process_diversity_index(zoo_merged, "Richness", predictor_vars = predictor_vars_selected)
#     set RMSE  MAE   R2 R2_correl R2_correl_log
# 1 learn 5.30 4.15 62.8      65.0          62.8
# 2  test 6.65 5.18 31.7      32.6          34.2


# ------------------------------------------
# 4. Classification ----
# ------------------------------------------

# Function to create diversity categories
create_diversity_categories <- function(data, index, train_indices) {
  values <- data[[index]]

  # Create categories based on median (low vs high)
  median_val <- median(values[train_indices], na.rm = TRUE)

  if (index == "mean_major_cop") {median_val = median(values[train_indices], na.rm = TRUE)}
  # true median of whole dataset at 0.91 mm
  # so it's close to the 1mm that makes more ecological sense

  # apply to all data: test, train and valid
  categories <- ifelse(values <= median_val, "Low", "High")
  categories <- factor(categories, levels = c("Low", "High"))

  # Print category distribution
  cat("\nCategory distribution for", index, ":\n")
  print(table(categories))
  cat("\nMedian value (from training set) for", index, ": ", median_val, "\n")
  return(list(categories = categories, median_val = median_val))  # Return both!
}

# Classification version of process_diversity_index
process_diversity_classif <- function(data, index, predictor_vars, best_params = NULL) {
  cat("\nProcessing", index, "classification...\n")
  complete_data <- data %>%
    dplyr::select(all_of(c(predictor_vars, index, "date", "transect", "station", "season"))) %>%
    na.omit()
  station_season <- complete_data %>% select(station, transect, season) # save for later plotting

  # split into learn (80%), valid (10%), test (10%)
  set.seed(1)

  # create a year_season column for B and D
  bd_assignment <- complete_data %>%
    filter(transect %in% c("B", "D")) %>%
    distinct(year_season = paste0(year(date), "_", season)) %>%
    mutate(set = sample(c("learn", "valid", "test"), n(), replace = TRUE,
                        prob = c(0.8, 0.1, 0.1)))

  # check distribution for B and D transects
  cat("Distribution for B and D transects bundles:\n")
  count(bd_assignment, set) %>%
    pivot_wider(names_from = set, values_from = n, values_fill = 0) %>%
    mutate(`% valid` = valid/(learn+valid+test)*100,
           `% test` = test/(learn+valid+test)*100) %>%
    print(width = Inf)

  # assign to all transects
  complete_data <- complete_data %>%
    mutate(year_season = paste0(year(date), "_", season)) %>%
    left_join(bd_assignment, by = "year_season") %>%
    mutate(set = if_else(transect %in% c("B", "D"), set,
                         sample(c("learn", "valid", "test"), n(), replace = TRUE,
                                prob = c(0.8, 0.1, 0.1)))) %>%
    select(-c("date":"year_season"))

  # Verify distribution for whole dataset
  cat("Distribution for whole dataset:\n")
  count(complete_data, set) %>%
    pivot_wider(names_from = set, values_from = n, values_fill = 0) %>%
    mutate(`% valid` = valid/(learn+valid+test)*100,
           `% test` = test/(learn+valid+test)*100) %>%
    print(width = Inf)

  # Get training indices and create categories using ONLY training set median
  train_idx <- which(complete_data$set == "learn")
  result <- create_diversity_categories(complete_data, index, train_idx)
  complete_data$diversity_class <- result$categories
  median_val <- result$median_val  # store for plotting

  # check class distribution by set
  cat("\nClass distribution by set:\n")
  print(table(complete_data$set, complete_data$diversity_class))

  # plot distribution
  plot_distribution <- complete_data %>%
    ggplot(aes(x = .data[[index]], fill = diversity_class)) +
    geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
    geom_vline(xintercept = median_val,
               linetype = "dashed", color = "red", size = 1) +
    facet_wrap(~ set) +
    scale_fill_manual(values = c("Low" = "#E41A1C", "High" = "#377EB8")) +
    labs(title = paste(index, "- Class Distribution"),
         x = index, y = "Count", fill = "Class") +
    theme_bw()
  print(plot_distribution)

  # Prepare matrices (convert factor to numeric for xgboost: 0, 1, 2)
  X <- complete_data %>% select(all_of(predictor_vars)) %>% as.matrix()
  y <- as.numeric(complete_data$diversity_class) - 1  # XGBoost needs 0-indexed classes
  valid_idx <- which(complete_data$set == "valid")
  Xl <- X[train_idx,]
  yl <- y[train_idx]
  Xv <- X[valid_idx,]
  yv <- y[valid_idx]

  # Define grid of hyperparameters
  grid <- crossing(
    eta = c(0.05, 0.1),
    max_depth = c(2, 3),
    min_child_weight = c(10, 15),
    lambda = c(10, 20),
    alpha = c(5, 10)
  )

  # Run grid search with multiclass objective
  grid_results <- xgb_grid(grid,
                           data = Xl,
                           label = yl,
                           nrounds = 500,
                           objective = "multi:softprob",  # multiclass classification
                           num_class = 2,  # low, high
                           eval_metric = "mlogloss"  # multiclass log loss
  )
  # multiclass logarithmic loss (also called cross-entropy loss). It's the standard evaluation metric for multiclass classification problems.
  # It measures how well your predicted probabilities match the actual classes. Lower values are better (0 is perfect)
  # Plot CV results
  p_eval <- plot(grid_results, rstd = TRUE)
  print(p_eval)

  # If no params provided, return CV results
  if (is.null(best_params)) {
    valid_results <- grid_results[grid_results$set == "valid", ]
    best_params <- valid_results[which.min(valid_results$error), ]
  }
  cat("\nUsing hyperparameters:\n")
  print(best_params)

  # Train final model with selected parameters
  model <- xgb_r(
    data = Xl,
    label = yl,
    objective = "multi:softprob",
    num_class = 2,
    repet = 10,
    eta = as.numeric(as.character(best_params$eta)),
    max_depth = as.numeric(as.character(best_params$max_depth)),
    min_child_weight = as.numeric(as.character(best_params$min_child_weight)),
    lambda = as.numeric(as.character(best_params$lambda)),
    alpha = as.numeric(as.character(best_params$alpha)),
    nrounds = as.numeric(as.character(best_params$trees))
  )

  # make predictions
  pred_probs <- predict(model, newdata = X)  # predictions for high class
  pred_matrix <- matrix(pred_probs, ncol = 2, byrow = TRUE) # take only the high predictions. the low = 1-high
  pred_probs <- pred_matrix[, 2]
  pred_class <- ifelse(pred_probs > 0.5, 1, 0)  # get predicted class (0, 1)

  # add to data
  complete_data$pred_class <- factor(pred_class, levels = 0:1, labels = c("Low", "High"))
  complete_data$prob_high <- pred_probs
  complete_data$prob_low <- 1 - pred_probs

  # Plot predictions by station/season
  complete_data <- bind_cols(complete_data, station_season)

  # evaluate classification performance
  metrics_list <- list()
  for (set_name in c("learn", "valid", "test")) {
    set_data <- complete_data %>% filter(set == set_name) # get the learn or test data
    # compute accuracy = How often am I right overall?
    accuracy <- mean(set_data$diversity_class == set_data$pred_class)
    cat("Accuracy:", round(accuracy, 3), "\n")

    # Confusion matrix of observed VS predicted data
    cat("Confusion matrix:")
    cm <- table(Observed = set_data$diversity_class, Predicted = set_data$pred_class)
    print(cm)

    # Per-class metrics
    cat("\nPer-class metrics:\n")
    for (class in c("Low", "High")) {
      true_pos <- cm[class, class]
      false_pos <- sum(cm[, class]) - true_pos
      false_neg <- sum(cm[class, ]) - true_pos

      precision <- true_pos / (true_pos + false_pos) # when I predict high, how often am I right?
      recall <- true_pos / (true_pos + false_neg) # of all the actual high cases, how many did I catch?
      f1 <- 2 * (precision * recall) / (precision + recall) # balanced score between being right and being complete

      cat(sprintf("%s - Precision: %.3f, Recall: %.3f, F1: %.3f\n",
                  class, precision, recall, f1))

      # save the values
      metrics_list[[paste(set_name, class, sep = "_")]] <- data.frame(
        set = set_name,
        class = class,
        precision = precision,
        accuracy = accuracy,
        recall = recall,
        f1 = f1)
    }
  }
  # combine all the metrics in one table
  metrics_df <- bind_rows(metrics_list)
  print(metrics_df)

  metrics_plot_data <- metrics_df %>%
    pivot_longer(cols = c(precision, recall, f1, accuracy), names_to = "metric", values_to = "value") %>%
    mutate(set = factor(set, levels = c("learn", "valid", "test")),
           class = factor(class, levels = c("Low", "High")))


  metrics_plot <- ggplot(data = metrics_plot_data, aes(x = class, y = value, fill = set)) +
    geom_col(position = "dodge", alpha = 0.85) +
    geom_text(aes(label = sprintf("%.2f", value)),
              position = position_dodge(width = 0.9),
              vjust = 1.5, size = 3, color = "black") +
    facet_wrap(~ metric) +
    scale_fill_manual(values = c("learn" = "#8DD3C7", "valid" = "#BEBADA", "test" = "#FB8072")) +
    labs(x = "Class", y = "Score", title = index, fill = "Set") +
    ylim(0, 1) +
    theme_bw()
  print(metrics_plot)

  # Plot confusion matrices
  cm_plot_data <- complete_data %>%
    count(set, diversity_class, pred_class) %>%
    group_by(set) %>%
    mutate(percent = n / sum(n) * 100, set = factor(set, levels = c("learn", "valid", "test"))) %>%
    ungroup()

  cm_plot <- ggplot(data = cm_plot_data, aes(x = diversity_class, y = pred_class, fill = percent)) +
    geom_tile() +
    geom_text(aes(label = sprintf("n=%d\n(%.1f%%)", n, percent)),
              color = "black", size = 4) +
    facet_wrap(~ set) +
    labs(x = "Observed Class", y = "Predicted Class",
         title = paste(index, "Binary Classification"),
         fill = "Percent (%)") +
    scale_fill_gradient(low = "#f7fbff", high = "#08519c", limits = c(0, 100)) +
    # scale_fill_gradient(low = "#2c7bb6", high = "#d7191c") +
    #scale_fill_viridis_c() +
    theme_bw() +
    theme(aspect.ratio = 1)
  print(cm_plot)

  plot_class_station <- ggplot(data = complete_data,
                               aes(x = diversity_class, fill = pred_class)) +
    geom_bar(position = "fill") +
    facet_grid(station ~ season) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = "Observed Class", y = "Proportion",
         fill = "Predicted",
         title = paste(index, "- Predictions by Station and Season")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(plot_class_station)

  # True distribution according to stations and seasons
  true_distrib <- complete_data %>%
    mutate(station_label = case_when(
      transect == "DOUARNENEZ" ~ "D1 (Douarnenez)",
      TRUE ~ station
    ),
    station_label = factor(station_label,
                           levels = c("B1", "B2", "B3", "MOLENE", "B4", "B5", "B6", "B7",
                                      "D1 (Douarnenez)", "D1", "D2", "D3", "D4", "D5", "D6"))) %>%
    count(station_label, season, diversity_class) %>%
    ggplot(aes(x = season, y = n, fill = diversity_class)) +
    geom_col(position = "fill") +
    facet_wrap(~ station_label, nrow = 2) +  # 3 rows, automatic columns
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    scale_fill_manual(values = c("Low" = "#E41A1C", "High" = "#377EB8")) +
    labs(x = "Season", y = "Proportion", fill = "True Class",
         title = paste(index, "- True Distribution by Station and Season")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(true_distrib)

  # Check if the model is following the 50%/50% for Low and High
  comparison <- complete_data %>%
    group_by(set) %>%
    summarise(
      observed_high = mean(diversity_class == "High") * 100,
      predicted_high = mean(pred_class == "High") * 100,
      .groups = "drop"
    )
  print(comparison)

  # Get variable importance
  imp <- xgbr.importance(model)
  p_imp <- plot(imp)
  print(p_imp)

  # Partial dependence plots
  p_partial <- partials(model, train = X, n = 6, regression = FALSE)
  print(p_partial)

  # Return results
  return(list(
    model = model,
    eval = grid_results,
    plot_eval = p_eval,
    predictions = complete_data,
    importance = imp,
    plot_importance = p_imp,
    plot_partial = p_partial,
    best_params = best_params,
    metrics_df = metrics_df,
    # plots for results exploration
    comparison = comparison, cm_plot = cm_plot,
    metrics_plot = metrics_plot, true_distrib = true_distrib,
    plot_class_station = plot_class_station
  ))
}

# BIOMASS
biomass_results <- process_diversity_classif(data = biomass_merged, index = "biomass_concentration", predictor_vars = predictor_vars)


# SIZE
# major
size_results <- process_diversity_classif(data = size_merged, index = "mean_major", predictor_vars = predictor_vars)
size_results$metrics_plot

size_results_cop <- process_diversity_classif(data = size_merged, index = "mean_major_cop", predictor_vars = predictor_vars)
size_results_cop$metrics_plot

# minor
minor_results <- process_diversity_classif(data = size_merged, index = "mean_minor", predictor_vars = predictor_vars)
minor_results$metrics_plot

minor_results_cop <- process_diversity_classif(data = size_merged, index = "mean_minor_cop", predictor_vars = predictor_vars)
minor_results_cop$metrics_plot


# BIOVOLUME
biov_results <- process_diversity_classif(data = size_merged, index = "mean_biov", predictor_vars = predictor_vars)
biov_results$metrics_plot
biov_results$plot_importance
biov_results$plot_partial

biov_results_cop <- process_diversity_classif(data = size_merged, index = "mean_biov_cop", predictor_vars = predictor_vars)
biov_results_cop$mean_biov_cop_plot_partial
biov_results_cop$mean_biov_cop_plot_obs_VS_pred


# CONCENTRATION
conc_results_log <- process_diversity_classif(data = conc_merged, index = "log_total_concentration", predictor_vars = predictor_vars)
conc_results_log$cm_plot
conc_results_log$metrics_plot
conc_results_log$plot_class_station
conc_results_log$plot_importance
conc_results_log$plot_partial

conc_results_cop_log <- process_diversity_classif(data = conc_merged, index = "log_cop_concentration", predictor_vars = predictor_vars)
conc_results_cop_log$metrics_plot


# DIVERSITY
shannon_results <- process_diversity_classif(zoo_merged, "Shannon", predictor_vars)
shannon_results$metrics_plot

richness_results <- process_diversity_classif(zoo_merged, "Richness", predictor_vars)
richness_results$metrics_plot

simpson_results <- process_diversity_classif(zoo_merged, "Simpson", predictor_vars)
simpson_results$metrics_plot

evenness_results <- process_diversity_classif(zoo_merged, "Evenness", predictor_vars)
evenness_results$metrics_plot


# PHYTO CONCENTRATION
nano_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "Nanoflagellates", predictor_vars = predictor_vars)
nano_results$metrics_plot

nano_log1p_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "log_Nanoflagellates", predictor_vars = predictor_vars)
nano_log1p_results$metrics_plot

dino_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "Dinoflagellates", predictor_vars = predictor_vars)
dino_results$metrics_plot

dino_log1p_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "log_Dinoflagellates", predictor_vars = predictor_vars)
dino_log1p_results$metrics_plot

diatoms_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "Diatoms", predictor_vars = predictor_vars)
diatoms_results$metrics_plot

diatoms_log1p_results <- process_diversity_classif(data = phyto_functional_groups_merged, index = "log_Diatoms", predictor_vars = predictor_vars)
diatoms_log1p_results$metrics_plot

# PHYTO SURFACE DIVERSITY INDICES
species_surf_results_shannon <- process_diversity_classif(phyto_surf_species, "Shannon", predictor_vars = predictor_vars)
species_surf_results_shannon$metrics_plot

species_surf_results_richness <- process_diversity_classif(phyto_surf_species, "Richness", predictor_vars)
species_surf_results_richness$metrics_plot

species_surf_results_simpson <- process_diversity_classif(phyto_surf_species, "Simpson", predictor_vars)
species_surf_results_simpson$metrics_plot

species_surf_results_eveness <- process_diversity_classif(phyto_surf_species, "Evenness", predictor_vars)
species_surf_results_eveness$metrics_plot

genus_surf_results_shannon <- process_diversity_classif(phyto_surf_genus, "Shannon", predictor_vars = predictor_vars)
genus_surf_results_shannon$metrics_plot

genus_surf_results_richness <- process_diversity_classif(phyto_surf_genus, "Richness", predictor_vars)
genus_surf_results_richness$metrics_plot

genus_surf_results_simpson <- process_diversity_classif(phyto_surf_genus, "Simpson", predictor_vars)
genus_surf_results_simpson$metrics_plot

genus_surf_results_eveness <- process_diversity_classif(phyto_surf_genus, "Evenness", predictor_vars)
genus_surf_results_eveness$metrics_plot
