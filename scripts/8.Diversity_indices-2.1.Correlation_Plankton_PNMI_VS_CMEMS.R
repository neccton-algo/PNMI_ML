#
# Exploration between PNMI plankton diversity and CMEMS outputs
#
# (c) 2025 L Drago, GNU General Public License v3


# ------------------------------------------
# 1. Setup ----
# ------------------------------------------
library("tidyverse")
library("gridExtra")
# correlation
library("corrplot")
# models
library("caret")
library("randomForest")

# ------------------------------------------
# 2. Load and prepare data ----
# ------------------------------------------

# PNMI diversity indices
zoo_diversity <- data.table::fread("results/zooplankton_diversity_indices.csv")
phyto_diversity <- data.table::fread("results/phytoplankton_diversity_indices.csv")
CMEMS_data <- data.table::fread("data/cmems/cmems_combined_data.csv")

# Merge datasets by date and station
zoo_merged <- merge(CMEMS_data, zoo_diversity, by = c("date", "station"), all = FALSE)
phyto_merged <- merge(CMEMS_data, phyto_diversity, by = c("date", "station"), all = FALSE)

# Check how many matches we got
cat("CMEMS records:", nrow(CMEMS_data), "\n")
cat("Zooplankton diversity records:", nrow(zoo_diversity), "\n")
cat("Phytoplankton diversity records:", nrow(phyto_diversity), "\n")
cat("Matched records for zooplankton:", nrow(zoo_merged), "\n")
cat("Matched records for phytoplankton:", nrow(phyto_merged), "\n")

# ------------------------------------------
# 3. First look at correlations zoo diversity and CMEMS
# ------------------------------------------

# For zooplankton
# Select CMEMS variables that might influence plankton diversity
potential_predictors <- c("surface_temp", "surface_sal", "mixed_layer_thickness",
                          "po4", "si", "no3", "nh4", "chl", "o2", "dissic", "ph")

# Create correlation matrix with diversity indices
zoo_cor_data <- zoo_merged %>%
  select(all_of(potential_predictors), Richness, Shannon, Simpson, InvSimpson, Evenness)
zoo_cor <- cor(zoo_cor_data, use = "pairwise.complete.obs")

# Similar analysis for phytoplankton
phyto_cor_data <- phyto_merged %>%
  filter(taxonomic_level == "species", depth == "surface") %>%
  select(all_of(potential_predictors), Richness, Shannon, Simpson, InvSimpson, Evenness)
phyto_cor <- cor(phyto_cor_data, use = "pairwise.complete.obs")

# Set up the plotting layout
par(mfrow = c(1, 2))
corrplot(zoo_cor, method = "circle", tl.cex = 0.7)
title("Zooplankton", line = 1)
corrplot(phyto_cor, method = "circle", tl.cex = 0.7)
title("Phytoplankton (surface species)", line = 1)
par(mfrow = c(1, 1)) # reset plotting layout

# Make a corrplot containing phyto and zoo diversity
zoo_subset <- zoo_merged %>% mutate(date = as.Date(date)) %>%
  select(date, station, all_of(potential_predictors),
         zoo_Shannon = Shannon, zoo_Simpson = Simpson,
         zoo_Richness = Richness, zoo_Evenness = Evenness)
phyto_subset <- phyto_merged %>% mutate(date = as.Date(date)) %>%
  filter(taxonomic_level == "species", depth == "surface") %>%
  select(date, station, phyto_Shannon = Shannon, phyto_Simpson = Simpson,
         phyto_Richness = Richness, phyto_Evenness = Evenness)
combined <- inner_join(zoo_subset, phyto_subset, by = c("date", "station"))

# Define order for variables (CMEMS variables, then zoo, then phyto)
custom_order <- c(
  potential_predictors,
  "zoo_Richness", "zoo_Shannon", "zoo_Simpson", "zoo_Evenness",
  "phyto_Richness", "phyto_Shannon", "phyto_Simpson", "phyto_Evenness"
)

cor_vars <- combined %>% select(all_of(custom_order))
combined_cor <- cor(cor_vars, use = "pairwise.complete.obs")
corrplot(combined_cor, method = "circle",  tl.col = "red", tl.cex = 0.7,
         type = "lower", diag = FALSE)
pdf("figures/ecology/diversity_VS_CMEMS/combined_correlations_ordered.pdf", width = 10, height = 10)
corrplot(combined_cor, method = "circle",  tl.col = "red", tl.cex = 0.7, type = "lower", diag = FALSE)
dev.off()


