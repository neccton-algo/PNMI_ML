#
# Compute diversity indices for phytoplankton and
#
# (c) 2025 L Drago, GNU General Public License v3

# ------------------------------------------
# 1. Setup ----
# ------------------------------------------

# Load required packages
library("vegan")       # For diversity indices
library("tidyverse")   # For data manipulation and visualization
library("lubridate")   # For date handling
library("reshape2")    # For data reshaping
library("ggpubr")      # For combining plots
library("ggplot2")     # For advanced plotting
library("RColorBrewer") # For color palettes
library("dplyr")     # For data manipulation
library("patchwork") # For combining plots

# Load abundance table with environmental data
phyto_env_data <- read.csv("data/data_paper_phytoplankton_environment.csv")
taxa_info <- read.csv("data/data_paper_phytoplankton_aphiaID.csv")
output_dir <- "figures/ecology/phyto_diversity_plots"

# ------------------------------------------
# 2.  Prepare the data ----
# ------------------------------------------

# Remove the stages
cols_to_keep <- all_cols[!grepl("cyst|auxospore", all_cols, ignore.case = TRUE)]
phyto_env_data <- phyto_env_data %>% select(all_of(cols_to_keep))

# not removing "Spatulodinium_immature" because there isn't any Spatulodinium
# same goes for chlorophyceae_colonial

# Function to transform phytoplankton data for both taxonomic levels and depths
prepare_phyto_data <- function(data_frame, taxonomic_level, sample_type) {
  # Determine which columns to keep based on sample_type (surface or bottom)
  pattern <- paste0("^", sample_type, "_")
  sample_cols <- grep(pattern, names(data_frame), value = TRUE)

  # Create a subset with metadata and abundance columns with only surface or bottom data
  subset_data <- data_frame %>%
    select(station, transect, date, year, month, julian_day, all_of(sample_cols))

  # Clean column names to extract taxa names by removing "surface" or "bottom"
  for(i in seq_along(sample_cols)) {
    names(subset_data)[6 + i] <- sub(pattern, "", sample_cols[i])
  }

  # If genus level is requested, aggregate by genus
  if(taxonomic_level == "genus") {
    # Create lookup table using taxa_info and keep only the elements that have a genus
    genus_lookup <- taxa_info %>%
      select(taxon, genus) %>%
      distinct() %>%
      filter(!is.na(genus))

    # Get all taxa columns (excluding metadata)
    taxa_cols <- setdiff(colnames(subset_data), c("station", "transect", "date", "year", "month", "julian_day"))

    # Create a new data frame for genus-level data
    genus_data <- subset_data %>%
      select(station, transect, date, year, month, julian_day)

    # Group abundance by genus
    for(genus_name in unique(genus_lookup$genus)) {
      # Find all taxa/species belonging to this genus
      genus_taxa <- genus_lookup %>% filter(genus == genus_name) %>% pull(taxon)
      # Convert spaces to underscores in the taxa names to match column format
      genus_taxa_formatted <- gsub(" ", "_", genus_taxa)
      # Find columns in our dataset that match these taxa
      matching_cols <- intersect(taxa_cols, genus_taxa_formatted)
      # Try to match genus name directly (for columns named with just the genus)
      genus_col <- paste0(genus_name)
      if(genus_col %in% taxa_cols) {
        matching_cols <- c(matching_cols, genus_col)
      }

      # Only proceed if we have matches
      if(length(matching_cols) > 0) {
        # Sum abundances for all species in this genus
        genus_data[[genus_name]] <- rowSums(subset_data[, matching_cols, drop = FALSE], na.rm = TRUE)
      }
    }

    # Replace the data with genus aggregated data
    subset_data <- genus_data
  } else if(taxonomic_level == "species") {
    # Filter to keep only species-level taxa (excluding genus-level taxa)
    species_taxa <- taxa_info %>%
      filter(rank == "species") %>%
      pull(taxon)

    # Convert species names to match column format (with underscores)
    species_taxa_formatted <- gsub(" ", "_", species_taxa)

    # Get all taxa columns (excluding metadata)
    taxa_cols <- setdiff(colnames(subset_data), c("station", "transect", "date", "year", "month", "julian_day"))

    # Get columns that represent species (having an underscore in the name)
    species_cols <- taxa_cols[grep("_", taxa_cols)]

    # Remove columns that are just genus names (without underscores)
    genus_only_cols <- setdiff(taxa_cols, species_cols)

    # Get a list of valid genera from taxa_info
    valid_genera <- taxa_info %>%
      filter(rank == "genus") %>%
      pull(taxon)

    # Convert genera names to match column format
    valid_genera_formatted <- gsub(" ", "_", valid_genera)

    # Find columns that match genus names exactly (to exclude them)
    genus_match_cols <- intersect(taxa_cols, valid_genera_formatted)

    # Subset data to keep only species-level columns (excluding genus-level columns)
    cols_to_keep <- c("station", "transect", "date", "year", "month", "julian_day", setdiff(species_cols, genus_match_cols))
    subset_data <- subset_data %>% select(all_of(cols_to_keep))
  }

  # Add information about sample type and taxonomic level
  subset_data$depth <- sample_type
  subset_data$taxonomic_level <- taxonomic_level

  return(subset_data)
}


# Prepare all four datasets
surface_species <- prepare_phyto_data(phyto_env_data, "species", "surface") %>% distinct()
bottom_species <- prepare_phyto_data(phyto_env_data, "species", "bottom") %>% distinct()
surface_genus <- prepare_phyto_data(phyto_env_data, "genus", "surface") %>% distinct()
bottom_genus <- prepare_phyto_data(phyto_env_data, "genus", "bottom") %>% distinct()


# ------------------------------------------
# 3. Compute Diversity Indices ----
# ------------------------------------------

# Function to compute diversity indices for phytoplankton data
compute_phyto_diversity <- function(abundance_data, group_cols = c("transect", "station", "date", "depth", "taxonomic_level")) {
  # Check if all required grouping columns are present
  missing_cols <- base::setdiff(group_cols, colnames(abundance_data))
  if(length(missing_cols) > 0) {
    warning(paste("Missing grouping columns:", paste(missing_cols, collapse = ", ")))
    group_cols <- intersect(group_cols, colnames(abundance_data))
  }

  # Identify metadata columns vs abundance columns
  meta_cols <- c("station", "transect", "date", "year", "month", "julian_day", "depth", "taxonomic_level")
  available_meta_cols <- intersect(meta_cols, colnames(abundance_data))
  abundance_cols <- setdiff(colnames(abundance_data), available_meta_cols)

  # Check if we have abundance columns to work with
  if(length(abundance_cols) == 0) {stop("No abundance columns found in the data")}

  # Group data and calculate diversity indices
  diversity_results <- abundance_data %>%
    group_by(across(all_of(group_cols))) %>%
    do({
      # Extract just the abundance columns for this group
      abundance_matrix <- as.matrix(.[abundance_cols])
      # Replace NAs with zeros
      abundance_matrix[is.na(abundance_matrix)] <- 0
      # Only calculate if we have non-zero data
      if(sum(abundance_matrix) > 0) {
        # Calculate richness (number of species present)
        richness <- specnumber(abundance_matrix)
        # Calculate Shannon diversity index
        shannon <- diversity(abundance_matrix, index = "shannon")
        # Calculate Simpson diversity index
        simpson <- diversity(abundance_matrix, index = "simpson")
        # Calculate Inverse Simpson diversity index
        invsimpson <- diversity(abundance_matrix, index = "invsimpson")
        # Calculate Pielou's evenness (Shannon / log(richness))
        # Avoid division by zero or log(1) = 0 when richness = 1
        evenness <- ifelse(richness > 1, shannon / log(richness), NA)
        # Create data frame with calculated indices
        data.frame(
          Richness = richness,
          Shannon = shannon,
          Simpson = simpson,
          InvSimpson = invsimpson,
          Evenness = evenness,
          TotalAbundance = sum(abundance_matrix, na.rm = TRUE)
        )
      } else {
        # Return NAs if all values are zero
        data.frame(
          Richness = NA,
          Shannon = NA,
          Simpson = NA,
          InvSimpson = NA,
          Evenness = NA,
          TotalAbundance = 0
        )
      }
    }) %>%
    ungroup()

  return(diversity_results)
}

# Calculate diversity indices for all four datasets
surface_species_div <- compute_phyto_diversity(surface_species)
bottom_species_div <- compute_phyto_diversity(bottom_species)
surface_genus_div <- compute_phyto_diversity(surface_genus)
bottom_genus_div <- compute_phyto_diversity(bottom_genus)

# Combine all diversity indices into a single dataset for easier analysis
all_phyto_diversity <- bind_rows(
  surface_species_div,
  bottom_species_div,
  surface_genus_div,
  bottom_genus_div
)

# Check if the indices were calculated correctly
summary(all_phyto_diversity)

# Save the diversity indices to a CSV file
write.csv(all_phyto_diversity, "results/phytoplankton_diversity_indices.csv", row.names = FALSE)


# ------------------------------------------
# 4. Create Temporal Plots ----
# -----------------------------------------

# Function to create separate plots for genus and species with surface/bottom columns
create_taxonomy_plots <- function(data, taxonomy_level) {
  # Calculate yearly statistics
  yearly_stats <- data %>%
    filter(taxonomic_level == taxonomy_level) %>%
    mutate(year = lubridate::year(as.Date(date))) %>%
    group_by(year, transect, depth) %>%
    summarise(across(c(Richness, Shannon, Simpson, Evenness),
                     list(mean = mean, sd = sd), na.rm = TRUE),
              .groups = "drop")

  # Get data for each depth level
  surface_df <- filter(yearly_stats, depth == "surface")
  bottom_df <- filter(yearly_stats, depth == "bottom")

  # Calculate y-axis limits for each metric to ensure consistent scales
  get_y_limits <- function(metric) {
    combined_data <- bind_rows(surface_df, bottom_df)
    mean_col <- paste0(metric, "_mean")
    sd_col <- paste0(metric, "_sd")

    # Calculate minimum and maximum including error bars
    min_val <- min(combined_data[[mean_col]] - combined_data[[sd_col]], na.rm = TRUE)
    max_val <- max(combined_data[[mean_col]] + combined_data[[sd_col]], na.rm = TRUE)

    # Add a small buffer
    buffer <- (max_val - min_val) * 0.05
    return(c(max(0, min_val - buffer), max_val + buffer))
  }

  # Get limits for each metric
  richness_limits <- get_y_limits("Richness")
  shannon_limits <- get_y_limits("Shannon")
  simpson_limits <- get_y_limits("Simpson")
  evenness_limits <- get_y_limits("Evenness")

  # Function to create individual plots
  create_plot <- function(df, metric, title, y_limits, show_x = FALSE) {
    p <- ggplot(df, aes(x = year, y = .data[[paste0(metric, "_mean")]], color = transect)) +
      geom_line() +
      geom_point() +
      geom_errorbar(aes(ymin = .data[[paste0(metric, "_mean")]] - .data[[paste0(metric, "_sd")]],
                        ymax = .data[[paste0(metric, "_mean")]] + .data[[paste0(metric, "_sd")]]),
                    width = 0.3, alpha = 0.7) +
      scale_color_brewer(palette = "Set1") +
      scale_x_continuous(breaks = seq(2010, 2022, by = 5)) +
      coord_cartesian(ylim = y_limits) +
      labs(title = title) +
      theme_light() +
      theme(panel.grid.minor = element_blank(),
            axis.title.y = element_blank(),
            plot.title = element_text(size = 12, hjust = 0.5),
            legend.position = "none")

    if(show_x) p <- p + labs(x = "Year") else p <- p + theme(axis.title.x = element_blank())

    return(p)
  }

  # Create all plots with consistent y-axis limits
  # Row 1: Species richness
  surf1 <- create_plot(surface_df, "Richness", "Species richness", richness_limits)
  bott1 <- create_plot(bottom_df, "Richness", "Species richness", richness_limits)

  # Row 2: Shannon
  surf2 <- create_plot(surface_df, "Shannon", "Shannon", shannon_limits)
  bott2 <- create_plot(bottom_df, "Shannon", "Shannon", shannon_limits)

  # Row 3: Simpson
  surf3 <- create_plot(surface_df, "Simpson", "Simpson", simpson_limits)
  bott3 <- create_plot(bottom_df, "Simpson", "Simpson", simpson_limits)

  # Row 4: Evenness (with x-axis labels)
  surf4 <- create_plot(surface_df, "Evenness", "Evenness", evenness_limits, TRUE)
  bott4 <- create_plot(bottom_df, "Evenness", "Evenness", evenness_limits, TRUE)

  # Create column headers
  surface_header <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "Surface", size = 5, fontface = "bold") +
    theme_void()

  bottom_header <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "Bottom", size = 5, fontface = "bold") +
    theme_void()

  # Combine all plots
  combined <- (surface_header + bottom_header) /
    (surf1 + bott1) /
    (surf2 + bott2) /
    (surf3 + bott3) /
    (surf4 + bott4) +
    plot_layout(heights = c(0.1, 1, 1, 1, 1))

  # Add common legend at the bottom
  combined_with_legend <- combined +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom",
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 9))

  # Add overall title
  final_plot <- combined_with_legend +
    plot_annotation(
      title = paste0("Temporal trends in phytoplankton diversity indexes - ",
                     taxonomy_level, " level (mean, sd values)"),
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
    )

  # Save plot
  ggsave(paste0("figures/ecology/phyto_diversity_plots/phytoplankton_diversity_", tolower(taxonomy_level), ".pdf"),
         final_plot, width = 10, height = 16)

  return(final_plot)
}

# Create separate plots for genus and species
genus_plot <- create_taxonomy_plots(all_phyto_diversity, "genus")
species_plot <- create_taxonomy_plots(all_phyto_diversity, "species")

# ------------------------------------------
# 5. Seasonal patterns ----
# -----------------------------------------

analyze_seasonal_patterns <- function(data, indices = c("Richness", "Shannon", "Simpson", "Evenness"),
                                      level,
                                      output_dir = NULL) {
  # Prepare data - filter for specific taxonomic level only
  data <- data %>%
    filter(taxonomic_level == level) %>%
    mutate(month_name = factor(month.abb[month(as.Date(date))], levels = month.abb),
           # Ensure depth factor is ordered with surface first
           depth = factor(depth, levels = c("surface", "bottom")))

  # Create plots for each index
  plots <- lapply(indices, function(idx) {
    # Split data by depth for separate plots
    surface_data <- data %>% filter(depth == "surface")
    bottom_data <- data %>% filter(depth == "bottom")

    # Create plot for surface data
    p_surface <- ggplot(surface_data, aes(x = month_name, y = .data[[idx]], fill = transect)) +
      geom_boxplot(alpha = 0.7) +
      geom_point(aes(color = transect), position = position_jitterdodge(), alpha = 0.7) +
      scale_color_brewer(palette = "Set1") +
      scale_fill_brewer(palette = "Set1") +
      # Remove facet_grid as we're already filtering by taxonomic level
      labs(title = paste("Surface -", idx), y = idx) +
      theme_light() +
      theme(panel.grid.minor = element_blank(),
            axis.title.x = element_blank(),
            legend.position = "none")

    # Create plot for bottom data
    p_bottom <- ggplot(bottom_data, aes(x = month_name, y = .data[[idx]], fill = transect)) +
      geom_boxplot(alpha = 0.7) +
      geom_point(aes(color = transect), position = position_jitterdodge(), alpha = 0.7) +
      scale_color_brewer(palette = "Set1") +
      scale_fill_brewer(palette = "Set1") +
      # Remove facet_grid as we're already filtering by taxonomic level
      labs(x = "Month", title = paste("Bottom -", idx), y = idx) +
      theme_light() +
      theme(panel.grid.minor = element_blank(),
            legend.position = "none")

    # Combine surface and bottom plots
    combined_plot <- p_surface / p_bottom +
      plot_layout(guides = "collect") +
      plot_annotation(title = paste("Seasonal Pattern in", idx))

    return(combined_plot)
  })

  # Combine plots
  combined <- wrap_plots(plots, ncol = 2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  # Add overall title with taxonomic level
  combined <- combined +
    plot_annotation(title = paste0("Seasonal Patterns in Phytoplankton Diversity (", toupper(substr(level, 1, 1)),
                                   substr(level, 2, nchar(level)), " level)"),
                    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5)))

  # Save if directory specified
  if(!is.null(output_dir)) {
    if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    filename <- file.path(output_dir, paste0("seasonal_patterns_", level, ".pdf"))
    ggsave(filename, combined, width = 14, height = 12)
    cat("File saved:", filename, "\n")
  }

  return(list(individual = plots, combined = combined))
}

seasonal_plots_species <- analyze_seasonal_patterns(all_phyto_diversity, output_dir = "figures/ecology/phyto_diversity_plots/seasonal_trends", level = "species")
seasonal_plots_genus <- analyze_seasonal_patterns(all_phyto_diversity, output_dir = "figures/ecology/phyto_diversity_plots/seasonal_trends", level = "genus")
# Can't really read a lot.
# Too much info


# ------------------------------------------
# 6. Look at the trends of mean and sd values of indices in the transects ----
# ------------------------------------------

# Calculate yearly summary statistics
summarize_diversity <- function(data) {
  data %>%
    mutate(year = lubridate::year(date)) %>%
    group_by(transect, year, taxonomic_level, depth) %>%
    summarise(across(c(Richness, Shannon, Simpson, Evenness),
                     list(mean = mean, sd = sd),
                     na.rm = TRUE,
                     .names = "{.fn}_{.col}"),
              n = n(),
              .groups = "drop")
}

# Plot yearly diversity trends
plot_diversity_trends <- function(summary_data, facet_var = "depth", level, output_dir = NULL) {
  summary_data <- summary_data %>%  filter(taxonomic_level == level)
  # Define indices and their labels
  indices <- c("mean_Richness", "mean_Shannon", "mean_Simpson", "mean_Evenness")
  labels <- c("Species Richness", "Shannon Diversity", "Simpson Diversity", "Evenness")
  names(labels) <- indices

  # Create plots for each index
  plots <- lapply(seq_along(indices), function(i) {
    idx <- indices[i]
    sd_idx <- gsub("mean_", "sd_", idx)

    ggplot(summary_data, aes(x = year, y = .data[[idx]], color = transect,
                             group = interaction(transect, .data[[facet_var]]))) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2) +
      geom_errorbar(aes(ymin = .data[[idx]] - .data[[sd_idx]],
                        ymax = .data[[idx]] + .data[[sd_idx]]),
                    width = 0.2, alpha = 0.7) +
      facet_wrap(as.formula(paste("~", facet_var)), scales = "free_y") +
      scale_color_brewer(palette = "Set1") +
      scale_x_continuous(breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1)) +
      labs(title = labels[i], x = "Year", y = labels[i]) +
      theme_light() +
      theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid.minor = element_blank())
  })

  # Combine plots
  combined <- ggarrange(plotlist = plots, common.legend = TRUE,
                        legend = "right", ncol = 2, nrow = 2) %>%
    annotate_figure(top = text_grob("Temporal trends in phytoplankton diversity indices",
                                    face = "bold", size = 14))

  # Save if directory provided
  if(!is.null(output_dir)) {
    if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    ggsave(file.path(paste0(output_dir, "yearly_diversity_trends_", level, ".pdf")),
           combined, width = 12, height = 10)
  }

  return(list(individual = plots, combined = combined))
}

phyto_summary <- summarize_diversity(all_phyto_diversity)
plot_diversity_trends(phyto_summary, facet_var = "depth", level = "species",
                      output_dir = "figures/ecology/phyto_diversity_plots/")
plot_diversity_trends(phyto_summary, facet_var = "depth", level = "genus",
                      output_dir = "figures/ecology/phyto_diversity_plots/")


# Test on transect B because the species richness looks low
# Filter B transect data
b_data <- surface_species %>%
  filter(transect == "B") %>%
  # Count present species (non-NA and positive values)
  rowwise() %>%
  mutate(species_count = sum(c_across(-c(station, transect, date, year, month,
                                         julian_day, depth, taxonomic_level)) > 0,
                             na.rm = TRUE))

# Calculate stats by year
year_stats <- b_data %>%
  group_by(year) %>%
  summarise(
    result = paste(round(mean(species_count), 1), "±",
                   round(sd(species_count), 1)),
    n = n()
  )

year_stats

