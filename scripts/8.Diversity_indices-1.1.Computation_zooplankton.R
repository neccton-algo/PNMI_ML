#
# Compute diversity indices for zooplankton and explore the results
#
# (c) 2025 L Drago, GNU General Public License v3

# ------------------------------------------
# 1. Setup ----
# ------------------------------------------

# Load required packages
library("vegan")       # diversity indices
library("tidyverse")   # data manipulation and visualization
library("lubridate")   # date handling
library("reshape2")    # data reshaping
library("ggpubr")      # combining plots
library("ggplot2")     # advanced plotting
library("RColorBrewer") # color palettes
library("dplyr")     # data manipulation
library("patchwork") # combining plots

source("scripts/0.setup.R")

# Load zooplankton morphological data
load("data/1.data-3.ecotaxa_living.RData")
# and abundance table with environmental data
zoo_env_data <- read.csv("data/data_paper_zooplankton_environment.csv")

# ------------------------------------------
# 2. Compute Taxonomic Diversity Indices ----
# ------------------------------------------

compute_diversity_indices <- function(abundance_data, group_cols = c("transect", "station", "date")) {
  # Extract abundance columns (starting with 'conc_')
  abundance_cols <- grep("^conc_", colnames(abundance_data), value = TRUE)

  # Group data if needed
  if(length(group_cols) > 0 && all(group_cols %in% colnames(abundance_data))) {
    # Create list to store results for each group
    diversity_results <- abundance_data %>%
      group_by(across(all_of(group_cols))) %>%
      do({
        # Extract just the abundance columns for this group
        abundance_matrix <- as.matrix(.[abundance_cols])

        # Replace NAs with zeros
        abundance_matrix[is.na(abundance_matrix)] <- 0

        # Calculate diversity indices
        data.frame(
          # Species richness
          Richness = specnumber(abundance_matrix),
          # Shannon diversity
          Shannon = vegan::diversity(abundance_matrix, index = "shannon"),
          # Simpson diversity
          Simpson = vegan::diversity(abundance_matrix, index = "simpson"),
          # Inverse Simpson
          InvSimpson = vegan::diversity(abundance_matrix, index = "invsimpson"),
          # Pielou's evenness
          Evenness = vegan::diversity(abundance_matrix, index = "shannon") / log(specnumber(abundance_matrix)),
          # Total abundance
          TotalAbundance = sum(abundance_matrix, na.rm = TRUE)
        )
      }) %>%
      ungroup()

    return(diversity_results)
  } else {
    # If grouping columns aren't available, calculate for entire dataset
    abundance_matrix <- as.matrix(abundance_data[abundance_cols])
    abundance_matrix[is.na(abundance_matrix)] <- 0

    # Calculate diversity indices
    div_indices <- data.frame(
      Richness = specnumber(abundance_matrix),
      Shannon = diversity(abundance_matrix, index = "shannon"),
      Simpson = diversity(abundance_matrix, index = "simpson"),
      InvSimpson = diversity(abundance_matrix, index = "invsimpson"),
      Evenness = diversity(abundance_matrix, index = "shannon") / log(specnumber(abundance_matrix)),
      TotalAbundance = sum(abundance_matrix, na.rm = TRUE)
    )

    return(div_indices)
  }
}

# ------------------------------------------
# 3. Create Temporal Plots ----
# ------------------------------------------

# Function to create temporal trend plots
plot_temporal_trends <- function(diversity_data,
                                 index_cols = c("Shannon", "Simpson", "Richness", "Evenness", "InvSimpson"),
                                 by_transect = TRUE,
                                 by_station = TRUE,
                                 save_dir = NULL) {

  # Ensure date is properly formatted
  if("date" %in% colnames(diversity_data)) {
    diversity_data$date <- as.Date(diversity_data$date)
  } else if(all(c("year", "month", "julian_day") %in% colnames(diversity_data))) {
    # Create date from year and julian day
    diversity_data$date <- as.Date(paste(diversity_data$year, diversity_data$julian_day), format = "%Y %j")
  } else {
    stop("No date information found in the diversity data")
  }

  # Check which indices are available
  available_indices <- intersect(index_cols, colnames(diversity_data))

  # Check if transect and station are available
  has_transect <- "transect" %in% colnames(diversity_data)
  has_station <- "station" %in% colnames(diversity_data)

  # List to store plots
  plots_list <- list()

  # Create plots for each diversity index
  for(index in available_indices) {
    # Base plot
    p <- ggplot(diversity_data, aes_string(x = "date", y = index)) +
      theme_bw() +
      labs(title = paste("Temporal Trend in", index),
           x = "Date", y = index) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 10),
        legend.position = "bottom"
      )

    # Add points
    if(by_transect && has_transect) {
      p <- p + geom_point(aes(color = transect), size = 2, alpha = 0.7) +
        scale_color_brewer(palette = "Set1")
    } else {
      p <- p + geom_point(size = 2, alpha = 0.7)
    }

    # Add trend lines
    if(by_transect && has_transect) {
      p <- p + geom_smooth(aes(color = transect, group = transect), method = "loess", se = TRUE)
    } else {
      p <- p + geom_smooth(method = "loess", se = TRUE, color = "blue")
    }

    # Add facets by station if requested
    if(by_station && has_station) {
      p <- p + facet_wrap(~station)
    }

    # Store the plot
    plots_list[[index]] <- p

    # Save plot if directory is provided
    if(!is.null(save_dir)) {
      if(!dir.exists(save_dir)) {
        dir.create(save_dir, recursive = TRUE)
      }

      filename <- file.path(save_dir, paste0(index, "_temporal_trend.pdf"))
      ggsave(filename, p, width = 10, height = 7)
    }
  }

  # Create a combined plot with all indices
  if(length(plots_list) > 1) {
    combined_plot <- ggarrange(
      plotlist = plots_list,
      common.legend = TRUE,
      legend = "bottom",
      ncol = 2,
      nrow = ceiling(length(plots_list)/2)
    )

    # title
    combined_plot <- annotate_figure(
      combined_plot,
      top = text_grob("Temporal Trends in Plankton Diversity Indices", face = "bold", size = 16)
    )

    # save combined plot
    if(!is.null(save_dir)) {
      filename <- file.path(save_dir, "combined_temporal_trends.pdf")
      ggsave(filename, combined_plot, width = 12, height = 10)
    }

    # Add to plots list
    plots_list[["combined"]] <- combined_plot
  }

  return(plots_list)
}

# Function to analyze seasonal patterns by month
analyze_seasonal_patterns <- function(diversity_data,
                                      index_cols = c("Shannon", "Simpson", "Richness", "Evenness"),
                                      by_transect = TRUE,
                                      save_dir = NULL) {

  # Ensure date is properly formatted
  if("date" %in% colnames(diversity_data)) {
    diversity_data$date <- as.Date(diversity_data$date)
    # Extract month
    diversity_data$month <- month(diversity_data$date)
  } else if("month" %in% colnames(diversity_data)) {
    # Month column already exists
  } else {
    stop("Cannot determine month information from the data")
  }

  # Add month name for better plotting
  diversity_data$month_name <- factor(month.abb[diversity_data$month],
                                      levels = month.abb)

  # Check which indices are available
  available_indices <- intersect(index_cols, colnames(diversity_data))

  # Check if transect is available
  has_transect <- "transect" %in% colnames(diversity_data)

  # List to store plots
  plots_list <- list()

  # Create boxplots for each diversity index by month
  for(index in available_indices) {
    # Base plot
    p <- ggplot(diversity_data, aes_string(x = "month_name", y = index)) +
      theme_bw() +
      labs(title = paste("Seasonal Pattern in", index),
           x = "Month", y = index) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 10),
        legend.position = "bottom"
      )

    # Add boxplot and points
    if(by_transect && has_transect) {
      p <- p + geom_boxplot(aes(fill = transect), alpha = 0.7) +
        scale_fill_brewer(palette = "Set1") +
        geom_point(aes(color = transect), position = position_jitterdodge(), alpha = 0.7) +
        scale_color_brewer(palette = "Set1")
    } else {
      p <- p + geom_boxplot(fill = "skyblue", alpha = 0.7) +
        geom_jitter(width = 0.2, alpha = 0.7)
    }

    # Store the plot
    plots_list[[paste0(index, "_seasonal")]] <- p

    # Save plot if directory is provided
    if(!is.null(save_dir)) {
      if(!dir.exists(save_dir)) {
        dir.create(save_dir, recursive = TRUE)
      }

      filename <- file.path(save_dir, paste0(index, "_seasonal_pattern.pdf"))
      ggsave(filename, p, width = 10, height = 7)
    }
  }

  # Create a combined plot with all indices
  if(length(plots_list) > 1) {
    combined_plot <- ggarrange(
      plotlist = plots_list,
      common.legend = TRUE,
      legend = "bottom",
      ncol = 2,
      nrow = ceiling(length(plots_list)/2)
    )

    # Add overall title
    combined_plot <- annotate_figure(
      combined_plot,
      top = text_grob("Seasonal Patterns in Plankton Diversity Indices", face = "bold", size = 16)
    )

    # Save combined plot if directory is provided
    if(!is.null(save_dir)) {
      filename <- file.path(save_dir, "combined_seasonal_patterns.pdf")
      ggsave(filename, combined_plot, width = 12, height = 10)
    }

    # Add to plots list
    plots_list[["combined"]] <- combined_plot
  }

  return(plots_list)
}

# Function to plot diversity vs environmental variables
plot_diversity_vs_environment <- function(diversity_data, env_data = NULL,
                                          index_cols = c("Shannon", "Simpson", "Richness", "Evenness"),
                                          env_vars = c("temp_surface", "temp_bottom", "sal_surface", "sal_bottom"),
                                          by_transect = TRUE,
                                          save_dir = NULL) {

  # If env_data is provided, merge with diversity data
  if(!is.null(env_data)) {
    # Identify common columns for merging
    common_cols <- intersect(colnames(diversity_data), colnames(env_data))
    if(length(common_cols) == 0) {
      stop("No common columns found for merging diversity and environmental data")
    }

    # Merge datasets
    data <- inner_join(diversity_data, env_data, by = common_cols)
  } else {
    data <- diversity_data
  }

  # Check which indices and environmental variables are available
  available_indices <- intersect(index_cols, colnames(data))
  available_env_vars <- intersect(env_vars, colnames(data))

  if(length(available_indices) == 0 || length(available_env_vars) == 0) {
    stop("No matching diversity indices or environmental variables found")
  }

  # Check if transect is available
  has_transect <- "transect" %in% colnames(data)

  # List to store plots
  plots_list <- list()

  # Create scatter plots for each diversity index vs each environmental variable
  for(index in available_indices) {
    for(env_var in available_env_vars) {
      # Base plot
      p <- ggplot(data, aes_string(x = env_var, y = index)) +
        theme_bw() +
        labs(title = paste(index, "vs", env_var),
             x = env_var, y = index) +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 10),
          legend.position = "bottom"
        )

      # Add points and trend line
      if(by_transect && has_transect) {
        p <- p + geom_point(aes(color = transect), size = 2, alpha = 0.7) +
          scale_color_brewer(palette = "Set1") +
          geom_smooth(method = "lm", se = TRUE, aes(color = transect, group = transect))
      } else {
        p <- p + geom_point(size = 2, alpha = 0.7) +
          geom_smooth(method = "lm", se = TRUE, color = "blue")
      }

      # Store the plot
      plot_name <- paste(index, "vs", env_var)
      plots_list[[plot_name]] <- p

      # Save plot if directory is provided
      if(!is.null(save_dir)) {
        if(!dir.exists(save_dir)) {
          dir.create(save_dir, recursive = TRUE)
        }

        filename <- file.path(save_dir, paste0(plot_name, ".pdf"))
        ggsave(filename, p, width = 9, height = 6)
      }
    }
  }

  return(plots_list)
}


# ------------------------------------------
# 4. Run the Analysis ----
# ------------------------------------------

# Calculate diversity indices from zoo_env_data
diversity_indices <- compute_diversity_indices(zoo_env_data) %>%
  # remove anormal 0 values
  filter(Richness > 0.01 & Shannon > 0.01)
# Make sure date is in proper format
diversity_indices$date <- as.Date(diversity_indices$date)
# check the distribution
summary(diversity_indices)

# Create output directory
output_dir <- "figures/ecology/zoo_diversity_plots"
if(!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Generate and save temporal trend plots
temporal_plots <- plot_temporal_trends(diversity_indices, save_dir = output_dir)

# Generate and save seasonal pattern plots
seasonal_plots <- analyze_seasonal_patterns(diversity_indices, save_dir = output_dir)

# Generate and save diversity vs environment plots
zoo_env_data$date <- as.Date(zoo_env_data$date)
env_plots <- plot_diversity_vs_environment(
  diversity_indices,
  env_data = zoo_env_data,
  index_cols = c("Shannon", "Simpson", "Richness", "Evenness", "InvSimpson"),
  env_vars = c("temp_surface", "sal_surface"),  # we use surface measurements since bottom ones have looots of NAs
  by_transect = TRUE,
  save_dir = paste0(output_dir, "/env_plots")
)



# Display some of the plots
print(temporal_plots$Shannon)  # Shannon diversity
print(temporal_plots$Richness)  # Richness
print(temporal_plots$Simpson)  # Simpson diversity
print(temporal_plots$Evenness)  # Evenness

print(seasonal_plots)
print(seasonal_plots$Richness_seasonal)

ggarrange(plotlist = env_plots, common.legend = TRUE,
  legend = "bottom", ncol = 4, nrow = 3)
print(env_plots$`Shannon vs temp_surface`)

# Save results to RData file for later use
save(diversity_indices, temporal_plots, seasonal_plots, env_plots,
     file = file.path("data/7.1.zoo_diversity_analysis_results.RData"))
write.csv(diversity_indices, "results/zooplankton_diversity_indices.csv", row.names = FALSE)


# ------------------------------------------
# 5. Look at the trends of mean and sd values of indices in the transects ----
# ------------------------------------------

# Create a summary table with diversity statistics by transect
summary_stats <- diversity_indices %>%
  mutate(year = lubridate::year(date)) %>%
  group_by(transect, year) %>%
  summarise(
    Mean_Richness = mean(Richness, na.rm = TRUE),
    SD_Richness = sd(Richness, na.rm = TRUE),
    Mean_Shannon = mean(Shannon, na.rm = TRUE),
    SD_Shannon = sd(Shannon, na.rm = TRUE),
    Mean_Simpson = mean(Simpson, na.rm = TRUE),
    SD_Simpson = sd(Simpson, na.rm = TRUE),
    Mean_Evenness = mean(Evenness, na.rm = TRUE),
    SD_Evenness = sd(Evenness, na.rm = TRUE),
    n_samples = n()
  )
summary_stats

# Save summary statistics
write.csv(summary_stats, file.path(output_dir, "diversity_summary_by_transect.csv"), row.names = FALSE)


# Function to plot diversity indices by year and transect
plot_yearly_diversity_trends <- function(summary_data,
                                         indices = c("Mean_Richness", "Mean_Shannon", "Mean_Simpson", "Mean_Evenness"),
                                         save_dir = NULL) {
  # List to store individual plots
  plot_list <- list()
  # Define labels for the plots
  pretty_labels <- c(
    "Mean_Richness" = "Species Richness",
    "Mean_Shannon" = "Shannon Diversity",
    "Mean_Simpson" = "Simpson Diversity",
    "Mean_Evenness" = "Evenness")

  # Create plots for each diversity index
  for(idx in indices) {
    # Create corresponding SD column name
    sd_col <- gsub("Mean_", "SD_", idx)

    # Check if SD column exists
    has_sd <- sd_col %in% colnames(summary_data)

    # Get pretty label
    y_label <- ifelse(idx %in% names(pretty_labels), pretty_labels[idx], idx)

    # Base plot
    p <- ggplot(summary_data, aes(x = year, y = .data[[idx]], color = transect, group = transect)) +
      geom_line(linewidth = 1) +
      geom_point(size = 3) +
      scale_color_brewer(palette = "Set1") +
      theme_bw() +
      labs(title = y_label,x = "Year",y = y_label,color = "Transect") +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right"
      )

    # Add error bars if SD columns exist
    if(has_sd) {
      p <- p + geom_errorbar(
        aes(ymin = .data[[idx]] - .data[[sd_col]],
            ymax = .data[[idx]] + .data[[sd_col]]),
        width = 0.2,alpha = 0.7)}

    # Store plot
    plot_list[[idx]] <- p

    # Save individual plot if directory provided
    if(!is.null(save_dir)) {
      if(!dir.exists(save_dir)) {dir.create(save_dir, recursive = TRUE)}
      ggsave(file.path(save_dir, paste0("yearly_", idx, ".pdf")),p,width = 10, height = 7)}}

  # Create combined plot
  combined_plot <- ggarrange(
    plotlist = plot_list,  common.legend = TRUE, legend = "right", ncol = 2, nrow = ceiling(length(indices)/2))

  # Add overall title
  combined_plot <- annotate_figure(combined_plot, top = text_grob("Temporal trends in zooplankton diversity indexes (mean, sd values)", face = "bold", size = 16))

  # Save combined plot if directory provided
  if(!is.null(save_dir)) {ggsave(file.path(save_dir, "yearly_diversity_trends.pdf"),
      combined_plot,width = 12, height = 10)
  }

  return(list(individual_plots = plot_list, combined_plot = combined_plot))
}

yearly_plots <- plot_yearly_diversity_trends(summary_stats, save_dir = paste0(output_dir, "/yearly_mean_sd"))
print(yearly_plots$combined_plot)


# ------------------------------------------
# 6. Create heatmaps for diversity indices by station and year ----
# ------------------------------------------

# Create heatmap data for diversity indices
diversity_heatmap_data <- diversity_indices %>%
  mutate(year = lubridate::year(date)) %>%
  group_by(station, year) %>%
  summarise(
    annual_mean_Shannon = mean(Shannon, na.rm = TRUE),
    annual_sd_Shannon = sd(Shannon, na.rm = TRUE),
    annual_mean_Simpson = mean(Simpson, na.rm = TRUE),
    annual_sd_Simpson = sd(Simpson, na.rm = TRUE),
    annual_mean_Richness = mean(Richness, na.rm = TRUE),
    annual_sd_Richness = sd(Richness, na.rm = TRUE),
    annual_mean_Evenness = mean(Evenness, na.rm = TRUE),
    annual_sd_Evenness = sd(Evenness, na.rm = TRUE),
    n_samples = n(),
    .groups = "drop"
  )

indices <- c("Shannon", "Richness", "Simpson", "Evenness")

for(index in indices) {
  # Mean heatmap
  p_mean <- ggplot(diversity_heatmap_data,
                   aes(x = factor(year), y = station, fill = .data[[paste0("annual_mean_", index)]])) +
    geom_tile() +
    scale_fill_viridis_c(name = paste0("Mean\n", index)) +
    scale_y_discrete(limits = rev(station_order)) +
    labs(x = "Year", y = "Station", title = paste("Annual mean", index, "diversity by station")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  # SD heatmap
  p_sd <- ggplot(diversity_heatmap_data,
                 aes(x = factor(year), y = station, fill = .data[[paste0("annual_sd_", index)]])) +
    geom_tile() +
    scale_fill_viridis_c(name = paste0("SD\n", index)) +
    scale_y_discrete(limits = rev(station_order)) +
    labs(x = "Year", y = "Station", title = paste("Variability in", index, "diversity by station")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_mean + p_sd)
  ggsave(file.path(output_dir, paste0("/", index, "_heatmap.png")), width = 10, height = 5)
}
