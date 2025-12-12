#
# Common settings and functions
#
# (c) 2024 L Drago, GNU General Public License v3

# Packages
required_packages <- c(
  "tidyverse",  # for dplyr, ggplot2, tidyr, etc.
  "vegan",      # ecological analysis
  "reshape2",   # data reshaping
  "ggpubr",     # plotting helper
  "patchwork",  # combine ggplots
  "permute",    # required by vegan
  "caret"       # for models

)

# Install any missing packages
installed <- rownames(installed.packages())
for (pkg in required_packages) {
  if (!pkg %in% installed) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# Load all packages
lapply(required_packages, library, character.only = TRUE)

# load coast data
coast <- read_csv(paste0("data/coast.csv", col_types=cols()))
world <- fortify(map_data('world')) %>% rename(lon=long)

# https://coastline.obs-vlfr.fr/
# Resolution full, 47°S, 49°N, -10°W, -3°E
coast_PNMI <- read_csv(paste0("data/gshhg_f_2024-04-12_13-39-02_PNMI.csv", col_types=cols()))

# Create folders for the figures
dir.create("figures/", recursive = TRUE)

# save a figure that will look good on a full width A4 page
# (21cm - 4cm of margin = 17cm) once reduced by a factor 1.5.
# this factor allows text to have ~10pts size and lines to be thin enough
figure_dir = "figures/"

savefig <- function(name, width=20, height=15, units="cm", ...) {
  ggsave(filename=paste0(figure_dir, name), width=width, height=height, units=units, ...)
}
openfig <- function(name, width=20, height=15, ...) {
  pdf(file=paste0(figure_dir, name), width=width/2.54, height=height/2.54, ...)
}


# France map
france <- world %>% filter(region == 'France')
rect_coords <- data.frame(
  lon = c(-5.5, -4, -4, -5.5, -5.5),
  lat = c(48, 48, 48.5, 48.5, 48)
)
# Plot the map of France
# Define the coordinates for the rectangle
rect_coords <- data.frame(
  lon = c(-5.5, -4, -4, -5.5, -5.5),
  lat = c(48, 48, 48.5, 48.5, 48)
)

# Plot the map of France with a rectangle
ggplot() +
  geom_polygon(data = france, aes(x = lon, y = lat, group = group), fill = 'gray') +
  coord_fixed(1.3) +
  geom_polygon(data = rect_coords, aes(x = lon, y = lat), fill = NA, color = 'red') +
  labs(title = "", x = "Longitude", y = "Latitude")

ggsave(paste0("figures/map_France.pdf"), width = 10, height = 10)
