setwd("~/GitHub/enviCoveR")
devtools::load_all()
# Document all functions
devtools::document()
# Check for errors
devtools::check()
# Install package locally
devtools::install()

# Load and test
library(enviCoveR)
library(sf)
library(rnaturalearth)

# # Load occurrences dataset (3 column format: Species, Longitude, Latitude)
data <- fread('data/mossIberBryo_2.csv', sep = ';')
data$Species <- word(data$ScientificName_CurrentlyAccepted, 1, 2)
data_year <- data[,c(7,5,4,6)]
data <- data[,c(7,5,4)]

# Load study area
study_area_pol <- ne_states(country = c("Spain"),
                            returnclass = "sf") %>%
                      filter(region %in% c('Madrid',
                                             'Castilla-La Mancha',
                                                'Extremadura'))

# 1. Inventory completeness
completeness <- inventory_completeness(
  data = occurrences,
  study_area_pol = study_area,
  dir_e = "JAZ_completeness_analysis",
  resolution = 0.1,
  cell_shape = "hexagon"
)

# 2. Geographical distance to WS cells
geo_distance <- calc_geographical_distance(
  estimators = completeness$estimators,
  study_area_pol = study_area,
  dir_e = "geo_distance",
  resolution = 0.1,
  cell_shape = "hexagon"
)

# 3. Temporal coverage
temporal <- temporal_coverage(
  data = occurrences,
  study_area_pol = study_area,
  dir_e = "temporal_coverage",
  resolution = 0.4,
  cell_shape = "hexagon",
  yearMin = 1880
)

# 4. Environmental coverage (with PCA calculation)
calculate_multAxis_space_pca(
  climwd = 'C:/Users/Joaquin Hortal/Desktop/gis_layers/CHELSA_10km',
  aggr_factor = 1,
  root_wd = '~/GitHub/InvCompleteness_EnvCoverage',
  noaxis = 4,
  area = study_area_pol,
  dir_e = dir_e,
  env_space_res = 0.2
)

climatic <- calculate_env_coverage(
  data = occurrences,
  study_area = study_area,
  dir_e = "climatic_coverage",
  well_surveyed_centroids = completeness$well_surveyed_centroids,
  pca_method = "calculate",
  climwd = "C:/Users/Joaquin Hortal/Desktop/gis_layers/CHELSA_10km",
  env_space_res = 0.2,
  rarity_analysis = TRUE
)

# 5. Environmental distance
env_distance <- calculate_environmental_distance(
  pca_raster = climatic$pca_raster,
  ws_pca_coordinates = climatic$env_space_stats$well_surveyed_pca,
  well_surveyed_centroids = completeness$well_surveyed_centroids,
  study_area_pol = study_area,
  dir_e = "env_distance",
  resolution = 0.4,
  cell_shape = "hexagon"
)

# 6. Sampling feasibility (infrastructure)
gaz <- list()

gaz[[1]] <- vect('naturalEarth/roads_iberia.gpkg')
crs(gaz[[1]]) <- crs_standard
names(gaz)[[1]] <- 'Roads'

gaz[[2]] <- vect('naturalEarth/populatedPlaces_iberia.gpkg')
names(gaz)[[2]] <- 'Populated_places'
crs(gaz[[2]]) <- crs_standard

gaz[[3]] <- vect('naturalEarth/urban_areas_iberia.gpkg')
names(gaz)[[3]] <- 'urban_areas'
crs(gaz[[3]]) <- crs_standard

roads_dist <- calc_distance_to_infrastructure(
  infrastructure_layer = roads,
  study_area_pol = study_area,
  layer_name = "roads",
  dir_e = "dist_roads",
  resolution = 0.4,
  cell_shape = "hexagon"
)



