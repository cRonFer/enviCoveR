library(inveCoveR)
occurrences <- read.csv("C:/Users/Joaquin Hortal/Desktop/NICED_SCENIC/jazmin/Mamiferos_Hgo_clean_26 05 27.csv")
occurrences <- occurrences[,c(6,15,14)]
colnames(occurrences) <- c("Species", "Longitude", "Latitude")

study_area <- read_sf("C:/Users/Joaquin Hortal/Desktop/NICED_SCENIC/jazmin/ANP_Hgo.shp")
# 1. Inventory completeness
completeness <- inventory_completeness(
  data = occurrences,
  study_area_pol = study_area,
  dir_e = "completeness_analysis",
  resolution = 0.1,
  cell_shape = "hexagon"
)

# 2. Geographical distance to WS cells
geo_distance <- calc_geographical_distance(
  estimators = completeness$estimators,
  study_area_pol = study_area,
  dir_e = "geo_distance",
  resolution = 0.4,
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
climatic <- calculate_climatic_coverage(
  data = occurrences,
  study_area = study_area,
  dir_e = "climatic_coverage",
  well_surveyed_centroids = completeness$well_surveyed_centroids,
  pca_method = "calculate",
  climwd = "path/to/climate/rasters",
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
roads_dist <- calc_distance_to_infrastructure(
  infrastructure_layer = roads,
  study_area_pol = study_area,
  layer_name = "roads",
  dir_e = "dist_roads",
  resolution = 0.4,
  cell_shape = "hexagon"
)

# Document all functions
devtools::document()

# Check for errors
devtools::check()

# Install package locally
devtools::install()

# Load and test
library(invecover)


################

# Option 1: Calculate PCA from rasters
result_calc <- calculate_climatic_coverage(
  data = occurrence_data,
  study_area = study_area_pol,
  dir_e = "climatic_calculated",
  pca_method = "calculate",
  climwd = "path/to/climate/rasters",
  well_surveyed_centroids = ws_centroids,
  env_space_res = 0.2,
  rarity_analysis = TRUE,
  replications = 100
)

# Option 2: Use user-provided PCA
result_user <- calculate_climatic_coverage(
  data = occurrence_data,
  study_area = study_area_pol,
  dir_e = "climatic_user",
  pca_method = "user_provided",
  user_pca = my_pca_raster,
  pc1_var = 0.35,
  pc2_var = 0.28,
  well_surveyed_centroids = ws_centroids,
  env_space_res = 0.2,
  rarity_analysis = TRUE,
  replications = 100
)
