#### Use Case for enviCoveR ###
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
library(data.table)
library(stringr)

#### INPUTS

# Load occurrences dataset (3 column format: Species, Longitude, Latitude)
data_path <- system.file("extdata/mossIberBryo_2.csv", package = "enviCoveR")
data_year <- fread(data_path, sep = ";")
data <- data_year[,c(-4)]

# Load study area
study_area <- ne_states(country = c("Spain"),
                            returnclass = "sf") %>%
                      dplyr::filter(region %in% c('Madrid',
                                             'Castilla-La Mancha',
                                                'Extremadura'))

# 1. Inventory completeness ####
completeness_results <- inventory_completeness(
  data = data,
  study_area_pol = study_area,
  dir_e = "p1",
  resolution = 0.4,
  cell_shape = 'hex',
  Records_t = 5,
  Ratio_t = 3,
  Slope_t = 0.2,
  Completeness_t = 65,
  grid_crs = 4326
)
# completeness_results_centroids <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p1/WS_centroids_sf.rds')
# completeness_results <- fread('C:/Users/Joaquin Hortal/Documents/outputs/p1/Estimators.CSV')

# 2. Geographical distance to WS cells ####
geo_distance_results <- calc_geographical_distance(
  completeness_estimators = completeness_results$estimators,
  study_area_pol = study_area,
  dir_e = "p2",
  resolution = 0.4,
  cell_shape = "hexagon"
)
# geo_distance_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p2/geographical_distance_results.rds')
# 3. Temporal coverage ####
temporal_results <- temporal_coverage(
  data = data_year,
  study_area_pol = study_area,
  completeness_estimators = completeness_results$estimators,
  dir_e = "p3",
  resolution = 0.4,
  cell_shape = "hexagon",
  yearMin = 1880
)
# temporal_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p3/temporal_results.rds')
temporal_results2 <- readRDS('C:/Users/MNCN-JHICA/Documents/outputs/p3/temporal_results.rds')
# 4. Environmental coverage (with PCA calculation) ####
env_wd <- 'C:/Users/Joaquin Hortal/Desktop/gis_layers/CHELSA_10km'
env_wd <- "C:/Users/MNCN-JHICA/Desktop/proyectoInveCov/chelsa"

multpca_results <- calculate_multaxis_pca(
  study_area_pol = study_area,
  env_wd = env_wd,
  aggr_factor = 1,
  noaxis = 4,
  dir_e = 'p4',
  env_space_res = 0.2
)

climatic_results <- calculate_env_coverage(
  data = data,
  study_area = study_area,
  dir_e = "p5",
  well_surveyed_centroids = completeness_results$well_surveyed_centroids,
  pca_method = "calculate",
  env_wd = env_wd,
  replications = 100,
  env_space_res = 0.2,
  rarity_analysis = FALSE
)
# climatic_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/environm_coverage_p5/environmental_coverage_results.rds')

# 5. Environmental distance ####
env_distance_results <- calculate_environmental_distance(
  pca_raster = climatic_results$pca_raster,
  ws_pca_coordinates = climatic_results$env_space_ws_df,
  well_surveyed_centroids = completeness_results$well_surveyed_centroids,
  completeness_estimators = completeness_results$estimators,
  study_area_pol = study_area,
  dir_e = "p6",
  resolution = 0.4,
  cell_shape = "hexagon"
)
env_distance_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/env_distance_p6/environmental_distances_by_cell.rds')

# 6. Sampling feasibility (infrastructure) ####
gaz <- list()
roads_path <- system.file("extdata/naturalEarth/roads_iberia.gpkg", package = "enviCoveR")
gaz[[1]] <- terra::vect(roads_path)
names(gaz)[[1]] <- 'Roads'

pplaces_path <- system.file("extdata/naturalEarth/populatedPlaces_iberia.gpkg", package = "enviCoveR")
gaz[[2]] <- terra::vect(pplaces_path)
names(gaz)[[2]] <- 'Populated_places'

urban_path <- system.file("extdata/naturalEarth/urban_areas_iberia.gpkg", package = "enviCoveR")
gaz[[3]] <- terra::vect(urban_path)
names(gaz)[[3]] <- 'Urban_areas'

infrast_names <- c('Roads','Populated_places','Urban_areas')
# WS_centroids_sf <- readRDS('outputs/p1/WS_centroids_sf.rds')
# completeness_estimators <- read.csv('outputs/p1/Estimators.CSV', sep = ";")

dist_infrast_results <- calc_distance_to_infrastructure(
  infrastructure_layers = gaz,
  layer_names = infrast_names,
  study_area_pol = study_area,
  dir_e = 'p7',
  resolution = 0.4,
  cell_shape = "hexagon",
  completeness_estimators = completeness_results$estimators
)
# dist_infrast_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/sfeasibility_p7/accessibility_index.rds')

### 7. Survey priorization maps:
surv_priorization_results <- survey_priorization(completeness_results = completeness_results,
                    temporal_results = temporal_results,
                    geo_distance_results = geo_distance_results,
                    env_distance_results = env_distance_results,
                    infrastructure_results = infrastructure_results,
                    study_area_pol = study_area,
                    dir_e = 'p8',
                    resolution = 0.4,
                    cell_shape = "hexagon",
                    include_feasibility = c("accesibility_score", "min_geodistance_norm_score"),
                    include_knowledge = c("score_year_norm", "env_dist_norm_score")
)

# Vista previa (más rápido, para desarrollo)
devtools::build_rmd("vignettes/enviCoveR_intro.Rmd")
# Construye la vignette y actualiza inst/doc/
devtools::build_vignettes()

# Verificar que se generó correctamente
list.files("inst/doc")
