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
# # Load occurrences dataset (3 column format: Species, Longitude, Latitude)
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
  grid_crs= 4326
)
completeness_results_centroids <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p1/WS_centroids_sf.rds')
completeness_results <- fread('C:/Users/Joaquin Hortal/Documents/outputs/p1/Estimators.CSV')

# 2. Geographical distance to WS cells ####
geo_distance_results <- calc_geographical_distance(
  completeness_estimators = completeness_results$estimators,
  study_area_pol = study_area,
  dir_e = "p2",
  resolution = 0.4,
  cell_shape = "hexagon"
)
geo_distance_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p2/geographical_distance_results.rds')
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
temporal_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/p3/geographical_distance_results.rds')

# 4. Environmental coverage (with PCA calculation) ####
env_wd <- 'C:/Users/Joaquin Hortal/Desktop/gis_layers/CHELSA_10km'
env_wd <- "C:/Users/MNCN-JHICA/Desktop/proyectoInveCov/chelsa"


calculate_multaxis_pca(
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
climatic_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/environm_coverage_p5/environmental_coverage_results.rds')
# Summary of environmental coverage results
print(str(climatic$env_space_stats))
'List of three SpatRaster objects representing:'
"- area: Environmental space frequency for the entire study area"
"- occurrences: Environmental space frequency occupied by occurrence records"
"- well_surveyed: Environmental space frequency occupied by well-surveyed cells"

print(paste(climatic$schoener_d,
"schoener_d: Numeric value (0-1) measuring overlap between environmental distribution",
"of study area vs. well-surveyed cells", climatic$p_value,
"if p < 0.05 environmental bias in well-surveyed cells"))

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
# completeness_estimators <- read.csv('outputs/p1/Estimators.CSV',
#                                     sep = ";")

dist_infrast_results <- calc_distance_to_infrastructure(
  infrastructure_layers = gaz,
  layer_names = infrast_names,
  study_area_pol = study_area,
  dir_e = 'p7',
  resolution = 0.4,
  cell_shape = "hexagon",
  completeness_estimators = completeness_results$estimators
)
dist_infrast_results <- readRDS('C:/Users/Joaquin Hortal/Documents/outputs/sfeasibility_p7/accessibility_index.rds')
### Combination of maps
survey_priorization <- completeness_results$estimators[,c('Area', 'complet_std',"well_surveyedC")]
survey_priorization <- rename(survey_priorization, cell_id = Area)
survey_priorization$complet_inv <- 1 - (survey_priorization$complet_std)

temporal_pr <- temporal_results$standardized_coverage[,c('cell_id', 'year_standardized')]%>%
                st_drop_geometry()
survey_priorization <- merge(survey_priorization, temporal_pr, by='cell_id', all=TRUE)

geoDist_pr <- geo_distance_results$all_cells[,c('cell_id', 'min_distance_norm')]
survey_priorization <- merge(survey_priorization, geoDist_pr, by='cell_id', all=TRUE)

env_distance_pr <- env_distance_results$distances_by_cell[,c('cell_id', 'distance_std')]
survey_priorization <- merge(survey_priorization, env_distance_pr, by='cell_id', all=TRUE)

dist_infrast_pr <- dist_infrast_results$accessibility_summary[,c('cell_id', 'accesibility_sum')]
survey_priorization <- merge(survey_priorization, dist_infrast_pr, by='cell_id', all=TRUE)

head(survey_priorization)
sf::st_transform(survey_priorization, 4326)

ggplot2::ggplot() +
  ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
  ggplot2::geom_sf(data = data,
                   ggplot2::aes(fill = {{ var }}),
                   color = "transparent") +
  ggplot2::scale_fill_viridis_c(option = palette,
                                name = fill_name,
                                direction = direction,
                                alpha = alpha,
                                limits = limits,
                                na.value = "transparent") +
  ggplot2::theme_minimal() +
  ggplot2::labs(title = title) +
  ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
    plot.title = ggplot2::element_text(size = title_size, face = "bold", hjust = 0.5),
    legend.position = "right",
    legend.title = ggplot2::element_text(size = legend_title_size, face = "bold"),
    legend.text = ggplot2::element_text(size = legend_text_size),
    axis.title = ggplot2::element_text(size = axis_title_size, face = "bold"),
    axis.text = ggplot2::element_text(size = axis_text_size, face = "bold")
  ) +
  ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                    ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

# Add WS cells outline if provided
if (!is.null(ws_cells) && nrow(ws_cells) > 0) {
  p <- p + ggplot2::geom_sf(data = completeness$well_surveyed_cells,
                            color = "black",
                            fill = "transparent",
                            linewidth = 1)
}

