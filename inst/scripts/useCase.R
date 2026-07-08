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
completeness <- inventory_completeness(
  data = data,
  study_area_pol = study_area,
  dir_e = "bryo_completeness02sq",
  resolution = 0.2,
  cell_shape = 'square',
  Ratio_t = 3,
  Slope_t = 0.2,
  Completeness_t = 65,
  grid_crs= 4326
)

# 2. Geographical distance to WS cells ####
geo_distance <- calc_geographical_distance(
  completeness_estimators = completeness$estimators,
  study_area_pol = study_area,
  dir_e = "bryo_geo_dist",
  resolution = 0.4,
  cell_shape = "hexagon"
)

# 3. Temporal coverage ####
temporal <- temporal_coverage(
  data = data_year,
  study_area_pol = study_area,
  completeness_estimators = completeness$estimators,
  dir_e = "bryo_temp",
  resolution = 0.4,
  cell_shape = "hexagon",
  yearMin = 1880
)

# 4. Environmental coverage (with PCA calculation) ####
env_wd <- 'C:/Users/Joaquin Hortal/Desktop/gis_layers/CHELSA_10km'
env_wd <- "C:/Users/MNCN-JHICA/Desktop/proyectoInveCov/chelsa"


calculate_multaxis_pca(
  study_area_pol = study_area,
  env_wd = env_wd,
  aggr_factor = 1,
  noaxis = 4,
  dir_e = 'bryo_multiaxis4',
  env_space_res = 0.2
)

climatic <- calculate_env_coverage(
  data = data,
  study_area = study_area,
  dir_e = "bryo_climatic02",
  well_surveyed_centroids = completeness$well_surveyed_centroids,
  pca_method = "calculate",
  env_wd = env_wd,
  replications = 10,
  env_space_res = 0.2,
  rarity_analysis = TRUE
)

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
env_distance <- calculate_environmental_distance(
  pca_raster = climatic$pca_raster,
  ws_pca_coordinates = climatic$env_space_ws_df,
  well_surveyed_centroids = completeness$well_surveyed_centroids,
  completeness_estimators = completeness$estimators,
  study_area_pol = study_area,
  dir_e = "bryo",
  resolution = 0.4,
  cell_shape = "hexagon"
)

# 6. Sampling feasibility (infrastructure) ####
gaz <- list()
roads_path <- system.file("extdata/naturalEarth/roads_iberia.gpkg", package = "enviCoveR")
gaz[[1]] <- terra::vect(roads_path)
names(gaz)[[1]] <- 'Roads'

pplaces_path <- system.file("extdata/naturalEarth/populatedPlaces_iberia.gpkg", package = "enviCoveR")
gaz[[2]] <- terra::vect(pplaces_path)
names(gaz)[[2]] <- 'Populated_places'

pplaces_path <- system.file("extdata/naturalEarth/urban_areas_iberia.gpkg", package = "enviCoveR")
gaz[[3]] <- terra::vect(pplaces_path)
names(gaz)[[3]] <- 'Urban_areas'


infrast_names <- c('Roads','Populated_places','Urban_areas')
# WS_centroids_sf <- readRDS('outputs/bryo2_completeness_analysis/WS_centroids_sf.rds')
completeness_estimators <- read.csv('outputs/bryo2_completeness_analysis/Estimators.CSV', sep = ";")
completeness_estimators$complet_inv <- 1 - (completeness_estimators$Completeness / 100)

dist_infrast <- calc_distance_to_infrastructure(
  infrastructure_layers = gaz,
  layer_names = infrast_names,
  study_area_pol = study_area,
  dir_e = 'bryo_infrast',
  resolution = 0.4,
  cell_shape = "hexagon",
  ws_centroids = climatic$env_space_ws_df,
  completeness_estimators = completeness$estimators
)

accesibility <- merge(Populated_places$distances,
                      st_drop_geometry(Urban_areas$distances),
                                       by = 'cell_id', all = TRUE)
accesibility <- merge(accesibility, st_drop_geometry(Roads$distances),
                                       by = 'cell_id', all = TRUE)

accesibility <- accesibility |>
                    mutate(accesibility_sum = min_distance_norm +
                             min_distance_norm.x +
                             min_distance_norm.y)

accesibility$accesibility_sum[is.na(accesibility$accesibility_sum)] <- 0

accesibility <- merge(accesibility, st_drop_geometry(WS_centroids_sf),
                      by = 'cell_id', all = TRUE)
WSc <- accesibility %>%
          select(c('cell_id', 'well_surveyedC')) %>%
              filter(!is.na(well_surveyedC))

# Map of normalized distance to infrastr.
map_plot <- ggplot() +
  geom_sf(data = study_area, fill = 'lightgrey', color = 'darkgrey') +
  geom_sf(data = accesibility, aes(fill = accesibility_sum), color = "transparent") +
  geom_sf(data = WSc, fill = "transparent",
          color = "black", linewidth = 1) +
  scale_fill_viridis_c(option = "plasma", name = "",
                       direction = -1, alpha = 0.6) +
  theme_minimal() +
  labs(title = 'Min distance (std) to infrastructures') +
  theme(plot.background = element_rect(fill = "white",
                                       color = "transparent"),
        plot.title = element_text(size = 16, face = "bold", hjust = 1.1),
        axis.title = ggplot2::element_text(size = 12, face = "bold")) +

  coord_sf(xlim = st_bbox(study_area)[c("xmin", "xmax")],
           ylim = st_bbox(study_area)[c("ymin", "ymax")])


ggsave('InfrastructureMinDistanceStd_Map.png', map_plot, dpi = 600,
       width = 6, height = 5)

geogdistance_est_accesibility <- geogdistance_est_accesibility[,c('cell_id','geometry', 'stdSum')]
saveRDS(geogdistance_est_accesibility, 'layerGeogDistanceToInfrastr')


