
## Introduction

**CoverkipR** provides a single, reproducible framework that identifies
areas for the priorization of survey efforts through the assessment of
biases and gaps in biodiversity data.

1)  Quantifies the level of knowledge (inventory completeness).
2)  Analysed the knowledge coverage (in both, environmental and temporal
    dimensions).
3)  Estimates sampling feasibility (accessibility to infrastructures and
    geographical distance to well-surveyed areas).

The package is modular so users can run individual assessments or
combine them into an integrated priority score.

## Installation

``` r

# devtools::install_github("enviCoveR", username = cRonFer)
library(enviCoveR)
```

## Data requirements

1.  A **dataframe** of validated species occurrence records with at
    least **3 columns** including species name and coordinates in
    decimal degrees (Longitude, Latitude). For the temporal analysis the
    dataset should include ‘Year’ column with temporal information
    (format YYYY).

``` r
# Load occurrences dataset (3 column format: Species, Longitude, Latitude)
data_path <- system.file("extdata/mossIberBryo_2.csv", package = "enviCoveR")
data_year <- fread(data_path, sep = ";")
data <- data_year[,c(-4)]
head(data_year)
#>                   Species Longitude Latitude  year
#>                    <char>     <num>    <num> <int>
#> 1: Claopodium whippleanum     -5.35    40.09  1992
#> 2:       Leptodon smithii     -5.35    40.09  1985
#> 3:   Sphagnum auriculatum     -5.35    40.09  1999
#> 4:   Sphagnum auriculatum     -5.35    40.09    NA
#> 5:   Sphagnum auriculatum     -5.35    40.09    NA
#> 6:       Leptodon smithii     -5.35    40.09  1985
```

2.  A **study area polygon** (can be downloaded using *rnaturalearth*
    package, see *Massicotte & South, 2023*)

``` r
# Load study area
study_area <- ne_states(country = c("Spain"),
                            returnclass = "sf") %>%
                      dplyr::filter(region %in% c('Madrid',
                                             'Castilla-La Mancha',
                                                'Extremadura'))
```

3.  **Grid** (choose between options):

    **a.** Provided by the user.

    **b.** Created by the function: choose cell resolution (*res*) and
    shape (*hexagonal* or *square*). This grid can be set up in any CRS
    but internally the function will transform the spatial object into
    the WGS84 reference. That allows the user to establish the size of
    the cell in meters. The default option, however, must be in degrees.

    **WARNING!** A common grid (**same** **extent, resolution and
    shape)** is required for valid map comparisons.

4.  Infrastructure spatial features.

## Workflow overview

``` mermaid

flowchart TD
    A["inventory_completeness()"]:::pink
    B["calc_geographical_distance()"]:::yellow
    C["calc_distance_to_infrastructure()"]:::yellow
    D["temporal_coverage()"]:::purple
    H["calculate_multaxis_pca()"]:::purple
    E["calculate_env_coverage()"]:::purple
    F["calculate_environmental_distance()"]:::purple
    G1(["Feasibility coverage Score"]):::yellow
    G2(["Knowledge coverage Score"]):::purple

    A --> B
    A --> C
    A --> D
    H --> E
    A --> E
    E --> F
    B --> G1
    C --> G1
    D --> G2
    E --> G2
    F --> G2

    classDef pink fill:#f8bbd0,stroke:#c2185b,stroke-width:2px,color:#000
    classDef yellow fill:#fff59d,stroke:#f9a825,stroke-width:2px,color:#000
    classDef purple fill:#ce93d8,stroke:#6a1b9a,stroke-width:2px,color:#000
```

## Glossary of terms

- Well-surveyed cell (WSc)

- Knowledge-gap score

- Priority weight

## 1. Inventory completeness (knowledge level).

The `inventory_completeness()` function calculates the quantitative
measure of how well the biodiversity of a geographic area has been
sampled, expressed as the percentage of estimated species richness
actually recorded in that area. Identifies well-surveyed cells (WSc)
based on user-defined thresholds. It is based on the R package functions
from knowBR, Lobo et al. (2018).

#### *Inputs:*

- Occurrence data.
- Study area polygon (spatial feature).
- Grid / Grid resolution and cell shape.
- Thresholds to define well-surveyed cells:
  - Records_t: minimum number of records per cell.
  - Ratio_t: minimum species‑to‑records ration (e.g. ratio = 2 means for
    each new record collected there are 0.5 new species added).
  - Slope_t: maximum final slope of the species accumulation curve.
  - Completeness_t: minimum completeness (%).

``` r
completeness_results <- inventory_completeness( 

  data = data, 
  study_area_pol = study_area, 
  dir_e = 'wd1', 
  resolution = 0.4, 
  cell_shape = 'hex', 
  Records_t = 15, 
  Ratio_t = 2, 
  Slope_t = 0.15, 
  Completeness_t = 75, 
  grid_crs = 4326
) 
```

#### *Outputs:*

- Table of estimators as in knowBR (‘Estimators.CSV’) with values by
  cell of completeness, slope, ratio, observed richness, estimated
  richness and well_surveyedC labelled.

- ‘Standard error of the estimators.csv’ and ‘Species per site.csv’ text
  files.

- ‘WS_centroids.csv’ text file and ‘WS_centroids_sf.rds’ Spatial feature
  with centroids of WSc for subsequent analyses.

- ‘completeness_thresholds.png’. Plot of distribution records, ratio and
  slope VS completeness values.

  <img src="images/completeness_thresholds.png" width="372" />

- ‘invComplSTD_Map.png’. Map of normalized inventory completeness values
  and well surveyed cells.

  <img src="images/invComplSTD_Map.png" width="365" />

- ‘wellSurveyCells_Map.png’ map of inventory completeness values (0-100)
  and well surveyed cells.

  <img src="images/wellSurveyCells_Map.png" width="350" height="300" />

## 

## Sampling feasibility

### 2. Geographical distance to well-suveyed cells.

Quantitative measure of the geographical distance between all the cells
that has been sampled and the WSc weighted by their own inventory
completeness value. For every non-WSc, the function computes the minimum
geographic distance (km) to the nearest WSc, nomalizes it
(‘distance_norm’), and combines it with the knowledge-gap score

#### *Inputs:*

- Study area polygon (spatial feature).
- Grid resolution and cell shape.
- completeness_results\$estimators from inventory_completeness().

``` r
geo_distance_results <- calc_geographical_distance( 

  completeness_estimators = completeness_results$estimators, 
  study_area_pol = study_area, 
  dir_e = 'wd2', 
  resolution = 0.4, 
  cell_shape = 'hex'
  ) 
```

#### *Outputs:*

- ‘geographical_distance_results.rds’ RDS object with a list containing
  the outputs of the function.

- ‘MinGeogDistance.png’ of normalized geographical distance to WSc
  (0-1).

  <img src="images/MinGeogDistanceStd_Map.png" width="337" />

- ‘Bivariate_Map_distance_vs_ignorance_Map.png’ Map of the score vs
  knowledge-gap score.

  <img src="images/Bivariate_Map_distance_vs_ignorance_Map-01.png"
  width="313" /><img src="images/Bivariate_Map_distance_vs_ignorance_Legend.png"
  width="118" />

### 3. Sampling accessibility.

Quantitative measure of the minimum geographical distance between all
the cells of the study area and the infrastructures that generates
potential survey bias. It assigns distance zero to cells that intersect
the feature.

#### *Inputs:*

- Study area polygon (spatial feature).

- Grid resolution and cell shape.

- completeness_results\$estimators from inventory_completeness().

- A list of SpatVector or sf objects representing the features. Spatial
  information can be uploaded from rnaturalEarth (e.g. populated places,
  roads or railroads), or by adding any variable associated with
  potential survey trends such as rivers, protected areas, or the
  location of institutions and museums. 

  ``` r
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
  ```

- Layer_names of the infrastructures.

``` r
infrast_names <- c('Roads','Populated_places','Urban_areas')
```

``` r
dist_infrast_results <- 

calc_distance_to_infrastructure( 

  infrastructure_layers = gaz, 
  layer_names = infrast_names, 
  study_area_pol = study_area, 
  dir_e = 'wd3', 
  resolution = 0.4, 
  cell_shape = 'hex', 
  ws_centroids = WS_centroids_sf, 
  completeness_estimators = completeness_results$estimators
  ) 
```

#### *Outputs:*

- Maps (.png) with minimum distance in km for each variable.

  <img src="images/Distance_to_Populated_places_Map.png" width="157" /><img src="images/Distance_to_Roads_Map.png" width="157" /><img src="images/Distance_to_Urban_areas_Map.png" width="157" />

- Maps (.png) with minimum normalized distance in km for each variable.

  <img src="images/Std_Distance_to_Populated_places_Map-01.png"
  width="157" /><img src="images/Std_Distance_to_Roads_Map.png" width="157" /><img src="images/Std_Distance_to_Urban_areas_Map.png" width="157" />

- RDS objects with minimum distance aggregated to the grid cells of the
  study for each variable.

- Infrastructure_Accessibility_Map.png with accessibility score of each
  cell (sum).

  <img src="images/Infrastructure_Accessibility_Map.png" width="325" />

- ‘Bivariate_Ignorance_vs_Accessibility_Map.png’ Map of the score vs
  knowledge-gap score.

  <img src="images/Bivariate_Ignorance_vs_Accessibility_Map.png"
  width="329" /><img src="images/Bivariate_Ignorance_vs_Accessibility_Legend.png"
  width="131" />

- ‘accessibility_index.csv’ Combined accessibility index (sum of
  normalized distances across layers).

## Knowledge coverage

### 4. Temporal coverage

Evaluation of the temporal representativeness of all the biodiversity
records assessed. Calculates the median and interquartile range year of
collection of the cells that has been sampled based on the information
provided by the biodiversity records. 

#### *Inputs:*

- Occurrence data (4 column format: Species, Longitude, Latitude, Year).

- Study area polygon (spatial feature).

- Grid/Grid resolution and shape.

- User‑defined reference for the temporal window:

  yearMin (oldest year considered if needed, default = 1900)

  yearMax (last year considered if needed, default = 2030 for plotting
  purposes). 

``` r
temporal_results <- temporal_coverage( 
  data = data_year, 
  study_area_pol = study_area, 
  completeness_estimators = completeness_results$estimators, 
  dir_e = 'wd3', 
  resolution = 0.4, 
  cell_shape = 'hex', 
  yearMin = 1880
  ) 
```

#### *Outputs:*

- ‘temporal_results.rds’ RDS object with a list containing the outputs
  of the function. 

- Spatial object with median year values and the IQR by cell for
  plotting purposes. 

- ‘Median_Temporal_Coverage_Map.png’ and ‘IQR_Temporal_Coverage_Map.png’
  maps with normalized temporal median and IQR per cell. 

  <img src="images/Median_Temporal_Coverage_Map.png" width="200" /><img src="images/IQR_Temporal_Coverage_Map.png" width="200" />

- ‘Bivariate_Ignorance_vs_Temporal.png’ Map of the score vs
  knowledge-gap score.

  <img src="images/Bivariate_Ignorance_vs_Temporal_Map.png" width="270" /> <img src="images/Bivariate_Ignorance_vs_Temporal_Legend.png"
  width="103" />

### 5. Environmental coverage

Processes a set of raster layers (e.g., climate variables), standardises
them, and reduces dimensionality through PCA returning the scores,
component rasters, and the proportion of variance explained by each
axis. All variables must be continuous (e.g. climatic – CHELSA,
WorldClim or habitat soil, Corine Land Cover, etc.) and have to be
resampled and rescaled to a uniform grid prior to analysis. 

Users must characterize the environmental space (PCA), and then **i)**
evaluate to what extent WSc cover it, and **ii)** compute environmental
distances to them. 

A broken‑stick analysis is also provided to assist in selecting the
number of significant axes ([Legendre & Legendre,
1998](bookmark://Legendre1998)).

#### *Inputs:*

- Study area polygon (spatial feature). 

  The function crops and masks the stack of rasters based on the polygon
  of the study area provided.

- Aggregation factor for rasters (default = 1). 

  raster cells can be aggregated internally into other resolution by the
  argument aggr_factor of the function (default value is 1 - original
  resolution).

- Number of axes to be evaluated (default = 2). 

  The argument noaxis is 2 by default which enables the creation of the
  2D environmental space, if the user set any other value the function
  only retrieves a print of the percentage of explained variance. 

- Resolution for environmental space binning (default = 0.2).

  each of them a representation of a unique environmental type ([Coelho
  et al., 2023](bookmark://Coelho2023)). Low bin size tends to represent
  a patchy non-continuous environmental space which difficult the
  overlap comparison between WSc and whole study area 

``` r
multpca_results <- calculate_multaxis_pca( 
    study_area_pol = study_area, 
    env_wd = env_wd, 
    aggr_factor = 1, 
    noaxis = 4, 
    dir_e = 'wd4', 
    env_space_res = 0.2
    ) 
```

#### *Outputs:*

- ‘PCA_Axis_X_Map.png’. N maps according to the number of axes assessed
  with the geographical distribution of PC scores values. 

  This function also returns maps of each axis considered with the cell
  resolution of the rasters included if aggr_factor is set by default
  (aggr_factor = 1).

- ‘PCA_Biplot.png’ Biplot of the first two axis with variables
  considered. 

- ‘pca_rasters.tif’ spatial object with scores information by cell in
  the study area. 

- ‘pca_results.rds’ RDS object with a list containing the outputs of the
  function. 

### 6. Environmental coverage

Recreates the multidimensional space from environmental variables
(climatic or habitat) derived from the occupied geographic space. Uses a
two axis PCA or a vector provided by user. Allows to compare the
environmental coverage between study area and WSc bins as ‘environmental
domains’. Also includes an optional rarity assessment of the space
covered by WSc (0 common - 1 rare). 

#### *Inputs:*

- Occurrence data.
- Study area polygon (spatial feature). 
- ‘Env_wd’. Working directory with environmental layers for the
  analysis. 

It can either calculate a PCA from raster layers provided by the user in
env_wd (pca_method = “calculate”) or accept a user‑provided PCA object
(pca_method = “user_provided”).

``` r
readPCA
summary()
```

- Aggregation factor for rasters (default = 1) 

- ‘well_surveyed_centroids’. Spatial feature with centroids of WSc from
  inventory_completeness(). 

- ’replications’. Number of null model replications in Schoeners’ D
  comparison. 

- Resolution for environmental space binning (default = 0.2). 

  ``` r
  climatic_results <- calculate_env_coverage(  
                                             data = data,  
                                             study_area = study_area,  
                                             dir_e = 'wd5',  
                                             well_surveyed_centroids = completeness_results$well_surveyed_centroids,
                                             pca_method = 'calculate',
                                             env_wd = env_wd,
                                             replications = 100,
                                             env_space_res = 0.2,
                                             rarity_analysis = TRUE
                                                    ) 
  ```

#### *Outputs:*

- ‘environmental_coverage_results.rds’ RDS object containing the outputs
  of the function. 
- ‘pca_rasters.tif’ Rasters of the environmental space (area,
  occurrences, WS cells).
- ‘pca_calculation_results.rds’ R object with the PCA output. 
- Schoener’s D value and p‑value, and “statistical_tests_results.txt”
  Kolmogorov-Smirnov test and significance to check the bias of each
  axis. 
- “environmental_space_plot.png” Plot of environmental space with
  marginal density plots. 
- **If rarity = TRUE:**  
  - ‘rarity_ks_test .txt’ Kolmogorov-Smirnov test and significance to
    check the bias. 

  - ‘rarity_density_plot.png’ Rarity index density plot (0 commonness –
    1 rarest).

    <img src="images/clipboard-2454479141.png" width="380" height="150" />

  - ‘rarity_geographic_map.png’ map of the geographical distribution of
    rarity.

    <img src="images/clipboard-4026507762.png" width="307" />

  - ‘environmental_space_rarity.png’ corresponding environmental space
    plot.<img src="images/clipboard-2922589085.png" width="327" />

### 7. Environmental distance

Quantitative measure of the geographical distance between all the cells
of the study area and the infrastructures that generates potential
survey bias.

#### *Inputs:*

- ws_pca_coordinates’. PCA coordinates of WS cells (return from the
  calculate_env_coverage()). 
- ‘completeness_estimators’ (return from inventory_completeness()) 
- Study area polygon (spatial feature). 
- Grid/Grid resolution and shape.

#### *Outputs:*

- ‘environmental_distance_map.png’. Map of environmental distance
  aggregated to the grid cells of the study (minimum value per grid
  cell). 
- ‘grid_environmental_distances.rds’ RDS object with minimum
  environmental distance aggregated to the grid cells of the study. 
- ‘environmental_distances_by_cell.rds’ RDS object with minimum
  environmental distance by raster cell. 
- ‘Bivariate_Ignorance_vs_EnvDistance_Map.png’ Map of the score vs
  knowledge-gap score. 

``` r
env_distance_results <- calculate_environmental_distance( 
        pca_raster = climatic_results$pca_raster, 
        ws_pca_coordinates = climatic_results$env_space_ws_df, 
        well_surveyed_centroids = completeness_results$well_surveyed_centroids, 
        completeness_estimators = completeness_results$estimators, 
        
        study_area_pol = study_area, 
        dir_e = 'wd6', 
        grid = grid, 
        resolution = 0.4, 
        cell_shape = "hexagon"
       ) 
```

## Integrated survey prioritization

<table>
<colgroup>
<col style="width: 58%" />
<col style="width: 41%" />
</colgroup>
<tbody>
<tr>
<td><ul>
<li>completeness_results from inventory_completeness()function.</li>
<li>temporal_results from temporal_coverage() function.</li>
<li>geo_distance_results from calc_geographical_distance()
function.</li>
</ul>
<!-- -->
<ul>
<li>distance_results from  calculate_environmental_distance()
function.</li>
<li>infrastructure_results from calc_distance_to_infrastructure()
function.</li>
<li>Study area polygon (spatial feature).</li>
</ul>
<!-- -->
<ul>
<li>Grid.</li>
<li>‘include_feasibility Metrics to include in the priority score for
accessibility (“accesibility_score”,“min_geodistance_norm_score”</li>
</ul>
<!-- -->
<ul>
<li>‘include_knowledge’. Metrics to include in the priority score for
knowledge (“score_year_norm”,“env_dist_norm_score”)</li>
</ul></td>
<td><ul>
<li>Map of ‘Accessibility Integrated Score’ (.png).</li>
</ul>
<!-- -->
<ul>
<li>Map of ‘Survey Prioritization: Knowledge Integrated Score’
(.png).</li>
</ul>
<!-- -->
<ul>
<li>‘survey_priorization.rds’ RDS object summary of cells assessed and
scores and metrics used.</li>
</ul></td>
</tr>
</tbody>
</table>

``` r
surv_priorization_results <- survey_priorization(
      completeness_results = completeness_results,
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
```
