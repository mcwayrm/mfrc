required_packages <- c("terra", "sf", "sp", "gstat", "tmap", "data.table", "jsonlite")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required R packages: ", paste(missing_packages, collapse = ", "))
}
if (utils::packageVersion("tmap") < "4.0") {
  stop("These maps require tmap >= 4.0.")
}

source_paths <- vapply(sys.frames(), function(frame) {
  if (is.character(frame$ofile) && length(frame$ofile) == 1L) frame$ofile else NA_character_
}, character(1))
source_paths <- source_paths[!is.na(source_paths)]
if (length(source_paths)) {
  script_path <- tail(source_paths, 1L)
} else {
  script_argument <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(script_argument) != 1L) {
    stop("Run this script with Rscript or source() using its file path.")
  }
  script_path <- sub("^--file=", "", script_argument)
}
root_dir <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))

condition_metrics <- c(
  "mean_stand_age", "age_diversity", "mean_tree_diameter",
  "diameter_diversity", "species_diversity", "basal_area"
)
metric_labels <- c(
  mean_stand_age = "Mean stand age",
  age_diversity = "Stand-age diversity",
  mean_tree_diameter = "Mean tree diameter",
  diameter_diversity = "Tree-size diversity",
  species_diversity = "Effective tree species",
  basal_area = "Live basal-area density"
)
metric_units <- c(
  mean_stand_age = "years",
  age_diversity = "effective age classes",
  mean_tree_diameter = "inches DBH",
  diameter_diversity = "effective diameter classes",
  species_diversity = "effective species",
  basal_area = "ft2 per forest acre"
)

effective_categories <- function(category, weight) {
  usable <- !is.na(category) & is.finite(weight) & weight > 0
  if (!any(usable)) return(NA_real_)
  totals <- tapply(weight[usable], as.character(category[usable]), sum)
  shares <- totals[is.finite(totals) & totals > 0]
  if (!length(shares)) return(NA_real_)
  shares <- shares / sum(shares)
  exp(-sum(shares * log(shares)))
}

read_condition_samples <- function(root_dir, boundary_path) {
  fia_dir <- file.path(root_dir, "data", "FIA")
  plot_path <- file.path(fia_dir, "MN_PLOT.csv")
  condition_path <- file.path(fia_dir, "MN_COND.csv")
  tree_path <- file.path(fia_dir, "MN_TREE.csv")
  required_inputs <- c(
    boundary_path, plot_path, condition_path, tree_path,
    file.path(root_dir, "data", "forest-layer", "forest-layer-2005.tif"),
    file.path(root_dir, "data", "forest-layer", "forest-layer-2025.tif")
  )
  if (any(!file.exists(required_inputs))) {
    stop("Missing forest-condition inputs: ",
         paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
  }

  boundary <- sf::st_read(boundary_path, quiet = TRUE)
  if (is.na(sf::st_crs(boundary)) || any(!sf::st_is_valid(boundary))) {
    stop("Minnesota boundary must have a CRS and valid geometry.")
  }
  boundary <- sf::st_sf(
    geometry = sf::st_union(sf::st_transform(boundary, 26915))
  )

  plots <- data.table::fread(
    plot_path,
    select = c(
      "CN", "STATECD", "UNITCD", "COUNTYCD", "PLOT", "MEASYEAR", "MEASMON",
      "MEASDAY", "INVYR", "PLOT_STATUS_CD", "LAT", "LON"
    ),
    colClasses = list(character = c("CN", "STATECD", "UNITCD", "COUNTYCD", "PLOT")),
    showProgress = FALSE
  )
  keys <- c("STATECD", "UNITCD", "COUNTYCD", "PLOT")
  if (anyNA(plots$CN) || anyDuplicated(plots$CN) ||
      any(is.na(plots$STATECD) | plots$STATECD != "27")) {
    stop("FIA PLOT must contain unique visit IDs and Minnesota state codes only.")
  }
  for (column in c(
    "MEASYEAR", "MEASMON", "MEASDAY", "INVYR", "PLOT_STATUS_CD", "LAT", "LON"
  )) {
    if (!is.numeric(plots[[column]])) stop("FIA PLOT has a nonnumeric column: ", column)
  }
  if (anyNA(plots$MEASYEAR)) {
    warning("Excluding ", sum(is.na(plots$MEASYEAR)), " FIA visits without MEASYEAR.")
  }
  plots <- plots[!is.na(MEASYEAR) & MEASYEAR >= 2000 & MEASYEAR <= 2025]
  if (!nrow(plots) || anyNA(plots[, c(keys, "INVYR"), with = FALSE])) {
    stop("No usable 2000-2025 FIA visits, or missing physical plot identifiers/INVYR.")
  }
  for (column in c("MEASMON", "MEASDAY")) {
    maximum <- if (column == "MEASMON") 12 else 31
    if (any(!is.na(plots[[column]]) &
            (plots[[column]] < 0 | plots[[column]] > maximum))) {
      stop("Invalid FIA measurement date component: ", column)
    }
    data.table::set(plots, which(is.na(plots[[column]])), column, 0L)
  }

  conditions <- data.table::fread(
    condition_path,
    select = c(
      "PLT_CN", "CONDID", "COND_STATUS_CD", "CONDPROP_UNADJ", "BALIVE", "STDAGE"
    ),
    colClasses = list(character = c("PLT_CN", "CONDID")),
    showProgress = FALSE
  )
  if (anyNA(conditions[, .(PLT_CN, CONDID)]) ||
      anyDuplicated(conditions[, .(PLT_CN, CONDID)])) {
    stop("FIA condition plot/condition identifiers must be unique and present.")
  }
  for (column in c("COND_STATUS_CD", "CONDPROP_UNADJ", "BALIVE", "STDAGE")) {
    if (!is.numeric(conditions[[column]])) {
      stop("FIA COND has a nonnumeric column: ", column)
    }
  }

  message("Reading live-tree attributes from MN_TREE.csv.")
  trees <- data.table::fread(
    tree_path,
    select = c("PLT_CN", "CONDID", "STATUSCD", "SPCD", "DIA", "TPA_UNADJ"),
    colClasses = list(character = c("PLT_CN", "CONDID", "SPCD")),
    showProgress = FALSE
  )
  for (column in c("STATUSCD", "DIA", "TPA_UNADJ")) {
    if (!is.numeric(trees[[column]])) stop("FIA TREE has a nonnumeric column: ", column)
  }

  summaries <- lapply(c(2005L, 2025L), function(year) {
    start_year <- year - 4L
    selected <- plots[MEASYEAR >= start_year & MEASYEAR <= year]
    data.table::setorderv(
      selected, c(keys, "MEASYEAR", "MEASMON", "MEASDAY", "INVYR", "CN")
    )
    selected <- selected[, .SD[.N], by = keys]
    selected <- selected[PLOT_STATUS_CD == 1L]
    if (!nrow(selected)) stop("No FIA plot visits in the ", start_year, "-", year, " window.")
    if (anyNA(selected[, c(keys, "INVYR"), with = FALSE])) {
      stop(year, ": missing physical plot identifiers or inventory year.")
    }

    forest <- conditions[
      PLT_CN %in% selected$CN & COND_STATUS_CD == 1L,
      .(PLT_CN, CONDID, CONDPROP_UNADJ, BALIVE, STDAGE)
    ]
    if (!nrow(forest)) stop(year, ": no forest conditions match selected FIA visits.")
    if (any(!is.finite(forest$CONDPROP_UNADJ) |
            forest$CONDPROP_UNADJ < 0 | forest$CONDPROP_UNADJ > 1)) {
      stop(year, ": invalid FIA forest-condition proportions.")
    }
    forest_share <- forest[, .(forest_share = sum(CONDPROP_UNADJ)), by = PLT_CN]
    if (any(!is.finite(forest_share$forest_share) |
            forest_share$forest_share <= 0 | forest_share$forest_share > 1.001)) {
      stop(year, ": invalid total forest-condition share.")
    }
    forest <- merge(forest, forest_share, by = "PLT_CN", sort = FALSE)
    forest[, forest_weight := CONDPROP_UNADJ / forest_share]
    forest[, `:=`(
      weighted_basal_area = BALIVE * forest_weight,
      valid_age = is.finite(STDAGE) & STDAGE > 0 & STDAGE <= 300
    )]
    if (any(!is.finite(forest$BALIVE) | forest$BALIVE < 0)) {
      stop(year, ": invalid FIA live basal area.")
    }
    condition_summary <- forest[, {
      valid_age <- valid_age & forest_weight > 0
      age_bins <- cut(
        STDAGE[valid_age],
        breaks = c(0, 20, 40, 60, 80, Inf),
        right = TRUE, labels = FALSE
      )
      list(
        basal_area = sum(weighted_basal_area),
        mean_stand_age = if (any(valid_age)) {
          weighted.mean(STDAGE[valid_age], forest_weight[valid_age])
        } else {
          NA_real_
        },
        age_diversity = if (any(valid_age)) {
          effective_categories(age_bins, forest_weight[valid_age])
        } else {
          NA_real_
        }
      )
    }, by = PLT_CN]

    tree_data <- trees[
      PLT_CN %in% forest$PLT_CN & STATUSCD == 1L,
      .(PLT_CN, CONDID, SPCD, DIA, TPA_UNADJ)
    ]
    tree_data <- merge(
      tree_data,
      forest[, .(PLT_CN, CONDID, forest_weight)],
      by = c("PLT_CN", "CONDID"), all = FALSE, sort = FALSE
    )
    tree_data[, tree_weight := TPA_UNADJ * forest_weight]
    usable_diameter <- is.finite(tree_data$DIA) & tree_data$DIA > 0 &
      is.finite(tree_data$tree_weight) & tree_data$tree_weight > 0
    tree_data <- tree_data[usable_diameter]
    if (!nrow(tree_data)) stop(year, ": no usable live-tree diameter records.")
    tree_data[, diameter_class := cut(
      DIA, breaks = c(0, 5, 10, 20, 30, Inf),
      right = TRUE, labels = FALSE
    )]
    tree_data[, tree_basal_area_weight := 0.005454 * DIA^2 * tree_weight]
    tree_summary <- tree_data[, .(
      mean_tree_diameter = weighted.mean(DIA, tree_weight),
      diameter_diversity = effective_categories(diameter_class, tree_weight),
      species_diversity = effective_categories(SPCD, tree_basal_area_weight)
    ), by = PLT_CN]
    metrics <- merge(condition_summary, tree_summary, by = "PLT_CN", all = TRUE)
    metrics <- merge(
      selected[, .(CN, LAT, LON)],
      metrics, by.x = "CN", by.y = "PLT_CN", all = FALSE, sort = FALSE
    )
    valid_coordinates <- is.finite(metrics$LAT) & is.finite(metrics$LON) &
      metrics$LAT >= -90 & metrics$LAT <= 90 &
      metrics$LON >= -180 & metrics$LON <= 180
    if (any(!valid_coordinates)) {
      warning(year, ": excluding ", sum(!valid_coordinates), " FIA sites with invalid coordinates.")
    }
    metrics <- metrics[valid_coordinates]
    points <- sf::st_transform(
      sf::st_as_sf(metrics, coords = c("LON", "LAT"), crs = 4326), 26915
    )
    in_state <- lengths(sf::st_intersects(points, boundary)) > 0L
    if (any(!in_state)) {
      warning(year, ": excluding ", sum(!in_state), " public FIA locations outside Minnesota.")
    }
    coordinates <- sf::st_coordinates(points[in_state, ])
    metrics <- data.table::as.data.table(sf::st_drop_geometry(points[in_state, ]))
    metrics[, `:=`(x = coordinates[, 1], y = coordinates[, 2])]
    metrics <- metrics[, lapply(.SD, mean, na.rm = TRUE),
                       by = .(x, y), .SDcols = condition_metrics]
    for (metric in condition_metrics) {
      metrics[!is.finite(get(metric)), (metric) := NA_real_]
    }
    for (metric in condition_metrics) {
      if (sum(is.finite(metrics[[metric]])) < 32L) {
        stop(year, ": fewer than 32 valid FIA sites for ", metric, ".")
      }
    }
    message(year, ": prepared ", nrow(metrics), " unique public FIA sites.")
    metrics[, target_year := year]
    metrics
  })
  list(
    boundary = boundary,
    metrics = data.table::rbindlist(summaries, use.names = TRUE, fill = TRUE)
  )
}

interpolate_metric <- function(sites, template, metric, resolution = 25000L) {
  usable <- sites[is.finite(get(metric))]
  if (nrow(usable) < 32L) stop("Insufficient sites to interpolate ", metric, ".")
  projection <- sp::CRS("+proj=utm +zone=15 +datum=NAD83 +units=m +no_defs")
  observations <- sp::SpatialPointsDataFrame(
    coords = as.matrix(usable[, .(x, y)]),
    data = as.data.frame(usable[, ..metric]),
    proj4string = projection
  )
  names(observations@data) <- metric
  cells <- which(!is.na(terra::values(template, mat = FALSE)))
  if (!length(cells)) stop("Forest template contains no valid cells.")
  result <- rep(NA_real_, terra::ncell(template))
  message("Interpolating ", metric, " to ", length(cells), " forest cells.")
  for (start in seq.int(1L, length(cells), by = resolution)) {
    selected_cells <- cells[start:min(start + resolution - 1L, length(cells))]
    coordinates <- terra::xyFromCell(template, selected_cells)
    query <- sp::SpatialPoints(coordinates, proj4string = projection)
    prediction <- gstat::idw(
      stats::as.formula(paste(metric, "~ 1")),
      locations = observations, newdata = query,
      idp = 2, nmax = 32, debug.level = 0
    )
    estimates <- prediction$var1.pred
    if (length(estimates) != length(selected_cells) || any(!is.finite(estimates))) {
      stop("IDW returned invalid predictions for ", metric, ".")
    }
    result[selected_cells] <- estimates
  }
  raster <- terra::rast(template)
  terra::values(raster) <- result
  names(raster) <- metric
  raster
}

scale_component <- function(raster, lower, upper, metric) {
  if (!is.finite(lower) || !is.finite(upper) || upper <= lower) {
    stop("Cannot scale ", metric, ": pooled site values have no valid range.")
  }
  scaled <- terra::clamp((raster - lower) / (upper - lower) * 100, 0, 100, values = TRUE)
  names(scaled) <- metric
  scaled
}

create_period_surface <- function(year, template, sites, ranges) {
  component_rasters <- lapply(condition_metrics, function(metric) {
    raw <- if (metric == "basal_area") {
      template
    } else {
      interpolate_metric(sites[target_year == year], template, metric)
    }
    scale_component(raw, ranges[[metric]][1], ranges[[metric]][2], metric)
  })
  names(component_rasters) <- condition_metrics
  components <- component_rasters[[1]]
  for (index in seq_along(component_rasters)[-1]) {
    components <- c(components, component_rasters[[index]])
  }
  names(components) <- condition_metrics
  index <- components[[1]]
  for (component in seq.int(2L, terra::nlyr(components))) {
    index <- index + components[[component]]
  }
  index <- index / length(condition_metrics)
  names(index) <- "condition_index"
  output <- c(components, index)
  names(output) <- c(condition_metrics, "condition_index")
  output
}

write_raster_product <- function(raster, path) {
  if (file.exists(path) || file.exists(sub("\\.tif$", ".partial.tif", path))) {
    stop("Refusing to overwrite an existing forest-condition raster: ", path)
  }
  partial <- sub("\\.tif$", ".partial.tif", path)
  terra::writeRaster(
    raster, partial, overwrite = FALSE,
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES")
  )
  if (!file.exists(partial) || file.info(partial)$size <= 0) {
    stop("Raster export failed: ", partial)
  }
  if (!file.rename(partial, path)) stop("Could not finalize raster: ", path)
}

run_forest_conditions <- function(root_dir) {
  boundary_path <- file.path(root_dir, "data", "david-wilson", "GIS", "bdry_counpy2.shp")
  raster_dir <- file.path(root_dir, "data", "forest-layer")
  output_dir <- file.path(root_dir, "data", "forest-conditions")
  map_dir <- file.path(root_dir, "outputs", "maps")
  table_dir <- file.path(root_dir, "outputs", "tables")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(map_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir) || !dir.exists(map_dir) || !dir.exists(table_dir)) {
    stop("Could not create forest-condition output directories.")
  }

  samples <- read_condition_samples(root_dir, boundary_path)
  templates <- lapply(c(2005L, 2025L), function(year) {
    raster <- terra::rast(file.path(raster_dir, sprintf("forest-layer-%d.tif", year)))
    if (terra::nlyr(raster) < 1L || !terra::same.crs(raster, "EPSG:26915") ||
        any(terra::res(raster) != 300)) {
      stop("Expected an EPSG:26915, 300-metre forest raster for ", year, ".")
    }
    raster[[1]]
  })
  names(templates) <- c("2005", "2025")
  terra::compareGeom(templates[["2005"]], templates[["2025"]], stopOnError = TRUE)

  pooled <- samples$metrics[, lapply(.SD, function(values) {
    stats::quantile(values[is.finite(values)], c(0.05, 0.95), names = FALSE)
  }), .SDcols = condition_metrics]
  ranges <- lapply(condition_metrics, function(metric) pooled[[metric]])
  names(ranges) <- condition_metrics
  surfaces <- lapply(c(2005L, 2025L), function(year) {
    create_period_surface(
      year, templates[[as.character(year)]], samples$metrics, ranges
    )
  })
  names(surfaces) <- c("2005", "2025")

  condition_paths <- file.path(
    output_dir, c("forest-conditions-2005.tif", "forest-conditions-2025.tif")
  )
  for (i in seq_along(surfaces)) write_raster_product(surfaces[[i]], condition_paths[i])
  shared_forest <- !is.na(surfaces[["2005"]][["condition_index"]]) &
    !is.na(surfaces[["2025"]][["condition_index"]])
  change <- terra::mask(
    surfaces[["2025"]][["condition_index"]] -
      surfaces[["2005"]][["condition_index"]],
    shared_forest, maskvalues = 0
  )
  names(change) <- "index_point_change"
  change_path <- file.path(output_dir, "forest-conditions-change-2005-2025.tif")
  write_raster_product(change, change_path)

  sample_summary <- data.table::rbindlist(lapply(c(2005L, 2025L), function(year) {
    period_sites <- samples$metrics[target_year == year]
    data.table::rbindlist(lapply(condition_metrics, function(metric) {
      values <- period_sites[[metric]]
      values <- values[is.finite(values)]
      data.table::data.table(
        target_year = year,
        component = metric,
        label = unname(metric_labels[[metric]]),
        units = unname(metric_units[[metric]]),
        valid_sites = length(values),
        mean = mean(values),
        median = stats::median(values),
        p10 = unname(stats::quantile(values, 0.1)),
        p90 = unname(stats::quantile(values, 0.9))
      )
    }))
  }))
  summary_rows <- data.table::rbindlist(lapply(c(2005L, 2025L), function(year) {
    raster <- surfaces[[as.character(year)]]
    values <- terra::values(raster[["condition_index"]], mat = FALSE)
    values <- values[is.finite(values)]
    data.table::data.table(
      target_year = year, forest_cells = length(values),
      mean_index = mean(values), median_index = stats::median(values),
      p10_index = unname(stats::quantile(values, 0.1)),
      p90_index = unname(stats::quantile(values, 0.9))
    )
  }))
  data.table::fwrite(
    sample_summary,
    file.path(table_dir, "forest-conditions-sample-summary.csv")
  )
  data.table::fwrite(
    summary_rows,
    file.path(table_dir, "forest-conditions-index-summary.csv")
  )
  change_values <- terra::values(change, mat = FALSE)
  change_values <- change_values[is.finite(change_values)]
  change_summary <- data.table::data.table(
    first_target_year = 2005L,
    last_target_year = 2025L,
    shared_forest_cells = length(change_values),
    mean_index_point_change = mean(change_values),
    median_index_point_change = stats::median(change_values),
    p10_index_point_change = unname(stats::quantile(change_values, 0.1)),
    p90_index_point_change = unname(stats::quantile(change_values, 0.9)),
    increasing_cells = sum(change_values > 0),
    decreasing_cells = sum(change_values < 0),
    unchanged_cells = sum(change_values == 0)
  )
  data.table::fwrite(
    change_summary,
    file.path(table_dir, "forest-conditions-change-summary.csv")
  )

  metadata_path <- file.path(output_dir, "forest-conditions-metadata.json")
  if (file.exists(metadata_path)) stop("Refusing to overwrite metadata: ", metadata_path)
  metadata <- list(
    index_name = "Exploratory FIA forest structural-condition index",
    periods = list(
      baseline = list(target_year = 2005, measurements = "2001-2005", forest_mask = 2005),
      recent = list(target_year = 2025, measurements = "2021-2025", forest_mask = 2022)
    ),
    resolution_m = 300,
    crs = "EPSG:26915",
    component_order = condition_metrics,
    component_labels = as.list(metric_labels),
    component_units = as.list(metric_units),
    component_scaling = "Pooled FIA-site 5th-95th percentiles across both periods, clipped to 0-100",
    index_formula = "Equal-weight arithmetic mean of six component scores",
    interpolation = "Inverse-distance weighting, power 2, 32 nearest FIA sites; predicts all forest-mask cells",
    site_selection = "Latest measurement per physical FIA plot within each five-year window",
    limitations = c(
      "Exploratory plot-level interpolation, not a design-based FIA population estimate.",
      "The index describes the measured attributes and is not a validated ecological-quality or management-performance score.",
      "Higher scores are not inherently better; the equal weights and direction of indicators are provisional.",
      "Stand age is condition-reported age; its diversity is among forest conditions on each plot, not within-tree age structure.",
      "Tree-size and species diversity are based on live-tree expansion factors; species diversity is basal-area weighted.",
      "FIA public coordinates are fuzzed or swapped; no spatial cross-validation was performed.",
      "The forest masks differ by year, and change is reported only where both masks contain forest.",
      "Silvicultural system, regeneration method, canopy rugosity, landscape, riparian position, ecological community, and ownership size are not included."
    )
  )
  jsonlite::write_json(metadata, metadata_path, pretty = TRUE, auto_unbox = TRUE)

  old_mode <- tmap::tmap_mode("plot")
  on.exit(tmap::tmap_mode(old_mode), add = TRUE)
  boundary <- samples$boundary
  map_base <- tmap::tm_shape(boundary, crs = 26915, is.main = TRUE) +
    tmap::tm_polygons(fill = "#f0f0f0", col = NA)
  finish_map <- function(map, title, note) {
    map + tmap::tm_shape(boundary) + tmap::tm_borders(col = "#555555", lwd = 0.7) +
      tmap::tm_title(
        title, size = 1.1, fontface = "bold",
        position = tmap::tm_pos_out("center", "top")
      ) +
      tmap::tm_credits(note, size = 0.65,
                       position = tmap::tm_pos_out("left", "bottom")) +
      tmap::tm_scalebar(breaks = c(0, 100, 200), text.size = 0.6) +
      tmap::tm_layout(
        frame = FALSE, bg.color = "white",
        meta.margins = c(0.10, 0, 0.07, 0.23),
        legend.position = tmap::tm_pos_out("right", "center"),
        legend.title.size = 0.8, legend.text.size = 0.7
      )
  }
  score_scale <- tmap::tm_scale_intervals(
    breaks = c(0, 20, 40, 60, 80, 100),
    labels = c("0-20", "20-40", "40-60", "60-80", "80-100"),
    values = grDevices::hcl.colors(5, "YlGnBu")
  )
  index_2025 <- surfaces[["2025"]][["condition_index"]]
  index_map <- finish_map(
    map_base + tmap::tm_shape(index_2025) +
      tmap::tm_raster(
        col.scale = score_scale,
        col.legend = tmap::tm_legend(title = "Index score\n0-100", na.show = FALSE)
      ),
    "Exploratory forest conditions: 2025",
    "Equal-weight score of six FIA attributes, scaled against pooled 2001-2005 and 2021-2025 sites.\nNot an ecological-quality ranking; FIA locations are fuzzed or swapped."
  )
  component_maps <- lapply(condition_metrics, function(metric) {
    finish_map(
      map_base + tmap::tm_shape(surfaces[["2025"]][[metric]]) +
        tmap::tm_raster(
          col.scale = score_scale,
          col.legend = tmap::tm_legend(title = "Component score\n0-100", na.show = FALSE)
        ),
      metric_labels[[metric]],
      paste("2025; relative component score. Units before scaling:", metric_units[[metric]])
    )
  })
  names(component_maps) <- condition_metrics
  change_map <- finish_map(
    map_base + tmap::tm_shape(change) +
      tmap::tm_raster(
        col.scale = tmap::tm_scale_intervals(
          breaks = c(-100, -20, -10, 10, 20, 100),
          labels = c("<= -20", "-20 to -10", "-10 to +10", "+10 to +20", ">= +20"),
          midpoint = NA,
          values = c("#b2182b", "#ef8a62", "#f7f7f7", "#67a9cf", "#2166ac")
        ),
        col.legend = tmap::tm_legend(title = "Index-point change\n2025 - 2005", na.show = FALSE)
      ),
    "Change in exploratory forest conditions: 2005-2025",
    "2025 index minus 2005 index; shared forest-mask cells only.\nPositive values mean higher measured index components, not necessarily improved forest quality."
  )
  save_map <- function(map, stem, width, height) {
    for (extension in c("png", "pdf")) {
      path <- file.path(map_dir, paste0(stem, ".", extension))
      message("Exporting ", path)
      tmap::tmap_save(map, path, width = width, height = height, units = "in", dpi = 300)
      if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
        stop("Map export failed: ", path)
      }
    }
  }
  save_map(index_map, "forest-conditions-2025", 8, 8)
  save_map(change_map, "forest-conditions-change-2005-2025", 8, 8)
  component_panel <- tmap::tmap_arrange(
    component_maps, ncol = 2, nrow = 3, sync = TRUE
  )
  save_map(component_panel, "forest-conditions-components-2025", 14, 18)
  message(
    "Saved 2005/2025 condition rasters, shared-mask change raster, component summaries, ",
    "and maps under data/forest-conditions, outputs/tables, and outputs/maps."
  )
  invisible(list(surfaces = surfaces, change = change))
}

run_forest_conditions(root_dir)
