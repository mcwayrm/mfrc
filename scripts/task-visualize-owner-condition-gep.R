# Heatmap annual service-value sums by 2025 condition-index band and owner.
# Dollar values retain source price bases and are not an inflation-harmonized GEP.

required_packages <- c("terra", "sf", "jsonlite", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required R packages: ", paste(missing_packages, collapse = ", "))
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
script_path <- normalizePath(script_path, mustWork = TRUE)
root_dir <- dirname(dirname(script_path))
source(file.path(dirname(script_path), "compare-value-common.R"), local = TRUE)

resolve_input_path <- function(root_dir, path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("Configured input paths must be non-empty strings.")
  }
  if (!grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", path, perl = TRUE)) {
    path <- file.path(root_dir, path)
  }
  normalizePath(path, winslash = "\\", mustWork = TRUE)
}

create_water_value_surface <- function(root_dir, year, template, cells) {
  config_path <- if (year == 2025L) {
    file.path(root_dir, "data", "water-quality", "history", "ndr-config-2025.json")
  } else {
    file.path(root_dir, "data", "water-quality", "history",
              sprintf("ndr-config-%d.json", year))
  }
  geopackage_path <- file.path(
    root_dir, "outputs", "maps", sprintf("water-quality-%d-by-watershed.gpkg", year)
  )
  hectare_table_path <- file.path(
    root_dir, "outputs", "tables", sprintf("water-quality-%d-per-hectare.csv", year)
  )
  inputs <- c(config_path, geopackage_path, hectare_table_path)
  if (any(!file.exists(inputs))) {
    stop("Missing water-quality inputs: ",
         paste(inputs[!file.exists(inputs)], collapse = ", "))
  }

  config <- jsonlite::fromJSON(config_path, simplifyVector = FALSE)
  current_path <- resolve_input_path(
    root_dir, config$scenarios$with_family_forest_buffers$lulc_path
  )
  counterfactual_path <- resolve_input_path(
    root_dir, config$scenarios$without_family_forest_buffers$lulc_path
  )
  current <- terra::rast(current_path)
  counterfactual <- terra::rast(counterfactual_path)
  terra::compareGeom(current, counterfactual, stopOnError = TRUE)
  if (terra::nlyr(current) != 1L || any(abs(terra::res(current) - 100) > 1e-6) ||
      !terra::same.crs(current, "EPSG:26915")) {
    stop("Expected matching 100 m EPSG:26915 water-quality scenarios.")
  }

  watersheds <- sf::st_read(geopackage_path, quiet = TRUE)
  table <- utils::read.csv(hectare_table_path, stringsAsFactors = FALSE)
  required_table_fields <- c(
    "ws_id", "map_id", "buffer_ha", "total_annual_value_usd_high_per_ha"
  )
  required_shape_fields <- c("ws_id", "total_annual_value_usd_high")
  if (!nrow(watersheds) || !all(required_shape_fields %in% names(watersheds)) ||
      !all(required_table_fields %in% names(table)) ||
      is.na(sf::st_crs(watersheds)) ||
      !isTRUE(sf::st_crs(watersheds) == sf::st_crs(26915)) ||
      any(!sf::st_is_valid(watersheds))) {
    stop("Water-quality watershed data are missing fields, CRS or valid geometry.")
  }
  if (anyDuplicated(as.character(watersheds$ws_id)) ||
      anyDuplicated(as.character(table$ws_id)) ||
      anyDuplicated(table$map_id)) {
    stop("Water-quality watershed identifiers must be unique.")
  }
  match_rows <- match(as.character(watersheds$ws_id), as.character(table$ws_id))
  if (anyNA(match_rows) || nrow(watersheds) != nrow(table)) {
    stop("Water-quality watershed tables do not match their geometries.")
  }
  table <- table[match_rows, , drop = FALSE]
  watersheds$map_id <- table$map_id
  expected_total <- sum(watersheds$total_annual_value_usd_high)
  table_rate <- table$total_annual_value_usd_high_per_ha
  table_rate[table$buffer_ha == 0] <- 0
  expected_from_rates <- sum(table_rate * table$buffer_ha)
  if (!is.finite(expected_total) || expected_total <= 0 ||
      abs(expected_total - expected_from_rates) > max(1, expected_total * 1e-8)) {
    stop("High water-quality value totals do not reconcile to the buffer rates.")
  }

  changed <- !is.na(current) & !is.na(counterfactual) & current != counterfactual
  zone <- terra::rasterize(
    terra::vect(watersheds), current, field = "map_id", background = NA
  )
  counts <- terra::zonal(
    terra::ifel(changed, 1, 0), zone, "sum", na.rm = TRUE
  )
  observed_area <- numeric(nrow(table))
  count_match <- match(table$map_id, counts[[1]])
  observed_area[!is.na(count_match)] <-
    counts[[2]][count_match[!is.na(count_match)]] *
    prod(terra::res(current)) / 10000
  if (any(abs(observed_area - table$buffer_ha) > 0.01)) {
    stop("Water-quality buffer areas do not reconcile to the scenario rasters.")
  }

  rate_by_watershed <- table_rate
  watershed_rate <- terra::subst(
    zone, from = table$map_id, to = rate_by_watershed, others = 0
  )
  eligible_rate <- terra::ifel(changed, watershed_rate, 0)
  eligible_rate <- terra::ifel(is.na(eligible_rate), 0, eligible_rate)
  temp_path <- tempfile(fileext = ".tif")
  on.exit(unlink(temp_path), add = TRUE)
  projected <- terra::project(
    eligible_rate, template, method = "average",
    filename = temp_path, overwrite = TRUE,
    wopt = list(datatype = "FLT4S", NAflag = -9999,
                gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  )
  projected_values <- terra::values(projected, mat = FALSE)
  mapped_total <- sum(projected_values, na.rm = TRUE) *
    prod(terra::res(template)) / 10000
  if (!is.finite(mapped_total) ||
      abs(mapped_total - expected_total) > expected_total * 0.03) {
    stop(
      "Projected high water-quality values do not reconcile to watershed totals: ",
      format(mapped_total, digits = 12), " versus ",
      format(expected_total, digits = 12)
    )
  }
  projected_values[cells]
}

aggregate_owner_condition <- function(
    service_values, water_cell_total, owner_fractions, owner_codes,
    owner_labels, condition_band, condition_labels, cell_area_ha) {
  rows <- vector("list", length(owner_codes) * length(condition_labels))
  row_index <- 0L
  for (owner_index in seq_along(owner_codes)) {
    for (band_index in seq_along(condition_labels)) {
      row_index <- row_index + 1L
      selected <- condition_band == band_index
      weights <- owner_fractions[selected, owner_index]
      area_ha <- sum(weights) * cell_area_ha
      if (!is.finite(area_ha) || area_ha <= 0) {
        component_values <- rep(NA_real_, length(service_values))
        names(component_values) <- names(service_values)
        water_value <- NA_real_
      } else {
        component_values <- vapply(service_values, function(values) {
          sum(values[selected] * weights, na.rm = TRUE) *
            cell_area_ha / area_ha
        }, numeric(1))
        water_value <- if (owner_codes[owner_index] == 3L) {
          sum(water_cell_total[selected], na.rm = TRUE) / area_ha
        } else {
          0
        }
      }
      rows[[row_index]] <- data.frame(
        ownership_code = owner_codes[owner_index],
        ownership_class = owner_labels[owner_index],
        condition_band = condition_labels[band_index],
        forest_area_ha = area_ha,
        timber_usd_per_ha_year = component_values[["timber"]],
        carbon_change_usd_per_ha_year = component_values[["carbon_change"]],
        landbird_usd_per_ha_year = component_values[["landbird"]],
        air_quality_usd_per_ha_year = component_values[["air_quality"]],
        water_quality_usd_per_ha_year = water_value,
        total_usd_per_ha_year = sum(component_values) + water_value,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

make_value_heatmap <- function(data, owner_levels, condition_levels, title,
                               legend_title, change = FALSE) {
  data$ownership_display <- factor(data$ownership_display, levels = owner_levels)
  data$condition_band <- factor(data$condition_band, levels = condition_levels)
  data$label <- if (change) {
    ifelse(is.finite(data$value), sprintf("%.1f%%", data$value), "")
  } else {
    ifelse(is.finite(data$value),
           format(round(data$value), big.mark = ",", scientific = FALSE, trim = TRUE),
           "")
  }
  plot <- ggplot2::ggplot(
    data, ggplot2::aes(x = ownership_display, y = condition_band, fill = value)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.45) +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 2.7) +
    ggplot2::labs(
      title = title, x = NULL, y = "2025 condition-index score",
      fill = legend_title
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 11),
      axis.text.x = ggplot2::element_text(size = 7.5, lineheight = 0.9),
      axis.text.y = ggplot2::element_text(size = 8),
      axis.title.y = ggplot2::element_text(size = 8),
      panel.grid = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 7.5),
      legend.text = ggplot2::element_text(size = 7),
      plot.margin = grid::unit(c(5, 6, 3, 5), "pt")
    )
  if (change) {
      absolute_changes <- abs(data$value[is.finite(data$value)])
      limit <- max(stats::quantile(
        absolute_changes, 0.95, names = FALSE
      ), 1)
    plot <- plot + ggplot2::scale_fill_gradient2(
      low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
        midpoint = 0, limits = c(-limit, limit),
        oob = function(x, range) pmax(range[1], pmin(x, range[2])),
        na.value = "#d9d9d9"
    )
  } else {
    plot <- plot + ggplot2::scale_fill_viridis_c(
      option = "C", begin = 0.08, end = 0.92, na.value = "#d9d9d9"
    )
  }
  plot
}

run_owner_condition_gep <- function(root_dir) {
  years <- c(2010L, 2025L)
  message("Loading ownership, condition, forest-mask and service rasters.")
  service_specs <- list(
    timber = "gep-timber-%d.tif",
    carbon_change = "gep-carbon-sequestration-%d.tif",
    landbird = "gep-biodiversity-%d.tif",
    air_quality = "gep-air-quality-%d.tif"
  )
  condition_path <- file.path(
    root_dir, "data", "forest-conditions", "forest-conditions-2025.tif"
  )
  owner_path <- file.path(
    root_dir, "data", "forest-ownership", "forest-ownership-2022-100m.tif"
  )
  owner_metadata_path <- sub("\\.tif$", ".json", owner_path)
  forest_paths <- file.path(
    root_dir, "data", "forest-layer", sprintf("forest-layer-%d.tif", years)
  )
  required_inputs <- c(condition_path, owner_path, owner_metadata_path, forest_paths)
  if (any(!file.exists(required_inputs))) {
    stop("Missing ownership, condition or forest-mask input: ",
         paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
  }

  condition_raster <- terra::rast(condition_path)
  if (!"condition_index" %in% names(condition_raster)) {
    stop("The 2025 condition raster has no condition_index layer.")
  }
  template <- condition_raster[["condition_index"]]
  forest_masks <- lapply(forest_paths, function(path) terra::rast(path)[[1]])
  names(forest_masks) <- as.character(years)
  for (forest in forest_masks) terra::compareGeom(template, forest, stopOnError = TRUE)
  service_paths <- lapply(service_specs, function(pattern) {
    file.path(root_dir, "data", "GEP", sprintf(pattern, years))
  })
  for (paths in service_paths) {
    if (any(!file.exists(paths))) {
      stop("Missing annual value raster: ", paste(paths[!file.exists(paths)], collapse = ", "))
    }
    for (path in paths) {
      value_raster <- terra::rast(path)
      terra::compareGeom(template, value_raster[[1]], stopOnError = TRUE)
    }
  }

  condition_all <- terra::values(template, mat = FALSE)
  forest_all <- lapply(forest_masks, terra::values, mat = FALSE)
  candidate <- which(
    is.finite(condition_all) &
      is.finite(forest_all[[1]]) &
      is.finite(forest_all[[2]])
  )
  if (!length(candidate)) stop("No shared forest cells have 2025 condition scores.")
  condition_values <- condition_all[candidate]
  if (any(condition_values < 0 | condition_values > 100)) {
    stop("Condition-index scores must lie between 0 and 100.")
  }
  condition_labels <- c("0-<20", "20-<40", "40-<60", "60-<80", "80-100")
  condition_band <- pmin(5L, as.integer(floor(condition_values / 20)) + 1L)

  service_values <- setNames(vector("list", length(years)), as.character(years))
  finite_support <- rep(TRUE, length(candidate))
  for (year in years) {
    year_values <- lapply(names(service_specs), function(service) {
      path <- file.path(root_dir, "data", "GEP",
                        sprintf(service_specs[[service]], year))
      raster <- terra::rast(path)[[1]]
      values <- terra::values(raster, mat = FALSE)[candidate]
      names(values) <- service
      values
    })
    names(year_values) <- names(service_specs)
    for (values in year_values) finite_support <- finite_support & is.finite(values)
    service_values[[as.character(year)]] <- year_values
  }
  if (!any(finite_support)) stop("Annual value rasters have no shared valid support.")
  if (mean(finite_support) < 0.98) {
    stop(
      "Only ", round(100 * mean(finite_support), 2),
      "% of shared forest cells have all annual value estimates."
    )
  }
  if (any(!finite_support)) {
    message("Excluding ", sum(!finite_support),
            " shared forest cells with missing annual value predictions.")
  }
  message("Projecting fractional ownership weights to the condition grid.")
  candidate <- candidate[finite_support]
  condition_band <- condition_band[finite_support]
  for (year in years) {
    service_values[[as.character(year)]] <- lapply(
      service_values[[as.character(year)]], `[`, finite_support
    )
  }

  ownership <- terra::rast(owner_path)
  owner_metadata <- jsonlite::fromJSON(owner_metadata_path, simplifyVector = FALSE)
  owner_codes <- c(0L, 3L:8L)
  owner_labels_all <- vapply(as.character(0:8), function(code) {
    as.character(owner_metadata$class_codes[[code]])
  }, character(1))
  owner_labels <- owner_labels_all[owner_codes + 1L]
  owner_fractions <- project_owner_fractions(
    ownership, template, candidate, owner_codes
  )
  colnames(owner_fractions) <- owner_labels
  cell_area_ha <- prod(terra::res(template)) / 10000

  message("Allocating high-scenario water-quality values to the condition grid.")
  water_surfaces <- lapply(years, function(year) {
    create_water_value_surface(root_dir, year, template, candidate)
  })
  names(water_surfaces) <- as.character(years)
  water_cell_total <- lapply(water_surfaces, function(values) values * cell_area_ha)

  message("Aggregating annual value rates and drawing heatmaps.")
  owner_area <- colSums(owner_fractions) * cell_area_ha
  owner_order <- order(owner_area, decreasing = TRUE)
  owner_codes <- owner_codes[owner_order]
  owner_labels <- owner_labels[owner_order]
  owner_fractions <- owner_fractions[, owner_order, drop = FALSE]

  summaries <- lapply(years, function(year) {
    aggregate_owner_condition(
      service_values[[as.character(year)]],
      water_cell_total[[as.character(year)]],
      owner_fractions, owner_codes, owner_labels,
      condition_band, condition_labels, cell_area_ha
    )
  })
  names(summaries) <- as.character(years)
  comparison <- merge(
    summaries[["2010"]], summaries[["2025"]],
    by = c("ownership_code", "ownership_class", "condition_band", "forest_area_ha"),
    suffixes = c("_2010", "_2025"), sort = FALSE
  )
  comparison$pct_change_2010_2025 <- ifelse(
    is.finite(comparison$total_usd_per_ha_year_2010) &
      comparison$total_usd_per_ha_year_2010 > 0,
    100 * (comparison$total_usd_per_ha_year_2025 -
             comparison$total_usd_per_ha_year_2010) /
      comparison$total_usd_per_ha_year_2010,
    NA_real_
  )

  labels_by_owner <- setNames(
    sprintf("%s\n(%.2f Mha)", owner_labels,
            owner_area[owner_order] / 1e6),
    owner_labels
  )
  to_plot_data <- function(data, value_column) {
    data.frame(
      ownership_class = data$ownership_class,
      ownership_display = unname(labels_by_owner[data$ownership_class]),
      condition_band = data$condition_band,
      value = data[[value_column]],
      stringsAsFactors = FALSE
    )
  }
  owner_levels <- unname(labels_by_owner[owner_labels])
  value_plot <- make_value_heatmap(
    to_plot_data(summaries[["2025"]], "total_usd_per_ha_year"),
    owner_levels, condition_labels,
    "2025 annual value-rate sum (USD per forest ha/year)",
    "USD / ha / year"
  )
  change_plot <- make_value_heatmap(
    to_plot_data(comparison, "pct_change_2010_2025"),
    owner_levels, condition_labels,
    "Percent change in annual value-rate sum, 2010-2025",
    "Percent change", change = TRUE
  )

  output_paths <- file.path(
    root_dir,
    c("outputs/tables/gep-owner-condition-sum-2025.csv",
      "outputs/tables/gep-owner-condition-change-2010-2025.csv",
      "outputs/figures/owner-condition-gep-heatmaps.png",
      "outputs/figures/owner-condition-gep-heatmaps.pdf")
  )
  existing <- output_paths[file.exists(output_paths)]
  if (length(existing)) {
    stop("Refusing to overwrite owner-condition heatmap outputs: ",
         paste(existing, collapse = ", "))
  }
  for (directory in unique(dirname(output_paths))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Could not create output directory: ", directory)
  }
  utils::write.csv(summaries[["2025"]], output_paths[1], row.names = FALSE, na = "")
  utils::write.csv(comparison, output_paths[2], row.names = FALSE, na = "")

  for (path in output_paths[3:4]) {
    if (grepl("\\.png$", path)) {
      grDevices::png(path, width = 12, height = 9, units = "in", res = 300)
    } else {
      grDevices::pdf(path, width = 12, height = 9, onefile = TRUE)
    }
    tryCatch({
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
      print(value_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      print(change_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
      grid::popViewport()
    }, finally = grDevices::dev.off())
    if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
      stop("Heatmap export failed: ", path)
    }
  }

  message(
    "Saved 2025 and 2010-2025 owner-condition heatmaps on ",
    length(candidate), " shared forest cells. ",
    "The annual value sum uses timber, live-carbon change, landbird habitat, ",
    "PM2.5 air quality and the high water-quality cost proxy."
  )
  print(summaries[["2025"]][
    order(summaries[["2025"]]$ownership_code,
          summaries[["2025"]]$condition_band),
    c("ownership_class", "condition_band", "forest_area_ha",
      "total_usd_per_ha_year")
  ], row.names = FALSE)
  invisible(list(
    summary_2025 = summaries[["2025"]],
    comparison = comparison,
    outputs = output_paths
  ))
}

if (sys.nframe() == 0L) run_owner_condition_gep(root_dir)
