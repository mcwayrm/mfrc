# Map watershed-level NDR differences per hectare of converted family-forest buffer.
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
  if (length(script_argument) != 1L) stop("Run with Rscript or source() using the script path.")
  script_path <- sub("^--file=", "", script_argument)
}
root_dir <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))

per_buffer_hectare <- function(value, area) {
  if (length(value) != length(area) || any(!is.finite(value) | value < 0) ||
      any(!is.finite(area) | area < 0)) stop("Invalid watershed values or buffer areas.")
  result <- rep(NA_real_, length(value))
  result[area > 0] <- value[area > 0] / area[area > 0]
  result
}

create_water_quality_maps <- function(
    root_dir, config_path = file.path(root_dir, "data", "water-quality", "ndr-config.json"),
    output_label = "water-quality") {
  result_path <- file.path(root_dir, "outputs", "maps", paste0(output_label, "-by-watershed.gpkg"))
  if (!file.exists(config_path) || !file.exists(result_path)) {
    stop("Missing water-quality configuration or watershed results.")
  }
  config <- jsonlite::fromJSON(config_path, simplifyVector = FALSE)
  resolve_path <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
      stop("Scenario land-cover path must be a non-empty string.")
    }
    if (!grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", path, perl = TRUE)) {
      path <- file.path(root_dir, path)
    }
    normalizePath(path, mustWork = TRUE)
  }
  current <- terra::rast(resolve_path(config$scenarios$with_family_forest_buffers$lulc_path))
  counterfactual <- terra::rast(resolve_path(config$scenarios$without_family_forest_buffers$lulc_path))
  terra::compareGeom(current, counterfactual, stopOnError = TRUE)
  if (terra::nlyr(current) != 1L || terra::nlyr(counterfactual) != 1L ||
      any(abs(terra::res(current) - 100) > 1e-6) ||
      !terra::same.crs(current, "EPSG:26915")) {
    stop("Expected matching single-layer 100 m EPSG:26915 scenario rasters.")
  }

  watersheds <- sf::st_read(result_path, quiet = TRUE)
  fields <- c("nitrogen_avoided_export_kg_year", "phosphorus_avoided_export_kg_year",
              "total_annual_value_usd_low", "total_annual_value_usd_high")
  if (!nrow(watersheds) || !all(fields %in% names(watersheds)) ||
      is.na(sf::st_crs(watersheds)) || any(!sf::st_is_valid(watersheds))) {
    stop("Watershed results are invalid or lack nutrient and value fields.")
  }
  if (!isTRUE(sf::st_crs(watersheds) == sf::st_crs(26915))) {
    stop("Watershed results and scenario rasters must use EPSG:26915.")
  }
  watersheds$map_id <- seq_len(nrow(watersheds))
  zone <- terra::rasterize(terra::vect(watersheds), current, field = "map_id")
  missing_mismatch <- terra::global(xor(is.na(current), is.na(counterfactual)),
                                    "sum", na.rm = TRUE)[1, 1]
  changed <- !is.na(current) & !is.na(counterfactual) & current != counterfactual
  invalid_conversion <- terra::global(changed & (current != 4 | counterfactual != 2),
                                      "sum", na.rm = TRUE)[1, 1]
  total_cells <- terra::global(changed, "sum", na.rm = TRUE)[1, 1]
  counts <- terra::zonal(terra::ifel(changed, 1, 0), zone, "sum", na.rm = TRUE)
  area <- counts[[2]][match(watersheds$map_id, counts[[1]])]
  area[is.na(area)] <- 0
  if (missing_mismatch != 0 || invalid_conversion != 0 || total_cells <= 0 ||
      sum(area) != total_cells) {
    stop("Scenario rasters have invalid differences or converted cells outside watershed zones.")
  }
  watersheds$buffer_ha <- area
  for (field in fields) {
    watersheds[[paste0(field, "_per_ha")]] <- per_buffer_hectare(watersheds[[field]], area)
  }
  omitted <- area == 0 & (watersheds[[fields[1]]] > 0 | watersheds[[fields[2]]] > 0)
  if (any(omitted)) {
    warning(sum(omitted), " watersheds have no converted area but nonzero modeled reductions; ",
            "their per-hectare values cannot be mapped.")
  }

  map_paths <- file.path(root_dir, "outputs", "maps",
                         paste0(rep(paste0(output_label, c("-avoided-export", "-gep-value")),
                                    each = 2), ".", rep(c("pdf", "png"), 2)))
  if (any(file.exists(map_paths))) {
    stop("Refusing to overwrite maps: ", paste(map_paths[file.exists(map_paths)], collapse = ", "))
  }
  map_panel <- function(field, title, legend_title) {
    ggplot2::ggplot(watersheds) +
      ggplot2::geom_sf(ggplot2::aes(fill = .data[[field]]), colour = "#777777", linewidth = 0.15) +
      ggplot2::scale_fill_viridis_c(trans = "log1p", na.value = "#dddddd",
                                   name = legend_title,
                                   breaks = function(limits) {
                                     expm1(seq(0, log1p(limits[2]), length.out = 4))
                                   },
                                   labels = function(values) format(signif(values, 2), trim = TRUE),
                                   guide = ggplot2::guide_colourbar(
                                     title.position = "top", barwidth = grid::unit(4.5, "cm")
                                   )) +
      ggplot2::labs(title = title) +
      ggplot2::theme_void() +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = 0.5),
                     legend.position = "bottom", legend.title = ggplot2::element_text(size = 8),
                     legend.text = ggplot2::element_text(size = 7))
  }
  panels <- list(
    map_panel(paste0(fields[1], "_per_ha"), "Nitrogen", "kg N / buffer ha / year"),
    map_panel(paste0(fields[2], "_per_ha"), "Phosphorus", "kg P / buffer ha / year"),
    map_panel(paste0(fields[3], "_per_ha"), "Low cost proxy", "USD / buffer ha / year"),
    map_panel(paste0(fields[4], "_per_ha"), "High cost proxy", "USD / buffer ha / year")
  )
  for (index in seq_along(map_paths)) {
    path <- map_paths[index]
    if (grepl("\\.png$", path)) {
      grDevices::png(path, width = 10, height = 5, units = "in", res = 300)
    } else {
      grDevices::pdf(path, width = 10, height = 5)
    }
    tryCatch({
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
      first <- if (index <= 2L) 1L else 3L
      print(panels[[first]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      print(panels[[first + 1L]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
      grid::popViewport()
    }, finally = grDevices::dev.off())
    if (!file.exists(path) || file.info(path)$size <= 0) stop("Map export failed: ", path)
  }
  message("Saved watershed maps; converted buffer area: ", sum(area), " ha.")
  invisible(watersheds)
}

if (sys.nframe() == 0L) create_water_quality_maps(root_dir)
