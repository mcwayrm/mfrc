# Year-specific land-cover scenarios with fixed ownership, hydrography and prices.
required <- c("terra", "sf", "jsonlite", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this script with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)))
source(file.path(root, "scripts", "task-value-water-quality.R"))
source(file.path(root, "scripts", "task-visualize-water-quality.R"))
source(file.path(root, "scripts", "water-quality-inputs.R"))

years <- c(2005L, 2010L, 2015L, 2020L, 2025L)
esa_years <- c(2005L, 2010L, 2015L, 2020L, 2022L)
base_path <- file.path(root, "data", "water-quality", "ndr-config.json")
base <- jsonlite::fromJSON(base_path, simplifyVector = FALSE)
history_dir <- file.path(root, "data", "water-quality", "history")
series_path <- file.path(root, "outputs", "tables", "water-quality-time-series.csv")
figure_paths <- file.path(root, "outputs", "figures",
                          paste0("water-quality-time-series.", c("png", "pdf")))
config_paths <- file.path(history_dir, paste0("ndr-config-", years, ".json"))
if (any(file.exists(c(series_path, figure_paths, config_paths)))) {
  stop("Refusing to overwrite water-quality history configuration or outputs.")
}
esa_dir <- "G:\\Shared drives\\NatCapTEEMs\\Files\\base_data\\lulc\\esa"
esa_paths <- file.path(esa_dir, paste0("lulc_esa_", esa_years, ".tif"))
crosswalk_path <- "G:\\Shared drives\\NatCapTEEMs\\Files\\base_data\\seals\\default_inputs\\esa_seals7_correspondence.csv"
ownership <- file.path(root, "data", "forest-ownership", "forest-ownership-2022-100m.tif")
hydro_zip <- file.path(root, "data", "DNR-hydropgraphy", "water_dnr_hydrography.zip")
if (any(!file.exists(c(esa_paths, crosswalk_path, ownership, hydro_zip)))) {
  stop("Missing historical land cover, crosswalk, ownership or hydrography.")
}
dir.create(history_dir, recursive = TRUE, showWarnings = FALSE)
grid <- terra::rast(resolve_repo_path(root, base$scenarios$with_family_forest_buffers$lulc_path))
state_mask <- !is.na(grid)
message("Building fixed circa-2022 family-ownership and hydrography buffer mask.")
buffer_mask <- ndr_family_buffer_mask(grid, ownership, hydro_zip)
crosswalk <- utils::read.csv(crosswalk_path)
table <- utils::read.csv(resolve_repo_path(root, base$common$biophysical_table_path))
if (anyDuplicated(crosswalk$src_id) || !all(crosswalk$dst_id %in% table$lucode)) {
  stop("Invalid ESA crosswalk.")
}
options_raster <- list(datatype = "INT1U", NAflag = 255,
                       gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
series <- vector("list", length(years))
for (i in seq_along(years)) {
  year <- years[i]
  config <- base
  config$target_year <- year
  config$esa_mask_year <- esa_years[i]
  config$history_basis <- "Year-specific ESA; fixed circa-2022 ownership, hydrography, DEM, PRISM normals, biophysical parameters and nominal 2014-era cost proxies"
  if (year != 2025L) {
    esa <- terra::project(terra::rast(esa_paths[i]), grid, method = "near")
    esa <- terra::ifel(state_mask, esa, NA)
    landcover <- terra::classify(esa, as.matrix(crosswalk[, c("src_id", "dst_id")]), others = NA)
    if (terra::global(state_mask & is.na(landcover), "sum", na.rm = TRUE)[1, 1] != 0) {
      stop("Historical land cover lacks coverage of the current Minnesota mask: ", year)
    }
    counterfactual <- ndr_buffer_counterfactual(esa, landcover, buffer_mask)
    current_path <- file.path(history_dir, paste0("lulc-current-", year, ".tif"))
    counter_path <- file.path(history_dir, paste0("lulc-without-buffers-", year, ".tif"))
    terra::writeRaster(landcover, current_path, wopt = options_raster)
    terra::writeRaster(counterfactual, counter_path, wopt = options_raster)
    config$scenarios$with_family_forest_buffers$lulc_path <- current_path
    config$scenarios$without_family_forest_buffers$lulc_path <- counter_path
    config$scenarios$with_family_forest_buffers$workspace_dir <-
      file.path(history_dir, as.character(year), "with-buffers")
    config$scenarios$without_family_forest_buffers$workspace_dir <-
      file.path(history_dir, as.character(year), "without-buffers")
  } else {
    # Verify that the reused 2022 run matches the historical eligibility rule.
    esa <- terra::project(terra::rast(esa_paths[i]), grid, method = "near")
    esa <- terra::ifel(state_mask, esa, NA)
    expected <- ndr_buffer_counterfactual(esa, grid, buffer_mask)
    actual <- terra::rast(resolve_repo_path(root, config$scenarios$without_family_forest_buffers$lulc_path))
    if (terra::global(expected != actual, "sum", na.rm = TRUE)[1, 1] != 0) {
      stop("The existing 2022 counterfactual does not match the shared buffer rule.")
    }
  }
  jsonlite::write_json(config, config_paths[i], auto_unbox = TRUE, pretty = TRUE)
  label <- paste0("water-quality-", year)
  summary <- run_water_quality(root, config_paths[i], label, execute_model = year != 2025L)
  mapped <- create_water_quality_maps(root, config_paths[i], label)
  area <- sum(mapped$buffer_ha)
  if (!is.finite(area) || area <= 0) stop("No eligible buffer area in ", year)
  summary$esa_mask_year <- esa_years[i]
  summary$buffer_area_ha <- area
  for (nutrient in c("nitrogen", "phosphorus")) {
    summary[[paste0(nutrient, "_avoided_kg_ha_year")]] <-
      summary[[paste0(nutrient, "_avoided_kg_year")]] / area
    for (bound in c("low", "high")) {
      summary[[paste0(nutrient, "_value_usd_ha_year_", bound)]] <-
        summary[[paste0(nutrient, "_value_usd_year_", bound)]] / area
    }
  }
  summary$total_value_usd_ha_year_low <- summary$total_annual_value_usd_low / area
  summary$total_value_usd_ha_year_high <- summary$total_annual_value_usd_high / area
  summary$history_basis <- config$history_basis
  series[[i]] <- summary
  utils::write.csv(sf::st_drop_geometry(mapped),
                   file.path(root, "outputs", "tables", paste0(label, "-per-hectare.csv")),
                   row.names = FALSE)
}
series <- do.call(rbind, series)
utils::write.csv(series, series_path, row.names = FALSE)
dir.create(dirname(figure_paths[1]), recursive = TRUE, showWarnings = FALSE)
for (path in figure_paths) {
  if (grepl("\\.png$", path)) grDevices::png(path, width = 8, height = 7, units = "in", res = 300)
  else grDevices::pdf(path, width = 8, height = 7)
  tryCatch({
    graphics::par(mfrow = c(2, 1), mar = c(4, 5, 3, 1), las = 1)
    for (per_ha in c(TRUE, FALSE)) {
      low <- if (per_ha) series$total_value_usd_ha_year_low else series$total_annual_value_usd_low / 1e6
      high <- if (per_ha) series$total_value_usd_ha_year_high else series$total_annual_value_usd_high / 1e6
      graphics::plot(years, high, type = "n", ylim = c(0, max(high) * 1.1), xaxt = "n",
                     xlab = "Land-cover composite year", ylab = if (per_ha) "USD / buffer ha / year" else "Million USD / year",
                     main = if (per_ha) "Water-quality cost proxies per eligible buffer hectare" else "Total annual water-quality cost proxies")
      graphics::polygon(c(years, rev(years)), c(low, rev(high)), col = "#d1e5f0", border = NA)
      graphics::lines(years, low, type = "o", pch = 16, col = "#2166ac")
      graphics::lines(years, high, type = "o", pch = 16, col = "#b35806")
      graphics::axis(1, at = years)
      graphics::legend("topleft", c("Low cost proxy", "High cost proxy"),
                       col = c("#2166ac", "#b35806"), lty = 1, pch = 16, bty = "n", cex = 0.8)
    }
  }, finally = grDevices::dev.off())
}
message("Saved five-interval water-quality scenarios; 2025 uses ESA 2022 and the verified existing NDR run.")
