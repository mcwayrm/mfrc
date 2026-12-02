# Prepare exploratory Minnesota inputs for the matched InVEST NDR scenarios.
required <- c("terra", "sf", "jsonlite", "curl")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this script with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)))
out <- file.path(root, "data", "water-quality")
inputs <- file.path(out, "inputs")
raw <- file.path(out, "source-data")
dir.create(inputs, recursive = TRUE, showWarnings = FALSE)
dir.create(raw, recursive = TRUE, showWarnings = FALSE)

esa <- "G:\\Shared drives\\NatCapTEEMs\\Files\\base_data\\lulc\\esa\\lulc_esa_2022.tif"
crosswalk <- "G:\\Shared drives\\NatCapTEEMs\\Files\\base_data\\seals\\default_inputs\\esa_seals7_correspondence.csv"
biophysical <- "F:\\apec_8601\\env8601_project\\base_data\\invest\\esa_and_modis_biophysical_table.csv"
watersheds <- "F:\\apec_8601\\env8601_project\\base_data\\invest\\watershed2.shp"
boundary <- file.path(root, "data", "david-wilson", "GIS", "bdry_counpy2.shp")
template <- file.path(root, "data", "forest-layer", "forest-layer-2025.tif")
ownership <- file.path(root, "data", "forest-ownership", "forest-ownership-2022-100m.tif")
hydro_zip <- file.path(root, "data", "DNR-hydropgraphy", "water_dnr_hydrography.zip")
invest <- file.path(Sys.getenv("LOCALAPPDATA"), "Programs", "InVEST 3.14.3 Workbench",
                    "resources", "invest", "invest.exe")
sources <- c(esa, crosswalk, biophysical, watersheds, boundary, template, ownership,
             hydro_zip, invest)
if (any(!file.exists(sources))) stop("Missing inputs: ", paste(sources[!file.exists(sources)], collapse = ", "))

paths <- file.path(inputs, c("watersheds-mn.gpkg", "ndr-biophysical-table.csv",
                            "dem-3dep-100m.tif", "precipitation-1991-2020.tif",
                            "lulc-current.tif", "lulc-without-buffers.tif"))
config_path <- file.path(out, "ndr-config.json")
if (any(file.exists(c(paths, config_path)))) {
  stop("Refusing to overwrite prepared NDR inputs or configuration.")
}

# Keep whole USGS source tiles around the state; clip reporting watersheds only.
api <- paste0(
  "https://tnmaccess.nationalmap.gov/api/v1/products?",
  "datasets=National%20Elevation%20Dataset%20%28NED%29%201%20arc-second",
  "&bbox=-97.3%2C43.4%2C-89.4%2C49.5&max=1000"
)
metadata <- jsonlite::fromJSON(api)
if (length(metadata$errors) || metadata$total > nrow(metadata$items)) {
  stop("USGS product query returned errors or incomplete results.")
}
items <- metadata$items
items <- items[grepl("^USGS 1 Arc Second n[0-9]+w[0-9]+ [0-9]{8}$", items$title) &
                 grepl("\\.tif$", items$downloadURL), , drop = FALSE]
items$tile <- sub("^USGS 1 Arc Second (n[0-9]+w[0-9]+) .*$", "\\1", items$title)
items <- items[order(items$tile, items$publicationDate, decreasing = TRUE), ]
items <- items[!duplicated(items$tile), ]
if (nrow(items) < 40L) stop("Unexpectedly few 3DEP source tiles.")
tile_dir <- file.path(raw, "3dep")
dir.create(tile_dir, showWarnings = FALSE)
options(timeout = max(1800, getOption("timeout")))
download_checked <- function(url, destination) {
  response <- curl::curl_fetch_memory(
    url, handle = curl::new_handle(nobody = TRUE, followlocation = TRUE)
  )
  expected_bytes <- as.numeric(curl::parse_headers_list(response$headers)[["content-length"]])
  if (response$status_code != 200L || length(expected_bytes) != 1L ||
      !is.finite(expected_bytes) || expected_bytes <= 0) {
    stop("Unable to verify download size: ", url)
  }
  if (file.exists(destination)) {
    if (file.info(destination)$size == expected_bytes) return(invisible(NULL))
    stop("Existing download has an unexpected size: ", destination)
  }
  partial <- paste0(destination, ".part")
  if (!file.exists(partial)) {
    status <- utils::download.file(url, partial, mode = "wb", quiet = TRUE)
    if (status != 0) stop("Download failed: ", url)
  }
  if (!file.exists(partial) || file.info(partial)$size != expected_bytes) {
    stop("Inspect or remove incomplete download before retrying: ", partial)
  }
  if (!file.rename(partial, destination)) stop("Could not finalize download: ", destination)
}
tile_paths <- file.path(tile_dir, basename(items$downloadURL))
for (i in seq_len(nrow(items))) {
  message("3DEP tile ", i, "/", nrow(items), ": ", items$tile[i])
  download_checked(items$downloadURL[i], tile_paths[i])
}
utils::write.csv(items[, c("tile", "title", "publicationDate", "sizeInBytes", "downloadURL")],
                 file.path(raw, "3dep-manifest.csv"), row.names = FALSE)
prism_url <- paste0(
  "https://data.prism.oregonstate.edu/normals/us/4km/ppt/monthly/",
  "prism_ppt_us_25m_2020_avg_30y.zip"
)
prism_zip <- file.path(raw, basename(prism_url))
download_checked(prism_url, prism_zip)
prism_dir <- file.path(raw, "prism")
dir.create(prism_dir, showWarnings = FALSE)
prism_members <- utils::unzip(prism_zip, list = TRUE)$Name
prism_tif <- grep("\\.tif$", prism_members, value = TRUE, ignore.case = TRUE)
if (length(prism_tif) != 1L) stop("Expected one PRISM annual precipitation raster.")
if (!file.exists(file.path(prism_dir, prism_tif))) {
  utils::unzip(prism_zip, exdir = prism_dir)
}

mn <- sf::st_read(boundary, quiet = TRUE)
mn <- sf::st_transform(sf::st_make_valid(sf::st_union(mn)), 26915)
w <- sf::st_read(watersheds, quiet = TRUE)
w <- sf::st_transform(w, 26915)
w <- w[lengths(sf::st_intersects(w, mn)) > 0, ]
w <- suppressWarnings(sf::st_intersection(sf::st_make_valid(w), mn))
w <- sf::st_cast(w, "MULTIPOLYGON", warn = FALSE)
if (!nrow(w) || any(!sf::st_is_valid(w)) || anyDuplicated(w$ws_id)) {
  stop("Clipped watershed geometries or IDs are invalid.")
}
overlaps <- sf::st_relate(w, w, pattern = "T********", sparse = TRUE)
if (any(vapply(seq_along(overlaps), function(i) any(overlaps[[i]] > i), logical(1)))) {
  stop("Clipped watershed polygons overlap.")
}
w$fid <- NULL
sf::st_write(w, paths[1], quiet = TRUE)

table <- utils::read.csv(biophysical, check.names = FALSE)
columns <- c("lucode", "load_n", "eff_n", "crit_len_n", "proportion_subsurface_n",
             "load_p", "eff_p", "crit_len_p")
if (!all(columns %in% names(table)) || anyDuplicated(table$lucode)) {
  stop("Generic biophysical table lacks NDR columns or has duplicate codes.")
}
utils::write.csv(table[, columns], paths[2], row.names = FALSE)

grid <- terra::disagg(terra::rast(template)[[1]], fact = 3)
terra::values(grid) <- NA
options_raster <- list(gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
dem <- terra::vrt(tile_paths)
state_mask <- terra::vect(mn)
dem_grid <- terra::project(dem, grid, method = "bilinear")
terra::mask(dem_grid, state_mask, touches = FALSE, filename = paths[3], wopt = options_raster)
precipitation_grid <- terra::project(terra::rast(file.path(prism_dir, prism_tif)),
                                    grid, method = "near")
terra::mask(precipitation_grid, state_mask, touches = FALSE, filename = paths[4], wopt = options_raster)

esa_grid <- terra::mask(terra::project(terra::rast(esa), grid, method = "near"),
                        state_mask, touches = FALSE)
correspondence <- utils::read.csv(crosswalk)
if (anyDuplicated(correspondence$src_id) ||
    !all(correspondence$dst_id %in% table$lucode)) stop("Invalid ESA crosswalk.")
landcover <- terra::classify(
  esa_grid, as.matrix(correspondence[, c("src_id", "dst_id")]), others = NA
)
terra::writeRaster(landcover, paths[5],
                   wopt = c(options_raster, list(datatype = "INT1U", NAflag = 255)))

# The eligible 100 m cell center must fall in a 50 m buffer and outside water.
members <- utils::unzip(hydro_zip, list = TRUE)$Name
entries <- grep("^water_dnr_hydrography/fgdb/water_dnr_hydrography_uncompressed[.]gdb/[^/]+$",
                members, value = TRUE)
if (!length(entries)) stop("Missing uncompressed DNR hydrography geodatabase.")
hydro_dir <- file.path(tempdir(), "ndr-hydrography")
dir.create(hydro_dir, showWarnings = FALSE)
utils::unzip(hydro_zip, files = entries, exdir = hydro_dir)
gdb <- file.path(hydro_dir, "water_dnr_hydrography", "fgdb",
                 "water_dnr_hydrography_uncompressed.gdb")
streams <- sf::st_read(gdb, query = paste("SELECT Strm_type FROM dnr_rivers_and_streams",
                                         "WHERE Strm_type IN (20, 21, 22, 62)"), quiet = TRUE)
water <- sf::st_read(gdb, query = paste("SELECT wb_class FROM dnr_hydro_features_all WHERE wb_class IN",
                                       "('Lake or Pond', 'Reservoir', 'Riverine polygon',",
                                       "'Innundation Area', 'Intermittent Water', 'Wetland')"),
                     quiet = TRUE)
if (!nrow(streams) || !nrow(water)) stop("Missing selected DNR hydrography.")
streams <- terra::project(terra::vect(sf::st_zm(streams)), terra::crs(grid))
water <- sf::st_transform(sf::st_zm(water), 26915)
water <- sf::st_make_valid(water)
water <- terra::vect(water)
water_cells <- terra::rasterize(water, grid, field = 1, background = 0)
water_buffer <- terra::rasterize(terra::buffer(water, 50), grid, field = 1, background = 0)
stream_buffer <- terra::rasterize(terra::buffer(streams, 50), grid, field = 1, background = 0)
owner <- terra::project(terra::rast(ownership), grid, method = "near")
forest_classes <- c(50, 60, 61, 62, 70, 71, 72, 80, 81, 82, 90, 100)
forest <- terra::classify(esa_grid, cbind(forest_classes, 1), others = 0)
eligible <- !is.na(owner) & owner == 3 & forest == 1 & water_cells == 0 &
  (water_buffer == 1 | stream_buffer == 1)
eligible <- terra::ifel(is.na(eligible), 0, eligible)
converted <- terra::global(eligible, "sum", na.rm = TRUE)[1, 1]
if (!is.finite(converted) || converted <= 0) stop("No eligible family-forest buffer cells.")
counterfactual <- terra::ifel(eligible == 1, 2, landcover)
terra::writeRaster(counterfactual, paths[6],
                   wopt = c(options_raster, list(datatype = "INT1U", NAflag = 255)))

config <- list(
  target_year = 2022L, watershed_id_field = "ws_id", invest_executable = invest,
  common = list(biophysical_table_path = paths[2], calc_n = TRUE, calc_p = TRUE,
                dem_path = paths[3], k_param = 2, n_workers = "-1",
                runoff_proxy_path = paths[4], subsurface_critical_length_n = 200,
                subsurface_eff_n = 0.8, threshold_flow_accumulation = 1000,
                watersheds_path = paths[1]),
  scenarios = list(
    with_family_forest_buffers = list(lulc_path = paths[5],
                                      workspace_dir = file.path(out, "results", "with-buffers")),
    without_family_forest_buffers = list(lulc_path = paths[6],
                                         workspace_dir = file.path(out, "results", "without-buffers"))
  )
)
jsonlite::write_json(config, config_path, auto_unbox = TRUE, pretty = TRUE)
message("Prepared ", converted, " eligible 100 m cells (", converted, " hectares).")
message("Exploratory parameters are uncalibrated; clipped watersheds omit out-of-state contributions.")
