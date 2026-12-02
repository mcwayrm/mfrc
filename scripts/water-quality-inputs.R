ndr_family_buffer_mask <- function(grid, ownership, hydro_zip) {
  members <- utils::unzip(hydro_zip, list = TRUE)$Name
  entries <- grep("^water_dnr_hydrography/fgdb/water_dnr_hydrography_uncompressed[.]gdb/[^/]+$",
                  members, value = TRUE)
  if (!length(entries)) stop("Missing uncompressed DNR hydrography geodatabase.")
  hydro_dir <- tempfile("ndr-hydrography-")
  dir.create(hydro_dir)
  on.exit(unlink(hydro_dir, recursive = TRUE), add = TRUE)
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
  water <- terra::vect(sf::st_make_valid(water))
  water_cells <- terra::rasterize(water, grid, field = 1, background = 0)
  water_buffer <- terra::rasterize(terra::buffer(water, 50), grid, field = 1, background = 0)
  stream_buffer <- terra::rasterize(terra::buffer(streams, 50), grid, field = 1, background = 0)
  owner <- terra::project(terra::rast(ownership), grid, method = "near")
  mask <- !is.na(owner) & owner == 3 & water_cells == 0 &
    (water_buffer == 1 | stream_buffer == 1)
  terra::ifel(is.na(mask), 0, mask)
}

ndr_buffer_counterfactual <- function(esa_grid, landcover, buffer_mask) {
  forest_classes <- c(50, 60, 61, 62, 70, 71, 72, 80, 81, 82, 90, 100)
  forest <- terra::classify(esa_grid, cbind(forest_classes, 1), others = 0)
  eligible <- buffer_mask == 1 & forest == 1 & !is.na(landcover)
  eligible <- terra::ifel(is.na(eligible), 0, eligible)
  if (terra::global(eligible & landcover != 4, "sum", na.rm = TRUE)[1, 1] != 0) {
    stop("Eligible ESA forest does not map to generic forest class 4.")
  }
  terra::ifel(eligible == 1, 2, landcover)
}
