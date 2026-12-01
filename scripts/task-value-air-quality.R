# Estimate the annual air-purification value of Minnesota forests through
# avoided PM2.5 mortality (health damage prevention), i-Tree Eco style:
# dry deposition on forest canopy -> county box-model concentration reduction
# -> concentration-response avoided deaths -> value of a statistical life.

required_packages <- c("terra", "sf", "tmap", "jsonlite", "data.table")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required R packages: ", paste(missing_packages, collapse = ", "))
}
if (utils::packageVersion("tmap") < "4.0") stop("Air-quality maps require tmap >= 4.0.")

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

air_quality_parameters <- function() {
  list(
    # Annual PM2.5 removal per m2 of tree cover modeled for Minneapolis, MN
    # (Nowak et al. 2013, Table 5, Environmental Pollution 178:395-402,
    # https://doi.org/10.1016/j.envpol.2013.03.050). Their hourly canopy
    # deposition averaged 0.65 cm/s gross with 34% mean resuspension; the
    # much lower effective annual velocity is recovered below by dividing
    # this city-scale result by the 2010 Hennepin County monitor mean.
    minneapolis_removal_g_per_m2_per_year = 0.23,
    calibration_year = 2010L,
    calibration_county_code = 53L,
    # All-cause adult mortality relative risk per 10 ug/m3 annual PM2.5
    # (Krewski et al. 2009, HEI Research Report 140; EPA BenMAP default).
    relative_risk_per_10ug = 1.06,
    # EPA central VSL: $7.4 million in 2006 USD at 1990 income levels,
    # "updated to the year of the analysis"
    # (https://www.epa.gov/environmental-economics/mortality-risk-valuation).
    vsl_2006_usd = 7.4e6,
    vsl_cpi_base = 201.6,
    # CPI-U annual averages, US city average, all items, 1982-84 = 100 (BLS).
    cpi_u = c(`2005` = 195.3, `2010` = 218.056, `2015` = 237.017,
              `2020` = 258.811, `2025` = 321.9),
    # Minnesota resident deaths, all causes. 2005-2015: NCHS final counts
    # (CDC, https://data.cdc.gov/resource/bi63-dtpu); 2020: NCHS counts
    # (https://data.cdc.gov/resource/9bhg-hcku); 2025: Census Bureau Vintage
    # 2025 components of change, July 2024-June 2025 (co-est2025-alldata.csv).
    mn_deaths = c(`2005` = 37535, `2010` = 38972, `2015` = 42800,
                  `2020` = 52186, `2025` = 50505),
    mn_deaths_data_periods = c(`2005` = "CY2005 final", `2010` = "CY2010 final",
                               `2015` = "CY2015 final", `2020` = "CY2020",
                               `2025` = "2024-07 to 2025-06"),
    # Annual-average boundary-layer box: mean of Holzworth (1972, EPA AP-101)
    # morning (~400 m) and afternoon (~1200 m) Minnesota mixing heights, and
    # the mean Minneapolis-St. Paul wind speed (~10.5 mph, NWS climatology).
    # At city scale these reproduce the 0.08% average Minneapolis air-quality
    # improvement reported by Nowak et al. (2013, Table 5).
    mixing_height_m = 800,
    wind_speed_m_per_s = 4.7,
    seconds_per_year = 31536000
  )
}

download_air_inputs <- function(air_dir, years) {
  dir.create(air_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(air_dir)) stop("Could not create directory: ", air_dir)
  census_base <- "https://www2.census.gov/programs-surveys/popest/datasets"
  urls <- c(
    stats::setNames(
      sprintf("https://aqs.epa.gov/aqsweb/airdata/annual_conc_by_monitor_%d.zip", years),
      sprintf("annual_conc_by_monitor_%d.zip", years)
    ),
    "co-est00int-tot.csv" =
      paste0(census_base, "/2000-2010/intercensal/county/co-est00int-tot.csv"),
    "co-est2020-alldata.csv" =
      paste0(census_base, "/2010-2020/counties/totals/co-est2020-alldata.csv"),
    "co-est2025-alldata.csv" =
      paste0(census_base, "/2020-2025/counties/totals/co-est2025-alldata.csv")
  )
  options(timeout = max(3600, getOption("timeout")))
  for (name in names(urls)) {
    path <- file.path(air_dir, name)
    if (!file.exists(path)) {
      message("Downloading ", name)
      status <- try(utils::download.file(urls[[name]], path, mode = "wb", quiet = TRUE),
                    silent = TRUE)
      if (inherits(status, "try-error") || status != 0) {
        unlink(path)
        stop("Download failed: ", urls[[name]])
      }
    }
    if (is.na(file.info(path)$size) || file.info(path)$size == 0) {
      stop("Empty air-quality input file: ", path)
    }
  }
  invisible(file.path(air_dir, names(urls)))
}

read_pm25_monitors <- function(air_dir, year) {
  zip_path <- file.path(air_dir, sprintf("annual_conc_by_monitor_%d.zip", year))
  archive <- utils::unzip(zip_path, list = TRUE)$Name
  if (length(archive) != 1L) stop("Unexpected archive contents: ", zip_path)
  data <- data.table::fread(text = readLines(unz(zip_path, archive)), showProgress = FALSE)
  required <- c("State Code", "County Code", "Site Num", "Parameter Code", "POC",
                "Latitude", "Longitude", "Datum", "Pollutant Standard", "Sample Duration",
                "Event Type", "Observation Percent", "Arithmetic Mean",
                "Units of Measure", "Year")
  if (!all(required %in% names(data))) {
    stop("Missing EPA AirData columns in ", zip_path, ": ",
         paste(setdiff(required, names(data)), collapse = ", "))
  }
  monitors <- data[as.character(`State Code`) == "27" & Year == year]
  frm <- monitors[`Parameter Code` == 88101 & `Pollutant Standard` == "PM25 Annual 2012" &
                    `Event Type` == "No Events"]
  non_frm <- monitors[`Parameter Code` == 88502 & `Event Type` == "No Events" &
                        grepl("^24", `Sample Duration`)]
  if (!nrow(frm)) stop("No Minnesota FRM PM2.5 annual records for ", year)
  selected <- rbind(
    frm[, .(`County Code`, `Site Num`, POC, Latitude, Longitude, Datum,
            `Observation Percent`, `Arithmetic Mean`, `Units of Measure`,
            method = "FRM/FEM (88101)")],
    non_frm[, .(`County Code`, `Site Num`, POC, Latitude, Longitude, Datum,
                `Observation Percent`, `Arithmetic Mean`, `Units of Measure`,
                method = "non-FRM (88502)")]
  )
  if (any(selected$`Units of Measure` != "Micrograms/cubic meter (LC)")) {
    stop("Unexpected PM2.5 units for ", year)
  }
  selected <- selected[is.finite(`Observation Percent`) & `Observation Percent` >= 50]
  if (any(!is.finite(selected$`Arithmetic Mean`) | selected$`Arithmetic Mean` <= 0 |
            selected$`Arithmetic Mean` > 35)) {
    stop("Nonpositive, nonfinite, or implausible annual PM2.5 mean for ", year)
  }
  if (any(!selected$Datum %in% c("NAD83", "WGS84")) ||
        any(!is.finite(selected$Latitude) | !is.finite(selected$Longitude))) {
    stop("Unsupported monitor datum or invalid coordinates for ", year)
  }
  selected[, site := paste0(`County Code`, "-", `Site Num`)]
  # Prefer the regulatory FRM/FEM annual mean where a site reports both.
  frm_sites <- unique(selected[method == "FRM/FEM (88101)", site])
  selected <- selected[method == "FRM/FEM (88101)" | !(site %in% frm_sites)]
  sites <- selected[, .(
    county_code = as.integer(`County Code`[1]),
    pm25_ug_m3 = mean(`Arithmetic Mean`), latitude = mean(Latitude),
    longitude = mean(Longitude), datum = Datum[1], method = method[1],
    poc_count = .N, minimum_observation_percent = min(`Observation Percent`)
  ), by = site]
  if (nrow(sites) < 10L) stop("Fewer than 10 usable PM2.5 monitors for ", year)
  points <- sf::st_as_sf(as.data.frame(sites), coords = c("longitude", "latitude"),
                         crs = 4269)
  coordinates <- sf::st_coordinates(sf::st_transform(points, 26915))
  sites[, `:=`(x = coordinates[, 1], y = coordinates[, 2], year = year)]
  message(year, ": ", nrow(sites), " PM2.5 monitors (",
          sum(sites$method == "FRM/FEM (88101)"), " FRM/FEM); annual means ",
          round(min(sites$pm25_ug_m3), 2), "-", round(max(sites$pm25_ug_m3), 2), " ug/m3.")
  sites
}

read_county_population <- function(air_dir, years) {
  read_estimates <- function(file, columns) {
    data <- data.table::fread(file.path(air_dir, file),
                              select = c("STATE", "COUNTY", "CTYNAME", columns),
                              encoding = "Latin-1", showProgress = FALSE)
    if (!all(c("STATE", "COUNTY", "CTYNAME", columns) %in% names(data))) {
      stop("Missing Census population columns in ", file)
    }
    data <- data[STATE == 27 & COUNTY > 0]
    if (nrow(data) != 87L || anyDuplicated(data$COUNTY)) {
      stop("Expected 87 unique Minnesota counties in ", file)
    }
    for (column in columns) {
      if (any(!is.finite(data[[column]]) | data[[column]] <= 0)) {
        stop("Invalid county population estimates in ", file)
      }
    }
    data[, c("COUNTY", "CTYNAME", columns), with = FALSE]
  }
  intercensal <- read_estimates("co-est00int-tot.csv", "POPESTIMATE2005")
  vintage_2020 <- read_estimates("co-est2020-alldata.csv",
                                 c("POPESTIMATE2010", "POPESTIMATE2015"))
  vintage_2025 <- read_estimates("co-est2025-alldata.csv",
                                 c("POPESTIMATE2020", "POPESTIMATE2025"))
  population <- Reduce(function(left, right) merge(left, right, by = "COUNTY"),
                       list(intercensal[, !"CTYNAME"], vintage_2020[, !"CTYNAME"],
                            vintage_2025))
  if (nrow(population) != 87L) stop("County population files do not align on FIPS codes.")
  data.table::setnames(population, c("COUNTY", "CTYNAME"), c("county_fips", "county_name"))
  expected <- paste0("POPESTIMATE", years)
  if (!all(expected %in% names(population))) {
    stop("Missing population estimates for target years: ",
         paste(setdiff(expected, names(population)), collapse = ", "))
  }
  population
}

read_counties <- function(boundary_path) {
  counties <- sf::st_read(boundary_path, quiet = TRUE)
  if (is.na(sf::st_crs(counties)) || any(!sf::st_is_valid(counties)) ||
        !"CTY_FIPS" %in% names(counties)) {
    stop("Invalid Minnesota county boundary: ", boundary_path)
  }
  counties <- sf::st_transform(counties, 26915)
  fips <- as.integer(counties$CTY_FIPS)
  if (anyNA(fips)) stop("Missing county FIPS codes in boundary attributes.")
  codes <- sort(unique(fips))
  dissolved <- sf::st_sf(
    county_fips = codes,
    geometry = do.call(c, lapply(codes, function(code) {
      sf::st_union(sf::st_geometry(counties)[fips == code])
    }))
  )
  dissolved$area_m2 <- as.numeric(sf::st_area(dissolved))
  if (nrow(dissolved) != 87L || any(!is.finite(dissolved$area_m2) | dissolved$area_m2 <= 0)) {
    stop("Expected 87 Minnesota counties with positive areas.")
  }
  dissolved
}

# Steady-state box model: the annual removal mass flux in a county lowers the
# concentration of air ventilating a box of mixing height H and crosswind
# width sqrt(county area) at mean wind speed u.
county_concentration_reduction <- function(removal_kg_per_year, area_m2, parameters) {
  if (any(!is.finite(removal_kg_per_year) | removal_kg_per_year < 0) ||
        any(!is.finite(area_m2) | area_m2 <= 0)) {
    stop("Box model requires finite nonnegative removal and positive county areas.")
  }
  removal_ug_per_s <- removal_kg_per_year * 1e9 / parameters$seconds_per_year
  removal_ug_per_s / (parameters$wind_speed_m_per_s * parameters$mixing_height_m *
                        sqrt(area_m2))
}

count_avoided_deaths <- function(population, mortality_rate, delta_ug_m3, beta) {
  if (any(!is.finite(population) | population <= 0) ||
        !is.finite(mortality_rate) || mortality_rate <= 0 || mortality_rate >= 0.05 ||
        any(!is.finite(delta_ug_m3) | delta_ug_m3 < 0) || !is.finite(beta) || beta <= 0) {
    stop("Avoided-death inputs must be finite, positive, and plausible.")
  }
  population * mortality_rate * (1 - exp(-beta * delta_ug_m3))
}

run_air_quality <- function(root_dir) {
  years <- c(2005L, 2010L, 2015L, 2020L, 2025L)
  parameters <- air_quality_parameters()
  beta <- log(parameters$relative_risk_per_10ug) / 10
  vsl <- parameters$vsl_2006_usd * parameters$cpi_u[as.character(years)] /
    parameters$vsl_cpi_base
  if (any(!is.finite(vsl) | vsl <= 0)) stop("Invalid CPI-adjusted VSL values.")

  air_dir <- file.path(root_dir, "data", "air-quality")
  input_dir <- file.path(root_dir, "data", "forest-layer")
  quantity_dir <- file.path(root_dir, "data", "forest-air-quality")
  output_dir <- file.path(root_dir, "data", "GEP")
  map_dir <- file.path(root_dir, "outputs", "maps")
  figure_dir <- file.path(root_dir, "outputs", "figures")
  table_dir <- file.path(root_dir, "outputs", "tables")
  template_paths <- file.path(input_dir, sprintf("forest-layer-%d.tif", years))
  metadata_paths <- sub("\\.tif$", ".json", template_paths)
  quantity_paths <- file.path(quantity_dir, sprintf("forest-pm25-removal-%d.tif", years))
  value_paths <- file.path(output_dir, sprintf("gep-air-quality-%d.tif", years))
  monitor_path <- file.path(quantity_dir, "pm25-monitor-annual-means.csv")
  price_path <- file.path(output_dir, "air-quality-vsl-prices.csv")
  summary_path <- file.path(table_dir, "air-quality-time-series.csv")
  county_path <- file.path(table_dir, "air-quality-county-2025.csv")
  coverage_path <- file.path(table_dir, "air-quality-monitor-coverage.csv")
  series_paths <- file.path(figure_dir, paste0("air-quality-time-series.", c("png", "pdf")))
  removal_map_paths <- file.path(map_dir, paste0("air-quality-removal-2025.", c("png", "pdf")))
  value_map_paths <- file.path(map_dir, paste0("air-quality-value-2025.", c("png", "pdf")))
  boundary_path <- file.path(root_dir, "data", "david-wilson", "GIS", "bdry_counpy2.shp")
  inputs <- c(template_paths, metadata_paths, boundary_path)
  if (any(!file.exists(inputs))) {
    stop("Missing inputs: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
  }
  outputs <- c(quantity_paths, sub("\\.tif$", ".json", quantity_paths), value_paths,
               sub("\\.tif$", ".json", value_paths), monitor_path, price_path,
               summary_path, county_path, coverage_path, series_paths,
               removal_map_paths, value_map_paths)
  if (any(file.exists(outputs))) {
    stop("Refusing to overwrite air-quality outputs: ",
         paste(outputs[file.exists(outputs)], collapse = ", "))
  }
  download_air_inputs(air_dir, years)
  metadata <- lapply(metadata_paths, jsonlite::fromJSON)
  templates <- lapply(seq_along(years), function(index) {
    raster <- terra::rast(template_paths[index])
    info <- metadata[[index]]
    if (!terra::same.crs(raster, "EPSG:26915") || any(terra::res(raster) != 300) ||
          info$target_year != years[index] ||
          info$mask_year != if (years[index] == 2025L) 2022L else years[index]) {
      stop("Unexpected forest template or metadata: ", template_paths[index])
    }
    raster[[1]]
  })
  for (index in seq_along(years)[-1]) {
    terra::compareGeom(templates[[1]], templates[[index]], stopOnError = TRUE)
  }
  counties <- read_counties(boundary_path)
  boundary <- sf::st_sf(geometry = sf::st_union(sf::st_geometry(counties)))
  population <- read_county_population(air_dir, years)
  if (!identical(sort(population$county_fips), counties$county_fips)) {
    stop("Census county FIPS codes do not match the boundary shapefile.")
  }
  county_raster <- terra::rasterize(terra::vect(counties), templates[[1]],
                                    field = "county_fips", touches = FALSE)
  county_values <- terra::values(county_raster, mat = FALSE)
  monitor_sites <- lapply(years, function(year) read_pm25_monitors(air_dir, year))
  calibration_sites <- monitor_sites[[match(parameters$calibration_year, years)]]
  calibration_sites <- calibration_sites[county_code == parameters$calibration_county_code]
  if (nrow(calibration_sites) < 2L) {
    stop("Too few Hennepin County monitors to calibrate the deposition velocity.")
  }
  calibration_pm25 <- mean(calibration_sites$pm25_ug_m3)
  # Effective annual net deposition velocity (m/s) implied by the Minneapolis
  # removal rate; folds in leaf seasonality, wind, and resuspension.
  effective_vd <- parameters$minneapolis_removal_g_per_m2_per_year /
    (calibration_pm25 * parameters$seconds_per_year * 1e-6)
  if (!is.finite(effective_vd) || effective_vd < 2e-4 || effective_vd > 3e-3) {
    stop("Calibrated effective deposition velocity is implausible: ", effective_vd)
  }
  # kg removed per forest hectare per year per (ug/m3) of ambient PM2.5.
  removal_rate_per_ug <- effective_vd * parameters$seconds_per_year * 1e4 * 1e-9
  message("Calibrated effective PM2.5 deposition velocity: ",
          signif(effective_vd * 100, 3), " cm/s (Hennepin ",
          parameters$calibration_year, " mean ", round(calibration_pm25, 2), " ug/m3).")
  for (directory in unique(dirname(outputs))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Could not create directory: ", directory)
  }
  warning("Exploratory PM2.5-only valuation: sparse monitor IDW, a single-box ",
          "exposure model confined to the source county, statewide crude ",
          "mortality, and an all-forest quantity without family-ownership ",
          "attribution. Validate before GEP inference.")
  cell_area_ha <- prod(terra::res(templates[[1]])) / 10000
  summaries <- vector("list", length(years))
  county_tables <- vector("list", length(years))
  removal_2025 <- value_2025 <- NULL
  for (index in seq_along(years)) {
    year <- years[index]
    template <- templates[[index]]
    cells <- which(!is.na(terra::values(template, mat = FALSE)))
    if (length(cells) != metadata[[index]]$forest_pixels) {
      stop("Template forest count mismatch: ", year)
    }
    sites <- monitor_sites[[index]]
    concentration <- terra::interpIDW(
      terra::rast(template), as.matrix(sites[, .(x, y, pm25_ug_m3)]),
      radius = 1e6, power = 2, near = FALSE
    )
    concentration_values <- terra::values(concentration, mat = FALSE)
    tolerance <- 1e-6
    if (any(!is.finite(concentration_values)) ||
          any(concentration_values < min(sites$pm25_ug_m3) - tolerance) ||
          any(concentration_values > max(sites$pm25_ug_m3) + tolerance)) {
      stop("IDW concentrations fall outside the monitor range: ", year)
    }
    removal_per_ha <- concentration_values[cells] * removal_rate_per_ug
    quantity <- terra::rast(template)
    terra::values(quantity) <- NA_real_
    quantity[cells] <- removal_per_ha
    names(quantity) <- "annual_PM25_removal_kg_per_forest_ha_per_year"
    county_of_cell <- county_values[cells]
    outside <- sum(is.na(county_of_cell))
    if (outside > 0.01 * length(cells)) {
      stop("Too many forest pixels fall outside county polygons: ", year)
    }
    removal_kg <- tapply(removal_per_ha[!is.na(county_of_cell)] * cell_area_ha,
                         county_of_cell[!is.na(county_of_cell)], sum)
    county_data <- data.table::data.table(
      county_fips = as.integer(names(removal_kg)),
      removal_kg = as.numeric(removal_kg)
    )
    county_data <- merge(
      data.table::data.table(county_fips = counties$county_fips,
                             area_m2 = counties$area_m2),
      county_data, by = "county_fips", all.x = TRUE
    )
    county_data[is.na(removal_kg), removal_kg := 0]
    mean_concentration <- terra::zonal(concentration, county_raster, "mean")
    data.table::setnames(mean_concentration, c("county_fips", "mean_pm25_ug_m3"))
    county_data <- merge(county_data, mean_concentration, by = "county_fips")
    county_data <- merge(
      county_data,
      population[, .(county_fips, county_name,
                     population = get(paste0("POPESTIMATE", year)))],
      by = "county_fips"
    )
    if (nrow(county_data) != 87L) stop("County accounting lost counties: ", year)
    mortality_rate <- parameters$mn_deaths[[as.character(year)]] /
      sum(county_data$population)
    county_data[, delta_pm25_ug_m3 := county_concentration_reduction(
      removal_kg, area_m2, parameters
    )]
    if (any(county_data$delta_pm25_ug_m3 >= 0.5 * county_data$mean_pm25_ug_m3)) {
      stop("Box-model concentration reduction is implausibly large: ", year)
    }
    county_data[, avoided_deaths := count_avoided_deaths(
      population, mortality_rate, delta_pm25_ug_m3, beta
    )]
    county_data[, value_usd := avoided_deaths * vsl[index]]
    county_data[, usd_per_tonne := ifelse(removal_kg > 0,
                                          value_usd / (removal_kg / 1000), NA_real_)]
    price_per_kg <- county_data$value_usd / county_data$removal_kg
    price_per_kg[county_data$removal_kg <= 0] <- NA_real_
    pixel_price <- price_per_kg[match(county_of_cell, county_data$county_fips)]
    value <- terra::rast(template)
    terra::values(value) <- NA_real_
    value[cells] <- removal_per_ha * pixel_price
    names(value) <- "annual_pm25_health_value_nominal_USD_per_forest_ha_per_year"
    value_total <- sum(terra::values(value, mat = FALSE) * cell_area_ha, na.rm = TRUE)
    if (!isTRUE(all.equal(value_total, sum(county_data$value_usd), tolerance = 1e-8))) {
      stop("Pixel values do not reproduce county avoided-mortality totals: ", year)
    }
    for (item in list(list(raster = quantity, path = quantity_paths[index]),
                      list(raster = value, path = value_paths[index]))) {
      terra::writeRaster(item$raster, item$path, overwrite = FALSE, datatype = "FLT8S",
                         NAflag = -9999, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES"))
      saved <- terra::rast(item$path)
      terra::compareGeom(item$raster, saved, stopOnError = TRUE)
      actual <- terra::values(saved, mat = FALSE)
      expected <- terra::values(item$raster, mat = FALSE)
      if (!identical(is.na(actual), is.na(expected)) ||
            any(abs(actual[!is.na(actual)] - expected[!is.na(expected)]) > 1e-8)) {
        stop("Written air-quality raster failed verification: ", item$path)
      }
    }
    info <- list(
      target_year = year,
      quantity = "Annual PM2.5 dry deposition to forest canopy, net of resuspension",
      quantity_units = "kg PM2.5 per forest hectare per year",
      value_units = sprintf("%d USD per forest hectare per year", year),
      currency = sprintf("nominal %d USD", year),
      formula = paste("removal = IDW(monitor annual mean PM2.5) * effective Vd;",
                      "delta_C = county removal flux / (u * H * sqrt(county area));",
                      "deaths = population * crude rate * (1 - exp(-beta * delta_C));",
                      "value = deaths * CPI-adjusted VSL, allocated to pixels by removal"),
      effective_deposition_velocity_m_per_s = effective_vd,
      deposition_calibration = list(
        minneapolis_removal_g_per_m2_per_year = parameters$minneapolis_removal_g_per_m2_per_year,
        source = "Nowak et al. (2013), Table 5; canopy Vd averaged 0.65 cm/s gross with 34% mean resuspension",
        calibration_year = parameters$calibration_year,
        calibration_county_fips = parameters$calibration_county_code,
        hennepin_monitor_mean_pm25_ug_m3 = calibration_pm25
      ),
      relative_risk_per_10ug = parameters$relative_risk_per_10ug,
      beta_per_ug_m3 = beta,
      mixing_height_m = parameters$mixing_height_m,
      wind_speed_m_per_s = parameters$wind_speed_m_per_s,
      vsl_2006_usd = parameters$vsl_2006_usd,
      vsl_nominal_usd = vsl[[index]],
      cpi_u = parameters$cpi_u[[as.character(year)]],
      mn_resident_deaths = parameters$mn_deaths[[as.character(year)]],
      mn_deaths_data_period = parameters$mn_deaths_data_periods[[as.character(year)]],
      statewide_crude_mortality_rate = mortality_rate,
      monitor_count = nrow(sites),
      frm_monitor_count = sum(sites$method == "FRM/FEM (88101)"),
      concentration_interpolation = "Inverse-distance weighting, power 2, all monitors",
      mask_template = template_paths[index], esa_mask_year = metadata[[index]]$mask_year,
      forest_pixels = length(cells), forest_pixels_outside_counties = outside,
      total_removal_tonnes = sum(county_data$removal_kg) / 1000,
      total_avoided_deaths = sum(county_data$avoided_deaths),
      total_annual_value_usd = sum(county_data$value_usd),
      sources = list(
        pm25 = "EPA AirData annual_conc_by_monitor (parameters 88101/88502)",
        population = "US Census Bureau county population estimates (intercensal 2000-2010; vintages 2020, 2025)",
        mortality = "NCHS all-cause Minnesota resident deaths (data.cdc.gov bi63-dtpu, 9bhg-hcku); 2025 from Census Vintage 2025 components of change",
        vsl = "https://www.epa.gov/environmental-economics/mortality-risk-valuation",
        crf = "Krewski et al. (2009), HEI Research Report 140",
        deposition = "Nowak et al. (2013), https://doi.org/10.1016/j.envpol.2013.03.050",
        mixing_height = "Holzworth (1972), EPA AP-101"
      ),
      interpretation = paste(
        "Exploratory PM2.5-only avoided-mortality proxy. Deposition uses one",
        "effective velocity without species, leaf-area, or seasonal leaf-off detail.",
        "Exposure stays in the source county through an annual-average box model;",
        "transport to downwind populations is ignored. Statewide crude all-cause",
        "mortality is applied to county populations of all ages, while the",
        "concentration-response function was estimated for adults. Morbidity and",
        "non-PM pollutants (O3, NO2, SO2) are excluded, so health benefits are",
        "understated in scope but the box model is uncertain in magnitude.",
        "Forest ownership is not attributed (lambda = 1 for all forest)."
      )
    )
    for (path in c(sub("\\.tif$", ".json", quantity_paths[index]),
                   sub("\\.tif$", ".json", value_paths[index]))) {
      jsonlite::write_json(info, path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
    }
    summaries[[index]] <- data.frame(
      target_year = year, esa_mask_year = metadata[[index]]$mask_year,
      monitor_count = nrow(sites),
      frm_monitor_count = sum(sites$method == "FRM/FEM (88101)"),
      forest_pixels = length(cells), forest_area_ha = length(cells) * cell_area_ha,
      forest_mean_pm25_ug_m3 = mean(concentration_values[cells]),
      total_removal_tonnes = sum(county_data$removal_kg) / 1000,
      statewide_population = sum(county_data$population),
      mn_resident_deaths = parameters$mn_deaths[[as.character(year)]],
      deaths_data_period = parameters$mn_deaths_data_periods[[as.character(year)]],
      crude_mortality_rate = mortality_rate,
      total_avoided_deaths = sum(county_data$avoided_deaths),
      vsl_nominal_usd = vsl[[index]],
      total_annual_value_usd = sum(county_data$value_usd),
      mean_value_usd_per_forest_ha = sum(county_data$value_usd) /
        (length(cells) * cell_area_ha)
    )
    county_data[, target_year := year]
    county_tables[[index]] <- county_data
    if (year == 2025L) {
      removal_2025 <- quantity
      value_2025 <- value
    }
    message("Saved ", year, " PM2.5 removal and avoided-mortality value rasters.")
  }
  monitor_table <- data.table::rbindlist(monitor_sites)
  data.table::fwrite(monitor_table[, .(year, site, method, poc_count,
                                       minimum_observation_percent, pm25_ug_m3, x, y)],
                     monitor_path)
  summary <- do.call(rbind, summaries)
  price_table <- data.frame(
    target_year = years,
    cpi_u_annual = parameters$cpi_u[as.character(years)],
    vsl_nominal_usd = vsl,
    mn_resident_deaths = parameters$mn_deaths[as.character(years)],
    deaths_data_period = parameters$mn_deaths_data_periods[as.character(years)],
    statewide_population = summary$statewide_population,
    crude_mortality_rate = summary$crude_mortality_rate,
    implied_usd_per_tonne_pm25 = summary$total_annual_value_usd /
      summary$total_removal_tonnes,
    vsl_source = "EPA central VSL $7.4M (2006 USD, 1990 income); CPI-U adjusted, no income growth",
    mortality_source = "NCHS all-cause resident deaths (2005-2020); 2025 uses Census Vintage 2025 components of change (2024-07 to 2025-06)",
    row.names = NULL
  )
  utils::write.csv(price_table, price_path, row.names = FALSE)
  utils::write.csv(summary, summary_path, row.names = FALSE)
  counties_2025 <- county_tables[[length(years)]]
  data.table::setorder(counties_2025, -value_usd)
  data.table::fwrite(counties_2025[, .(
    target_year, county_fips, county_name, population, area_m2,
    mean_pm25_ug_m3, removal_tonnes = removal_kg / 1000, delta_pm25_ug_m3,
    avoided_deaths, value_usd, usd_per_tonne
  )], county_path)
  coverage <- monitor_table[, .(
    monitor_count = .N, frm_monitor_count = sum(method == "FRM/FEM (88101)"),
    minimum_pm25_ug_m3 = min(pm25_ug_m3), maximum_pm25_ug_m3 = max(pm25_ug_m3),
    mean_pm25_ug_m3 = mean(pm25_ug_m3)
  ), by = year]
  data.table::fwrite(coverage, coverage_path)
  visualize_air_quality(summary, removal_2025, value_2025, boundary,
                        series_paths, removal_map_paths, value_map_paths)
  invisible(summary)
}

visualize_air_quality <- function(summary, removal, value, boundary,
                                  series_paths, removal_map_paths, value_map_paths) {
  old_mode <- tmap::tmap_mode("plot")
  on.exit(tmap::tmap_mode(old_mode), add = TRUE)
  maps <- list(
    list(raster = removal, paths = removal_map_paths,
         title = "A. Forest PM2.5 removal: 2025",
         legend = "kg PM2.5 / ha / year",
         palette = "brewer.greens",
         note = "Dry deposition net of resuspension on IDW monitor concentrations.\nESA mask: 2022; single effective deposition velocity."),
    list(raster = value, paths = value_map_paths,
         title = "B. Avoided PM2.5 mortality value: 2025",
         legend = "2025 USD / ha / year",
         palette = "brewer.blues",
         note = "County box-model exposure, Krewski et al. (2009) response, EPA VSL.\nBenefits confined to the source county; exploratory only.")
  )
  for (item in maps) {
    values <- terra::values(item$raster, mat = FALSE)
    limits <- range(values, na.rm = TRUE)
    if (any(!is.finite(limits)) || limits[2] <= 0) stop("No finite values to map.")
    map <- tmap::tm_shape(boundary, crs = 26915, is.main = TRUE) +
      tmap::tm_polygons(fill = "#eeeeee", col = NA) +
      tmap::tm_shape(item$raster) +
      tmap::tm_raster(
        col.scale = tmap::tm_scale_continuous(limits = limits, values = item$palette,
                                              value.na = NA),
        col.legend = tmap::tm_legend(title = item$legend, na.show = FALSE)
      ) +
      tmap::tm_shape(boundary) + tmap::tm_borders(col = "#555555", lwd = 0.7) +
      tmap::tm_title(item$title, size = 0.85, position = tmap::tm_pos_out("center", "top")) +
      tmap::tm_credits(item$note, size = 0.65, position = tmap::tm_pos_out("left", "bottom")) +
      tmap::tm_layout(frame = FALSE, meta.margins = c(0.12, 0, 0.07, 0.25),
                      legend.position = tmap::tm_pos_out("right", "center"),
                      legend.title.size = 0.8, legend.text.size = 0.7)
    for (path in item$paths) {
      tmap::tmap_save(map, path, width = 7, height = 7, units = "in", dpi = 300)
      if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
        stop("Map export failed: ", path)
      }
    }
  }
  for (path in series_paths) {
    if (grepl("\\.png$", path)) {
      grDevices::png(path, width = 8, height = 8, units = "in", res = 300, type = "cairo")
    } else {
      grDevices::pdf(path, width = 8, height = 8)
    }
    tryCatch({
      graphics::par(mfrow = c(2, 1), mar = c(4.5, 5, 2.5, 1), oma = c(4, 0, 2, 0), las = 1)
      graphics::plot(summary$target_year, summary$total_removal_tonnes / 1000,
                     type = "o", pch = 16, col = "#238443", lwd = 2, xaxt = "n",
                     xlab = "", ylab = "Thousand tonnes PM2.5 / year",
                     main = "Forest PM2.5 removal")
      graphics::axis(1, at = summary$target_year)
      graphics::plot(summary$target_year, summary$total_annual_value_usd / 1e6,
                     type = "o", pch = 16, col = "#2166ac", lwd = 2, xaxt = "n",
                     xlab = "Target year", ylab = "Million nominal USD / year",
                     main = "Avoided PM2.5 mortality value",
                     ylim = c(0, 1.15 * max(summary$total_annual_value_usd) / 1e6))
      graphics::axis(1, at = summary$target_year)
      graphics::text(summary$target_year, summary$total_annual_value_usd / 1e6,
                     labels = sprintf("%.1f deaths", summary$total_avoided_deaths),
                     pos = 3, cex = 0.7, col = "#555555")
      graphics::mtext("Exploratory statewide PM2.5 air-purification valuation",
                      side = 3, outer = TRUE, font = 2)
      graphics::mtext(
        "Values are in each target year's nominal USD (CPI-adjusted VSL).\nCounty box-model exposure only; morbidity and other pollutants excluded.",
        side = 1, outer = TRUE, line = 0.5, cex = 0.75
      )
    }, finally = grDevices::dev.off())
    if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
      stop("Time-series export failed: ", path)
    }
  }
}

if (sys.nframe() == 0L) run_air_quality(root_dir)
