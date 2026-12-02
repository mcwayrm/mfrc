# Value annual nutrient-load reductions from matched InVEST NDR scenarios.
#
# The counterfactual must differ from the current scenario only by removing
# eligible family-forest riparian buffers. Its export difference therefore
# already attributes the service to family forests.

required_packages <- c("sf", "jsonlite")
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

ndr_export_fields <- list(
  nitrogen = c("n_total_export", "n_exp_tot"),
  phosphorus = c("p_surface_export", "p_exp_tot")
)

resolve_repo_path <- function(root_dir, path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("Configured paths must be non-empty strings.")
  }
  if (!grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", path, perl = TRUE)) {
    path <- file.path(root_dir, path)
  }
  normalizePath(path, winslash = "\\", mustWork = FALSE)
}

validate_water_quality_prices <- function(price_path, nutrients) {
  if (!file.exists(price_path)) stop("Missing nutrient price table: ", price_path)
  prices <- utils::read.csv(price_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("nutrient", "usd_per_lb_low", "usd_per_lb_high", "price_year",
                "price_source", "price_basis")
  if (!all(required %in% names(prices))) {
    stop("Price table must include: ", paste(required, collapse = ", "))
  }
  prices$nutrient <- tolower(trimws(prices$nutrient))
  prices$usd_per_lb_low <- suppressWarnings(as.numeric(prices$usd_per_lb_low))
  prices$usd_per_lb_high <- suppressWarnings(as.numeric(prices$usd_per_lb_high))
  prices <- prices[prices$nutrient %in% nutrients, , drop = FALSE]
  if (anyDuplicated(prices$nutrient) ||
      !setequal(prices$nutrient, nutrients) ||
      any(!is.finite(prices$usd_per_lb_low) | prices$usd_per_lb_low < 0) ||
      any(!is.finite(prices$usd_per_lb_high) |
          prices$usd_per_lb_high < prices$usd_per_lb_low) ||
      any(is.na(prices$price_year) | !nzchar(trimws(prices$price_year))) ||
      any(is.na(prices$price_source) | !nzchar(trimws(prices$price_source))) ||
      any(is.na(prices$price_basis) | !nzchar(trimws(prices$price_basis)))) {
    stop("Each modeled nutrient needs a finite, nonnegative, sourced cost range.")
  }
  if (length(unique(prices$price_year)) != 1L) {
    stop("Nitrogen and phosphorus cost ranges must use the same reported price year.")
  }
  prices$usd_per_kg_low <- prices$usd_per_lb_low * 2.2046226218
  prices$usd_per_kg_high <- prices$usd_per_lb_high * 2.2046226218
  prices
}

find_ndr_results <- function(workspace, suffix = "") {
  suffix <- if (nzchar(suffix)) paste0("_", suffix) else ""
  candidates <- file.path(
    workspace,
    paste0("watershed_results_ndr", suffix, c(".gpkg", ".shp"))
  )
  found <- candidates[file.exists(candidates)]
  if (length(found) != 1L) {
    stop("Expected exactly one watershed_results_ndr.gpkg or .shp in: ", workspace)
  }
  found
}

read_ndr_results <- function(path, id_field, nutrients, scenario) {
  result <- sf::st_read(path, quiet = TRUE)
  if (!id_field %in% names(result)) {
    stop("Missing watershed ID field '", id_field, "' in ", scenario, " results.")
  }
  if (is.na(sf::st_crs(result)) || any(sf::st_is_empty(result)) ||
      any(!sf::st_is_valid(result))) {
    stop("Invalid watershed geometry or missing CRS in ", scenario, " results.")
  }
  ids <- as.character(result[[id_field]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Watershed IDs must be present and unique in ", scenario, " results.")
  }
  result[[id_field]] <- ids
  for (nutrient in nutrients) {
    field <- intersect(ndr_export_fields[[nutrient]], names(result))
    if (length(field) != 1L) {
      stop("Could not identify the ", nutrient, " export field in ",
           scenario, " results.")
    }
    values <- result[[field]]
    if (!is.numeric(values) || any(!is.finite(values) | values < 0)) {
      stop("Invalid ", nutrient, " exports in ", scenario, " results.")
    }
    result[[paste0(nutrient, "_export_kg_year")]] <- values
  }
  result
}

value_nutrient_reduction <- function(with_buffer, without_buffer, price_low, price_high) {
  reduction <- without_buffer - with_buffer
  data.frame(
    with_family_forest_buffers_export_kg_year = with_buffer,
    without_family_forest_buffers_export_kg_year = without_buffer,
    modeled_export_reduction_kg_year = reduction,
    avoided_export_kg_year = pmax(reduction, 0),
    cost_usd_per_kg_low = price_low,
    cost_usd_per_kg_high = price_high,
    annual_value_usd_low = pmax(reduction, 0) * price_low,
    annual_value_usd_high = pmax(reduction, 0) * price_high
  )
}

run_water_quality <- function(
    root_dir, config_path = file.path(root_dir, "data", "water-quality", "ndr-config.json"),
    output_label = "water-quality", execute_model = TRUE) {
  if (!file.exists(config_path)) {
    stop(
      "Missing NDR configuration: ", config_path,
      ". Copy scripts/ndr-config.example.json and provide the required local inputs."
    )
  }
  config <- jsonlite::fromJSON(config_path, simplifyVector = FALSE)
  required_config <- c("target_year", "watershed_id_field", "common", "scenarios")
  if (!all(required_config %in% names(config)) ||
      !is.numeric(config$target_year) || length(config$target_year) != 1L ||
      config$target_year %% 1 != 0 ||
      !is.character(config$watershed_id_field) ||
      length(config$watershed_id_field) != 1L ||
      !nzchar(config$watershed_id_field)) {
    stop("NDR configuration needs integer target_year and watershed_id_field.")
  }
  calc_n <- isTRUE(config$common$calc_n)
  calc_p <- isTRUE(config$common$calc_p)
  if (!calc_n && !calc_p) stop("Configure InVEST to calculate N or P.")
  nutrients <- c(if (calc_n) "nitrogen", if (calc_p) "phosphorus")
  price_path <- file.path(root_dir, "data", "GEP", "water-quality-nutrient-prices.csv")
  prices <- validate_water_quality_prices(price_path, nutrients)
  table_dir <- file.path(root_dir, "outputs", "tables")
  map_dir <- file.path(root_dir, "outputs", "maps")
  output_paths <- file.path(
    c(table_dir, table_dir, map_dir, table_dir),
    paste0(output_label, c("-by-watershed.csv", "-summary.csv",
                          "-by-watershed.gpkg", "-estimate.json"))
  )
  existing <- output_paths[file.exists(output_paths)]
  if (length(existing)) {
    stop("Refusing to overwrite water-quality outputs: ", paste(existing, collapse = ", "))
  }

  if (execute_model) {
    python <- Sys.which("python")
    if (!nzchar(python)) stop("Python is required to run execute_invest_ndr.py.")
    runner <- file.path(root_dir, "scripts", "execute_invest_ndr.py")
    status <- system2(
      python, args = c(shQuote(runner), "--config", shQuote(config_path)),
      stdout = "", stderr = ""
    )
    if (!identical(status, 0L)) stop("The matched InVEST NDR runs failed.")
  } else {
    message("Post-processing completed NDR results without executing the model.")
  }

  scenario_names <- c("with_family_forest_buffers", "without_family_forest_buffers")
  workspaces <- vapply(
    scenario_names,
    function(name) resolve_repo_path(root_dir, config$scenarios[[name]]$workspace_dir),
    character(1)
  )
  results <- lapply(seq_along(workspaces), function(index) {
    name <- scenario_names[index]
    suffix <- config$scenarios[[name]]$results_suffix
    if (is.null(suffix)) suffix <- ""
    read_ndr_results(
      find_ndr_results(workspaces[index], suffix),
      config$watershed_id_field, nutrients, name
    )
  })
  with_buffer <- results[[1]]
  without_buffer <- results[[2]]
  if (!isTRUE(sf::st_crs(with_buffer) == sf::st_crs(without_buffer))) {
    stop("The two NDR results use different coordinate reference systems.")
  }
  no_buffer_rows <- match(with_buffer[[config$watershed_id_field]],
                          without_buffer[[config$watershed_id_field]])
  if (anyNA(no_buffer_rows) || nrow(with_buffer) != nrow(without_buffer)) {
    stop("The matched NDR scenarios must contain the same watershed IDs.")
  }
  geometry_matches <- sf::st_equals(
    with_buffer, without_buffer[no_buffer_rows, ], sparse = TRUE
  )
  if (any(lengths(geometry_matches) != 1L)) {
    stop("NDR scenario watershed geometries do not match by watershed ID.")
  }
  overlaps <- sf::st_relate(
    with_buffer, with_buffer, pattern = "T********", sparse = TRUE
  )
  if (any(vapply(seq_along(overlaps), function(index) {
    any(overlaps[[index]] > index)
  }, logical(1)))) {
    stop("Watershed polygons overlap; use non-nested, non-overlapping outlets.")
  }

  output <- with_buffer
  for (nutrient in nutrients) {
    price_index <- match(nutrient, prices$nutrient)
    estimate <- value_nutrient_reduction(
      with_buffer[[paste0(nutrient, "_export_kg_year")]],
      without_buffer[[paste0(nutrient, "_export_kg_year")]][no_buffer_rows],
      prices$usd_per_kg_low[price_index], prices$usd_per_kg_high[price_index]
    )
    if (any(estimate$modeled_export_reduction_kg_year < 0)) {
      warning("Some watersheds export more in the family-forest scenario for ",
              nutrient, "; those negative reductions are valued at zero.")
    }
    names(estimate) <- paste0(nutrient, "_", names(estimate))
    for (column in names(estimate)) {
      output[[column]] <- estimate[[column]]
    }
  }
  output$total_annual_value_usd_low <- rowSums(
    as.data.frame(output)[, paste0(nutrients, "_annual_value_usd_low"), drop = FALSE]
  )
  output$total_annual_value_usd_high <- rowSums(
    as.data.frame(output)[, paste0(nutrients, "_annual_value_usd_high"), drop = FALSE]
  )
  output$target_year <- as.integer(config$target_year)

  summary <- data.frame(
    target_year = as.integer(config$target_year),
    price_year = prices$price_year[1],
    watersheds = nrow(output),
    nitrogen_avoided_kg_year = if (calc_n) sum(output$nitrogen_avoided_export_kg_year) else NA_real_,
    phosphorus_avoided_kg_year = if (calc_p) sum(output$phosphorus_avoided_export_kg_year) else NA_real_,
    nitrogen_value_usd_year_low = if (calc_n) sum(output$nitrogen_annual_value_usd_low) else NA_real_,
    nitrogen_value_usd_year_high = if (calc_n) sum(output$nitrogen_annual_value_usd_high) else NA_real_,
    phosphorus_value_usd_year_low = if (calc_p) sum(output$phosphorus_annual_value_usd_low) else NA_real_,
    phosphorus_value_usd_year_high = if (calc_p) sum(output$phosphorus_annual_value_usd_high) else NA_real_,
    total_annual_value_usd_low = sum(output$total_annual_value_usd_low),
    total_annual_value_usd_high = sum(output$total_annual_value_usd_high),
    attribution = "Counterfactual removes only eligible family-forest buffers; no second attribution factor applied"
  )

  for (directory in unique(dirname(output_paths))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Could not create output directory: ", directory)
  }
  utils::write.csv(sf::st_drop_geometry(output), output_paths[1], row.names = FALSE)
  utils::write.csv(summary, output_paths[2], row.names = FALSE)
  sf::st_write(output, output_paths[3], layer = "water_quality_value",
               quiet = TRUE, append = FALSE)
  jsonlite::write_json(
    list(
      target_year = as.integer(config$target_year),
      price_year = prices$price_year[1],
      quantity = "Avoided annual nitrogen and phosphorus export, kg/year",
      formula = "max(0, export_without_family_forest_buffers - export_with_family_forest_buffers) * sourced USD/kg",
      model = "InVEST Nutrient Delivery Ratio; matched scenarios use identical non-LULC inputs and parameters",
      attribution = "The counterfactual changes only eligible family-forest riparian buffers; no second attribution factor applied",
      price_sources = stats::setNames(prices$price_source, prices$nutrient),
      price_basis = stats::setNames(prices$price_basis, prices$nutrient),
      limitations = paste(
        "NDR estimates long-term steady-state nonpoint source nutrient export.",
        "Absolute loads and valuations require locally calibrated/validated inputs.",
        "Values cover only the configured watershed polygons and price basis."
      )
    ),
    output_paths[4], auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  message("Saved annual water-quality value range: $",
          format(round(summary$total_annual_value_usd_low), big.mark = ","),
          "–$",
          format(round(summary$total_annual_value_usd_high), big.mark = ","),
          " (", summary$price_year, ").")
  invisible(summary)
}

if (sys.nframe() == 0L) run_water_quality(root_dir)
