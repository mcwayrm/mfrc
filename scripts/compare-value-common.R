value_service_specs <- function(root_dir) {
  definitions <- list(
    list(
      service = "Timber stumpage",
      raster = "gep-timber-2025.tif",
      concept = "Annual gross stumpage-value proxy"
    ),
    list(
      service = "Aboveground carbon stock",
      raster = "gep-carbon-stock-2025.tif",
      concept = "Carbon-stock value proxy; not an annual flow"
    ),
    list(
      service = "Live aboveground carbon change",
      raster = "gep-carbon-sequestration-2025.tif",
      concept = "Annualized live-pool change proxy"
    ),
    list(
      service = "Landbird diversity",
      raster = "gep-biodiversity-2025.tif",
      concept = "Annual stated-preference habitat-value proxy"
    ),
    list(
      service = "PM2.5 air purification",
      raster = "gep-air-quality-2025.tif",
      concept = "Annual avoided PM2.5 mortality damages (VSL)"
    ),
    list(
      service = "FEMA forest bundle",
      raster = "gep-fema-implied-2025.tif",
      concept = "Annual benefit-transfer bundle; not additive"
    ),
    list(
      service = "FEMA riparian bundle",
      raster = "gep-fema-implied-riparian-2025.tif",
      concept = "Annual benefit-transfer bundle replacing the forest bundle in riparian areas"
    ),
    list(
      service = "ESVD selected-service bundle",
      raster = "gep-evsd-implied-2025.tif",
      concept = "Annual global benefit-transfer bundle; not additive"
    )
  )

  lapply(definitions, function(definition) {
    raster_path <- file.path(root_dir, "data", "GEP", definition$raster)
    metadata_path <- sub("\\.tif$", ".json", raster_path)
    if (!file.exists(raster_path) || !file.exists(metadata_path)) {
      stop("Missing value raster or metadata: ", raster_path)
    }
    metadata <- jsonlite::fromJSON(metadata_path, simplifyVector = FALSE)
    unit <- metadata$annual_value_units
    if (is.null(unit) || !length(unit) || !nzchar(unit)) unit <- metadata$value_units
    if (is.null(unit) || !length(unit) || !nzchar(unit)) unit <- metadata$output_units
    if (is.null(unit) || !length(unit) || !nzchar(unit)) {
      stop("Value units are not documented in: ", metadata_path)
    }
    if (!identical(as.integer(metadata$target_year), 2025L)) {
      stop("Unexpected target year in: ", metadata_path)
    }
    currency <- metadata$currency
    if (is.null(currency) || !length(currency) || !nzchar(currency)) {
      currency <- if (grepl("^2007 USD", unit)) "2007 USD" else "Not separately stated"
    }
    list(
      service = definition$service,
      raster_path = raster_path,
      metadata_path = metadata_path,
      rate_unit = as.character(unit),
      total_unit = sub(" per (forest )?hectare", "", as.character(unit),
                       ignore.case = TRUE),
      currency_basis = as.character(currency),
      concept = definition$concept,
      metadata = metadata
    )
  })
}

project_owner_fractions <- function(ownership, template, cells, owner_codes) {
  if (anyDuplicated(owner_codes) || any(!owner_codes %in% 0:9)) {
    stop("Ownership codes must be unique values from 0 through 9.")
  }
  projected_codes <- if (9L %in% owner_codes) 0:8 else owner_codes
  fractions <- matrix(0, nrow = length(cells), ncol = length(owner_codes))
  colnames(fractions) <- as.character(owner_codes)
  temp_paths <- character()
  on.exit(unlink(temp_paths[file.exists(temp_paths)]), add = TRUE)

  for (code in projected_codes) {
    indicator <- terra::ifel(
      is.na(ownership), 0,
      terra::ifel(ownership == code, 1, 0)
    )
    temp_path <- tempfile(fileext = ".tif")
    temp_paths <- c(temp_paths, temp_path)
    projected <- terra::project(
      indicator, template, method = "average",
      filename = temp_path, overwrite = TRUE,
      wopt = list(datatype = "FLT4S", NAflag = -9999,
                  gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
    )
    projected_values <- terra::values(projected, mat = FALSE)[cells]
    projected_values[!is.finite(projected_values)] <- 0
    if (any(projected_values < -0.01 | projected_values > 1.01)) {
      stop("Projected ownership fractions are outside the expected 0-1 range.")
    }
    if (code %in% owner_codes) {
      fractions[, match(code, owner_codes)] <-
        pmin(1, pmax(0, projected_values))
    }
    unlink(temp_path)
  }

  class_columns <- which(owner_codes %in% 0:8)
  classified_fraction <- rowSums(fractions[, class_columns, drop = FALSE])
  if (any(classified_fraction > 1.02)) {
    stop("Projected ownership-class fractions exceed one for a forest cell.")
  }
  overclassified <- classified_fraction > 1
  if (any(overclassified)) {
    fractions[overclassified, class_columns] <-
      fractions[overclassified, class_columns, drop = FALSE] /
      classified_fraction[overclassified]
    classified_fraction[overclassified] <- 1
  }
  if (9L %in% owner_codes) {
    fractions[, match(9L, owner_codes)] <- pmax(0, 1 - classified_fraction)
  }
  fractions
}

prepare_value_comparison <- function(root_dir) {
  required_packages <- c("terra", "jsonlite")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Install required R packages: ", paste(missing_packages, collapse = ", "))
  }

  owner_path <- file.path(
    root_dir, "data", "forest-ownership", "forest-ownership-2022-100m.tif"
  )
  owner_metadata_path <- sub("\\.tif$", ".json", owner_path)
  condition_path <- file.path(
    root_dir, "data", "forest-conditions", "forest-conditions-2025.tif"
  )
  condition_metadata_path <- file.path(
    root_dir, "data", "forest-conditions", "forest-conditions-metadata.json"
  )
  forest_path <- file.path(root_dir, "data", "forest-layer", "forest-layer-2025.tif")
  inputs <- c(owner_path, owner_metadata_path, condition_path,
              condition_metadata_path, forest_path)
  if (any(!file.exists(inputs))) {
    stop("Missing ownership, forest-condition, or forest-mask input: ",
         paste(inputs[!file.exists(inputs)], collapse = ", "))
  }

  owner_metadata <- jsonlite::fromJSON(owner_metadata_path, simplifyVector = FALSE)
  condition_metadata <- jsonlite::fromJSON(
    condition_metadata_path, simplifyVector = FALSE
  )
  expected_codes <- as.character(0:8)
  if (!all(expected_codes %in% names(owner_metadata$class_codes))) {
    stop("Ownership metadata must document class codes 0 through 8.")
  }
  owner_labels <- vapply(expected_codes, function(code) {
    as.character(owner_metadata$class_codes[[code]])
  }, character(1))
  owner_labels[2] <- "Non-forest in ownership layer"
  owner_labels[3] <- "Water in ownership layer"
  owner_labels <- c(owner_labels, "Ownership data unavailable")
  owner_codes <- c(0:8, 9L)

  condition_raster <- terra::rast(condition_path)
  forest_template <- terra::rast(forest_path)[[1]]
  if (!"condition_index" %in% names(condition_raster) ||
      terra::nlyr(condition_raster) != 7L) {
    stop("Expected the seven-band 2025 forest-condition raster.")
  }
  if (!isTRUE(all.equal(as.numeric(condition_metadata$resolution_m), 300)) ||
      !grepl("26915", condition_metadata$crs, fixed = TRUE)) {
    stop("Unexpected 2025 condition-grid metadata.")
  }
  terra::compareGeom(forest_template, condition_raster, stopOnError = TRUE)
  condition <- condition_raster[["condition_index"]]
  condition_all <- terra::values(condition, mat = FALSE)
  valid_cells <- which(is.finite(condition_all))
  condition_values <- condition_all[valid_cells]
  if (!length(valid_cells) || any(condition_values < 0 | condition_values > 100)) {
    stop("The 2025 condition index must have forest scores in the range 0-100.")
  }
  condition_band <- pmin(5L, as.integer(floor(condition_values / 20)) + 1L)
  band_labels <- c("0-<20", "20-<40", "40-<60", "60-<80", "80-100")

  ownership <- terra::rast(owner_path)
  if (terra::nlyr(ownership) != 1L ||
      !isTRUE(all.equal(as.numeric(terra::res(ownership)), c(100, 100)))) {
    stop("Expected a single-band 100 m ownership raster.")
  }
  frequencies <- terra::freq(ownership)
  if (is.null(frequencies) || any(!frequencies$value %in% 0:8)) {
    stop("Ownership raster contains no data or unexpected class codes.")
  }

  fractions <- project_owner_fractions(
    ownership, condition[[1]], valid_cells, owner_codes
  )
  colnames(fractions) <- owner_labels
  if (any(abs(rowSums(fractions) - 1) > 1e-8)) {
    stop("Ownership fractions do not sum to one on the forest-condition grid.")
  }

  services <- value_service_specs(root_dir)
  for (service in services) {
    value_raster <- terra::rast(service$raster_path)
    if (terra::nlyr(value_raster) < 1L) {
      stop("Value raster has no layers: ", service$raster_path)
    }
    terra::compareGeom(forest_template, value_raster[[1]], stopOnError = TRUE)
  }

  list(
    valid_cells = valid_cells,
    condition_values = condition_values,
    condition_band = condition_band,
    band_labels = band_labels,
    owner_codes = owner_codes,
    owner_labels = owner_labels,
    owner_fractions = fractions,
    services = services,
    cell_area_ha = prod(terra::res(forest_template)) / 10000,
    total_forest_area_ha = length(valid_cells) *
      prod(terra::res(forest_template)) / 10000,
    forest_pixels = length(valid_cells)
  )
}

value_area_tables <- function(comparison) {
  n_owner <- length(comparison$owner_codes)
  n_band <- length(comparison$band_labels)
  area <- matrix(0, nrow = n_owner, ncol = n_band)
  for (band in seq_len(n_band)) {
    selected <- comparison$condition_band == band
    area[, band] <- colSums(
      comparison$owner_fractions[selected, , drop = FALSE]
    ) * comparison$cell_area_ha
  }
  total_by_owner <- rowSums(area)
  total_by_band <- colSums(area)
  total_area <- sum(area)
  if (!isTRUE(all.equal(total_area, comparison$total_forest_area_ha,
                        tolerance = 1e-8))) {
    stop("Ownership-condition area table does not reproduce forest area.")
  }

  joint <- expand.grid(
    owner_index = seq_len(n_owner),
    band_index = seq_len(n_band),
    KEEP.OUT.ATTRS = FALSE
  )
  joint$ownership_code <- comparison$owner_codes[joint$owner_index]
  joint$ownership_class <- comparison$owner_labels[joint$owner_index]
  joint$condition_band <- comparison$band_labels[joint$band_index]
  joint$forest_area_ha <- area[cbind(joint$owner_index, joint$band_index)]
  joint$forest_area_acres <- joint$forest_area_ha * 2.4710538147
  joint$pct_of_owner_forest <- ifelse(
    total_by_owner[joint$owner_index] > 0,
    100 * joint$forest_area_ha / total_by_owner[joint$owner_index], NA_real_
  )
  joint$pct_of_condition_forest <- ifelse(
    total_by_band[joint$band_index] > 0,
    100 * joint$forest_area_ha / total_by_band[joint$band_index], NA_real_
  )
  joint$pct_of_all_forest <- 100 * joint$forest_area_ha / total_area
  joint <- joint[, c(
    "ownership_code", "ownership_class", "condition_band",
    "forest_area_ha", "forest_area_acres", "pct_of_owner_forest",
    "pct_of_condition_forest", "pct_of_all_forest"
  )]

  by_owner <- data.frame(
    ownership_code = comparison$owner_codes,
    ownership_class = comparison$owner_labels,
    forest_area_ha = total_by_owner,
    forest_area_acres = total_by_owner * 2.4710538147,
    pct_of_all_forest = 100 * total_by_owner / total_area,
    stringsAsFactors = FALSE
  )
  by_condition <- data.frame(
    condition_band = comparison$band_labels,
    forest_area_ha = total_by_band,
    forest_area_acres = total_by_band * 2.4710538147,
    pct_of_all_forest = 100 * total_by_band / total_area,
    stringsAsFactors = FALSE
  )
  list(joint = joint, by_owner = by_owner, by_condition = by_condition)
}

aggregate_service_values <- function(comparison, area_tables) {
  joint_results <- lapply(comparison$services, function(service) {
    value_raster <- terra::rast(service$raster_path)[[1]]
    rates <- terra::values(value_raster, mat = FALSE)[comparison$valid_cells]
    finite <- is.finite(rates)
    if (!any(finite)) stop("No finite values in: ", service$raster_path)
    rows <- vector("list", length(comparison$owner_codes) *
                   length(comparison$band_labels))
    row_index <- 0L
    for (owner_index in seq_along(comparison$owner_codes)) {
      for (band_index in seq_along(comparison$band_labels)) {
        row_index <- row_index + 1L
        selected <- comparison$condition_band == band_index & finite
        weights <- comparison$owner_fractions[selected, owner_index]
        valid_area <- sum(weights) * comparison$cell_area_ha
        total_value <- sum(rates[selected] * weights) *
          comparison$cell_area_ha
        full_area <- area_tables$joint$forest_area_ha[
          area_tables$joint$ownership_code == comparison$owner_codes[owner_index] &
            area_tables$joint$condition_band == comparison$band_labels[band_index]
        ]
        rows[[row_index]] <- data.frame(
          service = service$service,
          ownership_code = comparison$owner_codes[owner_index],
          ownership_class = comparison$owner_labels[owner_index],
          condition_band = comparison$band_labels[band_index],
          full_forest_area_ha = full_area,
          valid_value_area_ha = valid_area,
          value_coverage_pct = if (full_area > 0) 100 * valid_area / full_area else NA_real_,
          mean_value_per_ha = if (valid_area > 0) total_value / valid_area else NA_real_,
          estimated_total_value = total_value,
          rate_unit = service$rate_unit,
          total_value_unit = service$total_unit,
          currency_basis = service$currency_basis,
          value_concept = service$concept,
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, rows)
  })
  joint <- do.call(rbind, joint_results)

  by_owner <- do.call(rbind, lapply(split(joint, joint$service), function(group) {
    keys <- unique(group[, c("ownership_code", "ownership_class")])
    do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
      rows <- group[group$ownership_code == keys$ownership_code[i], , drop = FALSE]
      valid_area <- sum(rows$valid_value_area_ha)
      total_value <- sum(rows$estimated_total_value)
      full_area <- sum(rows$full_forest_area_ha)
      data.frame(
        service = rows$service[1],
        ownership_code = keys$ownership_code[i],
        ownership_class = keys$ownership_class[i],
        full_forest_area_ha = full_area,
        valid_value_area_ha = valid_area,
        value_coverage_pct = if (full_area > 0) 100 * valid_area / full_area else NA_real_,
        mean_value_per_ha = if (valid_area > 0) total_value / valid_area else NA_real_,
        estimated_total_value = total_value,
        rate_unit = rows$rate_unit[1],
        total_value_unit = rows$total_value_unit[1],
        currency_basis = rows$currency_basis[1],
        value_concept = rows$value_concept[1],
        stringsAsFactors = FALSE
      )
    }))
  }))
  by_condition <- do.call(rbind, lapply(split(joint, joint$service), function(group) {
    keys <- unique(group$condition_band)
    do.call(rbind, lapply(keys, function(band) {
      rows <- group[group$condition_band == band, , drop = FALSE]
      valid_area <- sum(rows$valid_value_area_ha)
      total_value <- sum(rows$estimated_total_value)
      full_area <- sum(rows$full_forest_area_ha)
      data.frame(
        service = rows$service[1],
        condition_band = band,
        full_forest_area_ha = full_area,
        valid_value_area_ha = valid_area,
        value_coverage_pct = if (full_area > 0) 100 * valid_area / full_area else NA_real_,
        mean_value_per_ha = if (valid_area > 0) total_value / valid_area else NA_real_,
        estimated_total_value = total_value,
        rate_unit = rows$rate_unit[1],
        total_value_unit = rows$total_value_unit[1],
        currency_basis = rows$currency_basis[1],
        value_concept = rows$value_concept[1],
        stringsAsFactors = FALSE
      )
    }))
  }))
  list(joint = joint, by_owner = by_owner, by_condition = by_condition)
}

check_new_outputs <- function(paths) {
  existing <- paths[file.exists(paths)]
  if (length(existing)) {
    stop("Refusing to overwrite existing comparison outputs: ",
         paste(existing, collapse = ", "))
  }
  for (directory in unique(dirname(paths))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Could not create directory: ", directory)
  }
}
