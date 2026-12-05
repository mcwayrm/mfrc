# Aggregate annual ecosystem-service values over the mapped family-forest area.

required_packages <- c("terra", "jsonlite", "ggplot2")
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
  if (length(script_argument) != 1L) stop("Run this script with Rscript.")
  script_path <- sub("^--file=", "", script_argument)
}
script_path <- normalizePath(script_path, mustWork = TRUE)
root_dir <- dirname(dirname(script_path))
source(file.path(dirname(script_path), "compare-value-common.R"), local = TRUE)

run_family_forest_gep_history <- function(root_dir) {
  years <- c(2005L, 2010L, 2015L, 2020L, 2025L)
  forest_dir <- file.path(root_dir, "data", "forest-layer")
  gep_dir <- file.path(root_dir, "data", "GEP")
  table_dir <- file.path(root_dir, "outputs", "tables")
  figure_dir <- file.path(root_dir, "outputs", "figures")
  ownership_path <- file.path(
    root_dir, "data", "forest-ownership", "forest-ownership-2022-100m.tif"
  )
  ownership_metadata_path <- sub("\\.tif$", ".json", ownership_path)
  forest_paths <- file.path(forest_dir, sprintf("forest-layer-%d.tif", years))
  forest_metadata_paths <- sub("\\.tif$", ".json", forest_paths)
  water_path <- file.path(table_dir, "water-quality-time-series.csv")
  timber_history_path <- file.path(
    table_dir, "timber-valuation-time-series-2005-2025.csv"
  )
  output_paths <- c(
    file.path(table_dir, "family-forest-gep-time-series.csv"),
    file.path(figure_dir, "family-forest-gep-time-series.png"),
    file.path(figure_dir, "family-forest-gep-time-series.pdf")
  )
  if (any(file.exists(output_paths))) {
    stop("Refusing to overwrite family-forest GEP outputs: ",
         paste(output_paths[file.exists(output_paths)], collapse = ", "))
  }
  inputs <- c(ownership_path, ownership_metadata_path, forest_paths,
              forest_metadata_paths, water_path, timber_history_path)
  if (any(!file.exists(inputs))) {
    stop("Missing family-forest GEP inputs: ",
         paste(inputs[!file.exists(inputs)], collapse = ", "))
  }

  ownership_metadata <- jsonlite::fromJSON(
    ownership_metadata_path, simplifyVector = FALSE
  )
  if (!identical(as.character(ownership_metadata$class_codes[["3"]]),
                 "Family forest")) {
    stop("Ownership code 3 is not documented as Family forest.")
  }
  ownership <- terra::rast(ownership_path)
  if (terra::nlyr(ownership) != 1L ||
      any(abs(terra::res(ownership) - 100) > 1e-6) ||
      !terra::same.crs(ownership, "EPSG:5070")) {
    stop("Unexpected 2022 ownership-raster geometry.")
  }

  masks <- lapply(forest_paths, function(path) terra::rast(path)[[1]])
  names(masks) <- as.character(years)
  mask_metadata <- lapply(forest_metadata_paths, function(path) {
    jsonlite::fromJSON(path, simplifyVector = FALSE)
  })
  for (index in seq_along(years)) {
    expected_mask_year <- if (years[index] == 2025L) 2022L else years[index]
    if (!terra::same.crs(masks[[index]], "EPSG:26915") ||
        any(abs(terra::res(masks[[index]]) - 300) > 1e-6) ||
        mask_metadata[[index]]$target_year != years[index] ||
        mask_metadata[[index]]$mask_year != expected_mask_year) {
      stop("Unexpected forest mask or metadata for year ", years[index], ".")
    }
    if (index > 1L) {
      terra::compareGeom(masks[[1]], masks[[index]], stopOnError = TRUE)
    }
  }

  template <- masks[[1]]
  cells <- seq_len(terra::ncell(template))
  family_fraction <- project_owner_fractions(
    ownership, template, cells, owner_codes = 3L
  )[, 1]
  if (any(!is.finite(family_fraction)) ||
      any(family_fraction < 0 | family_fraction > 1)) {
    stop("Projected family-forest ownership fractions are invalid.")
  }
  cell_area_ha <- prod(terra::res(template)) / 10000
  timber_history <- utils::read.csv(timber_history_path, stringsAsFactors = FALSE)
  if (!all(c("target_year", "price_year") %in% names(timber_history)) ||
      anyDuplicated(timber_history$target_year) ||
      !setequal(as.integer(timber_history$target_year), years)) {
    stop("Timber history does not contain one price-year record for every target year.")
  }

  service_specs <- list(
    list(name = "Timber", pattern = "gep-timber-%d.tif", panel = "services"),
    list(name = "Carbon sequestration",
         pattern = "gep-carbon-sequestration-%d.tif", panel = "services"),
    list(name = "Habitat", pattern = "gep-biodiversity-%d.tif", panel = "services"),
    list(name = "Air quality", pattern = "gep-air-quality-%d.tif", panel = "services"),
    list(name = "FEMA", pattern = "gep-fema-implied-riparian-%d.tif",
         panel = "bundles"),
    list(name = "ESVD", pattern = "gep-evsd-implied-%d.tif", panel = "bundles")
  )
  series <- list()
  row_index <- 0L
  for (service in service_specs) {
    for (index in seq_along(years)) {
      year <- years[index]
      value_path <- file.path(gep_dir, sprintf(service$pattern, year))
      metadata_path <- sub("\\.tif$", ".json", value_path)
      if (!file.exists(value_path) && service$name == "Carbon sequestration" &&
          year == 2005L) {
        row_index <- row_index + 1L
        series[[row_index]] <- data.frame(
          target_year = year, service = service$name, panel = service$panel,
          value_low_millions = NA_real_, value_high_millions = NA_real_,
          family_forest_area_ha = NA_real_, value_coverage_pct = NA_real_,
          currency_basis = "2007 USD", stringsAsFactors = FALSE
        )
        next
      }
      if (!file.exists(value_path)) {
        stop("Missing annual value raster: ", value_path)
      }
      if (!file.exists(metadata_path) &&
          !(service$name == "Timber" && year == 2005L)) {
        stop("Missing annual value metadata: ", metadata_path)
      }
      if (file.exists(metadata_path)) {
        metadata <- jsonlite::fromJSON(metadata_path, simplifyVector = FALSE)
      } else {
        price_year <- timber_history$price_year[
          match(year, timber_history$target_year)
        ]
        if (!is.finite(price_year) || price_year != year) {
          stop("Missing or unexpected 2005 timber price-year metadata.")
        }
        metadata <- list(target_year = year, currency = paste(price_year, "nominal USD"))
      }
      if (metadata$target_year != year) {
        stop("Unexpected target year in metadata: ", metadata_path)
      }
      value_raster <- terra::rast(value_path)[[1]]
      terra::compareGeom(template, value_raster, stopOnError = TRUE)
      mask_values <- terra::values(masks[[index]], mat = FALSE)
      value_values <- terra::values(value_raster, mat = FALSE)
      support <- is.finite(mask_values) & family_fraction > 0
      family_area_ha <- sum(family_fraction[support]) * cell_area_ha
      valid <- support & is.finite(value_values)
      coverage <- sum(family_fraction[valid]) / sum(family_fraction[support])
      if (!is.finite(family_area_ha) || family_area_ha <= 0 ||
          !is.finite(coverage) || coverage < 0.98) {
        stop("Insufficient valid family-forest coverage for ", service$name,
             " in ", year, ".")
      }
      total_value <- sum(value_values[valid] * family_fraction[valid]) *
        cell_area_ha
      currency <- metadata$currency
      if (is.null(currency) || !length(currency) || !nzchar(currency)) {
        units <- metadata$annual_value_units
        if (is.null(units) || !length(units) || !nzchar(units)) {
          units <- metadata$value_units
        }
        if (is.null(units) || !length(units) || !nzchar(units)) {
          stop("Missing annual value units in metadata: ", metadata_path)
        }
        currency <- sub(
          " per (forest )?hectare( per year)?$", "", as.character(units),
          ignore.case = TRUE
        )
      }
      row_index <- row_index + 1L
      series[[row_index]] <- data.frame(
        target_year = year, service = service$name, panel = service$panel,
        value_low_millions = total_value / 1e6,
        value_high_millions = total_value / 1e6,
        family_forest_area_ha = family_area_ha,
        value_coverage_pct = 100 * coverage,
        currency_basis = as.character(currency),
        stringsAsFactors = FALSE
      )
    }
  }

  water <- utils::read.csv(water_path, stringsAsFactors = FALSE)
  required_water_fields <- c(
    "target_year", "buffer_area_ha", "total_annual_value_usd_low",
    "total_annual_value_usd_high"
  )
  if (!all(required_water_fields %in% names(water)) ||
      anyDuplicated(water$target_year) ||
      !setequal(as.integer(water$target_year), years)) {
    stop("Water-quality history is missing required years or fields.")
  }
  water <- water[match(years, as.integer(water$target_year)), , drop = FALSE]
  if (any(!is.finite(water$total_annual_value_usd_low)) ||
      any(!is.finite(water$total_annual_value_usd_high)) ||
      any(water$total_annual_value_usd_low < 0) ||
      any(water$total_annual_value_usd_high < water$total_annual_value_usd_low)) {
    stop("Invalid annual water-quality value ranges.")
  }
  for (index in seq_along(years)) {
    row_index <- row_index + 1L
    series[[row_index]] <- data.frame(
      target_year = years[index], service = "Water quality", panel = "services",
      value_low_millions = water$total_annual_value_usd_low[index] / 1e6,
      value_high_millions = water$total_annual_value_usd_high[index] / 1e6,
      family_forest_area_ha = water$buffer_area_ha[index],
      value_coverage_pct = 100,
      currency_basis = as.character(water$price_year[index]),
      stringsAsFactors = FALSE
    )
  }
  series <- do.call(rbind, series)
  if (nrow(series) != length(years) * 7L) {
    stop("Unexpected number of family-forest service-year estimates.")
  }
  series$value_mid_millions <-
    (series$value_low_millions + series$value_high_millions) / 2
  series$panel <- factor(
    series$panel, levels = c("services", "bundles"),
    labels = c("Annual service values by component",
               "Benefit-transfer bundles (not additive)")
  )
  service_levels <- c(
    "Timber", "Carbon sequestration", "Habitat", "Air quality",
    "Water quality", "FEMA", "ESVD"
  )
  series$service <- factor(series$service, levels = service_levels)

  plot <- ggplot2::ggplot(
    series,
    ggplot2::aes(x = target_year, y = value_mid_millions,
                 colour = service, group = service)
  ) +
    ggplot2::geom_ribbon(
      data = series[series$service == "Water quality", ],
      ggplot2::aes(
        x = target_year, ymin = value_low_millions,
        ymax = value_high_millions, fill = service, group = service
      ),
      inherit.aes = FALSE, alpha = 0.18, colour = NA, show.legend = FALSE
    ) +
    ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.8, na.rm = TRUE) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = years) +
    ggplot2::scale_y_continuous(labels = function(x) {
      format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
    }) +
    ggplot2::scale_colour_manual(
      values = c(
        "Timber" = "#1b9e77", "Carbon sequestration" = "#7570b3",
        "Habitat" = "#66a61e", "Air quality" = "#d95f02",
        "Water quality" = "#1f78b4", "FEMA" = "#a6761d",
        "ESVD" = "#e7298a"
      ),
      drop = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = c("Water quality" = "#1f78b4"), guide = "none"
    ) +
    ggplot2::labs(
      title = "Family-forest annual ecosystem-service values, 2005-2025",
      subtitle = paste(
        "Ownership is a fixed circa-2022 fractional overlay; amounts are",
        "millions per year in each estimate's stated currency."
      ),
      x = "Target year", y = "Millions per year (stated currency)",
      colour = NULL
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank()
    )

  for (directory in unique(dirname(output_paths))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Could not create output directory: ", directory)
  }
  utils::write.csv(series, output_paths[1], row.names = FALSE, na = "")
  ggplot2::ggsave(output_paths[2], plot, width = 11, height = 8, units = "in", dpi = 300)
  ggplot2::ggsave(output_paths[3], plot, width = 11, height = 8, units = "in")
  for (path in output_paths) {
    if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
      stop("Family-forest GEP output was not created: ", path)
    }
  }
  message("Saved family-forest annual value series and two-panel figure.")
  invisible(series)
}

if (sys.nframe() == 0L) run_family_forest_gep_history(root_dir)
