argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(argument) != 1L) stop("Run with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument))))
results <- utils::read.csv(file.path(root, "outputs", "tables",
                                     "ecosystem-service-standardized-results.csv"))
years <- c(2005, 2010, 2015, 2020, 2025)
for (service in unique(results$service)) {
  rows <- results[results$service == service, ]
  stopifnot(identical(rows$target_year, as.integer(years)))
}
supported <- results[results$available, ]
stopifnot(
  all(is.finite(supported$area_ha) & supported$area_ha > 0),
  all(abs(supported$value_per_ha_low * supported$area_ha - supported$total_value_low) <=
        1e-8 * pmax(1, abs(supported$total_value_low))),
  all(abs(supported$value_per_ha_high * supported$area_ha - supported$total_value_high) <=
        1e-8 * pmax(1, abs(supported$total_value_high)))
)
missing <- results[!results$available, ]
stopifnot(all(is.na(missing$total_value_low)), all(nzchar(missing$missing_reason)))
stock <- results[results$service == "Carbon storage", ]
stopifnot(all(stock$per_hectare_units == "currency/ha"), all(stock$total_units == "currency"))
esvd <- results[results$service == "ESVD benchmark", ]
stopifnot(all(grepl("international dollars", esvd$currency_basis)))
assets <- unique(c(results$map_2025, results$time_series))
stopifnot(all(file.exists(file.path(root, assets))))

timber <- results[results$service == "Timber" & results$target_year == 2025, ]
raster <- terra::rast(file.path(root, "data", "GEP", "gep-timber-2025.tif"))[[1]]
total <- terra::global(raster, "sum", na.rm = TRUE)[1, 1] * 9
stopifnot(abs(timber$total_value_low - total) < 1e-6 * abs(total))
water <- utils::read.csv(file.path(root, "outputs", "tables", "water-quality-time-series.csv"))
base <- utils::read.csv(file.path(root, "outputs", "tables", "water-quality-summary.csv"))
stopifnot(
  water$esa_mask_year[water$target_year == 2025] == 2022,
  abs(water$total_annual_value_usd_low[water$target_year == 2025] - base$total_annual_value_usd_low) < 1e-6,
  abs(water$total_annual_value_usd_high[water$target_year == 2025] - base$total_annual_value_usd_high) < 1e-6,
  all(grepl("fixed circa-2022 ownership", water$history_basis))
)
cat("Service intervals, units, area-weighted values and 2025 map consistency passed.\n")
