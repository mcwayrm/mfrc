argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(argument) != 1L) stop("Run with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument))))
source(file.path(root, "scripts", "task-value-water-quality.R"))

positive <- value_nutrient_reduction(
  with_buffer = c(10, 4), without_buffer = c(15, 2),
  price_low = 2, price_high = 4
)
stopifnot(
  positive$modeled_export_reduction_kg_year[1] == 5,
  positive$avoided_export_kg_year[1] == 5,
  positive$annual_value_usd_low[1] == 10,
  positive$annual_value_usd_high[1] == 20,
  positive$modeled_export_reduction_kg_year[2] == -2,
  positive$avoided_export_kg_year[2] == 0,
  positive$annual_value_usd_low[2] == 0,
  positive$annual_value_usd_high[2] == 0
)

prices <- validate_water_quality_prices(
  file.path(root, "data", "GEP", "water-quality-nutrient-prices.csv"),
  c("nitrogen", "phosphorus")
)
stopifnot(
  all(prices$usd_per_kg_low <= prices$usd_per_kg_high),
  length(unique(prices$price_year)) == 1L,
  abs(prices$usd_per_kg_low[prices$nutrient == "nitrogen"] -
        1.24 * 2.2046226218) < 1e-10
)

cat("Water-quality nutrient reduction and valuation checks passed.\n")

source(file.path(root, "scripts", "task-visualize-water-quality.R"))
rates <- per_buffer_hectare(c(10, 0, 1), c(2, 1, 0))
stopifnot(rates[1] == 5, rates[2] == 0, is.na(rates[3]))
stopifnot(inherits(try(per_buffer_hectare(c(1, 2), 1), silent = TRUE), "try-error"))
stopifnot(inherits(try(per_buffer_hectare(-1, 1), silent = TRUE), "try-error"))

source(file.path(root, "scripts", "water-quality-inputs.R"))
grid <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 500,
                    ymin = 0, ymax = 100, crs = "EPSG:26915")
esa <- terra::setValues(grid, c(50, 50, 10, 50, NA))
landcover <- terra::setValues(grid, c(4, 4, 2, 4, NA))
buffer <- terra::setValues(grid, c(1, 0, 1, NA, 1))
actual <- terra::values(ndr_buffer_counterfactual(esa, landcover, buffer), mat = FALSE)
stopifnot(identical(actual, c(2, 4, 2, 4, NA_real_)))
