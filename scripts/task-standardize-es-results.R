# Assemble comparable reporting fields without combining different value concepts.
argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(argument) != 1L) stop("Run with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument), mustWork = TRUE)))
years <- c(2005L, 2010L, 2015L, 2020L, 2025L)
tables <- file.path(root, "outputs", "tables")
read_table <- function(name) {
  path <- file.path(tables, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing completed service results: ", path)
  data <- utils::read.csv(path, check.names = FALSE)
  if (!"target_year" %in% names(data) || anyDuplicated(data$target_year) ||
      any(!data$target_year %in% years)) stop("Invalid target-year results: ", path)
  data
}
standardize <- function(service, data, area, low, high = low, currency, concept,
                        map, series, missing_reason = "") {
  rows <- match(years, data$target_year)
  available <- !is.na(rows)
  if (any(!available) && !nzchar(missing_reason)) stop("Unexplained missing year for ", service)
  high_field <- high
  area <- data[[area]][rows]
  low <- data[[low]][rows]
  high <- data[[high_field]][rows]
  if (any(!is.finite(area[available]) | area[available] <= 0) ||
      any(!is.finite(low[available]) | !is.finite(high[available])) ||
      any(high[available] < low[available])) stop("Invalid area or values for ", service)
  assets <- file.path(root, c(map, series))
  if (any(!file.exists(assets)) || any(is.na(file.info(assets)$size) | file.info(assets)$size <= 0)) {
    stop("Missing or empty map or series for ", service)
  }
  data.frame(
    service = service, target_year = years, available = available,
    area_ha = area, value_per_ha_low = low / area, value_per_ha_high = high / area,
    total_value_low = low, total_value_high = high, currency_basis = currency,
    value_concept = concept,
    per_hectare_units = if (concept == "stock") "currency/ha" else "currency/ha/year",
    total_units = if (concept == "stock") "currency" else "currency/year",
    missing_reason = ifelse(available, "", missing_reason),
    map_2025 = map, time_series = series
  )
}
fema <- read_table("fema-implied-riparian-time-series")
esvd <- read_table("evsd-implied-time-series")
timber <- read_table("timber-spatial-time-series")
sequestration <- read_table("carbon-sequestration-time-series")
storage <- read_table("carbon-stock-value-time-series")
biodiversity <- read_table("biodiversity-time-series")
air <- read_table("air-quality-time-series")
water <- read_table("water-quality-time-series")
result <- do.call(rbind, list(
  standardize("FEMA benchmark", fema, "forest_area_ha", "total_annual_value_USD",
              currency = "2021 USD", concept = "annual benchmark",
              map = "outputs/maps/fema-implied-riparian-value-2025.pdf",
              series = "outputs/figures/fema-implied-riparian-time-series.pdf"),
  standardize("ESVD benchmark", esvd, "forest_area_ha", "total_annual_value_Int2020",
              currency = "2020 international dollars; not nominal USD", concept = "annual benchmark",
              map = "outputs/maps/evsd-implied-value-2025.pdf",
              series = "outputs/figures/evsd-implied-time-series.pdf"),
  standardize("Timber", timber, "mapped_forest_area_ha", "total_annual_value_usd",
              currency = "Nominal USD by price year; 2025 uses 2021 prices", concept = "annual flow proxy",
              map = "outputs/maps/timber-value-2025.pdf",
              series = "outputs/figures/timber-spatial-time-series.pdf"),
  standardize("Carbon sequestration", sequestration, "mapped_area_ha", "total_annual_value_2007_USD",
              currency = "2007 USD", concept = "annual flow proxy",
              map = "outputs/maps/carbon-sequestration-value-2025.pdf",
              series = "outputs/figures/carbon-sequestration-time-series.pdf",
              missing_reason = "2005 has fewer than 32 valid comparable matched FIA sites"),
  standardize("Carbon storage", storage, "mapped_forest_area_ha", "total_stock_value_2007_USD",
              currency = "2007 USD", concept = "stock",
              map = "outputs/maps/carbon-stock-value-hotspots-2025.pdf",
              series = "outputs/figures/carbon-stock-value-time-series.pdf"),
  standardize("Biodiversity", biodiversity, "forest_area_ha", "total_annual_value_USD",
              currency = "Survey-period USD; price year unconfirmed", concept = "annual flow proxy",
              map = "outputs/maps/biodiversity-value-2025.pdf",
              series = "outputs/figures/biodiversity-time-series.pdf"),
  standardize("Air purification", air, "forest_area_ha", "total_annual_value_usd",
              currency = "Target-year nominal USD", concept = "annual flow proxy",
              map = "outputs/maps/air-quality-value-2025.pdf",
              series = "outputs/figures/air-quality-time-series.pdf"),
  standardize("Water purification", water, "buffer_area_ha", "total_annual_value_usd_low",
              high = "total_annual_value_usd_high",
              currency = "Nominal 2014-era USD; exact price year unconfirmed", concept = "annual flow proxy",
              map = "outputs/maps/water-quality-2025-gep-value.pdf",
              series = "outputs/figures/water-quality-time-series.pdf")
))
output <- file.path(tables, "ecosystem-service-standardized-results.csv")
tex_paths <- file.path(tables, paste0(c("fema-results-intervals", "esvd-results-intervals",
                                       "timber-results-intervals", "water-results-intervals"), ".tex"))
if (any(file.exists(c(output, tex_paths)))) stop("Refusing to overwrite standardized result tables.")
utils::write.csv(result, output, row.names = FALSE)

write_interval_table <- function(service, path, label, caption, note, range = FALSE) {
  data <- result[result$service == service, ]
  money <- function(x) formatC(x, format = "f", digits = 2, big.mark = ",")
  if (range) {
    header <- c("\\begin{tabular}{@{}rrrrr@{}}", "\\toprule",
                " & \\multicolumn{2}{c}{Value (\\$/ha/year)} & \\multicolumn{2}{c}{Annual value (million \\$/year)} \\\\",
                "Year & Low & High & Low & High \\\\", "\\midrule")
    rows <- paste(data$target_year, money(data$value_per_ha_low), money(data$value_per_ha_high),
                  money(data$total_value_low / 1e6), money(data$total_value_high / 1e6), sep = " & ")
  } else {
    unit <- if (service == "ESVD benchmark") "Int\\$2020" else "\\$"
    header <- c("\\begin{tabular}{@{}rrr@{}}", "\\toprule",
                paste0("Year & Mean value (", unit, "/ha/year) & Annual value (million ", unit, "/year) \\\\"),
                "\\midrule")
    rows <- paste(data$target_year, money(data$value_per_ha_low),
                  money(data$total_value_low / 1e6), sep = " & ")
  }
  writeLines(c("\\begin{table}[htbp]", "\\centering", "\\small",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               header, paste0(rows, " \\\\"), "\\bottomrule", "\\end{tabular}",
               "\\smallskip", "\\begin{minipage}{0.95\\linewidth}", paste0("\\footnotesize ", note),
               "\\end{minipage}", "\\end{table}"), path)
}
write_interval_table("FEMA benchmark", tex_paths[1], "tab:fema-interval-results",
                     "FEMA forest and riparian benchmark by five-year forest composite.",
                     "Area-weighted mean per mapped forest hectare, in 2021 USD. Fixed rates and hydrography; changes reflect forest extent and buffer overlap. Source: \\path{outputs/tables/fema-implied-riparian-time-series.csv}.")
write_interval_table("ESVD benchmark", tex_paths[2], "tab:esvd-interval-results",
                     "ESVD illustrative benchmark by five-year forest composite.",
                     "Values retain the database's 2020 international-dollar basis, not nominal USD. Fixed rates mean that total changes reflect forest area only. Source: \\path{outputs/tables/evsd-implied-time-series.csv}.")
write_interval_table("Timber", tex_paths[3], "tab:timber-interval-results",
                     "Spatially summed annual stumpage-value proxies by five-year forest composite.",
                     "Mean per mapped forest hectare. Each total sums the corresponding kriged raster, including the 2025 map. Prices are nominal for 2005, 2010, 2015, 2020, and 2021 for the respective composites. Source: \\path{outputs/tables/timber-spatial-time-series.csv}.")
write_interval_table("Water purification", tex_paths[4], "tab:water-interval-results",
                     "Combined nutrient cost-proxy ranges by five-year land-cover scenario.",
                     "Per-hectare values use the eligible converted buffer area in each scenario, including cells without export values. Fixed circa-2022 ownership, hydrography and PRISM normals; 2025 uses ESA 2022. Nominal 2014-era costs; exact source year unconfirmed. The range is not a statistical confidence interval. Source: \\path{outputs/tables/water-quality-time-series.csv}.",
                     range = TRUE)
message("Saved 40 service-year rows and interval tables; carbon storage remains a stock and ESVD retains international dollars.")
