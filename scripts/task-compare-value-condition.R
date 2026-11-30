# Compare separate 2025 service-value estimates by ownership and condition band.
# Values retain their source units and are not summed across services.

source_paths <- vapply(sys.frames(), function(frame) {
  if (is.character(frame$ofile) && length(frame$ofile) == 1L) frame$ofile else NA_character_
}, character(1))
source_paths <- source_paths[!is.na(source_paths)]
if (length(source_paths)) {
  script_path <- tail(source_paths, 1L)
} else {
  script_argument <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(script_argument) != 1L) {
    stop("Run this script with Rscript or source() using its file path.")
  }
  script_path <- sub("^--file=", "", script_argument)
}
script_path <- normalizePath(script_path, mustWork = TRUE)
root_dir <- dirname(dirname(script_path))
source(file.path(dirname(script_path), "compare-value-common.R"), local = TRUE)

compare_value_condition <- function(root_dir) {
  comparison <- prepare_value_comparison(root_dir)
  area_tables <- value_area_tables(comparison)
  output_paths <- file.path(
    root_dir, "outputs", "tables",
    c("gep-value-by-owner-condition.csv",
      "gep-value-by-owner.csv",
      "gep-value-by-condition.csv")
  )
  check_new_outputs(output_paths)
  values <- aggregate_service_values(comparison, area_tables)
  utils::write.csv(values$joint, output_paths[1], row.names = FALSE, na = "")
  utils::write.csv(values$by_owner, output_paths[2], row.names = FALSE, na = "")
  utils::write.csv(values$by_condition, output_paths[3], row.names = FALSE, na = "")
  print(
    values$by_owner[
      values$by_owner$ownership_class %in% c(
        "Family forest", "Corporate/other private forest"
      ),
    ],
    row.names = FALSE
  )
  message(
    "Saved separate service values by ownership and condition for ",
    length(comparison$services), " value layers. Units and price bases remain separate."
  )
  invisible(values)
}

if (sys.nframe() == 0L) compare_value_condition(root_dir)
