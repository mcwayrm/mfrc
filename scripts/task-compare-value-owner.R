# Summarize forest area by ownership class and 2025 condition-index band.
# Ownership classes are area-weighted onto the 300 m forest-condition grid.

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

compare_value_owner <- function(root_dir) {
  comparison <- prepare_value_comparison(root_dir)
  tables <- value_area_tables(comparison)
  output_paths <- file.path(
    root_dir, "outputs", "tables",
    c("forest-area-by-owner-condition.csv",
      "forest-area-by-owner.csv",
      "forest-area-by-condition.csv")
  )
  check_new_outputs(output_paths)
  utils::write.csv(tables$joint, output_paths[1], row.names = FALSE, na = "")
  utils::write.csv(tables$by_owner, output_paths[2], row.names = FALSE, na = "")
  utils::write.csv(tables$by_condition, output_paths[3], row.names = FALSE, na = "")
  print(tables$by_owner)
  message(
    "Saved fractional ownership-by-condition forest-area tables for ",
    comparison$forest_pixels, " forest cells (",
    format(comparison$total_forest_area_ha, big.mark = ","), " ha)."
  )
  invisible(tables)
}

if (sys.nframe() == 0L) compare_value_owner(root_dir)
