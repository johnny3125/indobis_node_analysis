# Script 03: Create manuscript summary tables from cleaned, classified records
# Run from the project/repository root after Scripts 01 and 02:
#   Rscript scripts/03_make_summary_tables.R
#
# This script summarizes existing outputs. It does not download, filter, or
# reclassify occurrence records.

# -----------------------------------------------------------------------------
# 1. File locations and input checks
# -----------------------------------------------------------------------------

raw_file <- file.path("data", "raw", "indobis_occurrences_raw.csv")
dropped_file <- file.path("data", "interim", "records_dropped_TRUE.csv")
on_land_file <- file.path("data", "interim", "records_flagged_ON_LAND.csv")
duplicates_file <- file.path("data", "interim", "duplicate_records_removed.csv")
cleaned_file <- file.path("data", "processed", "indobis_cleaned.csv")

classified_file <- file.path(
  "data", "processed", "records_spatial_classified.csv"
)
summary_dir <- file.path("data", "summary_tables")

input_files <- c(
  raw_file, dropped_file, on_land_file, duplicates_file,
  cleaned_file, classified_file
)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files) > 0) {
  stop(
    "Required input file(s) not found. Run Scripts 01 and 02 first:\n",
    paste(missing_files, collapse = "\n")
  )
}

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

# Read CSV columns as text to avoid type-guessing warnings. Summary calculations
# below use labels and counts, so automatic numeric conversion is unnecessary.
read_csv_text <- function(path) {
  readr::read_csv(
    path,
    col_types = readr::cols(.default = readr::col_character()),
    show_col_types = FALSE
  )
}

records <- read_csv_text(classified_file)
cleaned_records <- read_csv_text(cleaned_file)
raw_records <- read_csv_text(raw_file)

required_fields <- c(
  "coordinate_status", "indian_ocean_status", "indian_eez_status",
  "sea_region", "depth_zone", "species_level", "phylum", "dataset_id"
)
missing_fields <- setdiff(required_fields, names(records))
if (length(missing_fields) > 0) {
  stop(
    "The classified file is missing expected field(s): ",
    paste(missing_fields, collapse = ", "),
    ". Check that Script 02 completed successfully."
  )
}

total_cleaned <- nrow(records)
if (nrow(cleaned_records) != total_cleaned) {
  stop("The cleaned and spatially classified files have different row counts.")
}

# -----------------------------------------------------------------------------
# 2. Small helper for count and percentage tables
# -----------------------------------------------------------------------------

make_summary <- function(values, summary_name, denominator_name,
                         denominator_n, missing_label = "Missing/unassigned",
                         category_order = NULL) {
  values <- trimws(as.character(values))
  values[is.na(values) | values == ""] <- missing_label
  
  if (is.null(category_order)) {
    category_order <- sort(unique(values))
  } else {
    # Keep the requested order and include any unexpected labels for visibility.
    category_order <- unique(c(category_order, setdiff(unique(values), category_order)))
  }
  
  counts <- table(factor(values, levels = category_order))
  result <- data.frame(
    summary = summary_name,
    category = names(counts),
    records = as.integer(counts),
    denominator = denominator_name,
    denominator_records = denominator_n,
    percentage = if (denominator_n > 0) {
      round(100 * as.integer(counts) / denominator_n, 2)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
  result
}

write_summary <- function(data, filename) {
  output_file <- file.path(summary_dir, filename)
  readr::write_csv(data, output_file, na = "")
  cat("Saved:", output_file, "\n")
}

# -----------------------------------------------------------------------------
# 3. Record cleaning flow
# -----------------------------------------------------------------------------

# These counts come from the raw file and the separate exclusion files created
# by Script 01. Each removal is measured at its own processing stage.
count_csv_rows <- function(path) nrow(read_csv_text(path))

raw_n <- nrow(raw_records)
dropped_n <- count_csv_rows(dropped_file)
on_land_n <- count_csv_rows(on_land_file)
duplicates_n <- count_csv_rows(duplicates_file)

after_dropped <- raw_n - dropped_n
after_on_land <- after_dropped - on_land_n
after_duplicates <- after_on_land - duplicates_n

if (after_duplicates != total_cleaned) {
  stop(
    "Cleaning-flow counts do not match the cleaned dataset. Expected ",
    after_duplicates, " final records from the removal files, but found ",
    total_cleaned, ". Check Script 01 outputs before using the summaries."
  )
}

cleaning_flow <- data.frame(
  processing_step = c(
    "Raw IndOBIS download",
    "After excluding dropped = TRUE",
    "After excluding ON_LAND records",
    "After removing duplicate records"
  ),
  records_removed_at_step = c(0L, dropped_n, on_land_n, duplicates_n),
  records_remaining = c(raw_n, after_dropped, after_on_land, after_duplicates),
  denominator_raw_records = raw_n,
  percentage_of_raw_records_remaining = if (raw_n > 0) {
    round(100 * c(raw_n, after_dropped, after_on_land, after_duplicates) / raw_n, 2)
  } else {
    NA_real_
  },
  stringsAsFactors = FALSE
)
write_summary(cleaning_flow, "summary_cleaning_flow.csv")

# -----------------------------------------------------------------------------
# 4. Coordinate and geographic summaries
# -----------------------------------------------------------------------------

valid_coordinate_rows <- records$coordinate_status == "Valid coordinate"
valid_coordinate_rows[is.na(valid_coordinate_rows)] <- FALSE
valid_records <- records[valid_coordinate_rows, , drop = FALSE]
valid_coordinate_n <- nrow(valid_records)

coordinate_summary <- make_summary(
  records$coordinate_status,
  summary_name = "Coordinate classification",
  denominator_name = "All cleaned records",
  denominator_n = total_cleaned,
  category_order = c("Valid coordinate", "Missing coordinate", "Invalid coordinate")
)
write_summary(coordinate_summary, "summary_coordinate_status.csv")

indian_ocean_summary <- make_summary(
  valid_records$indian_ocean_status,
  summary_name = "Indian Ocean status",
  denominator_name = "Records with valid coordinates",
  denominator_n = valid_coordinate_n,
  category_order = c("Inside Indian Ocean", "Outside Indian Ocean")
)
write_summary(indian_ocean_summary, "summary_indian_ocean_status.csv")

eez_summary <- make_summary(
  valid_records$indian_eez_status,
  summary_name = "Indian EEZ status",
  denominator_name = "Records with valid coordinates",
  denominator_n = valid_coordinate_n,
  category_order = c("Inside Indian EEZ", "Outside Indian EEZ")
)
write_summary(eez_summary, "summary_indian_eez_status.csv")

sea_region_summary <- make_summary(
  valid_records$sea_region,
  summary_name = "Sea-region distribution",
  denominator_name = "Records with valid coordinates",
  denominator_n = valid_coordinate_n,
  category_order = c(
    "Arabian Sea", "Laccadive Sea", "Bay of Bengal", "Andaman Sea",
    "Other Indian Ocean", "Outside Indian Ocean"
  )
)

inside_indian_ocean_n <- sum(
  valid_records$indian_ocean_status == "Inside Indian Ocean",
  na.rm = TRUE
)
in_domain_regions <- c(
  "Arabian Sea", "Laccadive Sea", "Bay of Bengal", "Andaman Sea",
  "Other Indian Ocean"
)
sea_region_summary$denominator_inside_indian_ocean <- ifelse(
  sea_region_summary$category %in% in_domain_regions,
  inside_indian_ocean_n,
  NA_integer_
)
sea_region_summary$percentage_of_inside_indian_ocean <- ifelse(
  sea_region_summary$category %in% in_domain_regions & inside_indian_ocean_n > 0,
  round(100 * sea_region_summary$records / inside_indian_ocean_n, 2),
  NA_real_
)
write_summary(sea_region_summary, "summary_sea_regions.csv")

# -----------------------------------------------------------------------------
# 5. Depth, taxonomic, and dataset summaries
# -----------------------------------------------------------------------------

depth_summary <- make_summary(
  records$depth_zone,
  summary_name = "Depth zone",
  denominator_name = "All cleaned records",
  denominator_n = total_cleaned,
  category_order = c(
    "Continental Shelf (0-200 m)", "Deep-sea (>200 m)",
    "Missing Depth", "Invalid/negative depth"
  )
)
write_summary(depth_summary, "summary_depth_zones.csv")

species_level_values <- tolower(trimws(as.character(records$species_level)))
species_level_values[species_level_values %in% c("true", "t", "1")] <- "Species-level"
species_level_values[species_level_values %in% c("false", "f", "0")] <- "Not species-level"
species_summary <- make_summary(
  species_level_values,
  summary_name = "Taxonomic resolution",
  denominator_name = "All cleaned records",
  denominator_n = total_cleaned,
  category_order = c("Species-level", "Not species-level", "Missing/unassigned")
)
write_summary(species_summary, "summary_species_level.csv")

phylum_summary <- make_summary(
  records$phylum,
  summary_name = "Records by phylum",
  denominator_name = "All cleaned records",
  denominator_n = total_cleaned,
  missing_label = "Missing/unassigned phylum"
)
phylum_summary <- phylum_summary[
  order(-phylum_summary$records, phylum_summary$category),
]
write_summary(phylum_summary, "summary_phylum.csv")

dataset_summary <- make_summary(
  records$dataset_id,
  summary_name = "Records by dataset after cleaning",
  denominator_name = "All cleaned records",
  denominator_n = total_cleaned,
  missing_label = "Missing dataset_id"
)
dataset_summary <- dataset_summary[
  order(-dataset_summary$records, dataset_summary$category),
]
write_summary(dataset_summary, "summary_dataset_contribution_cleaned.csv")

# -----------------------------------------------------------------------------
# 6. Completeness of key fields in the raw and cleaned datasets
# -----------------------------------------------------------------------------

key_fields <- c(
  "eventDate", "decimalLatitude", "decimalLongitude", "scientificName",
  "scientificNameID", "phylum", "depth","minimumDepthInMeters","maximumDepthInMeters"
)

completeness_by_stage <- function(data, stage_name, fields) {
  stage_n <- nrow(data)
  rows <- lapply(fields, function(field) {
    if (!field %in% names(data)) {
      return(data.frame(
        dataset_stage = stage_name,
        field = field,
        records_present = NA_integer_,
        records_missing = NA_integer_,
        denominator_records = stage_n,
        percentage_present = NA_real_,
        percentage_missing = NA_real_,
        note = "Field not present in this dataset",
        stringsAsFactors = FALSE
      ))
    }
    
    values <- trimws(as.character(data[[field]]))
    present <- !is.na(values) & nzchar(values)
    present_n <- sum(present)
    missing_n <- stage_n - present_n
    
    data.frame(
      dataset_stage = stage_name,
      field = field,
      records_present = present_n,
      records_missing = missing_n,
      denominator_records = stage_n,
      percentage_present = if (stage_n > 0) {
        round(100 * present_n / stage_n, 2)
      } else {
        NA_real_
      },
      percentage_missing = if (stage_n > 0) {
        round(100 * missing_n / stage_n, 2)
      } else {
        NA_real_
      },
      note = "",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

raw_completeness <- completeness_by_stage(
  raw_records,
  "Raw OBIS download (includes dropped records)",
  key_fields
)
cleaned_completeness <- completeness_by_stage(
  cleaned_records,
  "Final cleaned dataset (after exclusions and deduplication)",
  key_fields
)
completeness_summary <- rbind(raw_completeness, cleaned_completeness)
write_summary(completeness_summary, "summary_key_field_completeness.csv")

cat("All Script 03 summary tables were created in:", summary_dir, "\n")
