# Script 01: Download IndOBIS records and prepare a cleaned dataset
# Run from the project/repository root:
#   Rscript scripts/01_download_preprocess.R
#
# Install once if required:
#   install.packages(c("robis", "readr", "maps"))

# -----------------------------------------------------------------------------
# 1. Settings and download
# -----------------------------------------------------------------------------

indobis_node_id <- "1a3b0f1a-4474-4d73-9ee1-d28f92a83996"

raw_dir <- file.path("data", "raw")
interim_dir <- file.path("data", "interim")
processed_dir <- file.path("data", "processed")

dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(interim_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

# Field names used for cleaning. Edit these only if the downloaded CSV uses
# different names. All original fields are retained in the output.
flags_field <- "flags"
dropped_field <- "dropped"
longitude_field <- "decimalLongitude"
latitude_field <- "decimalLatitude"
event_date_field <- "eventDate"
scientific_name_field <- "scientificName"
species_field <- "species"
depth_field <- "depth"

# Request all IndOBIS node occurrences, including records marked as dropped.
raw_data <- robis::occurrence(
  nodeid = indobis_node_id,
  dropped = "include",
  verbose = TRUE
)

raw_data <- as.data.frame(raw_data)

if (nrow(raw_data) == 0) {
  stop("No records were returned. Check the node ID and internet connection.")
}

# Save the unmodified OBIS response before doing any cleaning.
raw_file <- file.path(raw_dir, "indobis_occurrences_raw.csv")
readr::write_csv(raw_data, raw_file, na = "")
cat("Raw records downloaded:", nrow(raw_data), "\n")
cat("Raw file saved:", raw_file, "\n")

# Add a row number to working copies so records can be traced to the raw CSV.
records <- raw_data
records$raw_row_number <- seq_len(nrow(records))

needed_fields <- c(
  flags_field, dropped_field, longitude_field, latitude_field, event_date_field,
  scientific_name_field, species_field
)
missing_fields <- setdiff(needed_fields, names(records))

if (length(missing_fields) > 0) {
  stop(
    "These fields were not found in the raw CSV: ",
    paste(missing_fields, collapse = ", "),
    ". Inspect the raw CSV and edit the field names in the Settings section."
  )
}

# -----------------------------------------------------------------------------
# 2. Quality-flag summary
# -----------------------------------------------------------------------------

# OBIS flags are stored as comma-separated values. Flag percentages use all
# downloaded records as the denominator. Flags may overlap, so percentages
# across flags may add up to more than 100%.
flag_text <- trimws(as.character(raw_data[[flags_field]]))
flag_text[is.na(flag_text)] <- ""
flag_list <- strsplit(flag_text, ",", fixed = TRUE)

flag_records <- data.frame(
  record_number = rep(seq_along(flag_list), lengths(flag_list)),
  flag = unlist(flag_list, use.names = FALSE),
  stringsAsFactors = FALSE
)

flag_records$flag <- trimws(flag_records$flag)
flag_records <- flag_records[flag_records$flag != "", , drop = FALSE]
flag_records$flag <- toupper(flag_records$flag)
flag_records <- unique(flag_records)

if (nrow(flag_records) > 0) {
  flag_summary <- aggregate(
    record_number ~ flag,
    data = flag_records,
    FUN = length
  )
  names(flag_summary)[names(flag_summary) == "record_number"] <- "records_with_flag"
} else {
  flag_summary <- data.frame(flag = character(), records_with_flag = integer())
}

records_without_flags <- sum(lengths(flag_list) == 0)
if (records_without_flags > 0) {
  flag_summary <- rbind(
    flag_summary,
    data.frame(flag = "NO_FLAG", records_with_flag = records_without_flags)
  )
}

flag_summary$denominator_records <- nrow(raw_data)
flag_summary$percentage_of_records <-
  100 * flag_summary$records_with_flag / nrow(raw_data)
flag_summary <- flag_summary[order(-flag_summary$records_with_flag), ]

flag_summary_file <- file.path(interim_dir, "obis_quality_flag_summary.csv")
readr::write_csv(flag_summary, flag_summary_file, na = "")
cat("Quality-flag summary saved:", flag_summary_file, "\n")

# -----------------------------------------------------------------------------
# 3. Remove dropped records, then ON_LAND records, then duplicates
# -----------------------------------------------------------------------------

# First save and exclude records where OBIS `dropped` is TRUE.
dropped_value <- tolower(trimws(as.character(records[[dropped_field]])))
is_dropped <- dropped_value %in% c("true", "t", "1", "yes")

dropped_records <- records[is_dropped, , drop = FALSE]
records_not_dropped <- records[!is_dropped, , drop = FALSE]

readr::write_csv(
  dropped_records,
  file.path(interim_dir, "records_dropped_TRUE.csv"),
  na = ""
)
cat("Records with dropped = TRUE saved separately and excluded:",
    nrow(dropped_records), "\n")

# Optional location plot. It is shown in an interactive R session and is not saved.
plot_record_locations <- function(data, step_name) {
  longitude <- suppressWarnings(as.numeric(as.character(data[[longitude_field]])))
  latitude <- suppressWarnings(as.numeric(as.character(data[[latitude_field]])))
  valid_coordinates <- is.finite(longitude) & is.finite(latitude) &
    longitude >= -180 & longitude <= 180 & latitude >= -90 & latitude <= 90
  
  maps::map(
    "world", fill = TRUE, col = "grey90", border = "grey65",
    xlim = c(-180, 180), ylim = c(-90, 90)
  )
  if (any(valid_coordinates)) {
    graphics::points(
      longitude[valid_coordinates], latitude[valid_coordinates],
      pch = 16, cex = 0.25, col = grDevices::rgb(0.1, 0.3, 0.8, 0.35)
    )
  }
  graphics::title(main = paste0(
    step_name, "\nRows: ", nrow(data),
    " | coordinates plotted: ", sum(valid_coordinates)
  ))
}

if (interactive()) {
  if (!requireNamespace("maps", quietly = TRUE)) {
    stop("Install the 'maps' package to view the inspection plots.")
  }
  plot_record_locations(records_not_dropped, "After excluding dropped = TRUE")
}

# Then save and exclude ON_LAND records from the non-dropped records only.
on_land <- grepl(
  "(^|[,;|])\\s*ON_LAND\\s*([,;|]|$)",
  toupper(as.character(records_not_dropped[[flags_field]])),
  perl = TRUE
)
on_land[is.na(on_land)] <- FALSE

on_land_records <- records_not_dropped[on_land, , drop = FALSE]
records_no_on_land <- records_not_dropped[!on_land, , drop = FALSE]

readr::write_csv(
  on_land_records,
  file.path(interim_dir, "records_flagged_ON_LAND.csv"),
  na = ""
)
cat("ON_LAND records among non-dropped records, saved separately and excluded:",
    nrow(on_land_records), "\n")

if (interactive()) {
  plot_record_locations(records_no_on_land, "After removing ON_LAND records")
}

# Identify duplicates using the requested Darwin Core fields.
duplicate_fields <- c(
  event_date_field,
  longitude_field,
  latitude_field,
  scientific_name_field
)
duplicate_key <- records_no_on_land[, duplicate_fields, drop = FALSE]

# Records with incomplete keys are retained because they cannot be safely
# compared using all four fields.
complete_key <- complete.cases(duplicate_key)
for (field in duplicate_fields) {
  if (is.character(duplicate_key[[field]])) {
    complete_key <- complete_key & nzchar(trimws(duplicate_key[[field]]))
  }
}

duplicate_row <- rep(FALSE, nrow(records_no_on_land))
duplicate_row[complete_key] <- duplicated(
  duplicate_key[complete_key, , drop = FALSE]
)

duplicate_records <- records_no_on_land[duplicate_row, , drop = FALSE]
prepared_data <- records_no_on_land[!duplicate_row, , drop = FALSE]

readr::write_csv(
  duplicate_records,
  file.path(interim_dir, "duplicate_records_removed.csv"),
  na = ""
)
cat("Duplicate records saved separately:", nrow(duplicate_records), "\n")
cat("Records with incomplete duplicate keys retained:", sum(!complete_key), "\n")

if (interactive()) {
  plot_record_locations(prepared_data, "After removing duplicate records")
}

# Keep only the requested source fields before adding the derived fields in
# Step 4. Any requested field not present in the OBIS response is reported.
columns_to_keep <- c(
  "occurrenceID", "dataset_id", "institutionCode", "ownerInstitutionCode",
  "basisOfRecord", "catalogNumber", "date_year", "eventDate",
  "decimalLatitude", "decimalLongitude", "minimumDepthInMeters",
  "maximumDepthInMeters", "depth", "bathymetry", "footprintWKT",
  "coordinateUncertaintyInMeters", "country", "waterBody", "locality",
  "shoredistance", "sss", "sst", "kingdom", "phylum", "class", "order",
  "family", "genus", "species", "scientificName",
  "scientificNameAuthorship", "scientificNameID", "originalScientificName",
  "identificationQualifier", "lifeStage", "individualCount", "marine",
  "brackish", "occurrenceStatus", "taxonRank", "flags", "dropped"
)

columns_found <- columns_to_keep[columns_to_keep %in% names(prepared_data)]
columns_missing <- setdiff(columns_to_keep, columns_found)

if (length(columns_missing) > 0) {
  message(
    "These requested columns were not in the OBIS download and will be skipped: ",
    paste(columns_missing, collapse = ", ")
  )
}

prepared_data <- prepared_data[, columns_found, drop = FALSE]
cat("Columns retained for Step 4:", ncol(prepared_data), "\n")

# -----------------------------------------------------------------------------
# 4. Add species-level and depth-zone fields; save cleaned data
# -----------------------------------------------------------------------------

# A record is flagged TRUE when either name field contains a genus and a
# species epithet. Parenthetical subgenera, Candidatus, and infraspecific
# additions (e.g. var., f., or a subspecies epithet) are allowed. Generic
# labels such as "Genus sp." and higher taxa are FALSE. All rows are retained.
species_value <- trimws(as.character(prepared_data[[species_field]]))
scientific_name_value <- trimws(
  as.character(prepared_data[[scientific_name_field]])
)

name_is_species_level <- function(name) {
  if (is.na(name) || !nzchar(trimws(name))) return(FALSE)
  
  name <- trimws(name)
  name <- sub("^(Candidatus|Ca\\.)[[:space:]]+", "", name, ignore.case = TRUE)
  name <- gsub("\\([^)]*\\)", " ", name) # remove an optional subgenus
  name <- gsub("[[:space:]]+", " ", trimws(name))
  name_parts <- strsplit(name, " ", fixed = TRUE)[[1]]
  
  if (length(name_parts) < 2) return(FALSE)
  
  genus_is_valid <- grepl("^[[:upper:]][[:alpha:]-]*$", name_parts[1])
  epithet_is_valid <- grepl("^[[:lower:]][[:alpha:]-]*$", name_parts[2])
  generic_or_unresolved <- tolower(sub("\\.$", "", name_parts[2])) %in%
    c("sp", "spp", "cf", "aff", "indet", "incertae", "unknown", "unidentified")
  
  genus_is_valid && epithet_is_valid && !generic_or_unresolved
}

species_name_match <- vapply(species_value, name_is_species_level, logical(1))
scientific_name_match <- vapply(
  scientific_name_value, name_is_species_level, logical(1)
)
prepared_data$species_level <- species_name_match | scientific_name_match

# Use the depth field set in the Settings section. If unavailable, stop so the
# correct field can be selected after inspecting the raw CSV.
if (!depth_field %in% names(prepared_data)) {
  stop(
    "Depth field '", depth_field,
    "' was not found. Inspect the raw CSV and update depth_field at the top."
  )
}

depth_m <- suppressWarnings(
  as.numeric(as.character(prepared_data[[depth_field]]))
)

# Match the manuscript threshold: shelf is 0-200 m inclusive; deep-sea is >200 m.
prepared_data$depth_zone <- ifelse(
  is.na(depth_m), "Missing Depth",
  ifelse(
    depth_m < 0, "Invalid/negative depth",
    ifelse(depth_m <= 200, "Continental Shelf (0-200 m)", "Deep-sea (>200 m)")
  )
)

# All original downloaded columns are kept, along with raw_row_number,
# species_level, and depth_zone. No column selection is done in this script.
cleaned_file <- file.path(processed_dir, "indobis_cleaned.csv")
readr::write_csv(prepared_data, cleaned_file, na = "")

cat("Cleaned dataset saved:", cleaned_file, "\n")
cat("Records in cleaned dataset:", nrow(prepared_data), "\n")

if (interactive()) {
  plot_record_locations(prepared_data, "Final cleaned dataset")
}
