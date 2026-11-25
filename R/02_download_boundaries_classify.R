# Script 02: Download Marine Regions boundaries and classify IndOBIS records
# Run from the project/repository root after Script 01:
#   Rscript scripts/02_download_boundaries_classify.R
#
# Install once if required:
#   install.packages(c("sf", "httr", "mregions2", "readr"))

# -----------------------------------------------------------------------------
# 1. Settings and input checks
# -----------------------------------------------------------------------------

required_packages <- c("sf", "httr", "mregions2", "readr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "))
}

cleaned_file <- file.path("data", "processed", "indobis_cleaned.csv")
boundary_dir <- file.path("data", "boundaries")
boundary_file <- file.path(boundary_dir, "indobis_boundaries.gpkg")
metadata_file <- file.path(boundary_dir, "boundary_metadata.csv")
product_metadata_file <- file.path(boundary_dir, "marine_regions_product_metadata.csv")
classified_file <- file.path("data", "processed", "records_spatial_classified.csv")
unclassified_file <- file.path(
  "data", "processed", "records_not_spatially_classified.csv"
)
show_inspection_maps <- interactive()

dir.create(boundary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("data", "processed"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(cleaned_file)) {
  stop("Cleaned input not found: ", cleaned_file,
       ". Run Script 01 first or update cleaned_file.")
}

# Read fields as text to prevent type-guessing warnings or accidental coercion.
# Coordinates are converted explicitly below for the spatial operations.
records <- readr::read_csv(
  cleaned_file,
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE
)
required_record_fields <- c("decimalLongitude", "decimalLatitude")
missing_record_fields <- setdiff(required_record_fields, names(records))
if (length(missing_record_fields) > 0) {
  stop("The cleaned dataset is missing: ",
       paste(missing_record_fields, collapse = ", "))
}

# Remove only known boundary outputs from previous runs. The raw cleaned dataset
# and all occurrence files are left untouched. Close the GeoPackage in QGIS if
# removal fails because it is locked by another application.
old_boundary_files <- c(
  boundary_file,
  paste0(boundary_file, "-wal"),
  paste0(boundary_file, "-shm"),
  file.path(boundary_dir, "indobis_boundaries_run2.gpkg"),
  metadata_file,
  product_metadata_file
)

for (old_file in old_boundary_files) {
  if (file.exists(old_file)) {
    unlink(old_file)
    if (file.exists(old_file)) {
      stop("Could not remove old boundary output: ", old_file,
           ". Close it in QGIS or another program, then rerun this script.")
    }
  }
}

# -----------------------------------------------------------------------------
# 2. Define the Marine Regions polygons to download
# -----------------------------------------------------------------------------

# Marine Regions stores IHO sea areas as separate features. The Indian Ocean
# domain therefore includes MRGID 1904 and its listed IHO subareas. The four
# manuscript regions are labelled separately; the other subareas are grouped
# as Other Indian Ocean. No geometric union is constructed.
boundary_specs <- data.frame(
  layer = c(rep("iho", 12), "eez", "eez"),
  mrgid = c(
    1904L, 4261L, 4262L, 4263L, 4264L, 4265L, 4266L, 4267L,
    4268L, 4269L, 4273L, 4274L, 8480L, 8333L
  ),
  region = c(
    "Indian Ocean", "Indian Ocean", "Indian Ocean", "Indian Ocean",
    "Indian Ocean", "Indian Ocean", "Indian Ocean", "Indian Ocean",
    "Arabian Sea", "Laccadive Sea", "Bay of Bengal", "Andaman Sea",
    "India EEZ", "India EEZ"
  ),
  component = c(
    "Indian Ocean (MRGID 1904)",
    "Mozambique Channel (MRGID 4261)",
    "Gulf of Suez (MRGID 4262)",
    "Gulf of Aqaba (MRGID 4263)",
    "Red Sea (MRGID 4264)",
    "Gulf of Aden (MRGID 4265)",
    "Persian Gulf (MRGID 4266)",
    "Gulf of Oman (MRGID 4267)",
    "Arabian Sea (MRGID 4268)",
    "Laccadive Sea (MRGID 4269)",
    "Bay of Bengal (MRGID 4273)",
    "Andaman Sea (MRGID 4274)",
    "India EEZ: mainland and Lakshadweep (MRGID 8480)",
    "India EEZ: Andaman and Nicobar (MRGID 8333)"
  ),
  stringsAsFactors = FALSE
)
indian_ocean_mrgids <- boundary_specs$mrgid[boundary_specs$layer == "iho"]

service_url <- "https://geo.vliz.be/geoserver/MarineRegions/wfs"
retrieved_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)

# Download one MRGID at a time. This makes a failed request identifiable and
# avoids dissolving or unioning complex polygons.
get_boundary <- function(layer, mrgid, region, component) {
  response <- httr::RETRY(
    "GET",
    url = service_url,
    query = list(
      service = "WFS",
      version = "1.0.0",
      request = "GetFeature",
      typeName = layer,
      cql_filter = paste0("mrgid=", mrgid),
      outputFormat = "application/json",
      srsName = "EPSG:4326"
    ),
    times = 4,
    pause_base = 2,
    pause_cap = 20,
    terminate_on = c(400, 401, 403, 404),
    quiet = TRUE,
    httr::timeout(180)
  )

  if (httr::http_error(response)) {
    error_text <- httr::content(response, as = "text", encoding = "UTF-8")
    stop("Marine Regions WFS failed for ", region, " (MRGID ", mrgid,
         "); HTTP ", httr::status_code(response), ". Response: ",
         substr(error_text, 1, 500))
  }

  geojson_file <- tempfile(fileext = ".geojson")
  on.exit(unlink(geojson_file), add = TRUE)
  writeBin(httr::content(response, as = "raw"), geojson_file)

  feature <- tryCatch(
    sf::st_read(geojson_file, quiet = TRUE),
    error = function(e) {
      stop("Could not read WFS GeoJSON for ", region, " (MRGID ", mrgid,
           "): ", conditionMessage(e))
    }
  )

  if (nrow(feature) == 0) {
    stop("No boundary returned for ", region, " (MRGID ", mrgid, ").")
  }

  if (is.na(sf::st_crs(feature))) {
    sf::st_crs(feature) <- 4326
  }
  feature <- sf::st_transform(feature, 4326)

  id_field <- if ("mrgid" %in% names(feature)) "mrgid" else "MRGID"
  if (!id_field %in% names(feature)) {
    stop("The WFS response for ", region, " has no MRGID field.")
  }
  returned_ids <- suppressWarnings(as.integer(feature[[id_field]]))
  if (any(!is.na(returned_ids) & returned_ids != mrgid)) {
    stop("The WFS response returned an unexpected MRGID for ", region, ".")
  }

  source_name <- if ("geoname" %in% names(feature)) {
    as.character(feature$geoname)
  } else {
    rep(region, nrow(feature))
  }
  source_gazetteer <- if ("gazetteerSource" %in% names(feature)) {
    as.character(feature$gazetteerSource)
  } else {
    rep(NA_character_, nrow(feature))
  }

  sf::st_sf(
    region = rep(region, nrow(feature)),
    mrgid = rep(as.integer(mrgid), nrow(feature)),
    component = rep(component, nrow(feature)),
    source_layer = rep(layer, nrow(feature)),
    source_feature_name = source_name,
    source_gazetteer_source = source_gazetteer,
    geometry = sf::st_geometry(feature)
  )
}

boundary_list <- lapply(seq_len(nrow(boundary_specs)), function(i) {
  get_boundary(
    layer = boundary_specs$layer[i],
    mrgid = boundary_specs$mrgid[i],
    region = boundary_specs$region[i],
    component = boundary_specs$component[i]
  )
})

boundaries_downloaded <- do.call(rbind, boundary_list)

# -----------------------------------------------------------------------------
# 3. Repair and save the boundary geometries and metadata
# -----------------------------------------------------------------------------

# Project first, then repair each feature separately with sf::st_make_valid().
# This uses a planar geometry operation and avoids the old lwgeom namespace
# error and spherical handling of problematic duplicate vertices. Do not use
# st_union(): test point membership against separate features/components.
boundaries_projected <- sf::st_transform(boundaries_downloaded, 6933)
boundaries_projected <- sf::st_make_valid(boundaries_projected)
boundaries_valid_wgs84 <- sf::st_transform(boundaries_projected, 4326)

geometry_valid <- sf::st_is_valid(boundaries_projected, NA_on_exception = TRUE)
if (any(is.na(geometry_valid) | !geometry_valid)) {
  stop("At least one boundary remains invalid after repair and projection.")
}

# Keep original WFS geometries, repaired WGS84 geometries, and the projected
# equal-area copy as separate GeoPackage layers.
sf::st_write(
  boundaries_downloaded, boundary_file,
  layer = "boundaries_source_wgs84", quiet = TRUE
)
sf::st_write(
  boundaries_valid_wgs84, boundary_file,
  layer = "boundaries_valid_wgs84", append = TRUE, quiet = TRUE
)
sf::st_write(
  boundaries_projected, boundary_file,
  layer = "boundaries_projected_6933", append = TRUE, quiet = TRUE
)

# Store the Marine Regions product title, license, citation, and DOI where
# supplied by the package catalogue.
# mrp_list is a data object in mregions2, not a function; do not add ().
product_catalog <- as.data.frame(mregions2::mrp_list)
product_catalog <- product_catalog[
  product_catalog$layer %in% c("iho", "eez"), , drop = FALSE
]
readr::write_csv(
  product_catalog,
  product_metadata_file,
  na = ""
)

boundary_metadata <- sf::st_drop_geometry(boundaries_valid_wgs84)

boundary_metadata$product_title <- product_catalog$title[
  match(boundary_metadata$source_layer, product_catalog$layer)
]
boundary_metadata$product_license <- product_catalog$license[
  match(boundary_metadata$source_layer, product_catalog$layer)
]
boundary_metadata$product_citation <- product_catalog$citation[
  match(boundary_metadata$source_layer, product_catalog$layer)
]
boundary_metadata$product_doi <- product_catalog$doi[
  match(boundary_metadata$source_layer, product_catalog$layer)
]
boundary_metadata$source_service <- service_url
boundary_metadata$retrieved_at_utc <- retrieved_at_utc
boundary_metadata$source_crs <- "EPSG:4326 (WGS 84)"
boundary_metadata$classify_crs <- "EPSG:6933 (WGS 84 / NSIDC EASE-Grid 2.0 Global)"
boundary_metadata$projected_geometry_valid <- geometry_valid
boundary_metadata$sf_version <- as.character(utils::packageVersion("sf"))
boundary_metadata$mregions2_version <- as.character(utils::packageVersion("mregions2"))

readr::write_csv(boundary_metadata, metadata_file, na = "")

cat("Boundary GeoPackage saved:", boundary_file, "\n")
cat("Boundary metadata saved:", metadata_file, "\n")

# -----------------------------------------------------------------------------
# 4. Classify cleaned occurrence records
# -----------------------------------------------------------------------------

longitude <- suppressWarnings(as.numeric(trimws(records$decimalLongitude)))
latitude <- suppressWarnings(as.numeric(trimws(records$decimalLatitude)))
coordinate_valid <-
  is.finite(longitude) & is.finite(latitude) &
  longitude >= -180 & longitude <= 180 &
  latitude >= -90 & latitude <= 90

records$coordinate_status <- ifelse(
  is.na(longitude) | is.na(latitude),
  "Missing coordinate",
  ifelse(coordinate_valid, "Valid coordinate", "Invalid coordinate")
)

# These are the only spatial classification columns added to the cleaned data.
# Indian Ocean includes the IHO Indian Ocean polygon and its four named seas.
# EEZ status is independent of sea-region status.
records$indian_ocean_status <- "Not classifiable: missing/invalid coordinates"
records$indian_eez_status <- "Not classifiable: missing/invalid coordinates"
records$sea_region <- "Not classifiable: missing/invalid coordinates"

valid_rows <- which(coordinate_valid)

if (length(valid_rows) > 0) {
  points_wgs84 <- sf::st_as_sf(
    data.frame(longitude = longitude[valid_rows],
               latitude = latitude[valid_rows]),
    coords = c("longitude", "latitude"),
    crs = 4326,
    remove = FALSE
  )
  points_projected <- sf::st_transform(points_wgs84, 6933)

  # Test points against each polygon/component separately; no polygons are
  # unioned or dissolved.
  inside_mrgid <- function(mrgid_value) {
    polygon <- boundaries_projected[
      boundaries_projected$mrgid == mrgid_value, , drop = FALSE
    ]
    if (nrow(polygon) == 0) {
      stop("Downloaded boundary not found for MRGID ", mrgid_value)
    }
    lengths(sf::st_intersects(points_projected, sf::st_geometry(polygon))) > 0
  }

  # Include all listed IHO components of the Indian Ocean, including marginal
  # seas that have their own polygons and are not covered by MRGID 1904 alone.
  in_indian_ocean <- rep(FALSE, length(valid_rows))
  for (mrgid_value in indian_ocean_mrgids) {
    in_indian_ocean <- in_indian_ocean | inside_mrgid(mrgid_value)
  }

  in_arabian <- inside_mrgid(4268L)
  in_laccadive <- inside_mrgid(4269L)
  in_bay <- inside_mrgid(4273L)
  in_andaman <- inside_mrgid(4274L)

  in_eez_8480 <- inside_mrgid(8480L)
  in_eez_8333 <- inside_mrgid(8333L)
  in_india_eez <- in_eez_8480 | in_eez_8333

  # One categorical label per valid record. Andaman and Nicobar EEZ records
  # are assigned to Andaman Sea only when they intersect the Andaman Sea
  # polygon; the EEZ also includes waters classed by Marine Regions as Bay of
  # Bengal or Indian Ocean. Named-sea precedence is explicit if polygons meet.
  assigned_sea <- ifelse(in_indian_ocean, "Other Indian Ocean", "Outside Indian Ocean")
  assigned_sea[in_arabian] <- "Arabian Sea"
  assigned_sea[in_laccadive] <- "Laccadive Sea"
  assigned_sea[in_bay] <- "Bay of Bengal"
  assigned_sea[in_andaman] <- "Andaman Sea"

  records$indian_ocean_status[valid_rows] <- ifelse(
    in_indian_ocean, "Inside Indian Ocean", "Outside Indian Ocean"
  )
  records$indian_eez_status[valid_rows] <- ifelse(
    in_india_eez, "Inside Indian EEZ", "Outside Indian EEZ"
  )
  records$sea_region[valid_rows] <- assigned_sea
}

# Optional interactive quality-control maps. These are shown in RStudio (or
# another interactive R session) and are not written to image files.
if (show_inspection_maps && length(valid_rows) > 0) {
  ocean_boundary_rows <- boundaries_valid_wgs84$mrgid %in% indian_ocean_mrgids
  eez_boundary_rows <- boundaries_valid_wgs84$mrgid %in% c(8480L, 8333L)
  sea_boundary_rows <- boundaries_valid_wgs84$mrgid %in% c(
    4268L, 4269L, 4273L, 4274L
  )
  map_xlim <- c(20, 120)
  map_ylim <- c(-60, 35)

  ocean_status_colours <- c(
    "Inside Indian Ocean" = "#1769AA",
    "Outside Indian Ocean" = "#BDBDBD"
  )
  eez_status_colours <- c(
    "Inside Indian EEZ" = "#D95F02",
    "Outside Indian EEZ" = "#BDBDBD"
  )
  sea_region_colours <- c(
    "Arabian Sea" = "#D95F02",
    "Laccadive Sea" = "#7570B3",
    "Bay of Bengal" = "#1B9E77",
    "Andaman Sea" = "#66A61E",
    "Other Indian Ocean" = "#1F78B4",
    "Outside Indian Ocean" = "#BDBDBD"
  )

  plot(
    sf::st_geometry(boundaries_valid_wgs84[ocean_boundary_rows, ]),
    xlim = map_xlim, ylim = map_ylim, col = NA, border = "grey45",
    axes = TRUE, main = "Indian Ocean status", xlab = "Longitude",
    ylab = "Latitude"
  )
  points(
    longitude[valid_rows], latitude[valid_rows], pch = 16, cex = 0.35,
    col = ocean_status_colours[records$indian_ocean_status[valid_rows]]
  )
  legend(
    "bottomleft", legend = names(ocean_status_colours),
    col = ocean_status_colours, pch = 16, cex = 0.65, bty = "n"
  )

  plot(
    sf::st_geometry(boundaries_valid_wgs84[eez_boundary_rows, ]),
    xlim = map_xlim, ylim = map_ylim, col = NA, border = "grey45",
    axes = TRUE, main = "Indian EEZ status", xlab = "Longitude",
    ylab = "Latitude"
  )
  points(
    longitude[valid_rows], latitude[valid_rows], pch = 16, cex = 0.35,
    col = eez_status_colours[records$indian_eez_status[valid_rows]]
  )
  legend(
    "bottomleft", legend = names(eez_status_colours),
    col = eez_status_colours, pch = 16, cex = 0.65, bty = "n"
  )

  plot(
    sf::st_geometry(boundaries_valid_wgs84[sea_boundary_rows, ]),
    xlim = map_xlim, ylim = map_ylim, col = NA, border = "grey45",
    axes = TRUE, main = "Sea-region classification", xlab = "Longitude",
    ylab = "Latitude"
  )
  points(
    longitude[valid_rows], latitude[valid_rows], pch = 16, cex = 0.35,
    col = sea_region_colours[records$sea_region[valid_rows]]
  )
  legend(
    "bottomleft", legend = names(sea_region_colours),
    col = sea_region_colours, pch = 16, cex = 0.6, bty = "n"
  )

}

# Save one complete classified table. Regional subsets and manuscript summary
# tables are intentionally left for the next script.
readr::write_csv(records, classified_file, na = "")

# Save only records that cannot be spatially classified; they remain in the
# complete classified table with an explicit status.
readr::write_csv(
  records[!coordinate_valid, , drop = FALSE],
  unclassified_file,
  na = ""
)

classification_metadata <- data.frame(
  item = c(
    "input_file", "input_records", "records_with_valid_coordinates",
    "records_without_valid_coordinates", "Indian Ocean definition",
    "EEZ definition", "sea-region definition", "boundary_source_crs",
    "classification_crs", "boundary_operation", "sea_assignment_rule",
    "run_time_utc"
  ),
  value = c(
    cleaned_file,
    nrow(records),
    sum(coordinate_valid),
    sum(!coordinate_valid),
    "Indian Ocean MRGID 1904; Mozambique Channel 4261; Gulfs of Suez, Aqaba, Aden, Oman and Persian Gulf 4262-4267; Arabian Sea 4268; Laccadive Sea 4269; Bay of Bengal 4273; Andaman Sea 4274",
    "Inside MRGID 8480 OR MRGID 8333",
    "One label from the four named IHO seas; otherwise Other Indian Ocean or Outside Indian Ocean",
    "EPSG:4326 (WGS 84)",
    "EPSG:6933 (WGS 84 / NSIDC EASE-Grid 2.0 Global)",
    "Point-in-polygon against separate repaired boundary features; no union",
    "Andaman Sea, Bay of Bengal, Laccadive Sea, Arabian Sea priority; then Other Indian Ocean; then Outside Indian Ocean",
    format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  stringsAsFactors = FALSE
)
readr::write_csv(
  classification_metadata,
  file.path(boundary_dir, "classification_metadata.csv"),
  na = ""
)

cat("Classified records saved:", classified_file, "\n")
cat("Records not spatially classifiable saved:", unclassified_file, "\n")
cat("Boundary and classification metadata saved in:", boundary_dir, "\n")
cat("Boundary download and spatial classification completed.\n")

