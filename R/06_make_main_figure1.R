# Script 04: Publication maps for the cleaned IndOBIS archive
# Run from the project/repository root after Scripts 01 and 02:
#   Rscript scripts/04_make_figure1.R
#
# Outputs in outputs/figures/:
#   Figure_1_indobis_hexagon_counts.tif / .jpg
#   Figure_S1_indobis_regions_and_depth.tif / .jpg
#   figure_metadata.csv, figure_category_counts.csv, figure_palette.csv
#
# All maps use a 2D longitude-latitude display. They include cleaned records
# with valid coordinates at or south of 32 degrees north, including records
# outside the Indian Ocean. Records outside that display range or without valid
# coordinates are counted in the metadata.

# 1. Packages, files, and settings --------------------------------------------

required_packages <- c(
  "sf", "readr", "dplyr", "ggplot2", "rnaturalearth",
  "rnaturalearthdata", "ggspatial", "scales"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "))
}

classified_file <- file.path("data", "processed", "records_spatial_classified.csv")
boundary_file <- file.path("data", "boundaries", "indobis_boundaries.gpkg")
output_dir <- file.path("outputs", "figures")

if (!file.exists(classified_file)) {
  stop("Classified cleaned dataset not found: ", classified_file,
       ". Run Scripts 01 and 02 first.")
}
if (!file.exists(boundary_file)) {
  stop("Boundary GeoPackage not found: ", boundary_file,
       ". Run Script 02 first.")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# For a hexagon, sf's cellsize is the distance between opposite edges.
# Here the input CRS is WGS 84, so 1 means one degree; cell area varies by latitude.
hex_cellsize_degrees <- 1
figure_width_in <- 12
figure_height_in <- 8
main_figure_dpi <- 900
supplementary_figure_dpi <- 900
maximum_display_latitude <- 32

region_colours <- c(
  "Arabian Sea" = "#D55E00",
  "Laccadive Sea" = "#CC79A7",
  "Bay of Bengal" = "#0072B2",
  "Andaman Sea" = "#009E73",
  "Other Indian Ocean" = "#E69F00",
  "Outside Indian Ocean" = "#4D4D4D",
  "Unclassified" = "#999999"
)

# Depth zones are represented by point symbols in Supplementary Figure S1.
depth_shapes <- c(
  "Continental Shelf (0-200 m)" = 16,
  "Deep-sea (>200 m)" = 17,
  "Missing Depth" = 15
)

# 2. Read and prepare data -----------------------------------------------------

records <- readr::read_csv(
  classified_file,
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE
)

required_fields <- c(
  "decimalLongitude", "decimalLatitude", "coordinate_status",
  "indian_ocean_status", "indian_eez_status", "sea_region", "depth_zone"
)
missing_fields <- setdiff(required_fields, names(records))
if (length(missing_fields) > 0) {
  stop("The classified dataset is missing fields: ",
       paste(missing_fields, collapse = ", "))
}

records$longitude <- suppressWarnings(as.numeric(records$decimalLongitude))
records$latitude <- suppressWarnings(as.numeric(records$decimalLatitude))
valid_coordinate <-
  is.finite(records$longitude) & is.finite(records$latitude) &
  records$longitude >= -180 & records$longitude <= 180 &
  records$latitude >= -90 & records$latitude <= 90

# Include records from inside and outside the Indian Ocean. The requested map
# frame ends at 32 degrees north, so records north of that limit are counted in
# metadata but are not plotted.
valid_records <- records[valid_coordinate, , drop = FALSE]
map_records <- valid_records[
  valid_records$latitude <= maximum_display_latitude, , drop = FALSE
]
if (nrow(map_records) == 0) {
  stop("No valid-coordinate records fall at or south of the 32-degree limit.")
}

map_records$sea_region <- trimws(as.character(map_records$sea_region))
map_records$sea_region[
  is.na(map_records$sea_region) | map_records$sea_region == "" |
    map_records$sea_region == "Not classifiable: missing/invalid coordinates"
] <- "Unclassified"
unexpected_regions <- setdiff(unique(map_records$sea_region), names(region_colours))
if (length(unexpected_regions) > 0) {
  stop("Unexpected sea_region label(s): ", paste(unexpected_regions, collapse = ", "),
       ". Add a colour for each label before plotting.")
}

map_records$depth_zone <- trimws(as.character(map_records$depth_zone))
map_records$depth_zone[
  is.na(map_records$depth_zone) | map_records$depth_zone == ""
] <- "Missing Depth"
unexpected_depth <- setdiff(unique(map_records$depth_zone), names(depth_shapes))
if (length(unexpected_depth) > 0) {
  stop("Unexpected depth_zone value(s): ", paste(unexpected_depth, collapse = ", "),
       ". This script maps shelf, deep-sea, and missing-depth records only.")
}

points_wgs84 <- sf::st_as_sf(
  map_records,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)

boundaries <- sf::st_read(
  boundary_file,
  layer = "boundaries_valid_wgs84",
  quiet = TRUE
)
if (!all(c("mrgid", "region", "component") %in% names(boundaries))) {
  stop("Boundary layer lacks expected fields mrgid, region, or component.")
}
boundaries$mrgid <- suppressWarnings(as.integer(boundaries$mrgid))

# IHO sea polygons used in Script 02. Supplementary map shows the four named
# sea boundaries and the other Indian Ocean outline; Figure 1 shows no sea lines.
indian_ocean_mrgids <- c(
  1904L, 4261L, 4262L, 4263L, 4264L, 4265L, 4266L, 4267L,
  4268L, 4269L, 4273L, 4274L
)
domain_boundaries <- boundaries[
  boundaries$mrgid %in% indian_ocean_mrgids, , drop = FALSE
]
eez_boundaries <- boundaries[
  boundaries$mrgid %in% c(8480L, 8333L), , drop = FALSE
]
if (nrow(domain_boundaries) == 0 || nrow(eez_boundaries) == 0) {
  stop("Indian Ocean or Indian EEZ boundaries are missing from the GeoPackage.")
}

domain_boundaries$boundary_label <- dplyr::case_when(
  domain_boundaries$mrgid == 4268L ~ "Arabian Sea",
  domain_boundaries$mrgid == 4269L ~ "Laccadive Sea",
  domain_boundaries$mrgid == 4273L ~ "Bay of Bengal",
  domain_boundaries$mrgid == 4274L ~ "Andaman Sea",
  TRUE ~ "Other Indian Ocean"
)

land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
land <- sf::st_transform(land, 4326)

# Use one shared map extent based on records displayed in the figures.
record_bbox <- sf::st_bbox(points_wgs84)
padding_x <- max((record_bbox["xmax"] - record_bbox["xmin"]) * 0.03, 2)
padding_y <- max((record_bbox["ymax"] - record_bbox["ymin"]) * 0.03, 2)
map_xlim <- c(
  max(-180, record_bbox["xmin"] - padding_x),
  min(180, record_bbox["xmax"] + padding_x)
)
map_ylim <- c(
  max(-90, record_bbox["ymin"] - padding_y),
  maximum_display_latitude
)

map_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    panel.grid.major = ggplot2::element_line(colour = "grey86", linewidth = 0.25),
    axis.title = ggplot2::element_text(size = 10,face = "bold"),
    axis.text = ggplot2::element_text(face = "bold", colour = "black"),
    legend.position = "right",
    legend.title = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_blank(),
    plot.caption = ggplot2::element_blank()
  )

save_map <- function(plot, base_name, dpi) {
  ggplot2::ggsave(
    file.path(output_dir, paste0(base_name, ".tif")), plot,
    width = figure_width_in, height = figure_height_in, units = "in",
    dpi = dpi, compression = "lzw", bg = "white"
  )
  ggplot2::ggsave(
    file.path(output_dir, paste0(base_name, ".jpg")), plot,
    width = figure_width_in, height = figure_height_in, units = "in",
    dpi = dpi, device = "jpeg", quality = 100, bg = "white"
  )
}

# 3. Figure 1: all archive records in one-degree hexagons ----------------------

hex_cells <- sf::st_make_grid(
  points_wgs84,
  cellsize = hex_cellsize_degrees,
  square = FALSE,
  flat_topped = TRUE,
  what = "polygons"
)

# Count points against the hexagons in their original degree grid. This avoids
# transforming grid cells across the 180-degree meridian, which can wrap edge
# geometries and create false vertical bands. Planar intersection is intentional
# because this grid is defined in longitude/latitude degrees. Points on a cell
# edge are assigned to the first intersecting cell so each record is counted once.
assign_points_to_hexagons <- function(points, hexagons) {
  previous_s2_setting <- sf::sf_use_s2()
  on.exit(sf::sf_use_s2(previous_s2_setting), add = TRUE)
  sf::sf_use_s2(FALSE)
  
  intersections <- sf::st_intersects(points, hexagons)
  cell_id <- vapply(
    intersections,
    function(cells) if (length(cells) > 0) cells[1] else NA_integer_,
    integer(1)
  )
  
  missing_cell <- which(is.na(cell_id))
  if (length(missing_cell) > 0) {
    cell_id[missing_cell] <- sf::st_nearest_feature(
      points[missing_cell, ], hexagons
    )
  }
  cell_id
}

cell_number <- assign_points_to_hexagons(points_wgs84, hex_cells)
cell_counts <- tabulate(cell_number, nbins = length(hex_cells))
hexagon_counts <- sf::st_sf(records = cell_counts, geometry = hex_cells)
hexagon_counts <- hexagon_counts[hexagon_counts$records > 0, , drop = FALSE]

if (sum(hexagon_counts$records) != nrow(map_records)) {
  stop("Hexagon counts do not sum to the number of mapped records.")
}


figure1 <- ggplot2::ggplot() +
  ggplot2::geom_sf(
    data = land, fill = "grey92", colour = "grey70", linewidth = 0.2
  ) +
  ggplot2::geom_sf(
    data = hexagon_counts,
    ggplot2::aes(fill = records),
    colour = "white",
    linewidth = 0.08
  ) +
  # Mask any part of coastal hexagons that extends onto land.
  ggplot2::geom_sf(
    data = land, fill = "grey92", colour = "grey70", linewidth = 0.2
  ) +
  ggplot2::geom_sf(
    data = eez_boundaries,
    ggplot2::aes(linetype = "Indian EEZ"),
    fill = NA,
    colour = "#D73027",
    linewidth = 0.65,
    show.legend = TRUE
  ) +
  ggplot2::scale_fill_viridis_c(
    option = "D",
    trans = "sqrt",
    name = "Records per\nhexagon",
    breaks = scales::breaks_pretty(n = 5),
    guide = ggplot2::guide_colorbar(
      barheight = grid::unit(45, "mm"), title.position = "top"
    )
  ) +
  ggplot2::scale_linetype_manual(
    values = c("Indian EEZ" = "longdash"), name = "Boundary"
  ) +
  ggplot2::coord_sf(
    crs = sf::st_crs(4326), datum = sf::st_crs(4326),
    xlim = map_xlim, ylim = map_ylim, expand = FALSE
  ) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.18) +
  ggplot2::labs(x = "Longitude", y = "Latitude") +
  map_theme

save_map(figure1, "Figure_1_indobis_hexagon_counts", main_figure_dpi)

# 4. Supplementary Figure S1: region colours and depth-zone symbols ------------

figure_s1 <- ggplot2::ggplot() +
  ggplot2::geom_sf(
    data = land, fill = "grey92", colour = "grey70", linewidth = 0.2
  ) +
  ggplot2::geom_sf(
    data = points_wgs84,
    ggplot2::aes(colour = sea_region, shape = depth_zone),
    size = 1.2,
    alpha = 0.8
  ) +
  ggplot2::geom_sf(
    data = domain_boundaries,
    ggplot2::aes(colour = boundary_label),
    fill = NA,
    linewidth = 0.65,
    show.legend = FALSE
  ) +
  ggplot2::geom_sf(
    data = eez_boundaries,
    ggplot2::aes(linetype = "Indian EEZ"),
    fill = NA,
    colour = "black",
    linewidth = 0.7,
    show.legend = TRUE
  ) +
  ggplot2::scale_colour_manual(
    values = region_colours,
    breaks = names(region_colours),
    name = "Sea-region class",
    drop = FALSE,
    guide = ggplot2::guide_legend(
      override.aes = list(shape = 15, size = 5, alpha = 1)
    )
  ) +
  ggplot2::scale_shape_manual(
    values = depth_shapes,
    breaks = names(depth_shapes),
    name = "Depth zone",
    drop = FALSE,
    guide = ggplot2::guide_legend(
      override.aes = list(colour = "black", size = 3, alpha = 1)
    )
  ) +
  ggplot2::scale_linetype_manual(
    values = c("Indian EEZ" = "longdash"), name = "Boundary"
  ) +
  ggplot2::coord_sf(
    crs = sf::st_crs(4326), datum = sf::st_crs(4326),
    xlim = map_xlim, ylim = map_ylim, expand = FALSE
  ) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.18) +
  ggplot2::labs(x = "Longitude", y = "Latitude") +
  map_theme

save_map(
  figure_s1,
  "Figure_S1_indobis_regions_and_depth",
  supplementary_figure_dpi
)

# 5. Metadata, counts, and colour/symbol key ----------------------------------

region_order <- c(
  "Arabian Sea", "Laccadive Sea", "Bay of Bengal", "Andaman Sea",
  "Other Indian Ocean", "Outside Indian Ocean", "Unclassified"
)
depth_order <- c(
  "Continental Shelf (0-200 m)",
  "Deep-sea (>200 m)",
  "Missing Depth"
)

region_counts <- as.data.frame(
  table(factor(map_records$sea_region, levels = region_order)),
  stringsAsFactors = FALSE
)
names(region_counts) <- c("category", "records")
region_counts$figure <- "Supplementary Figure S1: sea-region class"

depth_counts <- as.data.frame(
  table(factor(map_records$depth_zone, levels = depth_order)),
  stringsAsFactors = FALSE
)
names(depth_counts) <- c("category", "records")
depth_counts$figure <- "Supplementary Figure S1: depth zone"

category_counts <- rbind(region_counts, depth_counts)
category_counts$denominator <- nrow(map_records)
category_counts$percentage <- round(
  100 * category_counts$records / category_counts$denominator, 2
)
readr::write_csv(
  category_counts,
  file.path(output_dir, "figure_category_counts.csv"),
  na = ""
)

extent_wgs84 <- sf::st_bbox(points_wgs84)
map_metadata <- data.frame(
  item = c(
    "cleaned_archive_records_total",
    "records_with_valid_coordinates_mapped",
    "valid_coordinate_records_north_of_display_limit_not_mapped",
    "records_without_valid_coordinates_not_mapped",
    "records_classified_inside_indian_ocean",
    "records_classified_outside_indian_ocean",
    "figure1_grid_definition",
    "figure1_grid_cellsize_parameter_degrees",
    "figure1_count_definition",
    "figure1_colour_scale",
    "count_normalization",
    "map_projection",
    "mapped_longitude_extent",
    "mapped_latitude_extent",
    "depth_categories",
    "invalid_negative_depth_records_mapped",
    "figure1_output_resolution",
    "supplementary_figure_output_resolution",
    "figure_output_formats",
    "maximum_display_latitude_degrees_north",
    "boundary_source"
  ),
  value = c(
    nrow(records),
    nrow(map_records),
    sum(valid_records$latitude > maximum_display_latitude),
    sum(!valid_coordinate),
    sum(map_records$indian_ocean_status == "Inside Indian Ocean", na.rm = TRUE),
    sum(map_records$indian_ocean_status == "Outside Indian Ocean", na.rm = TRUE),
    "Hexagonal grid in WGS 84; cellsize is distance between opposite edges",
    hex_cellsize_degrees,
    "Raw count of valid-coordinate cleaned occurrence records assigned to each hexagon",
    "Viridis option D with square-root transform; legend labels show raw counts",
    "Not standardized by sampling effort or abundance; geographic cell area varies with latitude",
    "EPSG:4326 (WGS 84 longitude-latitude; 2D display)",
    paste0(round(extent_wgs84["xmin"], 3), " to ", round(extent_wgs84["xmax"], 3), " degrees"),
    paste0(round(extent_wgs84["ymin"], 3), " to ", round(extent_wgs84["ymax"], 3), " degrees"),
    paste(depth_order, collapse = "; "),
    sum(map_records$depth_zone == "Invalid/negative depth", na.rm = TRUE),
    paste0(main_figure_dpi, " dpi"),
    paste0(supplementary_figure_dpi, " dpi"),
    "TIFF (LZW compressed) and JPEG",
    maximum_display_latitude,
    "Marine Regions IHO sea-area polygons and India EEZ MRGIDs 8480 and 8333"
  ),
  stringsAsFactors = FALSE
)
readr::write_csv(map_metadata, file.path(output_dir, "figure_metadata.csv"), na = "")

palette_rows <- rbind(
  data.frame(
    figure = "Supplementary Figure S1: sea-region class",
    category = names(region_colours),
    colour_or_symbol = unname(region_colours),
    stringsAsFactors = FALSE
  ),
  data.frame(
    figure = "Supplementary Figure S1: depth zone",
    category = names(depth_shapes),
    colour_or_symbol = c("Circle", "Triangle", "Square"),
    stringsAsFactors = FALSE
  ),
  data.frame(
    figure = c("Figure 1", "Supplementary Figure S1"),
    category = "Indian EEZ boundary",
    colour_or_symbol = c("Red dashed line", "Black dashed line"),
    stringsAsFactors = FALSE
  )
)
readr::write_csv(palette_rows, file.path(output_dir, "figure_palette.csv"), na = "")

cat("Figure TIFF and JPEG files saved in:", output_dir, "\n")
cat("Valid-coordinate records within displayed latitude range:", nrow(map_records), "\n")
cat("Valid-coordinate records north of 32 degrees not displayed:",
    sum(valid_records$latitude > maximum_display_latitude), "\n")
cat("Figure 1 hexagon count sum:", sum(hexagon_counts$records), "\n")
