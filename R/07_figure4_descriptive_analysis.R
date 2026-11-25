# Descriptive analysis for the revised IndOBIS Figure 4
# Input: cleaned and spatially classified occurrence records
# Outputs: manuscript figure (TIFF/JPEG, 900 dpi) and CSV summary tables
# No inferential regressions are fitted. Counts describe archive representation.
#
# Usage from the directory containing this script:
#   Rscript figure4_descriptive_analysis.R [input_csv] [output_directory]
# Example:
#   Rscript figure4_descriptive_analysis.R "records_spatial_classified(1).csv" "figure4_outputs"

required_packages <- c("readr", "dplyr", "tidyr", "ggplot2", "patchwork", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install these R packages before running: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[[1]] else  file.path("data","processed","records_spatial_classified.csv")
output_dir <- if (length(args) >= 2) args[[2]] else file.path("outputs", "figures","figure4_descriptive_outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file,
       "\nPass the CSV path as the first command-line argument or edit input_file.")
}

records <- read_csv(input_file, show_col_types = FALSE, na = c("", "NA", "NaN"))
required_columns <- c("date_year", "depth", "shoredistance", "phylum",
                      "sea_region", "indian_ocean_status", "indian_eez_status", "dropped")
missing_columns <- setdiff(required_columns, names(records))
if (length(missing_columns)) {
  stop("Required column(s) missing from input: ", paste(missing_columns, collapse = ", "))
}

# Retain rows not marked as dropped. The input is expected to be the cleaned,
# spatially classified file; this check protects against accidental use of a raw file.
drop_value <- tolower(trimws(as.character(records$dropped)))
records <- records[is.na(drop_value) | drop_value %in% c("false", "f", "0", "no"), ]

records <- records %>%
  mutate(
    date_year = suppressWarnings(as.numeric(date_year)),
    depth = suppressWarnings(as.numeric(depth)),
    shoredistance = suppressWarnings(as.numeric(shoredistance)),
    shore_km = shoredistance / 1000,
    depth_valid = is.finite(depth) & depth >= 0,
    depth_class = case_when(
      depth_valid & depth <= 200 ~ "Shelf (≤200 m)",
      depth_valid & depth > 200 ~ "Deep-sea (>200 m)",
      TRUE ~ NA_character_
    ),
    sea_region = if_else(is.na(sea_region) | trimws(as.character(sea_region)) == "",
                         "Unspecified", trimws(as.character(sea_region))),
    phylum = if_else(is.na(phylum) | trimws(as.character(phylum)) == "",
                     "Unassigned phylum", trimws(as.character(phylum))),
    indian_ocean_status = trimws(as.character(indian_ocean_status)),
    indian_eez_status = trimws(as.character(indian_eez_status))
  )

N_all <- nrow(records)
N_dated <- sum(is.finite(records$date_year))
N_depth <- sum(records$depth_valid)
N_shore <- sum(is.finite(records$shore_km) & records$shore_km >= 0)
inside_io <- records %>% filter(indian_ocean_status == "Inside Indian Ocean")
N_io <- nrow(inside_io)

# ---- Summary tables ---------------------------------------------------------
annual <- records %>%
  filter(is.finite(date_year)) %>%
  count(collection_year = as.integer(date_year), name = "record_count") %>%
  complete(collection_year = seq(min(collection_year), max(collection_year)),
           fill = list(record_count = 0L)) %>%
  arrange(collection_year) %>%
  mutate(percent_of_dated_records = 100 * record_count / N_dated)
write_csv(annual, file.path(output_dir, "annual_record_counts.csv"))

decadal <- annual %>%
  mutate(decade = paste0(floor(collection_year / 10) * 10, "–",
                         floor(collection_year / 10) * 10 + 9)) %>%
  group_by(decade, decade_start = floor(collection_year / 10) * 10) %>%
  summarise(record_count = sum(record_count), .groups = "drop") %>%
  arrange(decade_start) %>%
  mutate(percent_of_dated_records = 100 * record_count / N_dated) %>%
  select(-decade_start)
write_csv(decadal, file.path(output_dir, "decadal_record_counts.csv"))

depth_classes <- records %>%
  filter(depth_valid) %>%
  count(depth_class, name = "record_count") %>%
  mutate(
    n_with_known_depth = N_depth,
    percent_of_known_depth_records = 100 * record_count / N_depth,
    n_in_full_dataset = N_all,
    percent_of_full_dataset = 100 * record_count / N_all
  ) %>%
  arrange(factor(depth_class, levels = c("Shelf (≤200 m)", "Deep-sea (>200 m)")))
write_csv(depth_classes, file.path(output_dir, "depth_class_summary.csv"))

missingness_table <- function(data, grouping, filename) {
  out <- data %>%
    group_by(.data[[grouping]]) %>%
    summarise(
      records_total = n(),
      records_with_valid_depth = sum(depth_valid),
      records_missing_or_invalid_depth = sum(!depth_valid),
      percent_depth_available = 100 * records_with_valid_depth / records_total,
      percent_depth_missing_or_invalid = 100 * records_missing_or_invalid_depth / records_total,
      .groups = "drop"
    ) %>%
    rename(category = all_of(grouping)) %>%
    arrange(desc(records_total))
  write_csv(out, file.path(output_dir, filename))
  out
}

depth_by_region <- missingness_table(records, "sea_region", "depth_completeness_by_sea_region.csv")
depth_by_phylum <- missingness_table(records, "phylum", "depth_completeness_by_phylum.csv")

# Fixed, interpretable distance bands; percentages use the entire cleaned dataset.
distance_breaks <- c(0, 25, 100, 250, 500, 1000, Inf)
distance_labels <- c("0–<25", "25–<100", "100–<250", "250–<500", "500–<1,000", "≥1,000")
distance_bands <- records %>%
  filter(is.finite(shore_km), shore_km >= 0) %>%
  mutate(distance_band_km = cut(shore_km, breaks = distance_breaks, labels = distance_labels,
                                right = FALSE, include.lowest = TRUE)) %>%
  count(distance_band_km, .drop = FALSE, name = "record_count") %>%
  mutate(n_with_distance = N_shore,
         percent_of_records_with_distance = 100 * record_count / N_shore)
write_csv(distance_bands, file.path(output_dir, "shore_distance_band_summary.csv"))

shore_stats <- records %>%
  filter(is.finite(shore_km), shore_km >= 0) %>%
  summarise(
    n_with_distance = n(),
    minimum_km = min(shore_km),
    q1_km = quantile(shore_km, 0.25),
    median_km = median(shore_km),
    q3_km = quantile(shore_km, 0.75),
    q95_km = quantile(shore_km, 0.95),
    maximum_km = max(shore_km),
    n_within_25_km = sum(shore_km <= 25),
    percent_within_25_km = 100 * n_within_25_km / n(),
    n_within_100_km = sum(shore_km <= 100),
    percent_within_100_km = 100 * n_within_100_km / n()
  )
write_csv(shore_stats, file.path(output_dir, "shore_distance_descriptive_statistics.csv"))

eez_summary <- inside_io %>%
  mutate(jurisdiction = case_when(
    indian_eez_status == "Inside Indian EEZ" ~ "Inside Indian EEZ",
    indian_eez_status == "Outside Indian EEZ" ~ "Outside Indian EEZ",
    TRUE ~ "Unclassified EEZ status"
  )) %>%
  count(jurisdiction, name = "record_count") %>%
  complete(jurisdiction = c("Inside Indian EEZ", "Outside Indian EEZ",
                            "Unclassified EEZ status"), fill = list(record_count = 0L)) %>%
  mutate(n_within_indian_ocean = N_io,
         percent_of_records_within_indian_ocean = 100 * record_count / N_io)
write_csv(eez_summary, file.path(output_dir, "eez_representation_within_indian_ocean.csv"))

# One compact, long-form table for discussion. Each metric names its denominator.
summary_rows <- tibble(
  metric = c(
    "Cleaned retained records",
    "Records with collection/observation year",
    "Records with missing collection/observation year",
    "Records with valid derived depth",
    "Records with missing or invalid derived depth",
    "Shelf records among known-depth records",
    "Deep-sea records among known-depth records",
    "Deep-sea records as a share of all cleaned records",
    "Records within operational Indian Ocean domain",
    "Inside Indian EEZ within operational Indian Ocean domain",
    "Outside Indian EEZ within operational Indian Ocean domain",
    "Distance from shore: median (km)",
    "Distance from shore: interquartile range (km)",
    "Records within 25 km of shore",
    "Records within 100 km of shore"
  ),
  value = c(
    N_all, N_dated, N_all - N_dated, N_depth, N_all - N_depth,
    sum(records$depth_class == "Shelf (≤200 m)", na.rm = TRUE),
    sum(records$depth_class == "Deep-sea (>200 m)", na.rm = TRUE),
    sum(records$depth_class == "Deep-sea (>200 m)", na.rm = TRUE) / N_all * 100,
    N_io,
    sum(inside_io$indian_eez_status == "Inside Indian EEZ", na.rm = TRUE),
    sum(inside_io$indian_eez_status == "Outside Indian EEZ", na.rm = TRUE),
    shore_stats$median_km,
    shore_stats$q3_km - shore_stats$q1_km,
    shore_stats$n_within_25_km,
    shore_stats$n_within_100_km
  ),
  denominator = c(
    NA, N_all, N_all, N_all, N_all, N_depth, N_depth, N_all,
    N_all, N_io, N_io, N_shore, N_shore, N_shore, N_shore
  ),
  percent = c(
    NA, 100 * N_dated / N_all, 100 * (N_all - N_dated) / N_all,
    100 * N_depth / N_all, 100 * (N_all - N_depth) / N_all,
    100 * sum(records$depth_class == "Shelf (≤200 m)", na.rm = TRUE) / N_depth,
    100 * sum(records$depth_class == "Deep-sea (>200 m)", na.rm = TRUE) / N_depth,
    100 * sum(records$depth_class == "Deep-sea (>200 m)", na.rm = TRUE) / N_all,
    100 * N_io / N_all,
    100 * sum(inside_io$indian_eez_status == "Inside Indian EEZ", na.rm = TRUE) / N_io,
    100 * sum(inside_io$indian_eez_status == "Outside Indian EEZ", na.rm = TRUE) / N_io,
    NA, NA, shore_stats$percent_within_25_km, shore_stats$percent_within_100_km
  ),
  interpretation = c(
    "Input rows after excluding records marked dropped",
    "Collection/observation year; not publication or database-mobilization year",
    "Missing date_year",
    "Derived depth: mean of bounds if both available; otherwise available bound",
    "Depth missing or negative",
    "Depth ≤200 m; denominator is records with valid depth",
    "Depth >200 m; denominator is records with valid depth",
    "Denominator is all cleaned records; not only known-depth records",
    "Denominator is all cleaned records",
    "EEZ comparison restricted to records inside operational Indian Ocean domain",
    "EEZ comparison restricted to records inside operational Indian Ocean domain",
    "Shore distance converted from metres to kilometres",
    "Q3 minus Q1",
    "Denominator is records with valid shore distance",
    "Denominator is records with valid shore distance"
  )
)
write_csv(summary_rows, file.path(output_dir, "descriptive_summary_for_results.csv"))

# ---- Manuscript figure ------------------------------------------------------
# Panel a: annual record counts, without a fitted trend line.
p_a <- ggplot(annual, aes(x = collection_year, y = record_count)) +
  geom_col(width = 0.9, fill = "#3B7EA1") +
  scale_x_continuous(breaks = pretty_breaks(7)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.06))) +
  labs(title = "Temporal distribution of cleaned dataset",
       x = "Collection/observation year", y = "Retained records (n)") +
  theme_classic(base_size = 10)

# Panel b: depth classes among records with valid derived depth.
p_b <- ggplot(depth_classes, aes(x = depth_class, y = record_count, fill = depth_class)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = paste0(comma(record_count), " (", round(percent_of_known_depth_records, 1), "%)")),
            vjust = -0.35, size = 3.2) +
  scale_fill_manual(values = c("Shelf (≤200 m)" = "#2D7FB8", "Deep-sea (>200 m)" = "#65A9A3")) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.16))) +
  labs(title = "Depth classes among records with depth",
       x = NULL, y = "Records with valid depth (n)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5))

# Panel c: distance bands, percentages use all records with valid shore distance.
p_c <- ggplot(distance_bands, aes(x = distance_band_km, y = record_count)) +
  geom_col(width = 0.72, fill = "#D18B37") +
  geom_text(aes(label = paste0(comma(record_count), " (", round(percent_of_records_with_distance, 1), "%)")),
            vjust = -0.3, size = 2.8) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Records by distance from shore",
       x = "Distance from shore (km)", y = "Retained records (n)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# Panel d: EEZ status only within the operational Indian Ocean domain.
eez_plot <- eez_summary %>% filter(jurisdiction != "Unclassified EEZ status")
p_d <- ggplot(eez_plot, aes(x = jurisdiction, y = record_count, fill = jurisdiction)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = paste0(comma(record_count), " (", round(percent_of_records_within_indian_ocean, 1), "%)")),
            vjust = -0.35, size = 3.1) +
  scale_fill_manual(values = c("Inside Indian EEZ" = "#2D7FB8", "Outside Indian EEZ" = "#A7B6BF")) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.16))) +
  labs(title = "Jurisdictional representation within Indian Ocean",
       x = NULL, y = "Retained records within domain (n)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

figure4 <- (p_a | p_b) / (p_c | p_d) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 8, colour = "grey30"))

ggsave(file.path(output_dir, "Figure_4_descriptive_record_distributions.tif"),
       figure4, width = 12, height = 8.2, units = "in", dpi = 900,
       compression = "lzw", bg = "white")
ggsave(file.path(output_dir, "Figure_4_descriptive_record_distributions.jpg"),
       figure4, width = 12, height = 8.2, units = "in", dpi = 900,
       device = "jpeg", quality = 100, bg = "white")

caption <- paste0(
  "Figure 4. Descriptive distribution of retained IndOBIS occurrence records (n = ", comma(N_all), "). ",
  "(a) Annual counts by collection/observation year (n = ", comma(N_dated), " dated records; ",
  comma(N_all - N_dated), " records lack date_year); some date_year values are midpoints derived from partial eventDate ranges. ",
  "(b) Shelf (≤200 m) and deep-sea (>200 m) counts among records with valid derived depth (n = ",
  comma(N_depth), "); depth is missing or invalid for ", comma(N_all - N_depth), " records (",
  round(100 * (N_all - N_depth) / N_all, 1), "% of the full dataset). Percentages shown are among records with known depth. ",
  "(c) Counts by distance-from-shore band; shoredistance was converted from metres to kilometres. Percentages use records with valid distance (n = ",
  comma(N_shore), "). ",
  "(d) Counts inside and outside the Indian EEZ among records within the operational Indian Ocean domain (n = ",
  comma(N_io), "); percentages use this subset as the denominator. ",
  "All panels are descriptive; record counts are not standardized by survey effort or spatial exposure."
)
writeLines(caption, file.path(output_dir, "Figure_4_caption.txt"))

message("Completed. Outputs written to: ", normalizePath(output_dir))
message("Input rows retained: ", comma(N_all),
        " | dated: ", comma(N_dated),
        " | valid depth: ", comma(N_depth),
        " | within operational Indian Ocean: ", comma(N_io))
