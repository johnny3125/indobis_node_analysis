# Script 05: Phylum-field composition, inequality indices, and combined Figure 2
# Run from the repository root after Script 03:
#   Rscript scripts/05_make_phylum_composition_figure.R
#
# Figure 2a identifies the ten most represented categories in the phylum field.
# Figure 2b shows inequality across all assigned categories with a Lorenz curve.
# Indices describe archive record composition, not ecological abundance or
# community-level species diversity.

# 1. Packages and paths -------------------------------------------------------

required_packages <- c("readr", "ggplot2", "patchwork", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "))
}

input_file <- file.path("data", "summary_tables", "summary_phylum.csv")
summary_dir <- file.path("data", "summary_tables")
figure_dir <- file.path("outputs", "figures")
figure_dpi <- 900
top_n <- 10L

if (!file.exists(input_file)) {
  stop("Cannot find ", input_file,
       ". Run scripts/03_make_summary_tables.R first.")
}
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read and validate the phylum summary ------------------------------------

phylum_summary <- readr::read_csv(input_file, show_col_types = FALSE)
required_columns <- c("category", "records", "denominator_records")
missing_columns <- setdiff(required_columns, names(phylum_summary))
if (length(missing_columns) > 0) {
  stop("Missing required column(s): ", paste(missing_columns, collapse = ", "))
}

phylum_summary$category <- trimws(as.character(phylum_summary$category))
phylum_summary$records <- as.integer(phylum_summary$records)
phylum_summary$denominator_records <- as.integer(
  phylum_summary$denominator_records
)
if (anyNA(phylum_summary$records) || any(phylum_summary$records < 0)) {
  stop("The records column must contain non-negative counts.")
}

cleaned_n <- unique(phylum_summary$denominator_records)
if (length(cleaned_n) != 1 || is.na(cleaned_n) || cleaned_n < 1) {
  stop("Expected one positive denominator_records value.")
}
if (sum(phylum_summary$records) != cleaned_n) {
  stop("Phylum counts do not sum to the cleaned-record denominator.")
}

missing_label <- "Missing/unassigned phylum"
is_missing <- is.na(phylum_summary$category) |
  phylum_summary$category == "" |
  phylum_summary$category == missing_label

missing_n <- sum(phylum_summary$records[is_missing])
assigned <- phylum_summary[!is_missing, c("category", "records")]
if (nrow(assigned) == 0 || anyDuplicated(assigned$category)) {
  stop("Expected one summary row per assigned phylum-field category.")
}

assigned_n <- sum(assigned$records)
category_n <- nrow(assigned)
if (assigned_n + missing_n != cleaned_n) {
  stop("Assigned and missing-phylum counts do not sum to cleaned records.")
}

# 3. Calculate indices across assigned categories ----------------------------

assigned$proportion <- assigned$records / assigned_n
shannon <- -sum(assigned$proportion * log(assigned$proportion))
simpson_1_minus_D <- 1 - sum(assigned$proportion^2)
pielou <- shannon / log(category_n)

# Gini coefficient: category counts sorted from smallest to largest.
counts_ascending <- sort(assigned$records)
gini <- (2 * sum(seq_along(counts_ascending) * counts_ascending) /
           (category_n * sum(counts_ascending))) -
  ((category_n + 1) / category_n)

index_summary <- data.frame(
  metric = c(
    "All cleaned records",
    "Records with assigned phylum-field category",
    "Records with missing/unassigned phylum",
    "Assigned phylum-field categories",
    "Shannon entropy (natural logarithm)",
    "Simpson diversity (1 - D)",
    "Pielou evenness",
    "Gini coefficient"
  ),
  value = c(
    cleaned_n, assigned_n, missing_n, category_n, shannon,
    simpson_1_minus_D, pielou, gini
  ),
  denominator_records = c(
    cleaned_n, cleaned_n, cleaned_n, assigned_n, assigned_n,
    assigned_n, assigned_n, assigned_n
  ),
  interpretation = c(
    "All records in the cleaned classified dataset",
    "Records with a non-missing phylum-field category",
    "Reported separately; excluded from the indices",
    "Number of assigned categories used in the indices",
    "Record-composition entropy among assigned categories",
    "Reported as one minus Simpson concentration D",
    "Shannon entropy divided by log(category count)",
    "Inequality in record counts among assigned categories"
  ),
  stringsAsFactors = FALSE
)
readr::write_csv(
  index_summary,
  file.path(summary_dir, "summary_phylum_inequality_indices.csv")
)

# 4. Prepare panel A: top ten, other assigned categories, and missing ---------

assigned <- assigned[order(-assigned$records, assigned$category), ]
top_categories <- head(assigned, min(top_n, nrow(assigned)))
other_n <- sum(assigned$records) - sum(top_categories$records)
other_category_n <- nrow(assigned) - nrow(top_categories)

plot_data <- data.frame(
  category = top_categories$category,
  records = top_categories$records,
  group = "Top 10 categories",
  stringsAsFactors = FALSE
)

if (other_n > 0) {
  plot_data <- rbind(
    plot_data,
    data.frame(
      category = paste0("Other assigned phyla (S = ",
                        other_category_n, ")"),
      records = other_n,
      group = "Other assigned phyla",
      stringsAsFactors = FALSE
    )
  )
}
if (missing_n > 0) {
  plot_data <- rbind(
    plot_data,
    data.frame(
      category = "Missing/unassigned phylum",
      records = missing_n,
      group = "Missing/unassigned",
      stringsAsFactors = FALSE
    )
  )
}
plot_data$percentage_all_cleaned <- 100 * plot_data$records / cleaned_n
plot_data$label <- paste0(
  format(plot_data$records, big.mark = ",", scientific = FALSE),
  " (", formatC(plot_data$percentage_all_cleaned, format = "f", digits = 1),
  "%)"
)
plot_data$group <- factor(
  plot_data$group,
  levels = c("Top 10 categories", "Other assigned phyla", "Missing/unassigned")
)
plot_data$category <- factor(plot_data$category, levels = rev(plot_data$category))
readr::write_csv(
  transform(plot_data, category = as.character(category)),
  file.path(summary_dir, "phylum_composition_figure_data.csv")
)

# 5. Prepare panel B: Lorenz curve -------------------------------------------

lorenz_counts <- sort(assigned$records)
lorenz_data <- data.frame(
  cumulative_share_categories = (0:category_n) / category_n,
  cumulative_share_records = c(0, cumsum(lorenz_counts) / assigned_n)
)
readr::write_csv(
  lorenz_data,
  file.path(summary_dir, "phylum_lorenz_curve_data.csv")
)

# 6. Draw and save the two-panel Figure 2 ------------------------------------

blue <- "#2878A5"
other_color <- "#68A6B8"
missing_color <- "#A6ADB4"
base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 11,color = "black"),
    axis.title = ggplot2::element_text(face = "bold",color = "black"),
    axis.text = ggplot2::element_text(color = "black",face="bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

panel_a <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = records, y = category, fill = group)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::geom_text(
    ggplot2::aes(label = label),
    hjust = -0.08,
    size = 3.1,
    show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Top 10 categories" = blue,
      "Other assigned phyla" = other_color,
      "Missing/unassigned" = missing_color
    ),
    guide = "none"
  ) +
  ggplot2::scale_x_continuous(
    labels = function(x) format(x, big.mark = ",", scientific = FALSE),
    expand = ggplot2::expansion(mult = c(0, 0.28))
  ) +
  ggplot2::labs(
    title = "Top 10 Phyla by Record Count",
    subtitle = paste0("All cleaned records: n = ",
                      format(cleaned_n, big.mark = ",")),
    x = "Number of Records",
    y = "Phylum"
  ) +
  base_theme +
  ggplot2::theme(
    axis.text.y = ggplot2::element_text(size = 8.5),
    panel.grid.major.y = ggplot2::element_blank(),
    plot.subtitle = ggplot2::element_text(size = 9, color = "black")
  )

panel_b <- ggplot2::ggplot(
  lorenz_data,
  ggplot2::aes(x = cumulative_share_categories,
               y = cumulative_share_records)
) +
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = missing_color,
    linewidth = 0.8
  ) +
  ggplot2::geom_area(fill = "#168C8C", alpha = 0.14) +
  ggplot2::geom_line(color = "#168C8C", linewidth = 1.1) +
  ggplot2::annotate(
    "label",
    x = 0.06,
    y = 0.93,
    label = paste0("Gini = ", formatC(gini, format = "f", digits = 2)),
    hjust = 0,
    size = 3.6,
    label.size = 0.25,
    fill = "white"
  ) +
  ggplot2::scale_x_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  ggplot2::coord_equal() +
  ggplot2::labs(
    title = "Lorenz Curve of Phylum-Level Representation",
    subtitle = paste0("Assigned records: ", format(assigned_n, big.mark = ","),
                      "  |  Phylum Count: ", category_n),
    x = "Cumulative Share of Assigned Phyla",
    y = "Cumulative Share of Records"
  ) +
  base_theme +
  ggplot2::theme(
    plot.subtitle = ggplot2::element_text(size = 9, color = "black"),
    legend.position = "none"
  )

figure_2 <- (panel_a | panel_b) +
  patchwork::plot_annotation(tag_levels = "a") &
  ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 13))

tiff_file <- file.path(figure_dir, "Figure_2_phylum_composition_inequality.tif")
jpg_file <- file.path(figure_dir, "Figure_2_phylum_composition_inequality.jpg")
ggplot2::ggsave(
  tiff_file, figure_2, width = 13, height = 7, units = "in",
  dpi = figure_dpi, device = "tiff", compression = "lzw", limitsize = FALSE
)
ggplot2::ggsave(
  jpg_file, figure_2, width = 13, height = 7, units = "in",
  dpi = figure_dpi, device = "jpeg", quality = 100, limitsize = FALSE
)

cat("Cleaned records:", cleaned_n, "\n")
cat("Assigned records:", assigned_n, "\n")
cat("Missing/unassigned records:", missing_n, "\n")
cat("Assigned categories:", category_n, "\n")
cat("H' =", round(shannon, 2), "| Simpson (1-D) =", round(simpson_1_minus_D, 2),
    "| Pielou J =", round(pielou, 2), "| Gini =", round(gini, 2), "\n")
cat("Figure TIFF:", tiff_file, "\n")
cat("Figure JPEG:", jpg_file, "\n")
