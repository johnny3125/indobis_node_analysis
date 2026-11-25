# Script 06: Phylum-field composition indices and Figure 3
# Run from the repository root after Script 03:
#   Rscript scripts/06_calculate_phylum_indices.R
#
# The indices describe the distribution of cleaned occurrence records among
# non-missing categories in the phylum field. They are not estimates of
# ecological abundance or community-level alpha diversity.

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
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Phylum summary not found: ", input_file,
       ". Run scripts/03_make_summary_tables.R first.")
}

phylum_summary <- readr::read_csv(input_file, show_col_types = FALSE)
required_columns <- c("category", "records", "denominator_records")
missing_columns <- setdiff(required_columns, names(phylum_summary))
if (length(missing_columns) > 0) {
  stop("Missing required column(s): ", paste(missing_columns, collapse = ", "))
}

phylum_summary$category <- trimws(as.character(phylum_summary$category))
phylum_summary$records <- as.numeric(phylum_summary$records)
phylum_summary$denominator_records <- as.numeric(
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
  stop("Phylum category counts do not sum to the cleaned-record denominator.")
}

missing_label <- "Missing/unassigned phylum"
is_missing <- is.na(phylum_summary$category) |
  phylum_summary$category == "" |
  phylum_summary$category == missing_label
missing_phylum_n <- sum(phylum_summary$records[is_missing])
assigned <- phylum_summary[!is_missing, c("category", "records")]
if (nrow(assigned) == 0 || anyDuplicated(assigned$category)) {
  stop("Expected one row per assigned phylum-field category.")
}

assigned$records <- as.integer(assigned$records)
assigned_n <- sum(assigned$records)
category_n <- nrow(assigned)
assigned$proportion <- assigned$records / assigned_n

# Diversity and inequality metrics -------------------------------------------
shannon <- -sum(assigned$proportion * log(assigned$proportion))
simpson_1_minus_D <- 1 - sum(assigned$proportion^2)
pielou <- shannon / log(category_n)
counts_ascending <- sort(assigned$records)
gini <- (2 * sum(seq_along(counts_ascending) * counts_ascending) /
           (category_n * sum(counts_ascending))) -
  ((category_n + 1) / category_n)

counts_descending <- sort(assigned$records, decreasing = TRUE)
share_top <- function(n) {
  sum(counts_descending[seq_len(min(n, category_n))]) / assigned_n
}

indices <- data.frame(
  metric = c(
    "Cleaned occurrence records",
    "Records with assigned phylum",
    "Records with missing/unassigned phylum",
    "Assigned phylum-field categories",
    "Shannon entropy (natural log)",
    "Effective number of categories (exp Shannon)",
    "Simpson diversity (1 - D)",
    "Pielou evenness",
    "Gini coefficient among assigned categories",
    "Share of assigned records in top 1 category",
    "Share of assigned records in top 5 categories",
    "Share of assigned records in top 10 categories"
  ),
  value = c(
    cleaned_n, assigned_n, missing_phylum_n, category_n, shannon, exp(shannon),
    simpson_1_minus_D, pielou, gini, share_top(1), share_top(5), share_top(10)
  ),
  denominator_records = c(
    cleaned_n, cleaned_n, cleaned_n, assigned_n, assigned_n, assigned_n,
    assigned_n, assigned_n, assigned_n, assigned_n, assigned_n, assigned_n
  ),
  interpretation = c(
    "All records in the cleaned classified dataset",
    "Records with a non-missing phylum-field category",
    "Reported separately; excluded from compositional indices",
    "Distinct assigned categories included in the indices",
    "Record-composition entropy; natural logarithm",
    "Effective number of equally represented categories",
    "Simpson diversity reported as 1 minus concentration D",
    "Shannon entropy divided by log(category count)",
    "Inequality in record counts among assigned categories",
    "Share of assigned records in the most frequent category",
    "Share of assigned records in the five most frequent categories",
    "Share of assigned records in the ten most frequent categories"
  ),
  stringsAsFactors = FALSE
)
readr::write_csv(indices, file.path(summary_dir, "summary_phylum_indices.csv"))

# Analysis data for the three distribution curves ---------------------------
lorenz_counts <- sort(assigned$records)
lorenz_data <- data.frame(
  cumulative_share_categories = (0:category_n) / category_n,
  cumulative_share_records = c(0, cumsum(lorenz_counts) / assigned_n)
)
readr::write_csv(lorenz_data,
                 file.path(summary_dir, "phylum_lorenz_curve_data.csv"))

rank_data <- assigned[order(-assigned$records, assigned$category), ]
rank_data$rank <- seq_len(nrow(rank_data))
rank_data$percentage <- 100 * rank_data$records / assigned_n
readr::write_csv(rank_data[, c("rank", "category", "records", "percentage")],
                 file.path(summary_dir, "phylum_rank_abundance_data.csv"))

dominance_data <- rank_data
dominance_data$cumulative_percentage <-
  100 * cumsum(dominance_data$records) / assigned_n
readr::write_csv(
  dominance_data[, c("rank", "category", "records", "percentage",
                     "cumulative_percentage")],
  file.path(summary_dir, "phylum_cumulative_dominance_data.csv")
)

# Figure 3 panels -------------------------------------------------------------
blue <- "#2878A5"
teal <- "#168C8C"
purple <- "#6A51A3"
neutral <- "#A6ADB4"
base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 11),
    axis.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text = ggplot2::element_text(color = "#30343B")
  )

# Panel A uses cards so unlike index units are not misleadingly compared as bars.
metric_cards <- data.frame(
  x = c(1, 2, 1, 2),
  y = c(2, 2, 1, 1),
  label = c("Shannon H′", "Simpson 1 − D", "Pielou J", "Gini"),
  value = c(
    formatC(shannon, format = "f", digits = 3),
    formatC(simpson_1_minus_D, format = "f", digits = 3),
    formatC(pielou, format = "f", digits = 3),
    formatC(gini, format = "f", digits = 3)
  )
)
p_a <- ggplot2::ggplot(metric_cards, ggplot2::aes(x = x, y = y)) +
  ggplot2::geom_tile(width = 0.92, height = 0.82, fill = "#EAF2F7",
                     color = "#B7CBD9", linewidth = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = label), nudge_y = 0.16,
                     size = 3.7, color = "#425563") +
  ggplot2::geom_text(ggplot2::aes(label = value), nudge_y = -0.16,
                     size = 5.2, fontface = "bold", color = blue) +
  ggplot2::scale_x_continuous(limits = c(0.45, 2.55), breaks = NULL) +
  ggplot2::scale_y_continuous(limits = c(0.45, 2.55), breaks = NULL) +
  ggplot2::labs(
    title = "Diversity and inequality metrics",
    subtitle = paste0("Assigned records: ", format(assigned_n, big.mark = ","),
                      "  |  Unassigned: ", format(missing_phylum_n, big.mark = ","),
                      "  |  Categories: ", category_n),
    x = NULL, y = NULL
  ) +
  base_theme + ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    plot.subtitle = ggplot2::element_text(size = 9, color = "#59636E")
  )

p_b <- ggplot2::ggplot(lorenz_data,
                       ggplot2::aes(cumulative_share_categories,
                                    cumulative_share_records)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                       color = neutral, linewidth = 0.8) +
  ggplot2::geom_area(fill = teal, alpha = 0.14) +
  ggplot2::geom_line(color = teal, linewidth = 1.1) +
  ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1),
                              limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  ggplot2::scale_y_continuous(labels = scales::label_percent(accuracy = 1),
                              limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  ggplot2::labs(title = "Lorenz curve", x = "Cumulative share of categories",
                y = "Cumulative share of records") + base_theme

p_c <- ggplot2::ggplot(rank_data, ggplot2::aes(rank, percentage)) +
  ggplot2::geom_line(color = blue, linewidth = 0.8) +
  ggplot2::geom_point(color = blue, size = 1.6) +
  ggplot2::scale_y_log10(labels = function(x) paste0(x, "%")) +
  ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 6)) +
  ggplot2::labs(title = "Rank–abundance distribution",
                subtitle = "Assigned-record percentage; logarithmic y-axis",
                x = "Category rank (most to least represented)",
                y = "Share of assigned records") + base_theme

p_d <- ggplot2::ggplot(dominance_data,
                       ggplot2::aes(rank, cumulative_percentage)) +
  ggplot2::geom_hline(yintercept = 50, linetype = "dashed", color = neutral,
                      linewidth = 0.7) +
  ggplot2::geom_line(color = purple, linewidth = 1.1) +
  ggplot2::geom_point(color = purple, size = 1.4) +
  ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 6)) +
  ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20),
                              labels = function(x) paste0(x, "%")) +
  ggplot2::labs(title = "Cumulative dominance",
                x = "Category rank (most to least represented)",
                y = "Cumulative share of records") + base_theme

figure_3 <- (p_a | p_b) / (p_c | p_d) +
  patchwork::plot_annotation(tag_levels = "a") &
  ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 13))

tiff_file <- file.path(figure_dir, "Figure_3_phylum_diversity_inequality.tif")
jpg_file <- file.path(figure_dir, "Figure_3_phylum_diversity_inequality.jpg")
ggplot2::ggsave(tiff_file, figure_3, width = 12, height = 8.5, units = "in",
                dpi = 600, device = "tiff", compression = "lzw",
                limitsize = FALSE)
ggplot2::ggsave(jpg_file, figure_3, width = 12, height = 8.5, units = "in",
                dpi = 600, device = "jpeg", quality = 100,
                limitsize = FALSE)

cat("Cleaned records:", cleaned_n, "\n")
cat("Assigned records:", assigned_n, "; missing/unassigned:", missing_phylum_n,
    "; categories:", category_n, "\n")
cat("H' =", round(shannon, 3), "| 1-D =", round(simpson_1_minus_D, 3),
    "| J =", round(pielou, 3), "| Gini =", round(gini, 3), "\n")
cat("Saved Figure 3 TIFF:", tiff_file, "\n")
cat("Saved Figure 3 JPEG:", jpg_file, "\n")
