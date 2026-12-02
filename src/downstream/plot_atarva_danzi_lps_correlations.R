#!/usr/bin/env Rscript

# Compare per-locus LPS summary statistics calculated by ATaRVa and Danzi.
#
# Usage:
#   Rscript plot_atarva_danzi_lps_correlations.R [INPUT.tab] [OUTPUT_DIRECTORY] [--min-motif-size N] [--max-motif-size N]
#
# If arguments are omitted, the defaults below are used. Correlations and
# agreement statistics use every locus with finite values for both methods.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

arguments <- commandArgs(trailingOnly = TRUE)

default_input <- paste0(
  "C:/Users/aelbay/OneDrive - The University of Colorado Denver/Desktop/",
  "shaikh_lps.tab"
)
default_output <- file.path("data", "1000g_output")

parse_positive_int <- function(value, flag_name) {
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed) || parsed < 1L || as.character(parsed) != trimws(value)) {
    stop(flag_name, " must be a positive integer, got: ", value)
  }
  parsed
}

positional_args <- character(0)
min_motif_size <- NA_integer_
max_motif_size <- NA_integer_

idx <- 1L
while (idx <= length(arguments)) {
  arg <- arguments[[idx]]
  if (arg == "--min-motif-size") {
    if (idx == length(arguments)) stop("--min-motif-size requires a value")
    min_motif_size <- parse_positive_int(arguments[[idx + 1L]], "--min-motif-size")
    idx <- idx + 2L
  } else if (startsWith(arg, "--min-motif-size=")) {
    min_motif_size <- parse_positive_int(sub("^--min-motif-size=", "", arg), "--min-motif-size")
    idx <- idx + 1L
  } else if (arg == "--max-motif-size") {
    if (idx == length(arguments)) stop("--max-motif-size requires a value")
    max_motif_size <- parse_positive_int(arguments[[idx + 1L]], "--max-motif-size")
    idx <- idx + 2L
  } else if (startsWith(arg, "--max-motif-size=")) {
    max_motif_size <- parse_positive_int(sub("^--max-motif-size=", "", arg), "--max-motif-size")
    idx <- idx + 1L
  } else if (startsWith(arg, "--")) {
    stop("Unknown option: ", arg)
  } else {
    positional_args <- c(positional_args, arg)
    idx <- idx + 1L
  }
}

if (!is.na(min_motif_size) && !is.na(max_motif_size) && min_motif_size > max_motif_size) {
  stop(
    "--min-motif-size (", min_motif_size,
    ") cannot exceed --max-motif-size (", max_motif_size, ")"
  )
}

input_file <- if (length(positional_args) >= 1L) positional_args[[1L]] else default_input
output_directory <- if (length(positional_args) >= 2L) positional_args[[2L]] else default_output

maximum_points_per_panel <- 30000L
random_seed <- 20261201L

if (!file.exists(input_file)) {
  stop("Input file does not exist: ", input_file)
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

message("Reading: ", normalizePath(input_file, winslash = "/"))
lps <- read.delim(
  input_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  na.strings = c(".", "NA", "NaN", "nan", ""),
  stringsAsFactors = FALSE
)

motif_filter_label <- NULL
if (!is.na(min_motif_size) || !is.na(max_motif_size)) {
  if (!("catalog_motif_length" %in% names(lps))) {
    stop("Column 'catalog_motif_length' is required when filtering by motif size.")
  }
  motif_lengths <- suppressWarnings(as.numeric(lps$catalog_motif_length))
  keep_motif <- is.finite(motif_lengths)
  if (!is.na(min_motif_size)) {
    keep_motif <- keep_motif & motif_lengths >= min_motif_size
  }
  if (!is.na(max_motif_size)) {
    keep_motif <- keep_motif & motif_lengths <= max_motif_size
  }
  total_before_filter <- nrow(lps)
  lps <- lps[keep_motif, , drop = FALSE]
  motif_filter_label <- if (!is.na(min_motif_size) && !is.na(max_motif_size)) {
    paste0(min_motif_size, "-", max_motif_size, " bp")
  } else if (!is.na(min_motif_size)) {
    paste0(">= ", min_motif_size, " bp")
  } else {
    paste0("<= ", max_motif_size, " bp")
  }
  message(
    "Filtered catalog motif size (", motif_filter_label, "): ",
    nrow(lps), " of ", total_before_filter, " rows retained."
  )
}

comparison_spec <- data.frame(
  metric = c("Mean", "Median", "Standard deviation", "P99", "Maximum", "Range", "IQR"),
  file_stem = c("mean", "median", "stdev", "p99", "maximum", "range", "iqr"),
  atarva_column = c(
    "atarva_lps_bp_mean",
    "atarva_lps_bp_median",
    "atarva_lps_bp_stdev",
    "atarva_lps_bp_p99",
    "atarva_lps_bp_max",
    "atarva_lps_bp_range",
    "atarva_lps_bp_iqr"
  ),
  danzi_column = c(
    "danzi_lps_bp_mean",
    "danzi_lps_bp_median",
    "danzi_lps_bp_stdev",
    "danzi_lps_bp_p99",
    "danzi_lps_bp_max",
    "danzi_lps_bp_range",
    "danzi_lps_bp_iqr"
  ),
  stringsAsFactors = FALSE
)

required_columns <- unique(c(comparison_spec$atarva_column, comparison_spec$danzi_column))
missing_columns <- setdiff(required_columns, names(lps))
if (length(missing_columns) > 0L) {
  stop("Required columns are missing: ", paste(missing_columns, collapse = ", "))
}

to_numeric <- function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(x))
}

safe_cor <- function(x, y, method) {
  if (length(x) < 3L || sd(x) == 0 || sd(y) == 0) return(NA_real_)
  suppressWarnings(cor(x, y, method = method))
}

format_stat <- function(x, digits = 3L) {
  ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "NA")
}

set.seed(random_seed)
summary_rows <- vector("list", nrow(comparison_spec))
plot_objects <- vector("list", nrow(comparison_spec))

for (i in seq_len(nrow(comparison_spec))) {
  specification <- comparison_spec[i, ]
  x_all <- to_numeric(lps[[specification$atarva_column]])
  y_all <- to_numeric(lps[[specification$danzi_column]])
  valid <- which(is.finite(x_all) & is.finite(y_all))
  x <- x_all[valid]
  y <- y_all[valid]
  difference <- y - x

  pearson_r <- safe_cor(x, y, "pearson")
  spearman_rho <- safe_cor(x, y, "spearman")
  mean_bias <- if (length(difference)) mean(difference) else NA_real_
  median_bias <- if (length(difference)) median(difference) else NA_real_
  mae <- if (length(difference)) mean(abs(difference)) else NA_real_
  rmse <- if (length(difference)) sqrt(mean(difference^2)) else NA_real_

  if (length(x) >= 2L && sd(x) > 0) {
    fit <- lm(y ~ x)
    regression_intercept <- unname(coef(fit)[[1L]])
    regression_slope <- unname(coef(fit)[[2L]])
  } else {
    regression_intercept <- NA_real_
    regression_slope <- NA_real_
  }

  summary_rows[[i]] <- data.frame(
    metric = specification$metric,
    unit = "bp",
    atarva_column = specification$atarva_column,
    danzi_column = specification$danzi_column,
    matched_loci = length(valid),
    pearson_r = pearson_r,
    spearman_rho = spearman_rho,
    mean_danzi_minus_atarva = mean_bias,
    median_danzi_minus_atarva = median_bias,
    mean_absolute_error = mae,
    root_mean_squared_error = rmse,
    regression_intercept = regression_intercept,
    regression_slope = regression_slope,
    stringsAsFactors = FALSE
  )

  plot_indexes <- if (length(valid) > maximum_points_per_panel) {
    sample(seq_along(valid), maximum_points_per_panel)
  } else {
    seq_along(valid)
  }
  points <- data.frame(atarva = x[plot_indexes], danzi = y[plot_indexes])

  annotation <- paste0(
    "n = ", comma(length(valid)),
    "\nPearson r = ", format_stat(pearson_r),
    "\nSpearman rho = ", format_stat(spearman_rho),
    "\nMean bias = ", format_stat(mean_bias, 2L), " bp"
  )

  panel <- ggplot(points, aes(x = atarva, y = danzi)) +
    geom_point(alpha = 0.48, size = 1.25, color = "#1F5A7A") +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      linewidth = 0.65,
      color = "#C44E52"
    ) +
    annotate(
      "label",
      x = -Inf,
      y = Inf,
      label = annotation,
      hjust = -0.04,
      vjust = 1.04,
      size = 3.0,
      fill = alpha("white", 0.90)
    ) +
    scale_x_continuous(trans = pseudo_log_trans(base = 10, sigma = 1)) +
    scale_y_continuous(trans = pseudo_log_trans(base = 10, sigma = 1)) +
    labs(
      title = specification$metric,
      x = "ATaRVa LPS statistic (bp)",
      y = "Danzi LPS statistic (bp)"
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      plot.title.position = "plot"
    )

  plot_objects[[i]] <- panel

  panel_path <- file.path(
    output_directory,
    paste0("atarva_danzi_lps_correlation_", specification$file_stem, ".png")
  )
  ggsave(panel_path, panel, width = 6.2, height = 5.2, dpi = 300, bg = "white")
}

correlation_summary <- do.call(rbind, summary_rows)
summary_path <- file.path(
  output_directory,
  "atarva_danzi_lps_correlation_statistics.tsv"
)
write.table(
  correlation_summary,
  summary_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

# Detailed locus-level report for any locus where at least one paired allele
# receives a different LPS value from the two methods.
disagreement_source_columns <- c(
  "chrom", "pos", "start", "end", "locus_id",
  "catalog_motif", "catalog_motif_length", "ref_length_bp",
  "vcf_called_samples", "vcf_called_alleles",
  "atarva_lpm_motif_histogram", "atarva_lpm_canonical_motif_histogram",
  "danzi_lps_motif_histogram", "danzi_lps_canonical_motif_histogram",
  "atarva_lps_bp_histogram", "danzi_lps_bp_histogram",
  "atarva_lps_bp_mean", "danzi_lps_bp_mean",
  "atarva_lps_bp_median", "danzi_lps_bp_median",
  "atarva_lps_bp_stdev", "danzi_lps_bp_stdev",
  "atarva_lps_bp_p99", "danzi_lps_bp_p99",
  "atarva_lps_bp_max", "danzi_lps_bp_max",
  "atarva_lps_bp_range", "danzi_lps_bp_range",
  "atarva_lps_bp_iqr", "danzi_lps_bp_iqr",
  "paired_alleles", "paired_fraction_of_called",
  "paired_mean_danzi_minus_atarva_bp",
  "paired_median_danzi_minus_atarva_bp",
  "paired_mean_absolute_difference_bp",
  "paired_exact_lps_bp_count", "paired_exact_lps_bp_fraction",
  "paired_same_canonical_motif_count",
  "paired_same_canonical_motif_fraction",
  "paired_danzi_smaller_count", "paired_equal_count",
  "paired_danzi_larger_count"
)

missing_disagreement_columns <- setdiff(disagreement_source_columns, names(lps))
if (length(missing_disagreement_columns) > 0L) {
  stop(
    "Columns required for the disagreement report are missing: ",
    paste(missing_disagreement_columns, collapse = ", ")
  )
}

paired_alleles_numeric <- to_numeric(lps$paired_alleles)
exact_fraction_numeric <- to_numeric(lps$paired_exact_lps_bp_fraction)
disagreement_indexes <- which(
  is.finite(paired_alleles_numeric) & paired_alleles_numeric > 0 &
    is.finite(exact_fraction_numeric) & exact_fraction_numeric < 1
)

disagreeing_loci <- lps[disagreement_indexes, disagreement_source_columns, drop = FALSE]
same_motif_fraction <- to_numeric(
  disagreeing_loci$paired_same_canonical_motif_fraction
)
exact_fraction <- to_numeric(disagreeing_loci$paired_exact_lps_bp_fraction)

disagreeing_loci$disagreement_class <- ifelse(
  same_motif_fraction == 0 & exact_fraction == 0,
  "complete motif and LPS disagreement",
  ifelse(
    exact_fraction == 0,
    "complete LPS disagreement",
    "partial LPS disagreement"
  )
)

for (metric_name in c("mean", "median", "stdev", "p99", "max", "range", "iqr")) {
  atarva_name <- paste0("atarva_lps_bp_", metric_name)
  danzi_name <- paste0("danzi_lps_bp_", metric_name)
  difference_name <- paste0("difference_danzi_minus_atarva_bp_", metric_name)
  disagreeing_loci[[difference_name]] <-
    to_numeric(disagreeing_loci[[danzi_name]]) -
    to_numeric(disagreeing_loci[[atarva_name]])
}

disagreement_order <- order(
  to_numeric(disagreeing_loci$paired_mean_absolute_difference_bp),
  decreasing = TRUE,
  na.last = TRUE
)
disagreeing_loci <- disagreeing_loci[disagreement_order, , drop = FALSE]

disagreement_path <- file.path(
  output_directory,
  "atarva_danzi_lps_disagreeing_loci.tsv"
)
write.table(
  disagreeing_loci,
  disagreement_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

subtitle_prefix <- if (!is.null(motif_filter_label)) {
  paste0("Catalog motif size: ", motif_filter_label, ". ")
} else {
  ""
}

combined_plot <- wrap_plots(plot_objects, ncol = 3L) +
  plot_annotation(
    title = "ATaRVa and Danzi LPS statistics across loci",
    subtitle = paste0(
      subtitle_prefix,
      "Each point is one locus with values from both methods. Dashed line: exact agreement (y = x). ",
      "Axes use a pseudo-log scale."
    ),
    caption = paste0(
      "Correlations use all matched loci; panels display up to ",
      comma(maximum_points_per_panel), " loci. Bias = Danzi - ATaRVa."
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 17),
      plot.subtitle = element_text(size = 11),
      plot.caption = element_text(size = 9, hjust = 0)
    )
  )

combined_png <- file.path(output_directory, "atarva_danzi_lps_correlations.png")
combined_pdf <- file.path(output_directory, "atarva_danzi_lps_correlations.pdf")
ggsave(combined_png, combined_plot, width = 15, height = 13, dpi = 300, bg = "white")
ggsave(combined_pdf, combined_plot, width = 15, height = 13, device = cairo_pdf)

message("Analyzed ", nrow(lps), " input rows.")
message("Wrote: ", normalizePath(summary_path, winslash = "/"))
message("Wrote: ", normalizePath(disagreement_path, winslash = "/"))
message("Wrote: ", normalizePath(combined_png, winslash = "/"))
message("Wrote: ", normalizePath(combined_pdf, winslash = "/"))
print(correlation_summary, row.names = FALSE)
