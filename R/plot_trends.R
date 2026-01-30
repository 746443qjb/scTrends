#' Plot gene expression trends along pseudotime
#'
#' @description
#' `plot_trends()` visualizes gene expression trajectories along pseudotime
#' based on bin-averaged expression (e.g. from [scBin()]) and trend
#' classification results (e.g. from [scTrends()]). It can:
#' \itemize{
#'   \item filter genes by trend type (e.g. `"Up"`, `"Down"`, `"Complex"`);
#'   \item filter by trend strength score (default ≥ 0.5);
#'   \item optionally filter by statistical significance (`p_value` or `q_value`);
#'   \item plot individual gene trajectories;
#'   \item overlay the mean trajectory and an uncertainty band (standard error).
#' }
#'
#' The function is designed to be style-agnostic: it returns a ggplot object
#' that can be further customized with user-defined themes, labels, etc.
#'
#' @param trend_result Either:
#'   \itemize{
#'     \item an object of class `"scTrends"` produced by [scTrends()], or
#'     \item a `data.frame` with at least the columns `gene`, `trend`,
#'           `trend_strength`, and optionally `p_value`, `q_value`.
#'   }
#' @param bin_means A numeric matrix of bin-averaged expression values with
#'   genes in rows and pseudotime bins in columns (e.g. `scbin_result$bin_means`).
#'   Row names must match the `gene` column in `trend_result`.
#' @param x Numeric vector of pseudotime coordinates corresponding to
#'   columns of `bin_means` (e.g. `scbin_result$x`).
#' @param trend_type Character scalar specifying which trend to plot.
#'   Use `"none"` to ignore trend categories and include all selected genes.
#' @param min_strength Numeric threshold for trend strength (0-1). Only genes
#'   with `trend_strength >= min_strength` will be plotted. Default 0.5.
#' @param sig_metric Significance metric to use for gene filtering.
#'   One of `"p_value"`, `"q_value"`, or `"none"` (no significance filtering).
#'   Default `"none"`.
#' @param sig_cutoff Numeric threshold for `p_value` or `q_value` when
#'   `sig_metric != "none"`. Default is `0.05`.
#' @param max_genes Integer. Maximum number of genes to plot after filtering.
#'   Default 30.
#' @param show_individual Logical; if `TRUE`, plot individual gene trajectories.
#' @param show_mean Logical; if `TRUE`, overlay the mean trajectory across
#'   selected genes.
#' @param show_se Logical; if `TRUE` and `show_mean = TRUE`, add a ribbon
#'   representing mean ± `se_scale` × standard error.
#' @param individual_color Color for individual gene trajectories.
#' @param individual_alpha Alpha (transparency) for individual trajectories.
#' @param individual_size Line width for individual trajectories.
#' @param mean_color Color for the mean trajectory.
#' @param mean_size Line width for the mean trajectory.
#' @param se_fill Fill color for the standard error ribbon.
#' @param se_alpha Alpha (transparency) for the standard error ribbon.
#' @param se_scale Numeric multiplier for standard error (e.g. 1.96 ≈ 95% band).
#'
#' @return
#' A `ggplot` object that can be further customized with additional
#' `ggplot2` layers, themes, and labels.
#'
#' @examples
#' \dontrun{
#'   # Basic usage: plot high-strength Up genes
#'   p <- plot_trends(
#'     trend_result = trends,
#'     bin_means    = sb$bin_means,
#'     x            = sb$x,
#'     trend_type   = "Up",
#'     min_strength = 0.7  # High confidence only
#'   )
#'
#'   # Filter by both strength and significance
#'   p <- plot_trends(
#'     trend_result = trends,
#'     bin_means    = sb$bin_means,
#'     x            = sb$x,
#'     trend_type   = "Up",
#'     min_strength = 0.6,
#'     sig_metric   = "q_value",
#'     sig_cutoff   = 0.05
#'   ) +
#'     ggplot2::labs(
#'       title = "Up-regulated genes (strength ≥ 0.6, FDR < 0.05)",
#'       x = "Pseudotime",
#'       y = "Normalized Expression"
#'     ) +
#'     ggplot2::theme_minimal()
#'
#'   # Plot all trends with moderate strength, no significance filter
#'   p <- plot_trends(
#'     trend_result = trends,
#'     bin_means    = sb$bin_means,
#'     x            = sb$x,
#'     trend_type   = "none",
#'     min_strength = 0.5,
#'     sig_metric   = "none"
#'   )
#' }
#'
#' @export
plot_trends <- function(
    trend_result,
    bin_means,
    x,
    trend_type = "none",
    min_strength = 0.5,
    sig_metric = c("none", "p_value", "q_value"),
    sig_cutoff = 0.05,
    max_genes = 30,
    show_individual = TRUE,
    show_mean = TRUE,
    show_se = TRUE,
    individual_color = "gray60",
    individual_alpha = 0.3,
    individual_size = 0.5,
    mean_color = "darkblue",
    mean_size = 1.5,
    se_fill = "steelblue",
    se_alpha = 0.3,
    se_scale = 1.96
) {

  sig_metric <- match.arg(sig_metric)

  # ============================================================
  # 1. Normalize trend_result: accept scTrends or data.frame
  # ============================================================
  if (inherits(trend_result, "scTrends")) {
    tr_df <- trend_result$results
  } else if (is.data.frame(trend_result)) {
    tr_df <- trend_result
  } else {
    stop("`trend_result` must be an 'scTrends' object or a data.frame.")
  }

  # Check required columns
  required_cols <- c("gene", "trend", "trend_strength")
  missing_cols <- setdiff(required_cols, colnames(tr_df))
  if (length(missing_cols) > 0) {
    stop(
      "trend_result is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  # Validate bin_means
  if (!is.matrix(bin_means) && !inherits(bin_means, "Matrix")) {
    stop("`bin_means` must be a numeric matrix with genes in rows.")
  }
  if (is.null(rownames(bin_means))) {
    stop("`bin_means` must have rownames corresponding to gene IDs.")
  }
  if (length(x) != ncol(bin_means)) {
    stop("Length of `x` must match the number of columns in `bin_means`.")
  }

  # ============================================================
  # 2. Gene filtering
  # ============================================================
  sig_genes <- tr_df

  # (A) Filter by trend_type (if not "none")
  available_trends <- unique(tr_df$trend[!is.na(tr_df$trend)])

  if (trend_type != "none") {
    if (!trend_type %in% available_trends) {
      stop(
        "Trend type '", trend_type, "' not found. Available trends: ",
        paste(available_trends, collapse = ", ")
      )
    }
    sig_genes <- dplyr::filter(sig_genes, .data$trend == trend_type)
  }

  # (B) Filter by trend strength ← NEW!
  if (!is.numeric(min_strength) || min_strength < 0 || min_strength > 1) {
    stop("`min_strength` must be a numeric value between 0 and 1.")
  }

  sig_genes <- sig_genes |>
    dplyr::filter(.data$trend_strength >= min_strength) |>
    dplyr::arrange(dplyr::desc(.data$trend_strength))  # Sort by strength (descending)

  if (nrow(sig_genes) == 0) {
    stop(
      "No genes with trend_strength >= ", min_strength, " under current filters. ",
      "Try lowering min_strength or changing trend_type."
    )
  }

  # (C) Filter by significance metric (if not "none") ← UPDATED!
  if (sig_metric != "none") {
    if (!sig_metric %in% colnames(sig_genes)) {
      stop(
        "Selected sig_metric ('", sig_metric,
        "') not found in trend_result. ",
        "Available columns: ", paste(colnames(sig_genes), collapse = ", ")
      )
    }

    if (sig_metric == "p_value") {
      sig_genes <- sig_genes |>
        dplyr::filter(.data$p_value < sig_cutoff) |>
        dplyr::arrange(.data$p_value)
    } else if (sig_metric == "q_value") {
      sig_genes <- sig_genes |>
        dplyr::filter(.data$q_value < sig_cutoff) |>
        dplyr::arrange(.data$q_value)
    }

    if (nrow(sig_genes) == 0) {
      stop(
        "No genes with ", sig_metric, " < ", sig_cutoff, " under current filters. ",
        "Try increasing sig_cutoff or setting sig_metric = 'none'."
      )
    }
  }

  # (D) Limit number of genes
  sig_genes <- dplyr::slice_head(sig_genes, n = max_genes)

  # (E) Ensure selected genes exist in bin_means
  missing_in_matrix <- setdiff(sig_genes$gene, rownames(bin_means))
  if (length(missing_in_matrix) > 0) {
    warning(
      length(missing_in_matrix), " selected genes were not found in `bin_means` ",
      "and will be removed from plotting."
    )
    sig_genes <- sig_genes[!(sig_genes$gene %in% missing_in_matrix), , drop = FALSE]
  }

  if (nrow(sig_genes) == 0) {
    stop("No genes available for plotting after matching with `bin_means`.")
  }

  # ============================================================
  # 3. Prepare data for plotting
  # ============================================================
  gene_data <- bin_means[sig_genes$gene, , drop = FALSE]
  n_genes <- nrow(gene_data)
  n_bins  <- ncol(gene_data)

  df_plot <- data.frame(
    x          = rep(x, times = n_genes),
    expression = as.vector(t(gene_data)),
    gene       = rep(rownames(gene_data), each = n_bins),
    stringsAsFactors = FALSE
  )

  # Mean and standard error across genes
  mean_expr <- colMeans(gene_data, na.rm = TRUE)
  se_expr   <- apply(
    gene_data, 2,
    function(col) stats::sd(col, na.rm = TRUE) / sqrt(sum(!is.na(col)))
  )

  df_mean <- data.frame(
    x         = x,
    mean_expr = mean_expr,
    se        = se_expr
  )

  # ============================================================
  # 4. Build ggplot
  # ============================================================
  p <- ggplot2::ggplot()

  # Individual gene trajectories
  if (show_individual) {
    p <- p +
      ggplot2::geom_line(
        data = df_plot,
        ggplot2::aes(x = .data$x, y = .data$expression, group = .data$gene),
        color = individual_color,
        alpha = individual_alpha,
        linewidth = individual_size
      )
  }

  # Standard error ribbon (around mean)
  if (show_mean && show_se) {
    p <- p +
      ggplot2::geom_ribbon(
        data = df_mean,
        ggplot2::aes(
          x = .data$x,
          ymin = .data$mean_expr - se_scale * .data$se,
          ymax = .data$mean_expr + se_scale * .data$se
        ),
        fill  = se_fill,
        alpha = se_alpha
      )
  }

  # Mean trajectory
  if (show_mean) {
    p <- p +
      ggplot2::geom_line(
        data = df_mean,
        ggplot2::aes(x = .data$x, y = .data$mean_expr),
        color    = mean_color,
        linewidth = mean_size
      )
  }

  # ============================================================
  # 5. Automatic title with filter info
  # ============================================================
  title_parts <- character(0)

  if (trend_type != "none") {
    title_parts <- c(title_parts, paste0("Trend: ", trend_type))
  }

  title_parts <- c(title_parts, paste0("Strength ≥ ", min_strength))

  if (sig_metric != "none") {
    title_parts <- c(title_parts, paste0(sig_metric, " < ", sig_cutoff))
  }

  title <- paste0(
    paste(title_parts, collapse = ", "),
    " (n = ", n_genes, ")"
  )

  p <- p + ggplot2::ggtitle(title)

  return(p)
}
