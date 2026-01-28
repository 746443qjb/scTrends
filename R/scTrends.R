#' Classify gene expression trends along pseudotime
#'
#' @description
#' \code{scTrends} classifies each gene into temporal trend categories along
#' pseudotime using a GAM-based, feature-rich classifier. The function provides
#' three levels of information:
#'
#' \enumerate{
#'   \item \strong{Trend Classification}: Categorical assignment to patterns
#'         such as "Up", "Down", "Up-Down", "Stable", etc.
#'   \item \strong{Trend Strength Score}: Quantitative measure (0-1) indicating
#'         how well a gene exemplifies its assigned pattern.
#'   \item \strong{Statistical Significance} (optional): Tests whether genes show
#'         any temporal signal above noise.
#' }
#'
#' Each gene is assigned to one of: \code{"Stable"}, \code{"Borderline_Stable"},
#' \code{"Up"}, \code{"Down"}, \code{"Up-Down"}, \code{"Down-Up"}, \code{"Complex"},
#' or \code{"Insufficient_Data"}.
#'
#' @section Trend Strength Score:
#' The trend strength score (0-1) quantifies how well a gene exemplifies its
#' classified pattern. Unlike traditional effect sizes, strength is
#' \strong{category-specific} and measures \strong{typicality}:
#'
#' \itemize{
#'   \item \strong{Stable}: How flat is the expression?
#'         \itemize{
#'           \item \code{strength = 0.7*exp(-5*CV) + 0.3*exp(-3*|delta|)}
#'           \item Lower CV and smaller total change yield higher strength
#'           \item Strength approaches 1.0 as expression becomes perfectly flat
#'         }
#'   \item \strong{Up/Down}: How steep and monotonic is the change?
#'         \itemize{
#'           \item \code{strength = sqrt((|delta|/(|delta|+0.3)) * monotonicity)}
#'           \item Combines change magnitude (saturating function) with consistency
#'           \item Strength approaches 1.0 for very steep, perfectly monotonic trends
#'         }
#'   \item \strong{Up-Down/Down-Up}: How prominent is the peak/valley?
#'         \itemize{
#'           \item \code{strength = prominence/(prominence+0.2)}
#'           \item Measures sharpness and height of peaks relative to baseline
#'           \item Strength approaches 1.0 for extremely prominent, sharp peaks
#'         }
#'   \item \strong{Complex}: How oscillatory is the pattern?
#'         \itemize{
#'           \item \code{strength = 0.5*(sign_changes/8) + 0.5*var_explained}
#'           \item Rewards frequent direction changes and high model fit
#'           \item Strength approaches 1.0 for highly oscillatory patterns
#'         }
#' }
#' \strong{Key Properties}:
#' \itemize{
#'   \item \strong{Range}: \code{strength ∈ [0,1]} by construction
#'   \item \strong{Independence}: Completely independent of classification thresholds;
#'         uses saturating functions with fixed parameters (0.3, 0.2, etc.)
#'   \item \strong{Interpretation}: Higher strength means the gene more perfectly
#'         embodies its trend pattern
#'   \item \strong{Non-zero}: Even borderline cases have low but non-zero strength
#'         (typically 0.1-0.3), reflecting that they barely meet criteria
#' }
#'
#' @section Interpreting Strength:
#'
#' Recommended interpretation guidelines:
#' \itemize{
#'   \item \strong{0.9-1.0}: Exemplary pattern (near-perfect)
#'   \item \strong{0.7-0.9}: Strong pattern (high confidence)
#'   \item \strong{0.5-0.7}: Moderate pattern (clearly present)
#'   \item \strong{0.3-0.5}: Weak pattern (borderline case)
#'   \item \strong{0.0-0.3}: Very weak (may be noise, consider filtering)
#' }
#'
#' A gene can be \emph{classified} into a category but have low strength,
#' indicating it barely meets the classification criteria. This is valuable
#' information for quality control.
#'
#' @section Statistical Testing:
#' When \code{compute_pvalue = TRUE}, the function performs an omnibus permutation
#' test:
#'
#' \itemize{
#'   \item \strong{Null Hypothesis (H0)}: Expression is flat along pseudotime
#'         (no temporal pattern)
#'   \item \strong{Alternative (H1)}: Some temporal signal exists
#'   \item \strong{Test statistic}: Deviance reduction from null model to GAM
#'   \item \strong{Method}: Permutation-based (randomly shuffle expression values
#'         across bins and recompute statistic)
#' }
#'
#' \strong{Important}: P-values test for the \emph{existence} of temporal signal,
#' not whether a gene belongs to a specific trend category. The classification
#' itself is rule-based using feature thresholds, not hypothesis testing.
#'
#' Typical interpretation:
#' \itemize{
#'   \item \code{p_value < 0.05 & q_value < 0.05}: Gene has statistically
#'         significant temporal dynamics
#'   \item \code{trend_strength > 0.7}: Gene shows a strong pattern (regardless
#'         of statistical significance)
#'   \item Both conditions: High-confidence temporal gene
#' }
#'
#' @param scbin_result An object of class \code{"scBin"} returned by
#'   \code{\link{scBin}}.
#' @param min_cells Minimum number of valid bins required for classification.
#'   Genes with fewer bins are labeled \code{"Insufficient_Data"}. Default 4.
#' @param peak_position_margin Fraction of bins (0-0.5) excluded at trajectory
#'   edges when checking if a peak/valley is "interior". Default 0.15 means
#'   peaks in the outer 15\% of pseudotime are treated differently.
#' @param max_sign_changes_mono Maximum allowed sign changes in the first
#'   derivative for monotonic classification. Default 1 allows minor fluctuations.
#'
#' @param gam_k Basis dimension for GAM smooth term. Higher values allow more
#'   flexible curves but may overfit. Default 5 works well for most trajectories.
#' @param stable_cv_threshold CV threshold for strict \code{"Stable"}
#'   classification. Genes with CV below this are candidates for "Stable".
#'   Default 0.15.
#' @param stable_range_threshold Maximum normalized expression range for
#'   \code{"Stable"}. Range is \code{(max - min) / median}. Default 0.12.
#' @param stable_autocorr_threshold Minimum lag-1 autocorrelation for
#'   \code{"Stable"}. High autocorrelation suggests systematic low variation
#'   vs random noise. Default 0.8.
#' @param min_peak_prominence Minimum normalized prominence for peak/valley
#'   detection. Prominence is \code{(peak_height - baseline) / range}.
#'   Default 0.15.
#' @param min_slope_ratio Minimum normalized slope magnitude around peaks.
#'   Ensures peaks are sharp enough to be biologically meaningful. Default 0.08.
#' @param total_change_up Minimum normalized net change to classify as
#'   \code{"Up"}. Calculated as \code{(last_bin - first_bin) / range}.
#'   Default 0.15.
#' @param total_change_down Maximum normalized net change for \code{"Down"}
#'   (should be negative). Default -0.15.
#' @param monotone_consistency Minimum fraction of derivative steps in the
#'   same direction for monotonic trends. Default 0.70 = 70\% consistency.
#' @param min_sign_changes_complex Minimum derivative sign changes to consider
#'   a \code{"Complex"} pattern. Default 3.
#' @param complex_variance_threshold Minimum variance explained by GAM for
#'   \code{"Complex"} classification. Default 0.3.
#'
#' @param compute_pvalue Logical; if \code{TRUE}, perform permutation-based
#'   omnibus test for temporal signal. Default \code{FALSE}.
#' @param n_perm Number of permutations for omnibus test. Default 1000.
#'   Ignored if \code{compute_pvalue = FALSE}.
#' @param adjust_method Multiple testing correction method for
#'   \code{\link[stats]{p.adjust}}: \code{"BH"} (Benjamini-Hochberg, default),
#'   \code{"bonferroni"}, etc. Use \code{"none"} to skip adjustment.
#' @param alpha Significance level for flagging genes based on adjusted
#'   q-values. Default 0.05.
#'
#' @param n_cores Number of cores for parallel computation. Default uses
#'   \code{detectCores() - 2}. Set to 1 to disable parallelization.
#' @param use_parallel Logical; enable parallel processing. Default \code{TRUE}.
#' @param return_details Logical; if \code{TRUE}, include per-gene diagnostic
#'   features in output (CV, peak prominence, derivative info, etc.).
#'   Default \code{FALSE}.
#' @param verbose Logical; print progress messages and summary statistics.
#'   Default \code{TRUE}.
#'
#' @return
#' An S3 object of class \code{"scTrends"} containing:
#' \describe{
#'   \item{\code{results}}{Data frame with one row per gene:
#'     \itemize{
#'       \item \code{gene}: Gene identifier
#'       \item \code{trend}: Classified trend category
#'       \item \code{trend_strength}: Typicality-based strength score (0-1)
#'       \item \code{p_value}: P-value from omnibus test (if \code{compute_pvalue = TRUE})
#'       \item \code{q_value}: FDR-adjusted q-value (if applicable)
#'       \item \code{significant}: Logical flag (\code{q_value < alpha})
#'       \item Additional columns if \code{return_details = TRUE}
#'     }
#'   }
#'   \item{\code{summary}}{List with dataset statistics:
#'     \itemize{
#'       \item \code{n_genes}, \code{n_bins}: Dataset dimensions
#'       \item \code{trend_counts}: Table of genes per category
#'       \item \code{n_significant}: Count of significant genes (if tested)
#'       \item \code{strength_quantiles}: Distribution of strength scores
#'       \item \code{strength_by_category}: Mean/median strength per trend type
#'     }
#'   }
#'   \item{\code{parameters}}{List of all parameter values used}
#'   \item{\code{detailed_results}}{Raw per-gene outputs (if \code{return_details = TRUE})}
#' }
#'
#' @examples
#' \dontrun{
#' # Basic usage: classification + strength scores
#' result <- scTrends(scbin_result)
#'
#' # View summary
#' print(result)
#'
#' # Filter by trend strength
#' strong_trends <- subset(result$results, trend_strength > 0.7)
#' table(strong_trends$trend)
#'
#' # Examine strength distribution
#' hist(result$results$trend_strength,
#'      breaks = 20,
#'      main = "Trend Strength Distribution",
#'      xlab = "Strength (0 = weak, 1 = perfect)")
#'
#' # Add statistical testing
#' result_tested <- scTrends(scbin_result, compute_pvalue = TRUE, n_perm = 1000)
#'
#' # Conservative filtering: high strength AND significant
#' high_conf <- subset(result_tested$results,
#'                     trend_strength > 0.8 & significant == TRUE)
#'
#' # Identify weak signals (may be noise)
#' weak_signals <- subset(result$results, trend_strength < 0.3)
#' table(weak_signals$trend)  # Which trends have weak signals?
#' }
#'
#' @seealso
#' \code{\link{scBin}} for binning pseudotime
#'
#' @references
#' Saturating functions for biological signal processing:
#'
#' Michaelis, L., & Menten, M. L. (1913). Die kinetik der invertinwirkung.
#' \emph{Biochem. Z}, 49(333-369), 352.
#'
#' @importFrom stats p.adjust quantile
#' @importFrom parallel detectCores makeCluster stopCluster clusterSetRNGStream clusterExport clusterEvalQ
#' @importFrom doParallel registerDoParallel
#' @importFrom pbapply pblapply
#' @export
scTrends <- function(scbin_result,
                     # ========== Classification parameters ==========
                     min_cells = 4,
                     peak_position_margin = 0.15,
                     max_sign_changes_mono = 1,
                     gam_k = 5,
                     stable_cv_threshold = 0.15,
                     stable_range_threshold = 0.12,
                     stable_autocorr_threshold = 0.8,
                     min_peak_prominence = 0.15,
                     min_slope_ratio = 0.08,
                     total_change_up = 0.15,
                     total_change_down = -0.15,
                     monotone_consistency = 0.70,
                     min_sign_changes_complex = 3,
                     complex_variance_threshold = 0.3,
                     # ========== Statistical testing ==========
                     compute_pvalue = FALSE,
                     n_perm = 1000,
                     adjust_method = "BH",
                     alpha = 0.05,
                     # ========== Computation ==========
                     n_cores = parallel::detectCores() - 2,
                     use_parallel = TRUE,
                     return_details = FALSE,
                     verbose = TRUE) {

  # ========== Input validation ==========
  if (!inherits(scbin_result, "scBin")) {
    stop("Input must be an object of class 'scBin' produced by scBin().")
  }

  bin_means  <- scbin_result$bin_means
  x          <- scbin_result$x
  n_genes    <- nrow(bin_means)
  n_bins     <- ncol(bin_means)
  gene_names <- rownames(bin_means)

  # ========== Header ==========
  if (verbose) {
    cat("╔══════════════════════════════════════════════════════════╗\n")
    cat("║           scTrends: Gene Trend Classification            ║\n")
    cat("╚══════════════════════════════════════════════════════════╝\n\n")
    cat("Dataset:    ", n_genes, "genes ×", n_bins, "bins\n")

    if (compute_pvalue) {
      cat("Testing:    Omnibus test (", n_perm, " permutations per gene)\n", sep = "")
    } else {
      cat("Testing:    DISABLED (faster computation)\n")
    }
    cat("\n")
  }

  # ========== Parallel setup ==========
  cl <- NULL
  if (use_parallel && !is.na(n_cores) && n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)

    if (compute_pvalue) {
      parallel::clusterSetRNGStream(cl, iseed = 123)
    }

    # Export functions to cluster
    parallel::clusterExport(
      cl,
      c("classify_single_gene",
        "calculate_trend_strength_typicality",
        "omnibus_gam_test",
        "test_for_flatness"),
      envir = environment()
    )

    parallel::clusterEvalQ(cl, {
      library(mgcv)
      library(stats)
    })

    if (verbose) {
      cat("Parallel:   ", n_cores, " cores initialized\n\n", sep = "")
    }
  }

  # ========== Main classification ==========
  if (verbose) cat("Classifying genes...\n")

  if (!is.null(cl)) {
    # Parallel execution
    results <- pbapply::pblapply(
      seq_len(n_genes),
      function(i) {
        classify_single_gene(
          gm = bin_means[i, ],
          x = x,
          min_cells = min_cells,
          peak_position_margin = peak_position_margin,
          max_sign_changes_mono = max_sign_changes_mono,
          gam_k = gam_k,
          stable_cv_threshold = stable_cv_threshold,
          stable_range_threshold = stable_range_threshold,
          stable_autocorr_threshold = stable_autocorr_threshold,
          min_peak_prominence = min_peak_prominence,
          min_slope_ratio = min_slope_ratio,
          total_change_up = total_change_up,
          total_change_down = total_change_down,
          monotone_consistency = monotone_consistency,
          min_sign_changes_complex = min_sign_changes_complex,
          complex_variance_threshold = complex_variance_threshold,
          compute_pvalue = compute_pvalue,
          n_perm = n_perm,
          return_details = return_details,
          verbose = FALSE
        )
      },
      cl = cl
    )
    parallel::stopCluster(cl)

  } else {
    # Sequential execution
    results <- vector("list", n_genes)
    for (i in seq_len(n_genes)) {
      if (verbose && i %% max(1, n_genes %/% 50) == 0) {
        pct <- round(i / n_genes * 100)
        bar_len <- pct %/% 2
        cat("\r[",
            paste0(rep("█", bar_len), collapse = ""),
            paste0(rep("░", 50 - bar_len), collapse = ""),
            "] ", i, "/", n_genes, " (", pct, "%)",
            sep = "")
        flush.console()
      }

      results[[i]] <- classify_single_gene(
        gm = bin_means[i, ],
        x = x,
        min_cells = min_cells,
        peak_position_margin = peak_position_margin,
        max_sign_changes_mono = max_sign_changes_mono,
        gam_k = gam_k,
        stable_cv_threshold = stable_cv_threshold,
        stable_range_threshold = stable_range_threshold,
        stable_autocorr_threshold = stable_autocorr_threshold,
        min_peak_prominence = min_peak_prominence,
        min_slope_ratio = min_slope_ratio,
        total_change_up = total_change_up,
        total_change_down = total_change_down,
        monotone_consistency = monotone_consistency,
        min_sign_changes_complex = min_sign_changes_complex,
        complex_variance_threshold = complex_variance_threshold,
        compute_pvalue = compute_pvalue,
        n_perm = n_perm,
        return_details = return_details,
        verbose = FALSE
      )
    }
    if (verbose) cat("\n")
  }

  if (verbose) cat("✓ Classification complete!\n\n")

  # ========== Extract results ==========
  trends <- vapply(results, function(r) {
    if (is.null(r$trend) || is.na(r$trend)) "Insufficient_Data" else r$trend
  }, character(1))

  trend_strength <- vapply(results, function(r) {
    if (is.null(r$trend_strength)) NA_real_ else r$trend_strength
  }, numeric(1))

  p_values <- vapply(results, function(r) {
    if (is.null(r$p_value)) NA_real_ else r$p_value
  }, numeric(1))

  # ========== Multiple testing correction ==========
  if (compute_pvalue && adjust_method != "none" && any(!is.na(p_values))) {
    valid_idx <- !is.na(p_values)
    q_values <- rep(NA_real_, n_genes)
    q_values[valid_idx] <- stats::p.adjust(p_values[valid_idx], method = adjust_method)
    significant <- rep(NA, n_genes)
    significant[valid_idx] <- (q_values[valid_idx] < alpha)
  } else {
    q_values <- rep(NA_real_, n_genes)
    significant <- rep(NA, n_genes)
  }

  # ========== Build results data frame ==========
  result_df <- data.frame(
    gene            = gene_names,
    trend           = trends,
    trend_strength  = trend_strength,
    p_value         = p_values,
    q_value         = q_values,
    significant     = significant,
    stringsAsFactors = FALSE,
    row.names       = NULL
  )

  if (return_details) {
    result_df$cv <- vapply(results, function(r) {
      if (!is.null(r$details$cv)) r$details$cv else NA_real_
    }, numeric(1))

    result_df$peak_prominence <- vapply(results, function(r) {
      if (!is.null(r$details$peak_prominence)) r$details$peak_prominence else NA_real_
    }, numeric(1))

    result_df$total_change <- vapply(results, function(r) {
      if (!is.null(r$details$total_change)) r$details$total_change else NA_real_
    }, numeric(1))

    result_df$monotonicity <- vapply(results, function(r) {
      if (!is.null(r$details$monotonicity)) r$details$monotonicity else NA_real_
    }, numeric(1))

    result_df$var_explained <- vapply(results, function(r) {
      if (!is.null(r$details$var_explained)) r$details$var_explained else NA_real_
    }, numeric(1))

    result_df$classification_reason <- vapply(results, function(r) {
      if (!is.null(r$details$classification_reason)) {
        r$details$classification_reason
      } else {
        NA_character_
      }
    }, character(1))
  }

  # ========== Summary statistics ==========
  trend_counts <- table(trends)
  strength_quantiles <- quantile(trend_strength,
                                 probs = c(0.25, 0.5, 0.75, 0.9),
                                 na.rm = TRUE)

  # Strength distribution by category
  strength_by_category <- sapply(unique(trends), function(t) {
    idx <- which(trends == t)
    c(
      mean = mean(trend_strength[idx], na.rm = TRUE),
      median = median(trend_strength[idx], na.rm = TRUE),
      n_high = sum(trend_strength[idx] > 0.7, na.rm = TRUE)
    )
  })

  # ========== Verbose output ==========
  if (verbose) {
    cat("╔══════════════════════════════════════════════════════════╗\n")
    cat("║                     Results Summary                      ║\n")
    cat("╚══════════════════════════════════════════════════════════╝\n\n")

    ordered_trends <- c(
      "Stable", "Borderline_Stable",
      "Up", "Down",
      "Up-Down", "Down-Up",
      "Complex", "Insufficient_Data"
    )

    for (t in ordered_trends) {
      if (t %in% names(trend_counts)) {
        n <- trend_counts[t]
        pct <- round(n / n_genes * 100, 1)

        # Statistics for this trend
        stats_t <- strength_by_category[, t]
        mean_str <- stats_t["mean"]
        median_str <- stats_t["median"]
        n_high <- stats_t["n_high"]

        n_sig <- if (compute_pvalue) {
          sum(trends == t & significant, na.rm = TRUE)
        } else {
          0
        }

        display_name <- if (t == "Borderline_Stable") {
          paste0(t, " *")
        } else {
          t
        }

        if (compute_pvalue) {
          cat(sprintf(
            "  %-22s: %5d (%5.1f%%) | μ=%.2f, M=%.2f | %4d>0.7 | %4d sig\n",
            display_name, n, pct, mean_str, median_str, n_high, n_sig
          ))
        } else {
          cat(sprintf(
            "  %-22s: %5d (%5.1f%%) | μ=%.2f, M=%.2f | %4d>0.7\n",
            display_name, n, pct, mean_str, median_str, n_high
          ))
        }
      }
    }

    # Overall strength distribution
    cat("\n  Strength Distribution (all genes):\n")
    str_breaks <- c(0, 0.3, 0.5, 0.7, 0.9, 1.0)
    str_hist <- cut(trend_strength, breaks = str_breaks, include.lowest = TRUE)
    str_table <- table(str_hist)

    for (i in seq_along(str_table)) {
      cat(sprintf("    %s: %5d (%4.1f%%)\n",
                  names(str_table)[i],
                  str_table[i],
                  str_table[i] / n_genes * 100))
    }

    cat("\n  Strength Interpretation:\n")
    cat("    0.9-1.0: Exemplary (near-perfect pattern)\n")
    cat("    0.7-0.9: Strong (high confidence)\n")
    cat("    0.5-0.7: Moderate (clearly present)\n")
    cat("    0.3-0.5: Weak (borderline case)\n")
    cat("    0.0-0.3: Very weak (may be noise)\n")

    if ("Borderline_Stable" %in% names(trend_counts)) {
      cat("\n  * Borderline_Stable: genes with weak trends not meeting\n")
      cat("    strict Stable criteria but showing low variability\n")
    }

    cat("\nTotal: ", n_genes, " genes", sep = "")
    if (compute_pvalue) {
      n_sig_total <- sum(significant, na.rm = TRUE)
      cat(" | ", n_sig_total, " significant (",
          round(n_sig_total / n_genes * 100, 1), "%)", sep = "")
    }
    n_high_total <- sum(trend_strength > 0.7, na.rm = TRUE)
    cat(" | ", n_high_total, " high-strength (>0.7, ",
        round(n_high_total / n_genes * 100, 1), "%)", sep = "")

    cat("\n\n✓ Analysis complete!\n\n")
  }

  # ========== Prepare output ==========
  output <- list(
    results = result_df,
    summary = list(
      n_genes = n_genes,
      n_bins = n_bins,
      trend_counts = trend_counts,
      n_significant = if (compute_pvalue) sum(significant, na.rm = TRUE) else NA,
      strength_quantiles = strength_quantiles,
      strength_by_category = strength_by_category,
      stable_types = list(
        strict_stable = sum(trends == "Stable", na.rm = TRUE),
        borderline_stable = sum(trends == "Borderline_Stable", na.rm = TRUE)
      )
    ),
    parameters = list(
      min_cells = min_cells,
      peak_position_margin = peak_position_margin,
      max_sign_changes_mono = max_sign_changes_mono,
      gam_k = gam_k,
      stable_cv_threshold = stable_cv_threshold,
      stable_range_threshold = stable_range_threshold,
      stable_autocorr_threshold = stable_autocorr_threshold,
      min_peak_prominence = min_peak_prominence,
      min_slope_ratio = min_slope_ratio,
      total_change_up = total_change_up,
      total_change_down = total_change_down,
      monotone_consistency = monotone_consistency,
      min_sign_changes_complex = min_sign_changes_complex,
      complex_variance_threshold = complex_variance_threshold,
      compute_pvalue = compute_pvalue,
      n_perm = n_perm,
      adjust_method = adjust_method,
      alpha = alpha
    )
  )

  if (return_details) {
    output$detailed_results <- results
  }

  class(output) <- "scTrends"
  return(output)
}


#' Print method for scTrends objects
#' @param x An object of class "scTrends"
#' @param ... Additional arguments (ignored)
#' @export
print.scTrends <- function(x, ...) {
  cat("scTrends Classification Results\n")
  cat("================================\n\n")

  cat("Genes:", x$summary$n_genes, "\n")
  cat("Bins:", x$summary$n_bins, "\n\n")

  cat("Trend Distribution:\n")
  print(x$summary$trend_counts)

  cat("\nStrength Quantiles:\n")
  print(round(x$summary$strength_quantiles, 3))

  if (!is.na(x$summary$n_significant)) {
    cat("\nSignificant genes:", x$summary$n_significant,
        sprintf("(%.1f%%)", x$summary$n_significant / x$summary$n_genes * 100),
        "\n")
  }

  invisible(x)
}


#' Summary method for scTrends objects
#' @param object An object of class "scTrends"
#' @param ... Additional arguments (ignored)
#' @export
summary.scTrends <- function(object, ...) {
  cat("scTrends Classification Summary\n")
  cat("================================\n\n")

  cat("Dataset:\n")
  cat("  Genes:", object$summary$n_genes, "\n")
  cat("  Bins:", object$summary$n_bins, "\n\n")

  cat("Classification Parameters:\n")
  cat("  Stable CV threshold:", object$parameters$stable_cv_threshold, "\n")
  cat("  Peak prominence threshold:", object$parameters$min_peak_prominence, "\n")
  cat("  Monotone change (Up):", object$parameters$total_change_up, "\n")
  cat("  Monotone change (Down):", object$parameters$total_change_down, "\n")
  cat("  Monotone consistency:", object$parameters$monotone_consistency, "\n\n")

  cat("Results:\n")
  print(object$summary$trend_counts)

  cat("\nStrength Statistics:\n")
  cat("  Quantiles:\n")
  print(round(object$summary$strength_quantiles, 3))

  cat("\n  By Category:\n")
  print(round(t(object$summary$strength_by_category), 3))

  if (!is.na(object$summary$n_significant)) {
    cat("\nStatistical Testing:\n")
    cat("  Method:", object$parameters$adjust_method, "correction\n")
    cat("  Alpha:", object$parameters$alpha, "\n")
    cat("  Significant genes:", object$summary$n_significant,
        sprintf("(%.1f%%)\n", object$summary$n_significant / object$summary$n_genes * 100))
  }

  invisible(object)
}
