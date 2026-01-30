#' Classify the temporal trend of a single gene with typicality-based strength
#'
#' @description
#' Internal helper function used by \code{\link{scTrends}} to classify a single
#' gene's temporal trend based on bin-averaged expression along pseudotime.
#'
#' The function performs the following steps:
#' \enumerate{
#'   \item Fits a GAM (Generalized Additive Model) to smooth the expression profile
#'   \item Extracts shape features: CV, total change, monotonicity, peak prominence, etc.
#'   \item Assigns the gene to a trend category based on feature thresholds
#'   \item Computes trend strength measuring how well the gene exemplifies its pattern
#'   \item Optionally performs significance testing via permutation
#' }
#'
#' Each gene is classified into one of: \code{"Stable"}, \code{"Borderline_Stable"},
#' \code{"Up"}, \code{"Down"}, \code{"Up-Down"}, \code{"Down-Up"}, \code{"Complex"},
#' or \code{"Insufficient_Data"}.
#'
#' @section Trend Strength Calculation:
#' Strength quantifies how well a gene exemplifies its assigned trend pattern:
#'
#' \itemize{
#'   \item \strong{Stable}: How flat is the expression?
#'         \code{strength = exp(-5·CV) + exp(-3·|Δ|)}, where lower CV and smaller
#'         total change yield higher strength.
#'   \item \strong{Up/Down}: How steep and monotonic is the change?
#'         \code{strength = √[(|Δ|/(|Δ|+0.3)) × monotonicity]}, combining change
#'         magnitude and consistency.
#'   \item \strong{Up-Down/Down-Up}: How prominent is the peak/valley?
#'         \code{strength = prominence/(prominence+0.2)}, measuring peak sharpness.
#'   \item \strong{Complex}: How oscillatory is the pattern?
#'         \code{strength = 0.5·(sign_changes/8) + 0.5·var_explained}, rewarding
#'         frequent direction changes and high model fit.
#' }
#'
#' These functions use saturating transformations to ensure:
#' \itemize{
#'   \item \code{strength ∈ [0,1]} by construction
#'   \item Independence from user-defined classification thresholds
#'   \item Low but non-zero scores for borderline cases
#'   \item Near-perfect scores (>0.9) for exemplary patterns
#' }
#'
#' @param gm Numeric vector of gene expression values across pseudotime bins.
#' @param x Numeric vector of pseudotime coordinates (same length as \code{gm}).
#' @param min_cells Minimum number of valid (non-NA) bins required for classification.
#'   Genes with fewer valid bins are labeled \code{"Insufficient_Data"}.
#' @param peak_position_margin Fraction (0-0.5) of bins to exclude at trajectory
#'   edges when checking if a peak/valley is "interior". Default 0.15 means peaks
#'   in the outer 15\% are treated differently.
#' @param max_sign_changes_mono Maximum allowed sign changes in the first derivative
#'   for a gene to be considered monotonic. Default 1 permits minor fluctuations.
#' @param gam_k Basis dimension \code{k} for the GAM smoother. Higher values allow
#'   more flexible curves but may overfit. Default 5 is suitable for most trajectories.
#' @param stable_cv_threshold Coefficient of variation (CV) threshold for strict
#'   \code{"Stable"} classification. Genes with CV below this value are candidates.
#' @param stable_range_threshold Maximum normalized expression range for stability.
#'   Calculated as \code{(max - min) / median}.
#' @param stable_autocorr_threshold Minimum lag-1 autocorrelation required for
#'   \code{"Stable"} classification. High autocorrelation suggests systematic
#'   low variation rather than random noise.
#' @param min_peak_prominence Minimum normalized prominence for peak/valley detection.
#'   Prominence is \code{(peak_height - baseline) / range}.
#' @param min_slope_ratio Minimum normalized slope magnitude on each side of a
#'   peak/valley, ensuring the feature is sharp enough to be biologically meaningful.
#' @param total_change_up Minimum normalized net change \code{(end - start) / range}
#'   to classify a gene as \code{"Up"}.
#' @param total_change_down Maximum normalized net change to classify as \code{"Down"}
#'   (typically negative).
#' @param monotone_consistency Minimum fraction of derivative steps in the same
#'   direction required for monotonic trends. Default 0.70 = 70\% consistency.
#' @param min_sign_changes_complex Minimum number of derivative sign changes to
#'   consider a \code{"Complex"} pattern.
#' @param complex_variance_threshold Minimum variance explained by the GAM for
#'   \code{"Complex"} classification.
#' @param compute_pvalue Logical; if \code{TRUE}, perform permutation-based
#'   omnibus test for temporal signal.
#' @param n_perm Number of permutations for p-value estimation. Ignored if
#'   \code{compute_pvalue = FALSE}.
#' @param return_details Logical; if \code{TRUE}, include per-gene diagnostic
#'   features in the return list (CV, peak prominence, derivative info, etc.).
#' @param verbose Logical; if \code{TRUE}, print classification messages for debugging.
#'
#' @return
#' A list with the following elements:
#' \describe{
#'   \item{\code{trend}}{Character; the assigned trend category.}
#'   \item{\code{trend_strength}}{Numeric (0-1); typicality-based strength score.}
#'   \item{\code{p_value}}{Numeric; permutation p-value if \code{compute_pvalue = TRUE},
#'         otherwise \code{NA}.}
#'   \item{\code{details}}{List of diagnostic features (only if \code{return_details = TRUE}):
#'     \itemize{
#'       \item \code{cv}: Coefficient of variation
#'       \item \code{total_change}: Normalized net change
#'       \item \code{monotonicity}: Monotonicity score (0-1)
#'       \item \code{peak_prominence}: Peak/valley prominence
#'       \item \code{var_explained}: Variance explained by GAM
#'       \item \code{sign_changes}: Number of derivative sign changes
#'       \item \code{classification_reason}: Text explanation of the classification
#'     }
#'   }
#' }
#'
#' @keywords internal
#' @noRd
#'
#' @importFrom mgcv gam
#' @importFrom stats sd cor fitted residuals var
classify_single_gene <- function(
    gm, x,
    # Fixed parameters
    min_cells = 4,
    peak_position_margin = 0.15,
    max_sign_changes_mono = 1,
    # Core classification parameters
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
    # Statistical testing
    compute_pvalue = FALSE,
    n_perm = 1000,
    # Output control
    return_details = FALSE,
    verbose = FALSE
) {

  # ============================================================
  # Helper functions
  # ============================================================
  safe_return <- function(trend, strength, pval = NA_real_, details = NULL) {
    result <- list(
      trend = as.character(trend),
      trend_strength = as.numeric(strength),
      p_value = as.numeric(pval)
    )
    if (return_details && !is.null(details)) {
      result$details <- details
    }
    return(result)
  }

  calc_slope_robust <- function(y, x_vals) {
    if (length(y) < 2 || length(x_vals) < 2) return(NA_real_)
    tryCatch({
      fit <- stats::lm(y ~ x_vals)
      unname(stats::coef(fit)[2])
    }, error = function(e) NA_real_)
  }

  calc_sign_changes <- function(pred) {
    deriv1 <- diff(pred)
    sign_deriv <- sign(deriv1)
    sum(abs(diff(sign_deriv)) == 2, na.rm = TRUE)
  }

  # ============================================================
  # Phase 1: Data cleaning
  # ============================================================
  gm <- as.numeric(gm)
  ok <- !is.na(gm) & !is.na(x)
  if (sum(ok) < min_cells) {
    return(safe_return("Insufficient_Data", strength = 0))
  }

  gm <- gm[ok]
  x2 <- x[ok]
  n_bins <- length(gm)

  # ============================================================
  # Phase 2: Basic feature extraction (pre-GAM)
  # ============================================================
  mean_expr <- mean(gm)
  if (abs(mean_expr) < 1e-6) mean_expr <- 1e-6

  cv <- stats::sd(gm) / abs(mean_expr)
  rng <- max(gm) - min(gm)
  baseline <- stats::median(gm)
  if (baseline < 1e-6) baseline <- 1e-6
  relative_change <- rng / baseline

  # Autocorrelation
  if (n_bins >= 3) {
    autocorr <- tryCatch({
      stats::cor(gm[-n_bins], gm[-1], method = "spearman")
    }, error = function(e) NA_real_)
  } else {
    autocorr <- NA_real_
  }

  # ============================================================
  # Phase 3: Early Stable classification
  # ============================================================
  is_stable <- !is.na(cv) && !is.na(relative_change) &&
    cv < stable_cv_threshold &&
    relative_change < stable_range_threshold

  if (!is.na(autocorr)) {
    is_stable <- is_stable && (autocorr > stable_autocorr_threshold)
  }

  if (is_stable) {
    # Compute strength: how flat is it?
    cv_score <- exp(-5 * cv)
    change_score <- exp(-3 * abs(relative_change))
    strength <- 0.7 * cv_score + 0.3 * change_score
    strength <- max(0, min(1, strength))

    # Optional significance test
    p_value <- if (compute_pvalue && n_perm > 0) {
      test_for_flatness(gm, x2, n_perm)
    } else {
      NA_real_
    }

    details <- if (return_details) {
      list(
        cv = cv,
        relative_change = relative_change,
        autocorr = autocorr,
        classification_reason = "Low variability across all stability metrics"
      )
    } else NULL

    if (verbose) {
      cat("  → Stable (CV:", round(cv, 3),
          ", Strength:", round(strength, 2), ")\n")
    }

    return(safe_return("Stable", strength, p_value, details))
  }

  # ============================================================
  # Phase 4: GAM fitting
  # ============================================================
  fit <- tryCatch({
    dat <- data.frame(y = gm, x = x2)
    mgcv::gam(y ~ s(x, k = min(gam_k, length(x2) - 2)), data = dat)
  }, error = function(e) NULL, warning = function(w) NULL)

  if (is.null(fit)) {
    details <- if (return_details) {
      list(classification_reason = "GAM fitting failed", n_bins = n_bins)
    } else NULL
    return(safe_return("Insufficient_Data", strength = 0, details = details))
  }

  pred <- tryCatch({
    stats::predict(fit)
  }, error = function(e) NULL)

  if (is.null(pred) || any(is.na(pred))) {
    return(safe_return("Insufficient_Data", strength = 0))
  }

  # ============================================================
  # Phase 5: GAM-based feature extraction
  # ============================================================
  tryCatch({
    start_val <- pred[1]
    end_val   <- pred[length(pred)]
    max_val   <- max(pred)
    min_val   <- min(pred)
    max_idx   <- which.max(pred)[1]
    min_idx   <- which.min(pred)[1]

    pred_rng <- max_val - min_val
    if (pred_rng < 1e-6) pred_rng <- 1e-6

    # Peak/valley prominence
    peak_prominence   <- (max_val - max(start_val, end_val)) / pred_rng
    valley_prominence <- (min(start_val, end_val) - min_val) / pred_rng

    # Position check
    edge_bins <- round(n_bins * peak_position_margin)
    peak_in_middle   <- (max_idx > edge_bins) && (max_idx < (n_bins - edge_bins))
    valley_in_middle <- (min_idx > edge_bins) && (min_idx < (n_bins - edge_bins))

    # Slopes around peak
    left_slope_norm  <- 0
    right_slope_norm <- 0
    if (!is.na(max_idx) && max_idx > 1 && max_idx < length(pred)) {
      left_slope <- calc_slope_robust(pred[1:max_idx], x2[1:max_idx])
      right_slope <- calc_slope_robust(pred[max_idx:length(pred)],
                                       x2[max_idx:length(x2)])
      if (!is.na(left_slope))  left_slope_norm  <- left_slope / pred_rng
      if (!is.na(right_slope)) right_slope_norm <- right_slope / pred_rng
    }

    # Slopes around valley
    valley_left_norm  <- 0
    valley_right_norm <- 0
    if (!is.na(min_idx) && min_idx > 1 && min_idx < length(pred)) {
      valley_left_slope <- calc_slope_robust(pred[1:min_idx], x2[1:min_idx])
      valley_right_slope <- calc_slope_robust(pred[min_idx:length(pred)],
                                              x2[min_idx:length(x2)])
      if (!is.na(valley_left_slope))  valley_left_norm  <- valley_left_slope / pred_rng
      if (!is.na(valley_right_slope)) valley_right_norm <- valley_right_slope / pred_rng
    }

    # Global slope
    global_slope      <- calc_slope_robust(pred, x2)
    global_slope_sign <- sign(global_slope)

    # Net change
    total_change <- (end_val - start_val) / pred_rng

    # Sign changes
    sign_changes <- calc_sign_changes(pred)

    # Monotonicity score
    diffs <- diff(pred)
    up_ratio   <- mean(diffs > 0, na.rm = TRUE)
    down_ratio <- mean(diffs < 0, na.rm = TRUE)
    monotone_score <- max(up_ratio, down_ratio)

    # Residual variance
    residuals <- gm - pred
    residual_variance <- stats::var(residuals, na.rm = TRUE) /
      stats::var(gm, na.rm = TRUE)

    # Variance explained
    var_explained <- 1 - residual_variance

    # ============================================================
    # Phase 6: Trend classification
    # ============================================================
    trend <- "Complex"
    classification_reason <- "Default"

    # Priority 1: Peak patterns (Up-Down)
    if (!is.na(peak_prominence) && !is.na(left_slope_norm) &&
        !is.na(right_slope_norm) &&
        peak_prominence > min_peak_prominence &&
        peak_in_middle &&
        left_slope_norm >  min_slope_ratio &&
        right_slope_norm < -min_slope_ratio) {

      trend <- "Up-Down"
      classification_reason <- sprintf(
        "Peak at %.0f%%, prominence=%.2f",
        (max_idx / n_bins) * 100, peak_prominence
      )

      # Priority 2: Valley patterns (Down-Up)
    } else if (!is.na(valley_prominence) && !is.na(valley_left_norm) &&
               !is.na(valley_right_norm) &&
               valley_prominence > min_peak_prominence &&
               valley_in_middle &&
               valley_left_norm < -min_slope_ratio &&
               valley_right_norm >  min_slope_ratio) {

      trend <- "Down-Up"
      classification_reason <- sprintf(
        "Valley at %.0f%%, prominence=%.2f",
        (min_idx / n_bins) * 100, valley_prominence
      )

      # Priority 3: Monotonic patterns
    } else if (!is.na(total_change) && !is.na(monotone_score) &&
               !is.na(sign_changes) && !is.na(global_slope_sign)) {

      high_consistency_threshold <- min(0.95, monotone_consistency * 1.15)
      relaxed_up_threshold   <- total_change_up   * 0.8
      relaxed_down_threshold <- total_change_down * 0.8

      # Monotonic Up
      if ((total_change > total_change_up ||
           (total_change > relaxed_up_threshold &&
            monotone_score > high_consistency_threshold)) &&
          monotone_score > monotone_consistency &&
          sign_changes <= max_sign_changes_mono &&
          global_slope_sign > 0) {

        trend <- "Up"
        classification_reason <- sprintf(
          "Monotone increase, Δ=%.2f, mono=%.2f",
          total_change, monotone_score
        )

        # Monotonic Down
      } else if ((total_change < total_change_down ||
                  (total_change < relaxed_down_threshold &&
                   monotone_score > high_consistency_threshold)) &&
                 monotone_score > monotone_consistency &&
                 sign_changes <= max_sign_changes_mono &&
                 global_slope_sign < 0) {

        trend <- "Down"
        classification_reason <- sprintf(
          "Monotone decrease, Δ=%.2f, mono=%.2f",
          total_change, monotone_score
        )

        # Priority 4: Complex vs Borderline_Stable
      } else {
        if (sign_changes >= min_sign_changes_complex ||
            residual_variance > complex_variance_threshold) {

          trend <- "Complex"
          classification_reason <- sprintf(
            "Multiple changes (n=%d) or high variance (%.2f)",
            sign_changes, residual_variance
          )

        } else {
          # Check for borderline stability
          is_within_mono_range <- (total_change < total_change_up) &&
            (total_change > total_change_down)
          max_mono_threshold <- max(abs(total_change_up), abs(total_change_down))

          if (is_within_mono_range &&
              abs(total_change) < max_mono_threshold * 0.5 &&
              !is.na(cv) && cv < stable_cv_threshold * 1.5) {

            trend <- "Borderline_Stable"
            classification_reason <- sprintf(
              "Borderline stable, Δ=%.2f, CV=%.2f",
              total_change, cv
            )
          } else {
            trend <- "Complex"
            classification_reason <- "No clear pattern"
          }
        }
      }
    }

    # ============================================================
    # Phase 7: Trend strength calculation (typicality-based)
    # ============================================================
    trend_strength <- calculate_trend_strength_typicality(
      trend = trend,
      cv = cv,
      total_change = total_change,
      monotone_score = monotone_score,
      peak_prominence = peak_prominence,
      valley_prominence = valley_prominence,
      var_explained = var_explained,
      sign_changes = sign_changes
    )

    # ============================================================
    # Phase 8: Statistical testing (optional)
    # ============================================================
    p_value <- if (compute_pvalue && n_perm > 0) {
      omnibus_gam_test(gm, x2, fit, n_perm, gam_k)
    } else {
      NA_real_
    }

    # ============================================================
    # Phase 9: Build return object
    # ============================================================
    details <- if (return_details) {
      list(
        cv = cv,
        relative_change = relative_change,
        autocorr = autocorr,
        total_change = total_change,
        monotonicity = monotone_score,
        peak_prominence = peak_prominence,
        valley_prominence = valley_prominence,
        var_explained = var_explained,
        sign_changes = sign_changes,
        residual_variance = residual_variance,
        classification_reason = classification_reason
      )
    } else NULL

    if (verbose) {
      cat("  → ", trend,
          " (Strength:", round(trend_strength, 2), ")\n", sep = "")
      cat("    Reason:", classification_reason, "\n")
    }

    return(safe_return(trend, trend_strength, p_value, details))

  }, error = function(e) {
    if (verbose) cat("  ERROR in classification:", e$message, "\n")
    return(safe_return("Insufficient_Data", strength = 0))
  })
}


# ============================================================
# Helper: Calculate typicality-based trend strength
# ============================================================
#' Calculate trend strength based on how well gene exemplifies its pattern
#'
#' @description
#' Strength quantifies how well a gene exemplifies its assigned trend pattern:
#'
#' \itemize{
#'   \item \strong{Stable}: How flat is the expression?
#'         \code{strength = exp(-5*CV) + exp(-3*|delta|)}, where lower CV and smaller
#'         total change yield higher strength.
#'   \item \strong{Up/Down}: How steep and monotonic is the change?
#'         \code{strength = sqrt((|delta|/(|delta|+0.3)) * monotonicity)}, combining change
#'         magnitude and consistency.
#'   \item \strong{Up-Down/Down-Up}: How prominent is the peak/valley?
#'         \code{strength = prominence/(prominence+0.2)}, measuring peak sharpness.
#'   \item \strong{Complex}: How oscillatory is the pattern?
#'         \code{strength = 0.5*(sign_changes/8) + 0.5*var_explained}, rewarding
#'         frequent direction changes and high model fit.
#' }
#' @keywords internal
#' @noRd
calculate_trend_strength_typicality <- function(
    trend, cv, total_change, monotone_score,
    peak_prominence, valley_prominence, var_explained,
    sign_changes) {

  strength <- switch(
    trend,

    # ========== Stable: ==========
    "Stable" = {
      cv_score <- exp(-5 * cv)
      # CV=0 → 1.0, CV=0.1 → 0.61, CV=0.2 → 0.37

      change_score <- exp(-3 * abs(total_change))

      0.7 * cv_score + 0.3 * change_score
    },

    "Borderline_Stable" = {
      cv_score <- exp(-3 * cv)
      0.5 * cv_score
    },

    # ========== Up: ==========
    "Up" = {
      change_magnitude <- abs(total_change)
      change_score <- change_magnitude / (change_magnitude + 0.3)

      mono_score <- monotone_score


      sqrt(change_score * mono_score)
    },

    "Down" = {
      change_magnitude <- abs(total_change)
      change_score <- change_magnitude / (change_magnitude + 0.3)
      mono_score <- monotone_score
      sqrt(change_score * mono_score)
    },

    # ========== Up-Down: ==========
    "Up-Down" = {
      prom_score <- peak_prominence / (peak_prominence + 0.2)
      # prominence=0.2 → 0.5, prominence=0.6 → 0.75, prominence=1.0 → 0.83
      prom_score
    },

    "Down-Up" = {
      prom_score <- valley_prominence / (valley_prominence + 0.2)
      prom_score
    },

    # ========== Complex:  ==========
    "Complex" = {
      sign_change_score <- if (!is.na(sign_changes) && sign_changes > 0) {
        min(1, sign_changes / 8)
      } else {
        0
      }

      var_score <- if (!is.na(var_explained)) var_explained else 0

      0.5 * sign_change_score + 0.5 * var_score
    },

    # Default
    0.5
  )

  return(max(0, min(1, strength)))
}


# ============================================================
# Helper: Omnibus test for temporal signal
# ============================================================
#' @keywords internal
#' @noRd
omnibus_gam_test <- function(gm, x_vals, gam_fit, n_perm, gam_k) {

  # Observed deviance reduction
  null_dev <- gam_fit$null.deviance
  resid_dev <- gam_fit$deviance

  if (is.na(null_dev) || is.na(resid_dev) || null_dev <= 0) {
    return(NA_real_)
  }

  obs_stat <- (null_dev - resid_dev) / null_dev

  # Permutation null distribution
  null_stats <- replicate(n_perm, {
    gm_perm <- sample(gm)
    gam_perm <- tryCatch({
      mgcv::gam(gm_perm ~ s(x_vals, k = min(gam_k, length(x_vals) - 2)))
    }, error = function(e) NULL)

    if (is.null(gam_perm)) return(NA_real_)

    null_d <- gam_perm$null.deviance
    resid_d <- gam_perm$deviance

    if (is.na(null_d) || is.na(resid_d) || null_d <= 0) return(NA_real_)

    (null_d - resid_d) / null_d
  })

  null_stats <- null_stats[!is.na(null_stats)]

  if (length(null_stats) == 0) return(NA_real_)

  p_value <- mean(null_stats >= obs_stat)
  return(p_value)
}


# ============================================================
# Helper: Test for flatness (for Stable genes)
# ============================================================
#' @keywords internal
#' @noRd
test_for_flatness <- function(gm, x_vals, n_perm) {

  # Fit linear model
  fit_linear <- stats::lm(gm ~ x_vals)
  obs_slope <- abs(stats::coef(fit_linear)[2])

  # Permute and refit
  null_slopes <- replicate(n_perm, {
    gm_perm <- sample(gm)
    fit_perm <- stats::lm(gm_perm ~ x_vals)
    abs(stats::coef(fit_perm)[2])
  })

  p_value <- mean(null_slopes >= obs_slope)
  return(p_value)
}



