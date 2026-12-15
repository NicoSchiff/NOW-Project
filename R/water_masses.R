# ==============================================================================
# Water mass end-members and sigma0-spicity classification
# create_endmembers(), classify_watermass()
# Optional sensitivity functions (defined when RUN_WM_SENSITIVITY is TRUE)
# ==============================================================================

## 2.5 Water mass end-members and sigma0-spicity classification ---------------


#' Define Arctic water mass endmembers
#'
#' Water mass endmembers based on literature values and regional characteristics
#' for the North Water (NOW) polynya and Baffin Bay system.
#'
#' @param reference_lon numeric, reference longitude for spicity calculations
#' @param reference_lat numeric, reference latitude for spicity calculations
#'
#' @details Endmember properties derived from:
#' - Burger et al. (2023) for Arctic water masses
#' - Regional observations from ArcticNet expeditions (2005-2023)
#' - Temperature and salinity uncertainties represent natural variability
#'
#' @return tibble with water mass properties including σ₀ and spicity
#' @export
create_endmembers <- function(reference_lon = -75, reference_lat = 76) {

  # Required packages
  library(tidyverse)
  library(purrr)
  library(gsw)      # For seawater properties calculations


  # Define water mass endmembers with uncertainty estimates based on Barut et al. (2025)
  endmembers <- tibble(
    watermass = c("PMW", "UHW", "CBAW", "BBPW", "SPMW"),
    SA = c(31.2, 32.6, 34.7, 33.6, 34.3),      # Mean absolute salinity (g/kg)
    SA_sd = c(0.9, 0.3, 0.1, 0.2, 0.1),              # Salinity uncertainty (g/kg)
    CT = c(-1.5, -1.3, 0.0, -1.1, 0.7),     # Mean conservative temperature (°C)
    CT_sd = c(0.1, 0.1, 0.1, 0.3, 0.6)           # Temperature uncertainty (°C)
  ) %>%
    mutate(
      # Calculate potential density anomaly (σ₀) referenced to surface pressure
      sigma0 = gsw_sigma0(SA = SA, CT = CT),

      # Calculate potential spicity (π₀) - orthogonal coordinate to σ₀
      spicity = gsw_pspi(SA, CT, pr = 0)
    )

  return(endmembers)
}

# ═══════════════════════════════════════════════════════════════════════════════
# MAIN CLASSIFICATION FUNCTION
# ═══════════════════════════════════════════════════════════════════════════════

#' Classify water masses using σ₀-spicity methodology
#'
#' This function implements a water mass classification approach inspired by
#' Huang et al. (2024), using potential density (σ₀) and potential spicity (π₀)
#' coordinates to provide robust water mass discrimination for Arctic waters.
#'
#' @param data data.frame containing oceanographic observations with 'sigma0' and 'spicity' columns
#' @param endmembers data.frame with water mass endmembers (output from create_endmembers())
#' @param threshold numeric, maximum Euclidean distance (kg/m³) for "pure" water mass assignment (default: 0.6)
#' @param comparable_ratio numeric, ratio threshold for detecting transitional waters (default: 1.3)
#' @param return_long logical, return full diagnostic information (TRUE) or just classification (FALSE)
#'
#' @details
#' Classification logic inspired by Huang et al. (2024):
#' 1. Calculate Euclidean distances to all endmembers in σ₀-π₀ space
#' 2. CONDITION 1: Comparable distances to ≥2 endmembers → "Mixed" water
#' 3. CONDITION 2: All distances > threshold → "Mixed" water (far from all endmembers)
#' 4. Otherwise: Assign to closest endmember if distance < threshold
#'
#' @return data.frame with original data plus classification results
#' @export
classify_watermass <- function(data, endmembers, threshold = 0.6, comparable_ratio = 1.3, return_long = FALSE) {

  # Input validation
  required_cols <- c("sigma0", "spicity")
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # Filter out rows with missing values in required columns
  valid_data <- data %>%
    filter(!is.na(sigma0), !is.na(spicity))

  if (nrow(valid_data) == 0) {
    stop("No valid observations found (all sigma0 or spicity values are NA)")
  }

  # Perform classification for each valid observation
  results <- valid_data %>%
    rowwise() %>%
    do({
      point <- c(.$sigma0, .$spicity)  # Current observation in σ₀-π₀ space

      # Skip if point contains NA values
      if (any(is.na(point))) {
        if (return_long) {
          return(tibble(
            condition_1_comparable = NA,
            condition_2_large_dist = NA,
            classification = NA_character_,
            min_distance = NA_real_,
            closest_endmember = NA_character_,
            PMW = NA_real_, UHW = NA_real_, CBAW = NA_real_,
            BBPW = NA_real_, SPMW = NA_real_
          ))
        } else {
          return(tibble(classification = NA_character_))
        }
      }

      # Calculate Euclidean distances to all endmembers in σ₀-spicity space
      distances <- endmembers %>%
        mutate(distance = sqrt((sigma0 - point[1])^2 + (spicity - point[2])^2)) %>%
        pull(distance, name = watermass)

      # CONDITION 1: Comparable distances to multiple endmembers (transitional waters)
      sorted_dist <- sort(distances)
      condition_1 <- length(sorted_dist) >= 2 &&
        !is.na(sorted_dist[1]) && !is.na(sorted_dist[2]) &&
        sorted_dist[1] > 0 &&
        (sorted_dist[2] / sorted_dist[1]) <= comparable_ratio &&
        length(distances[distances <= sorted_dist[2] * comparable_ratio]) >= 2

      # CONDITION 2: All distances exceed threshold (complex mixing)
      condition_2 <- all(distances > threshold, na.rm = TRUE)

      # Apply classification logic with explicit handling of edge cases
      min_dist <- min(distances, na.rm = TRUE)
      closest_wm <- names(which.min(distances))

      classification <- if (is.na(min_dist) || length(closest_wm) == 0) {
        "Unclassified"
      } else if (condition_1 || condition_2) {
        "Mixed"
      } else if (min_dist < threshold) {
        closest_wm
      } else {
        "Unclassified"
      }

      # Return results based on requested detail level
      if (return_long) {
        tibble(
          condition_1_comparable = condition_1,
          condition_2_large_dist = condition_2,
          classification = classification,
          min_distance = min_dist,
          closest_endmember = ifelse(length(closest_wm) > 0, closest_wm, NA_character_),
          PMW = distances["PMW"],
          UHW = distances["UHW"],
          CBAW = distances["CBAW"],
          BBPW = distances["BBPW"],
          SPMW = distances["SPMW"]
        )
      } else {
        tibble(
          classification = classification,
          distance = min_dist)
      }
    }) %>%
    ungroup()

  # Bind results back to original data
  return(bind_cols(valid_data, results))
}

## 2.12 Optional: sensitivity of the classification parameters ---------------
# Defined only when RUN_WM_SENSITIVITY is TRUE (used in Part 3).

if (RUN_WM_SENSITIVITY) {

# ═══════════════════════════════════════════════════════════════════════════════
# PARAMETER SENSITIVITY ANALYSIS FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════

  #' Test sensitivity of classification to comparable ratio parameter
#'
#' @param data data.frame with sigma0 and spicity columns
#' @param endmembers data.frame with water mass endmembers
#' @param ratios numeric vector of comparable ratio values to test
#' @param threshold numeric, fixed threshold for analysis
#' @return data.frame with classification counts for each ratio
#' @export
test_ratios <- function(data, endmembers, ratios = c(1.0, 1.1, 1.2, 1.3, 1.5, 2.0), threshold = 0.6) {

  results <- map_dfr(ratios, ~{
    classified <- classify_watermass(data, endmembers,
                                     threshold = threshold, comparable_ratio = .x)
    classified %>%
      count(classification) %>%
      mutate(ratio = .x)
  })

  return(results %>%
           pivot_wider(names_from = classification, values_from = n, values_fill = 0))
}

#' Test sensitivity of classification to distance threshold parameter
#'
#' @param data data.frame with sigma0 and spicity columns
#' @param endmembers data.frame with water mass endmembers
#' @param thresholds numeric vector of threshold values to test
#' @param comparable_ratio numeric, fixed comparable ratio for analysis
#' @return data.frame with classification counts for each threshold
#' @export
test_thresholds <- function(data, endmembers,
                            thresholds = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
                            comparable_ratio = 1.3) {

  results <- map_dfr(thresholds, ~{
    classified <- classify_watermass(data, endmembers,
                                     threshold = .x, comparable_ratio = comparable_ratio)
    classified %>%
      count(classification) %>%
      mutate(threshold = .x)
  })

  return(results %>%
           pivot_wider(names_from = classification, values_from = n, values_fill = 0))
}

# ══════════════════════════════════════════════════════════════════════════════
# PARAMETER SENSITIVITY WITH ROBUST NA HANDLING
# ══════════════════════════════════════════════════════════════════════════════

library(tidyverse)
library(viridis)
library(corrplot)

#' Complete 2D parameter grid search with robust column handling
test_parameter_grid <- function(data, endmembers,
                                threshold_seq = seq(0.3, 1.0, 0.1),
                                ratio_seq = seq(1.0, 2.0, 0.2)) {

  cat("Testing", length(threshold_seq), "×", length(ratio_seq), "parameter combinations\n")

  # Define ALL possible water mass columns
  all_water_masses <- c("BBPW", "CBAW", "Mixed", "PMW", "SPMW", "UHW")

  param_grid <- expand_grid(
    threshold = threshold_seq,
    ratio = ratio_seq
  )

  results <- map2_dfr(param_grid$threshold, param_grid$ratio, ~{

    cat("Testing threshold =", .x, ", ratio =", .y, "\n")

    # Run classification
    classified <- classify_watermass(
      data = data,
      endmembers = endmembers,
      threshold = .x,
      comparable_ratio = .y
    )

    # Count water masses with EXPLICIT missing columns handling
    counts <- classified %>%
      count(classification) %>%
      # FORCE all water mass columns to exist with 0 as default
      complete(classification = all_water_masses, fill = list(n = 0)) %>%
      pivot_wider(names_from = classification, values_from = n, values_fill = 0)

    # Ensure ALL columns exist (in case complete() missed some)
    for(wm in all_water_masses) {
      if(!wm %in% names(counts)) {
        counts[[wm]] <- 0
      }
    }

    # Add parameters and reorder columns
    counts %>%
      mutate(threshold = .x, ratio = .y, .before = 1) %>%
      select(threshold, ratio, all_of(all_water_masses))
  })

  return(results)
}

# Calculate performance metrics with robust NA handling
calculate_performance_metrics <- function(grid_results) {

  grid_results %>%
    # Replace any remaining NAs with 0 (shouldn't happen but safety first)
    mutate(across(BBPW:UHW, ~replace_na(.x, 0))) %>%

    mutate(
      # Total samples (now guaranteed to work)
      total = BBPW + CBAW + Mixed + PMW + SPMW + UHW,

      # Key metrics
      mixed_percent = Mixed / total * 100,
      classification_rate = 100,  # Always 100% since we classify everything

      # Shannon diversity index
      diversity = {
        props <- select(., BBPW:UHW) / total
        -rowSums(props * log(props + 1e-10), na.rm = TRUE)  # Add small constant to avoid log(0)
      },

      # Balance of pure water masses (CV = coefficient of variation)
      pure_masses = select(., BBPW, PMW, SPMW, UHW),  # Exclude Mixed and rare CBAW
      balance_cv = {
        pure_counts <- select(., BBPW, PMW, SPMW, UHW)
        apply(pure_counts, 1, function(x) sd(x) / mean(x))
      },

      # Rare water mass detection (CBAW presence)
      rare_detection = CBAW > 0,

      # Classification efficiency (high diversity + balanced + some mixed)
      efficiency = diversity * (1 / (1 + balance_cv)) * (1 - abs(mixed_percent - 15) / 15)
    ) %>%

    # Handle any infinite or NaN values
    mutate(
      balance_cv = replace(balance_cv, !is.finite(balance_cv), 0),
      efficiency = replace(efficiency, !is.finite(efficiency), 0)
    )
}

# # Create performance indices
# performance_indices <- grid_metrics %>%
#   mutate(
#     # Normalize metrics to 0-1 scale
#     mixed_score = 1 - abs(mixed_percent - 15) / 15,  # Target: 15% mixed
#     diversity_score = (diversity - min(diversity)) / (max(diversity) - min(diversity)),
#     balance_score = 1 / (1 + balance_cv),  # Lower CV is better
#     rare_score = as.numeric(rare_detection),  # Binary: 0 or 1
#
#     # Composite indices
#     ecological_index = (diversity_score + balance_score) / 2,
#     technical_index = (mixed_score + rare_score) / 2,
#     performance_index = (ecological_index + technical_index) / 2
#   ) %>%
#   # Clip scores to valid range [0, 1]
#   mutate(across(ends_with("_score"), ~pmax(0, pmin(1, .x))))
}


# ==============================================================================
