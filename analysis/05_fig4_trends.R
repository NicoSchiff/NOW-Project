# ==============================================================================
# Step 5. Figure 4: Sen's slopes and Mann-Kendall tests by station and water mass
# Needs: NOW (step 1). Creates temporal_trends_processed, also used in step 8.
# ==============================================================================

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: TEMPORAL TREND ANALYSIS AND DECADAL VARIABILITY
# ══════════════════════════════════════════════════════════════════════════════
#
# This section quantifies multi-decadal trends (2005-2023) in physical and
# biogeochemical properties across the NOW transect using robust non-parametric
# statistical methods. Employs Mann-Kendall trend detection with Sen's slope
# estimation for trend magnitude quantification.
#
# Key analyses:
# - Station-by-station trend detection for all water masses
# - Magnitude estimation using Sen's slope (robust to outliers)
# - Significance testing with Mann-Kendall (no distributional assumptions)
# - Spatial patterns in temporal change across the transect
#
# Output: Multi-panel Figure 4 showing temporal trend heatmaps
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# 4.1 TEMPORAL TREND CALCULATION AND STATISTICAL TESTING
# ──────────────────────────────────────────────────────────────────────────────

#' Calculate decadal trends using robust non-parametric methods
#'
#' Applies Mann-Kendall trend test combined with Sen's slope estimation to
#' detect and quantify temporal changes in oceanographic properties. This
#' approach is particularly suitable for environmental time series with:
#' - Non-normal distributions common in oceanographic data
#' - Potential outliers from extreme events or sensor issues
#' - Irregular sampling intervals across years and stations
#' - Small sample sizes in some station×water mass combinations
#'
#' @details Statistical methodology:
#' \itemize{
#'   \item Mann-Kendall test: Non-parametric trend detection (no normality assumption)
#'   \item Sen's slope: Robust trend magnitude (median of pairwise slopes)
#'   \item Minimum sample size: n≥3 for reliable trend estimation
#'   \item Significance threshold: p<0.05 with multiple testing awareness
#' }
#'
#' @note Arctic oceanography considerations:
#' - Sea ice variability affects sampling frequency and bias
#' - Climate oscillations (NAO, AO) may create non-linear trends
#' - Water mass source changes require station-specific analysis
temporal_trends_raw <- NOW %>%
  # Prepare data for trend analysis
  select(Station_Cluster, eventDate, classification, all_of(var_levels)) %>%
  pivot_longer(any_of(var_levels), names_to = "variable", values_to = "value") %>%
  drop_na(value) %>% # Remove missing observations

  # Group by analysis units
  group_by(Station_Cluster, classification, variable) %>%
  filter(n() >= 3) %>% # Minimum sample size for trends

  # Apply Mann-Kendall test and Sen's slope to each group
  group_modify(~ sen_slope(.x, eventDate, value)) %>% # Custom function for trend analysis
  ungroup()

# ──────────────────────────────────────────────────────────────────────────────
# 4.2 TREND DATA PROCESSING AND SIGNIFICANCE ASSESSMENT
# ──────────────────────────────────────────────────────────────────────────────

#' Process trend results for visualization and interpretation
#'
#' Cleans trend calculation outputs and applies significance filtering for
#' publication-quality visualization. Non-significant trends are masked to
#' emphasize meaningful temporal changes while avoiding false discoveries.
#'
#' @details Processing steps:
#' \itemize{
#'   \item Infinite values: Replace with NA (numerical stability)
#'   \item Significance symbols: Standard notation (***, **, *, ns)
#'   \item Masking: Hide non-significant trends in heatmap visualization
#'   \item Standardization: Consistent variable ordering and labeling
#' }
temporal_trends_processed <- temporal_trends_raw %>%
  # Clean numerical artifacts from trend calculations
  mutate(across(where(is.numeric), ~ if_else(is.infinite(.x), NA_real_, .x))) %>%
  # Generate significance symbols and plotting variables
  mutate(
    # Standard significance notation for scientific publication
    p_value_signif = case_when(
      is.na(sen_slope) ~ NA_character_,
      p_value_mk < 0.001 ~ "***", # Highly significant
      p_value_mk < 0.01 ~ "**", # Very significant
      p_value_mk < 0.05 ~ "*", # Significant
      TRUE ~ NA_character_ # Non-significant (masked)
    ),

    # Plotting variables (NA for non-significant trends)
    sen_slope_plot = if_else(is.na(p_value_signif), NA_real_, sen_slope), # Slope for significant trends only
    z_mk_plot = if_else(is.na(p_value_signif), NA_real_, z_mk), # Test statistic for significant trends

    # Standardize factor levels for consistent plotting
    variable = factor(variable, levels = var_levels), # Canonical variable order
    Var.plot = factor(var_labels[as.character(variable)], levels = var_labels) # Readable labels
  )


# EXPORT — TEMPORAL TREND SUMMARY TABLE
#' Summary table of temporal trends (Sen's slope, 95% CI, significance)
#'
#' Numeric values rounded to 2 decimals; CI formatted as "[lower – upper]".
trend_summary <-
  temporal_trends_processed %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>% # Round numeric columns
  mutate(ci = paste0("[", ci_lower, " – ", ci_upper, "]")) %>% # Format confidence interval
  select(
    Station_Cluster, classification, variable,
    n_obs, sen_slope, ci, p_value_signif
  ) # Keep reporting columns


# Output: table for Figure 4 (temporal_trends_summary)
if (SAVE_OUTPUTS) {
  writexl::write_xlsx(
    x = trend_summary, # Trend summary table
    path = file.path(TABLE_DIR, paste0("temporal_trends_summary", ".xlsx")
    ) # Descriptive filename
  )
}


# ──────────────────────────────────────────────────────────────────────────────
# 4.4 GENERATE TEMPORAL TREND ANALYSIS FIGURE (MANUSCRIPT FIGURE 4)
# ──────────────────────────────────────────────────────────────────────────────

#' Create comprehensive temporal trend heatmap for decadal change analysis
#'
#' Multi-panel visualization revealing patterns of environmental change across
#' the North Water (NOW) transect from 2005-2023. Each panel shows station×water_mass
#' heatmaps with Sen's slope magnitudes and Mann-Kendall significance levels.
#'
#' Scientific objectives:
#' - Identify coherent spatial patterns of temporal change
#' - Distinguish variables experiencing strongest environmental shifts
#' - Reveal water-mass-specific responses to climate forcing
#' - Document evidence of Arctic Ocean transitions (Atlantification, Pacification)
#'
#' Analytical approach:
#' - Sen's slope: Robust trend estimator resistant to outliers
#' - Mann-Kendall test: Non-parametric significance assessment
#' - Station×water_mass framework: Links trends to oceanographic structure
#' - Color scaling: Red (warming/increasing), Blue (cooling/decreasing)

# Define layout configuration for comprehensive trend analysis
layout_config_trends <- list(
  # Variables ordered by oceanographic significance and interpretability
  variables = c("CT", "SA", "Nitrate", "Phosphate", "Silicate", "Nstar", "fPW"),

  # Strategic positioning for scientific narrative:
  # Row 1: Physical framework (T, S) + strategic spacing
  # Row 2: Complete nutrient suite (N, P, Si, O₂) showing biogeochemical shifts
  # Row 3: Water mass tracer (N*) + visual balance
  positions = c(1, 2, 4, 5, 6, 7, 8),

  # Grid dimensions optimized for trend comparison
  nrow = 3, # Three rows for thematic organization
  ncol = 3 # Four columns accommodate nutrient suite in single row
)

# Generate comprehensive temporal trend analysis figure
# This reveals decade-scale environmental changes across the NOW transect
temporal_trend_heatmap <- create_trend_grid(
  plot_function = create_trend_heatmap, # Function generating station×water_mass heatmaps
  dataset = temporal_trends_processed, # Complete trend dataset with Sen's slopes
  layout_config = layout_config_trends, # Layout configuration defined above
  fill_col = "sen_slope_plot", # Column containing trend magnitudes
  fill_lab = "Sen's slope (units/year)" # Scientific units for legend
)

# Display comprehensive trend analysis
# Expected to reveal coherent patterns of Arctic Ocean transition
temporal_trend_heatmap

# Export publication-ready trend figure with optimal specifications
# Dimensions accommodate multiple heatmaps with individual legends
# Output: Figure 4 (wm_trends)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = temporal_trend_heatmap,
    filename = paste0("wm_trends", FIG_EXT), # Descriptive manuscript filename
    path = FIG_DIR, # Global output directory
    width = 25, # Extra wide format for multi-panel heatmap layout
    height = 10, # Sufficient height for three-row scientific presentation
    dpi = 300 # Publication-quality resolution for journal submission
  )
}
