# ==============================================================================
# Step 4. Figure 3 (properties by station and water mass) and Figure S4 (depths)
# Needs: NOW (step 1). Creates wm_stat, also used in step 8.
# ==============================================================================

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: VERTICAL STRUCTURE AND PROPERTY DISTRIBUTIONS
# ══════════════════════════════════════════════════════════════════════════════
#
# This section analyzes the vertical structure of physical and biogeochemical
# properties across the NOW transect. Examines how temperature, salinity,
# nutrients, and derived tracers vary by station and water mass classification.
#
# Key analyses:
# - Cross-transect gradients in water mass properties
# - Depth distribution of classified water masses
# - Statistical summary of property ranges within each water mass
#
# Output: Multi-panel Figure 3 showing vertical property structure
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# 3.1 DATA PREPARATION AND STATISTICAL AGGREGATION
# ──────────────────────────────────────────────────────────────────────────────

#' Aggregate oceanographic properties by station and water mass classification
#'
#' Computes comprehensive statistical summaries for all measured variables
#' within each station × water mass combination. Excludes mixed waters to
#' focus on well-defined water mass properties.
#'
#' @details Statistical measures include:
#' \itemize{
#'   \item Sample size (n): Number of observations per group
#'   \item Central tendency: Median (robust to outliers)
#'   \item Variability: Q1, Q3 for interquartile range
#'   \item Extremes: Min, max for full data range
#' }
#'
#' @note Median and IQR chosen over mean and SD due to:
#' - Non-normal distributions common in oceanographic data
#' - Robustness to outliers from sensor drift or mixing events
#' - Better representation of water mass "core" properties
wm_stat <- NOW %>%
  filter(!classification %in% "Mixed") %>% # Exclude mixed/transitional waters
  group_by(Station_Cluster, classification) %>% # Group by station and water mass
  rstatix::get_summary_stats(any_of(var_levels), type = "full") %>% # Full statistical summary
  mutate(
    variable = factor(variable, levels = var_levels), # Maintain canonical variable order
    Var.plot = var_labels[as.character(variable)] # Apply readable plot labels
  ) %>%
  left_join(
    .,
    NOW %>% group_by(Station_Cluster) %>% summarise(lon_med = median(decimalLongitude, na.rm = TRUE), .groups = "drop")
  )

# EXPORT — WATER MASS SUMMARY STATISTICS (Excel)
#' Summary table of water-mass properties per station cluster
#'
#' Numeric values rounded to 2 decimals; central tendency and dispersion
#' formatted as "mean ± sd" and "median [q1 – q3]".
# ── Summary table (unchanged) ────────────────────────────────────────────────
wm_summary <- wm_stat %>%
  mutate(
    median_iq = paste0(median, " [", q1, " – ", q3, "]"),
    iq = paste0(" [", q1, " – ", q3, "]"),
    range_min_max     = paste0("[", min, " – ", max, "]")
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
  select(
    Station_Cluster, classification, variable,
    n, median, iqr, median_iq,iq, range_min_max
  ) %>%
  arrange(variable, Station_Cluster, classification)

# ── One data frame per parameter ─────────────────────────────────────────────
wm_summary_list <- wm_summary %>%
  group_by(variable) %>%
  group_split() %>% # One tibble per variable
  set_names(map_chr(., ~ as.character(unique(.x$variable)))) %>% # Sheet name = variable
  map(~ select(.x, -variable)) # Drop redundant column

# ── Sheet 2: global statistics per water mass (all stations pooled) ──────────
wm_summary_global <- NOW %>%
  filter(!classification %in% "Mixed") %>% # Same exclusion as wm_stat
  group_by(classification) %>% # Pool all station clusters
  rstatix::get_summary_stats(any_of(var_levels), type = "full") %>%
  mutate(
    variable = factor(variable, levels = var_levels),
    Var.plot = var_labels[as.character(variable)]
  ) %>%
  ungroup() %>%
  mutate(
    median_iq = paste0(median, " [", q1, " – ", q3, "]"),
    iq = paste0(" [", q1, " – ", q3, "]"),
    range_min_max     = paste0("[", min, " – ", max, "]")
  ) %>%
  select(
    classification, variable,
    n, median, iqr, median_iq,iq, range_min_max
  ) %>%
  arrange(variable, classification)

# ── Optional: add the global-by-water-mass sheet first ───────────────────────
sheets <- c(list("Global_by_watermass" = wm_summary_global), wm_summary_list)

# ── Multi-sheet export ───────────────────────────────────────────────────────
# Output: table for Figure 3 and the Results text (wm_summary_stats)
if (SAVE_OUTPUTS) {
  writexl::write_xlsx(
    x    = sheets,
    path = file.path(TABLE_DIR, "wm_summary_stats.xlsx")
  )
}

# Station <-> median longitude lookup table
station_axis <- NOW %>%
  filter(!classification %in% "Mixed") %>% # Focus on classified observations
  group_by(Station_Cluster, classification) %>% # Group by station and water mass
  get_summary_stats(Depth, type = "full") %>% # Full depth statistics
  left_join(
    .,
    NOW %>% group_by(Station_Cluster) %>% summarise(lon_med = median(decimalLongitude, na.rm = TRUE), .groups = "drop")
  ) %>%
  distinct(Station_Cluster, lon_med) %>%
  arrange(lon_med)


# ──────────────────────────────────────────────────────────────────────────────
# 3.3 GENERATE VERTICAL STRUCTURE ANALYSIS FIGURE (MANUSCRIPT FIGURE 3)
# ──────────────────────────────────────────────────────────────────────────────

#' Create comprehensive vertical structure figure for NOW transect analysis
#'
#' Multi-panel visualization revealing how physical and biogeochemical properties
#' vary across the North Water (NOW) transect within each classified water mass.
#'
#' Scientific objectives:
#' - Document cross-transect gradients in water mass properties
#' - Validate consistency of water mass classification across stations
#' - Identify biogeochemical signatures distinguishing water masses
#' - Reveal spatial patterns in nutrient distributions and water mass provenance
#'
#' Figure design rationale:
#' - Physical properties (T, S) establish water mass framework
#' - Nutrients (NO₃, PO₄, SiO₄) reveal biogeochemical gradients
#' - N* tracer indicates Pacific vs Atlantic water mass influence
#' - 3×3 grid provides balanced layout with strategic spacing

# Define layout configuration for optimal scientific presentation
layout_config <- list(
  # Variables ordered by oceanographic importance and logical grouping
  variables = c(
    "SA", "CT",
    "Nitrate", "Phosphate", "Silicate",
    # "NP","SiN","SiP",
    "Nstar", "fPW"
  ),

  # Positions create thematic grouping:
  # Row 1: Physical properties (1,2) + blank (3)
  # Row 2: Primary nutrients (4,5,6)
  # Row 3: Primary nutrients (7,8,9)
  # Row 4: Derived tracer (10,11) + blanks (12)
  positions = c(
    1, 2,
    4, 5, 6,
    7, 8
  ),

  # Grid dimensions optimized for manuscript format
  nrow = 3, # Three rows for thematic organization
  ncol = 3 # Three columns for balanced appearance
)

# Generate comprehensive water mass vertical structure figure
# Uses plot_linerange to show median ± IQR for each water mass at each station
wm_vertical_structure <- make_grid(
  plot_function = plot_linerange, # Function generating individual property panels
  dataset = wm_stat, # Statistical summary of water mass properties
  layout_config = layout_config # Layout configuration defined above
)

# Display the assembled multi-panel figure
# This reveals cross-transect patterns in water mass properties and
# validates the consistency of our water mass classification scheme
wm_vertical_structure

# Export publication-ready figure with optimal specifications
# Uncomment when ready for manuscript submission
# Output: Figure 3 (wm_vertical_structure)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = wm_vertical_structure,
    filename = paste0("wm_vertical_structure", FIG_EXT), # Descriptive filename for manuscript
    path = FIG_DIR, # Global output directory
    width = 20, # Wide format accommodates multi-panel layout and legend
    height = 10, # Sufficient height for three-row scientific presentation
    dpi = 300 # Publication-quality resolution for journal submission
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 3.4 WATER MASS DEPTH DISTRIBUTION ANALYSIS
# ──────────────────────────────────────────────────────────────────────────────

#' Analyze depth distribution of classified water masses
#'
#' Examines the vertical positioning of water masses across the NOW transect.
#' Critical for validating oceanographic understanding of water column
#' stratification and identifying potential misclassifications.
#'
#' @details Expected depth patterns:
#' \itemize{
#'   \item PMW (Pacific Mode Water): Surface to ~100m
#'   \item UHW (Upper Halocline Water): ~100-300m
#'   \item BBPW (Baffin Bay Polar Water): ~200-500m
#'   \item SPMW (Subpolar Mode Water): >400m
#'   \item CBAW (Canada Basin Atlantic Water): >500m (deepest)
#' }

# ── Station-level statistics (with median longitude for ordering) ────────────
wm_depth_stats <- NOW %>%
  filter(!classification %in% "Mixed") %>%
  group_by(Station_Cluster, classification) %>%
  get_summary_stats(Depth, type = "full") %>%
  ungroup() %>%
  left_join(
    NOW %>%
      group_by(Station_Cluster) %>%
      summarise(lon_med = median(decimalLongitude, na.rm = TRUE), .groups = "drop"),
    by = "Station_Cluster"
  )


# ── Sheet 1: global statistics per water mass (all stations pooled) ──────────
wm_depth_global <- NOW %>%
  filter(!classification %in% "Mixed") %>%
  group_by(classification) %>%
  get_summary_stats(Depth, type = "full") %>%
  ungroup() %>%
  fmt_depth() %>%
  select(classification, n, median, iqr, median_iq, range) %>%
  arrange(classification)

# ── Sheet 2: detail by station cluster × water mass ──────────────────────────
wm_depth_detail <- wm_depth_stats %>%
  fmt_depth() %>%
  arrange(lon_med, Station_Cluster, classification) %>%
  select(Station_Cluster, classification, n, median_iq, range)

# ── Export ───────────────────────────────────────────────────────────────────
# Output: table for Figure S4 (wm_depth_stats)
if (SAVE_OUTPUTS) {
  writexl::write_xlsx(
    x = list(
      "Global_by_watermass" = wm_depth_global,
      "By_station"          = wm_depth_detail
    ),
    path = file.path(TABLE_DIR, "wm_depth_stats.xlsx")
  )
}

# Station <-> median longitude lookup table
station_axis <- wm_depth_stats %>%
  distinct(Station_Cluster, lon_med) %>%
  arrange(lon_med)

# Create water mass depth distribution plot
wm_depth_plot <- ggplot(wm_depth_stats) +
  # Depth range as vertical line segments (IQR)
  geom_linerange(
    aes(
      -lon_med, median, # X: longitude, Y: median depth
      ymin = q1, ymax = q3, # Range: depth IQR
      colour = classification # Color by water mass
    ),
    # position  = position_dodge2(width = 0.25, preserve = "single"),
    linewidth = 1.2
  ) +

  # Median depths as filled points
  geom_point(
    aes(
      -lon_med, median,
      fill = classification,
      shape = classification
    ),
    # position = position_dodge2(width = 0.25, preserve = "single"),
    size = 3.5
  ) +

  # Consistent water mass aesthetics
  scale_fill_manual(values = wm_palette, name = "Water Mass") +
  scale_color_manual(values = wm_palette, name = "Water Mass") +
  scale_shape_manual(
    name = "Water Mass",
    values = c(21, 22, 23, 24, 25) # Water mass-specific shapes
  ) +
  scale_x_reverse(
    breaks = seq(
      round(max(-NOW$decimalLongitude), 1) + 1.5,
      round(min(-NOW$decimalLongitude), 1) - 1.5,
      by = -1
    )
  ) +

  # Inverted y-axis following oceanographic convention (depth increases downward)
  scale_y_reverse(expand = expansion(mult = c(0.25, 0.25))) +

  # Stacked x axis (station, then longitude), titles on the right
  guides(x = compose_stack(
    guide_axis_base(
      key = key_manual(
        aesthetic = -station_axis$lon_med,
        label     = station_axis$Station_Cluster
      ),
      theme = theme(axis.line.x = element_blank())
    ),
    guide_axis_base(
      theme = theme(axis.line.x = element_line(linewidth = 0.75))
    ),
    side.titles = c("Station", "Longitude (°W)")
  )) +

  # Axis labels (y only; x handled by the guides)
  labs(
    x = NULL,
    y = "Depth (m)"
  ) +

  # Enhanced theme for standalone figure
  plot_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 2), # Prominent border
    strip.background = element_rect(fill = "grey50"), # Grey strip background
    strip.text = element_text(face = "bold"), # Bold strip text
    plot.margin = margin_auto(3, unit = "cm"),
    axis.line.x = element_line(color = "black", linewidth = 0.6),
    axis.line.y = element_blank()
  )

# Display water mass depth structure
wm_depth_plot

# Export depth structure figure
# Output: Figure S4 (wm_depth)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = wm_depth_plot,
    filename = paste0("wm_depth", FIG_EXT), # Supplementary figure
    path = FIG_DIR, # Global output directory
    width = 15, # Standard width for single-panel
    height = 7.5, # Appropriate height for depth range
    dpi = 300 # Publication-quality resolution
  )
}
