# ==============================================================================
# Step 2. Figure 1: station map, sampling timeline and depth coverage
# Needs: NOW (step 1).
# ==============================================================================

# Bathymetry along the transect (used in Figure 1C)
NOW_Bathy <- read.csv(BATHY_FILE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: NORTH WATER TRANSECT OVERVIEW AND SAMPLING COVERAGE
# ══════════════════════════════════════════════════════════════════════════════
#
# This section generates a comprehensive overview figure showing the spatial
# and temporal distribution of oceanographic sampling across the NOW transect.
# Three complementary visualizations provide context for subsequent analyses:
# - Geographic map showing station locations
# - Temporal coverage showing sampling history (2005-2023)
# - Bathymetric context with depth distribution of measurements
#
# Output: Multi-panel figure suitable for manuscript Figure 1
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# 1.1 GEOGRAPHIC MAP: NOW STATION LOCATIONS
# ──────────────────────────────────────────────────────────────────────────────

#' Create basemap of North Water polynya region
#'
#' Geographic context map showing station positions across the NOW transect.
#' Covers Baffin Bay to Nares Strait with optimal projection for Arctic regions.
#' Each station cluster is color-coded for identification across all panels.
#'
#' @details Geographic bounds optimized for NOW polynya system:
#' \itemize{
#'   \item Western boundary (-85°W): Captures full Baffin Bay extent
#'   \item Eastern boundary (-65°W): Includes Greenland coastal waters
#'   \item Southern boundary (75°N): Southern edge of polynya influence
#'   \item Northern boundary (77.5°N): Northern extent including Nares Strait
#' }
NOW_map <- basemap(
  limits = c(
    -85, # Western border: Full Baffin Bay coverage
    -65, # Eastern border: Greenland coastal margin
    75, # Southern border: Southern polynya extent
    77.5 # Northern border: Nares Strait region
  ),
  rotate = TRUE # Display longitudes as °W (oceanographic convention)
) +
  # Station positions with cluster-specific coloring
  ggspatial::geom_spatial_point(
    data = NOW,
    aes(
      x = decimalLongitude,
      y = decimalLatitude,
      fill = factor(Station_Cluster) # Cluster ID for consistent coloring across panels
    ),
    shape = 21, # Filled circles with black outline
    size = 5 # Large enough for publication visibility
  ) +
  # Colorblind-friendly station palette
  scale_fill_brewer(
    palette = "Set3", # Pastel colors for geographic clarity
    name = "Station"
  ) +
  # Professional cartographic styling
  theme(
    # Text sizing for publication readability
    axis.text = element_text(size = 17.5, colour = "black"),
    axis.title = element_text(size = 17.5, colour = "black"),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 15),
    strip.text = element_text(size = 15, face = "bold"),

    # Professional map appearance
    panel.background = element_blank(), # Clean background for geographic clarity
    axis.ticks = element_line(linewidth = 1, colour = "black"),
    panel.border = element_rect(linewidth = 1.5, colour = "black"),
    legend.position = "right"
  )

# ──────────────────────────────────────────────────────────────────────────────
# 1.2 TEMPORAL COVERAGE: SAMPLING HISTORY ACROSS TRANSECT
# ──────────────────────────────────────────────────────────────────────────────

#' Temporal sampling distribution plot (Longitude × Time)
#'
#' Shows the evolution of sampling effort across the NOW transect from 2005-2023.
#' Reveals temporal biases, seasonal patterns, and data availability for trend analysis.
#' X-axis shows longitude gradient from Baffin Bay (west) to Nares Strait (east).
sampling_timeline <- ggplot(NOW, aes(x = -decimalLongitude, y = as.Date(eventDate))) +
  # Sampling points colored by station cluster
  geom_point(
    aes(fill = factor(Station_Cluster)),
    shape = 21, # Consistent with map symbols
    size = 5 # Publication-appropriate size
  ) +
  # Consistent color scheme across all panels
  scale_fill_brewer(
    palette = "Set3",
    name = "Station",
    na.value = "grey50" # Handle any missing cluster assignments
  ) +
  # Time axis formatting for multi-year dataset
  scale_y_date(
    date_breaks = "2 years", # Reasonable spacing for 18-year dataset
    date_labels = "%Y" # Year-only labels for clarity
  ) +
  # Longitude axis: reversed to match oceanographic convention (west → east)
  scale_x_reverse(
    breaks = seq(
      round(max(-NOW$decimalLongitude), 1) + 1.5, # Western extent with margin
      round(min(-NOW$decimalLongitude), 1) - 1.5, # Eastern extent with margin
      by = -1 # 1-degree intervals
    )
  ) +
  # Axis labels following oceanographic conventions
  labs(
    x = "Longitude (°W)",
    y = "Year"
  ) +
  # Consistent theme with map styling
  plot_theme +
  theme(
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 2),
    strip.background = element_rect(fill = "grey50"),
    strip.text       = element_text(face = "bold"),
    axis.line        = element_blank() # Clean borders instead of axis lines
  )

# ──────────────────────────────────────────────────────────────────────────────
# 1.3 BATHYMETRIC CONTEXT: DEPTH DISTRIBUTION WITH SEAFLOOR PROFILE
# ──────────────────────────────────────────────────────────────────────────────

#' Bathymetric section with sampling depth distribution
#'
#' Shows the relationship between sampling depths and seafloor bathymetry.
#' Critical for interpreting water mass distributions and benthic influences.
#' Grey ribbon represents seafloor, points show actual measurement depths.
bathymetric_section <- ggplot(NOW, aes(x = -decimalLongitude, y = Depth)) +
  # Sampling depths colored by station cluster
  geom_point(
    aes(fill = factor(Station_Cluster)),
    shape = 21,
    size = 2.5 # Slightly smaller to avoid overcrowding
  ) +
  # Seafloor bathymetry ribbon (grey background)
  geom_ribbon(
    data = NOW_Bathy,
    aes(
      x = -decimalLongitude,
      ymin = Depth, # Seafloor depth (negative values)
      ymax = rep(round(max(Depth), 1), length(Depth)) # Maximum depth for ribbon extent
    ),
    fill = "grey75", # Subtle background color
    inherit.aes = FALSE # Don't inherit point aesthetics
  ) +
  # Consistent station coloring
  scale_fill_brewer(palette = "Set3", name = "Station") +

  # Oceanographic depth convention: surface = 0, increasing downward
  scale_y_reverse() +

  # Longitude axis matching other panels
  scale_x_reverse(
    breaks = seq(
      round(max(-NOW$decimalLongitude), 1) + 1.5,
      round(min(-NOW$decimalLongitude), 1) - 1.5,
      by = -1
    )
  ) +
  # Standard oceanographic depth labeling
  labs(
    x = "Longitude (°W)",
    y = "Depth (m)"
  ) +
  # Consistent professional styling
  plot_theme +
  theme(
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 2),
    strip.background = element_rect(fill = "grey50"),
    strip.text       = element_text(face = "bold"),
    axis.line        = element_blank()
  )

# ──────────────────────────────────────────────────────────────────────────────
# 1.4 FIGURE COMPOSITION: MULTI-PANEL LAYOUT ASSEMBLY
# ──────────────────────────────────────────────────────────────────────────────


#' Remove individual legends for clean multi-panel layout
#'
#' Legends removed from individual panels to avoid redundancy.
#' Final figure uses unified legend or summary table in bottom-right panel.
panel_A <- NOW_map + theme(legend.position = "none")
panel_B <- sampling_timeline + theme(legend.position = "none")
panel_C <- bathymetric_section + theme(legend.position = "none")

#' Assemble publication-ready multi-panel overview figure
#'
#' Creates Figure 1 for manuscript: comprehensive NOW transect overview.
#' Layout optimized for two-column journal format with clear panel labeling.
#'
#' @details Panel arrangement:
#' \itemize{
#'   \item Panel A (top-left): Geographic map showing station locations
#'   \item Panel B (top-right): Temporal coverage (longitude × time)
#'   \item Panel C (bottom-left): Bathymetric section with sampling depths
#'   \item Panel D (bottom-right): Reserved for legend or summary table
#' }
NOW_overview <- ggpubr::ggarrange(
  panel_A, panel_B, panel_C, # Three main visualization panels
  # get_legend,
  labels = LETTERS, # Standard scientific panel labeling (A, B, C)
  nrow = 2, # Two-row layout for journal format
  ncol = 2, # Two-column layout
  widths = c(1, 1), # Equal width panels
  heights = c(1, 1), # Equal height panels
  align = "v" # Vertical alignment for professional appearance
)

# Display assembled figure for review
NOW_overview

#' Export high-resolution figure for manuscript submission
#'
#' Saves publication-ready figure with optimal dimensions and resolution.
#' Dimensions chosen for two-column journal format with clear readability.
# Output: Figure 1 (NOW_overview)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = NOW_overview,
    filename = paste0("NOW_overview", FIG_EXT), # Uses global file format setting
    path = FIG_DIR, # Uses global output directory
    width = 15, # Width optimized for two-column format
    height = 7.5, # Height maintaining good aspect ratio
    dpi = 300 # Publication-quality resolution
  )
}
