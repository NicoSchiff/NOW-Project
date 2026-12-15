# ==============================================================================
# Step 3. Figure 2 (Theta-SA and sigma0-spicity) and Figure S3 (distances)
# Needs: NOW and wm_ref (step 1).
# ==============================================================================

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: WATER MASS DIAGNOSTICS AND CLASSIFICATION VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
#
# This section generates diagnostic plots for water mass identification and
# classification validation in the North Water (NOW) polynya system.
# Combines traditional T-S analysis with modern σ₀-spicity methodology
# following Huang et al. (2024) for robust Arctic water mass classification.
#
# Output: Multi-panel Figure 2 showing water mass diagnostic plots
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# 2.1 TEMPERATURE-SALINITY DIAGRAM WITH ISOPYCNAL ANALYSIS
# ──────────────────────────────────────────────────────────────────────────────

#' Classical T-S diagram for water mass identification (Figure 2A)
#'
#' Traditional oceanographic approach using Temperature-Salinity relationships
#' with overlaid potential density (σ₀) contours for water mass characterization.
#' Depth-coded observations reveal vertical water column structure and mixing.
#'
#' @details Key diagnostic features:
#' \itemize{
#'   \item Isopycnal contours: Calculated using gsw package for accuracy
#'   \item Water mass endmembers: Literature values from Burger et al. (2023)
#'   \item Depth gradient: Ocean.deep color scale following conventions
#'   \item Reference coordinates: Median transect position for density calculations
#' }
#'
#' @note Arctic waters often exhibit complex T-S relationships due to:
#' - Sea ice formation/melting processes
#' - Strong haloclines from freshwater inputs
#' - Winter convection and summer stratification
TS_plot <- ggplot(NOW, aes(x = SA, y = CT, fill = Depth)) +
  # Main data points with depth gradient coloring
  geom_point(
    shape = 21, # Filled circles with outline
    size = 3.5, # Publication-appropriate size
    alpha = 0.75, # Slight transparency for overlapping points
    color = "grey25", # Dark outline for contrast
    stroke = 1 # Outline thickness
  ) +

  # Potential density isopycnal contours using accurate seawater calculations
  ggoce::geom_isopycnal(
    salinity_type    = "absolute", # Absolute Salinity (PSU)
    temperature_type = "conservative", # CT (not potential)
    ref_longitude    = median(NOW$decimalLongitude), # Reference longitude for calculations
    ref_latitude     = median(NOW$decimalLatitude), # Reference latitude for calculations
    trim_freezing    = FALSE # Include sub-freezing Arctic waters
  ) +

  # Water mass endmember positions from literature
  geom_point(
    data = wm_ref %>% filter(!watermass %in% "CBAW"),
    aes(x = SA, y = CT, shape = watermass),
    size = 5, # Prominent endmember symbols
    fill = "white", # White fill for visibility
    color = "black", # Black outline for contrast
    stroke = 1.2, # Thick outline for emphasis
    inherit.aes = FALSE # Don't inherit depth coloring
  ) +

  # Depth-based color scale using oceanographic conventions
  scale_fill_gradientn(
    colours = rev(ocean.deep(100)), # Deep ocean color palette (reversed)
    name = "Depth (m)" # Clear legend title
  ) +

  # Water mass endmember symbols
  scale_shape_manual(
    values = c(22, 23, 24, 25, 21), # Distinct geometric shapes
    name = "Water Mass Endmember"
  ) +

  # Axis labels following oceanographic conventions
  labs(
    x = expression(S[A] ~ "(g" ~ kg^-1 * ")"),
    y = expression(Theta ~ "(°C)")
  ) +

  # Legend customization for publication clarity
  guides(
    shape = guide_legend(
      override.aes = list(size = 4), # Smaller shapes in legend for space
      title = "Water Mass" # Concise legend title
    )
  ) +

  # Consistent theme across diagnostic plots
  plot_theme

# Display T-S diagnostic plot for review
TS_plot

# ──────────────────────────────────────────────────────────────────────────────
# 2.2 SIGMA-ZERO SPICITY CLASSIFICATION DIAGRAM
# ──────────────────────────────────────────────────────────────────────────────

#' σ₀-π₀ water mass classification plot (Figure 2B)
#'
#' Advanced water mass classification using σ₀-spicity methodology from
#' Huang et al. (2024). More robust than T-S analysis for Arctic systems
#' with complex mixing and strong stratification.
#'
#' @details Methodological advantages:
#' \itemize{
#'   \item σ₀-π₀ space: More conservative than T-S for mixing analysis
#'   \item Distance-based classification: Quantitative assignment to endmembers
#'   \item Arctic-specific: Optimized for polar water mass identification
#'   \item Mixing validation: Distance gradients show classification confidence
#' }
#'
#' @note Spicity (π₀) represents thermohaline variability orthogonal to density,
#' providing enhanced resolution of water mass mixing processes.

# Initialize base plot for multi-layer construction
spicity_base <- ggplot()

# Add each classified water mass with distance-based color gradients
for (mass_type in names(wm_palette)) {
  # Extract observations classified as current water mass
  mass_subset <- subset(NOW, classification == mass_type)

  # Add layer with independent color scale for each water mass
  spicity_base <- spicity_base +
    ggnewscale::new_scale_fill() + # Enable multiple fill scales
    geom_point(
      data = mass_subset,
      aes(x = sigma0, y = spicity, fill = distance), # Distance to nearest endmember
      size = 3.5, # Consistent point size
      shape = 21, # Filled circles
      color = "black", # Black outlines for contrast
      stroke = 1 # Outline thickness
    ) +
    # Distance-based color gradient from water mass color to white
    scale_fill_binned(
      low = wm_palette[mass_type], # Water mass-specific base color
      high = "white", # White for maximum distance
      limits = c(0, 0.6), # Standardized distance range
      name = paste(mass_type, "dist."), # Water mass-specific legend
      na.value = "grey50", # Grey for missing distances
      guide = guide_coloursteps(
        direction = "horizontal", # Horizontal color bars
        title.position = "top", # Title above color bar
        title.hjust = 0.5, # Center title
        barwidth = unit(3, "cm"), # Standard bar width
        barheight = unit(0.5, "cm") # Compact bar height
      )
    )
}

# Complete spicity plot with endmembers and mixed waters
spicity_plot <- spicity_base +
  # Add literature water mass endmember positions
  geom_point(
    data = wm_ref %>% filter(!watermass %in% "CBAW"),
    aes(x = sigma0, y = spicity, shape = watermass),
    size = 5, # Prominent endmember symbols
    stroke = 1.5, # Thick outlines
    color = "black", # Black outlines
    fill = "white", # White fill for visibility
    inherit.aes = FALSE # Independent aesthetics
  ) +

  # Add mixed/unclassified waters
  geom_point(
    data = subset(NOW, classification == "Mixed"),
    aes(x = sigma0, y = spicity),
    size = 3.5, # Standard point size
    shape = 21, # Filled circles
    fill = "grey", # Grey for mixed waters
    color = "black", # Black outlines
    stroke = 1, # Standard outline
    inherit.aes = FALSE # Independent aesthetics
  ) +

  # Endmember symbol mapping
  scale_shape_manual(
    values = c(22, 23, 24, 25, 21), # Distinct geometric shapes
    name = "Water Mass Endmember"
  ) +

  # Remove endmember legend (shown in Panel A)
  guides(shape = "none") +

  # Axis labels with proper scientific notation
  labs(
    x = expression("Potential Density" ~ sigma[0] ~ "(kg" ~ m^-3 * ")"), # σ₀ with proper subscript
    y = expression("Potential Spicity" ~ pi[0] ~ "(kg" ~ m^-3 * ")") # π₀ with proper subscript (label corrected)
  ) +

  # Consistent theme with adjusted legend sizing
  plot_theme +
  theme(
    legend.text = element_text(size = 7.5), # Smaller text for multiple legends
    legend.title = element_text(size = 10) # Proportional title size
  )

# Display spicity diagnostic plot for review
print(spicity_plot)

# ──────────────────────────────────────────────────────────────────────────────
# 2.3 COMBINED WATER MASS DIAGNOSTIC FIGURE ASSEMBLY
# ──────────────────────────────────────────────────────────────────────────────

#' Assemble comprehensive water mass diagnostic figure (Figure 2)
#'
#' Combined T-S and σ₀-π₀ analysis providing complementary perspectives on
#' water mass structure in the NOW polynya system. Panel A shows classical
#' approach, Panel B shows modern classification methodology.
#'
#' @details Publication layout:
#' \itemize{
#'   \item Panel A: T-S diagram with isopycnals and endmembers
#'   \item Panel B: σ₀-π₀ classification with distance validation
#'   \item Horizontal layout: Optimal for two-column journal format
#'   \item Consistent scaling: Aligned axes for visual comparison
#' }
wm_plot <- ggpubr::ggarrange(
  TS_plot, # Panel A: Classical T-S analysis
  spicity_plot, # Panel B: Modern σ₀-π₀ classification
  nrow = 1, # Single row layout
  align = "hv", # Horizontal and vertical alignment
  labels = LETTERS # Standard panel labeling (A, B)
)

# Display combined diagnostic figure

# Export publication-ready combined figure
# Output: Figure 2 (wm_plot)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = wm_plot,
    filename = paste0("wm_plot", FIG_EXT), # Descriptive filename
    path = FIG_DIR, # Global output directory
    width = 22.5, # Wide format for side-by-side panels
    height = 7.5, # Appropriate height for detail
    dpi = 300 # Publication-quality resolution
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 2.4 CLASSIFICATION VALIDATION: DISTANCE DISTRIBUTION ANALYSIS
# ──────────────────────────────────────────────────────────────────────────────

#' Validate water mass classification through distance distribution analysis
#'
#' Examines the distribution of σ₀-π₀ distances from observations to nearest
#' water mass endmembers. Small distances indicate confident classification;
#' large distances suggest mixed waters or classification uncertainty.
#'
#' @details Validation metrics:
#' \itemize{
#'   \item Distance distribution: Histogram showing classification confidence
#'   \item Sample sizes: Number of observations per water mass
#'   \item Median distances: Central tendency of classification quality
#'   \item Faceted display: Individual assessment for each water mass
#' }

# Calculate comprehensive statistics for each classified water mass
wm_dist_stats <- NOW %>%
  filter(!classification %in% "Mixed") %>% # Exclude mixed waters from validation
  group_by(classification) %>% # Group by water mass type
  rstatix::get_summary_stats(distance, type = "full") %>% # Full statistical summary
  mutate(
    # Create annotation labels with key metrics
    stats_label = paste0("n = ", n, "; median = ", round(median, 3)) # Sample size and median distance
  )


# EXPORT — WATER MASS CLASSIFICATION DISTANCE STATISTICS (Excel)
#' Summary table of classification distances per water mass
#'
#' Distance to the end-member reference used for water mass validation.
#' Values rounded to 3 decimals (consistent with the plot annotation).
wm_dist_summary <-
  NOW %>%
  group_by(classification) %>% # Group by water mass type
  rstatix::get_summary_stats(distance, show = c("n", "median", "iqr")) %>% # Keep reporting columns
  arrange(factor(classification, levels = Water_order)) # Canonical water mass order


# ── Single-table export ──────────────────────────────────────────────────────
# Output: table for Figure S3 (wm_distance_stats)
if (SAVE_OUTPUTS) {
  writexl::write_xlsx(
    x = wm_dist_summary, # Distance summary table
    path = file.path(TABLE_DIR, paste0("wm_distance_stats", ".xlsx")
    ) # Descriptive filename
  )
}

# Create faceted validation plot
wm_dist_plot <- ggplot(
  data = NOW %>%
    filter(!classification %in% "Mixed"), # Focus on classified observations
  aes(x = distance, fill = classification)
) +
  # Distance distribution histograms
  geom_histogram(
    color = "white", # White bin outlines for clarity
    alpha = 0.8, # Slight transparency
    bins = 20 # Reasonable bin count for detail
  ) +

  # Separate panel for each water mass
  ggh4x::facet_wrap2(~classification, axes = "all", strip = strip_vanilla(clip = "on")) +

  # Water mass-specific coloring consistent with diagnostic plots
  scale_fill_manual(values = wm_palette) +

  # Add statistical annotations to each panel
  geom_text(
    data = wm_dist_stats,
    aes(x = Inf, y = Inf, label = stats_label),
    inherit.aes = FALSE, # Independent positioning
    hjust = 1.1, # Right-justified
    vjust = 1.5, # Top-positioned
    size = 5, # Readable annotation size
    fontface = "bold" # Emphasis for key statistics
  ) +

  # Clear axis labels for interpretation
  labs(
    x = "Distance to Closest Water Mass Endmember", # Descriptive x-axis
    y = "Count", # Clear y-axis meaning
    fill = "Water Mass" # Legend title
  ) +

  # Professional theme with facet customization
  plot_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
    axis.line = element_blank(),
    strip.background = element_rect(fill = "grey50", linewidth = 2), # Prominent facet headers
    strip.text = element_text(face = "bold"), # Bold water mass names
    legend.position = "none" # Remove redundant legend
  )

# Display validation plot for review
wm_dist_plot

# Export classification validation figure
# Output: Figure S3 (wm_dist)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = wm_dist_plot,
    filename = paste0("wm_dist", FIG_EXT), # Supplementary figure
    path = FIG_DIR, # Global output directory
    width = 15, # Wide format for multiple facets
    height = 7.5, # Standard height
    dpi = 300 # Publication-quality resolution
  )
}
