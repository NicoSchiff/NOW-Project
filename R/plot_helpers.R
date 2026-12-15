# ==============================================================================
# Plotting helpers used by several figures
# plot_linerange(), make_grid(), fmt_depth(), create_trend_heatmap(),
# create_trend_grid(), my_cor_panel(), scatter_panel()
# ==============================================================================

# ──────────────────────────────────────────────────────────────────────────────
# 3.2 VISUALIZATION FUNCTIONS FOR VERTICAL STRUCTURE ANALYSIS
# ──────────────────────────────────────────────────────────────────────────────

#' Create median ± IQR plots for oceanographic properties
#'
#' Generates publication-quality plots showing property distributions across
#' the NOW transect. Each water mass is color-coded and shape-coded for
#' clear identification. Uses robust statistics (median, IQR) appropriate
#' for oceanographic datasets with potential outliers.
#'
#' @param data Filtered dataset for single variable
#' @param variable Character string of variable name (for internal consistency)
#' @return ggplot2 object with station-by-station property comparison
#'
#' @details Design principles:
#' \itemize{
#'   \item Line ranges: Show IQR (25th-75th percentile) as measure of variability
#'   \item Point symbols: Show median values with water mass-specific shapes
#'   \item Position dodge: Separate overlapping water masses at same station
#'   \item Consistent coloring: Matches water mass diagnostic plots
#' }
plot_linerange <- function(data, show_lon_axis = FALSE) {
  station_axis <- data |>
    dplyr::distinct(Station_Cluster, lon_med) |>
    dplyr::arrange(lon_med) # west (most negative) → east

  p <- ggplot(data) +
    geom_linerange(
      aes(lon_med, median, # longitude kept negative
        ymin = q1, ymax = q3,
        colour = classification
      ),
      position = position_dodge2(width = 0.25, preserve = "single"),
      linewidth = 1.2
    ) +
    geom_point(
      aes(lon_med, median,
        shape = classification,
        fill  = classification
      ),
      position = position_dodge2(width = 0.25, preserve = "single"),
      size = 3.5
    ) +
    scale_fill_manual(values = wm_palette, name = "Water Mass") +
    scale_color_manual(values = wm_palette, name = "Water Mass") +
    scale_shape_manual(name = "Water Mass", values = c(21, 22, 23, 24, 25)) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
    labs(
      x = NULL,
      y = var_labels[[as.character(data$variable[1])]]
    ) +
    theme_classic(base_size = 15) +
    theme(
      axis.text = element_text(colour = "black"), # Black text for better contrast
      axis.ticks.x.top = element_blank(), # Remove top axis ticks
      axis.line.x.top = element_blank(), # Remove top axis line
      panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
      axis.line = element_blank(),
      strip.background = element_rect(fill = "grey50", linewidth = 2), # Prominent facet headers
      strip.text = element_text(face = "bold"), # Bold water mass names
      legend.position = "none" # Remove redundant legend
    )

  if (show_lon_axis) {
    # Breaks consistent with the other figures
    lon_breaks <- seq(
      floor(min(NOW$decimalLongitude)) - 1.5, # ex. -79
      ceiling(max(NOW$decimalLongitude)) + 1.5, # ex. -71
      by = 1
    )

    p <- p +
      scale_x_continuous(
        breaks = lon_breaks,
        labels = function(x) abs(round(x, 0)) # show |lon|: 78, 76, ...
      ) +
      guides(x = compose_stack(
        guide_axis_base(
          key = key_manual(
            aesthetic = station_axis$lon_med, # longitude kept negative
            label     = station_axis$Station_Cluster
          ),
          theme = theme(
            axis.line.x = element_blank(),
            axis.text.x = element_text(size = 15, colour = "black", angle = 45, hjust = 1)
          )
        ),
        guide_axis_base(
          theme = theme(
            axis.line.x = element_line(linewidth = 0.75),
            axis.text.x = element_text(size = 15, colour = "black")
          )
        ),
        side.titles = c("Station", "Longitude (°W)")
      )) +
      theme_classic(base_size = 15) +
      theme(
        axis.text = element_text(colour = "black"), # Black text for better contrast
        axis.ticks.x.top = element_blank(), # Remove top axis ticks
        axis.line.x.top = element_blank(), # Remove top axis line
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
        axis.line = element_blank(),
        strip.background = element_rect(fill = "grey50", linewidth = 2), # Prominent facet headers
        strip.text = element_text(face = "bold"), # Bold water mass names
        legend.position = "none", # Remove redundant legend
        plot.margin = margin(t = 5, r = 10, b = 5, l = 35, unit = "pt")
      )
  } else {
    p <- p +
      scale_x_continuous(
        breaks = station_axis$lon_med, # longitude kept negative
        labels = station_axis$Station_Cluster
      ) +
      labs(x = NULL) +
      theme_classic(base_size = 15) +
      theme(
        axis.text.x = element_text(size = 15, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 15, colour = "black"), # Black text for better contrast
        axis.ticks.x.top = element_blank(), # Remove top axis ticks
        axis.line.x.top = element_blank(), # Remove top axis line
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
        axis.line = element_blank(),
        strip.background = element_rect(fill = "grey50", linewidth = 2), # Prominent facet headers
        strip.text = element_text(face = "bold"), # Bold water mass names
        legend.position = "none" # Remove redundant legend
      )
  }

  p
}

#' Assemble multi-panel figure grid with shared legend for water mass analysis
#'
#' Creates comprehensive figure showing all oceanographic properties
#' in organized grid layout. Optimized for manuscript Figure 3 with
#' professional spacing and labeling to reveal cross-transect variability
#' within classified water masses.
#'
#' @param plot_function Function to generate individual property panels
#' @param dataset Statistical summary dataset containing water mass properties
#' @param layout_config List containing variables, positions, and grid dimensions
#' @return Combined ggplot2 object with multiple panels and shared legend
#'
#' @details Grid organization optimized for oceanographic manuscript:
#' \itemize{
#'   \item Row 1: Physical properties (CT, SA) + strategic blanks
#'   \item Row 2: Primary nutrients (Nitrate, Phosphate, Silicate) revealing biogeochemical gradients
#'   \item Row 3: Derived tracers (N*) indicating water mass provenance + balanced layout
#'   \item Right side: Shared legend showing water mass classifications
#'   \item Panel labels: Sequential lettering (A-F) for manuscript referencing
#' }
#'
#' @examples
#' # Define layout for 6 variables in 3×3 grid
#' layout_config <- list(
#'   variables = c("CT", "SA", "Nitrate", "Phosphate", "Silicate", "Nstar"),
#'   positions = c(1, 2, 4, 5, 6, 7),
#'   nrow = 3, ncol = 3
#' )
#' grid <- make_grid(plot_linerange, wm_stat, layout_config)
#'
make_grid <- function(plot_function, dataset, layout_config) {
  blank_plot <- ggplot() +
    theme_void()

  variables <- layout_config$variables
  positions <- layout_config$positions
  nrow <- layout_config$nrow
  ncol <- layout_config$ncol

  total_slots <- nrow * ncol
  plots_list <- rep(list(blank_plot), total_slots)
  labels <- rep("", total_slots)

  # Identify bottom panels per column: for each column, find the LAST
  # occupied position (highest row index among filled slots)
  col_of <- function(p) ((p - 1) %% ncol) + 1
  row_of <- function(p) ((p - 1) %/% ncol) + 1

  occupied <- positions
  bottom_pos <- sapply(1:ncol, function(cc) {
    in_col <- occupied[col_of(occupied) == cc]
    if (length(in_col) == 0) NA_integer_ else in_col[which.max(row_of(in_col))]
  })
  bottom_pos <- bottom_pos[!is.na(bottom_pos)]

  for (i in seq_along(variables)) {
    pos <- positions[i]
    if (!is.na(pos) && pos <= total_slots) {
      plots_list[[pos]] <- plot_function(
        filter(dataset, variable == variables[i]),
        show_lon_axis = pos %in% bottom_pos
      )
      labels[pos] <- LETTERS[i]
    }
  }

  do.call(ggarrange, c(
    plots_list,
    list(
      labels        = labels,
      nrow          = nrow,
      ncol          = ncol,
      align         = "hv",
      common.legend = TRUE,
      legend        = "right"
    )
  ))
}
# ── Formatting helper (no mean / SD) ─────────────────────────────────────────
fmt_depth <- function(df) {
  df %>%
    mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
    mutate(
      median_iq = paste0(median, " [", q1, " – ", q3, "]"),   # Median [IQR]
      range     = paste0("[", min, " – ", max, "]")           # Observed range
    )
}
# ──────────────────────────────────────────────────────────────────────────────
# 4.3 TREND VISUALIZATION FUNCTIONS
# ──────────────────────────────────────────────────────────────────────────────

#' Create heatmap tiles for trend visualization
#'
#' Generates publication-quality heatmap showing trend magnitudes across
#' stations and water masses. Color intensity represents Sen's slope magnitude,
#' while overlaid symbols indicate statistical significance levels.
#'
#' @param data Filtered dataset for single variable
#' @param variable Variable name for internal consistency
#' @param fill_col Column name for heatmap fill values
#' @param fill_lab Legend label for fill scale
#' @return ggplot2 heatmap with significance annotation
#'
#' @details Design principles:
#' \itemize{
#'   \item Diverging color scale: Red (positive) to blue (negative) trends
#'   \item Symmetric limits: Equal emphasis on positive and negative changes
#'   \item Grey masking: Non-significant trends shown as neutral grey
#'   \item Significance overlay: Star symbols indicate confidence levels
#' }
create_trend_heatmap <- function(data, variable = NULL,
                                 fill_col = "sen_slope_plot",
                                 fill_lab = "Sen's slope") {
  # Calculate symmetric color scale limits based on data range
  trend_values <- data[[fill_col]]
  max_absolute_trend <- max(abs(trend_values), na.rm = TRUE)

  # Extract variable-specific legend label
  var_name <- as.character(unique(data$variable))
  legend_label <- var_labels[[var_name]]

  ggplot(data) +
    # Heatmap tiles colored by trend magnitude
    geom_tile(
      aes(
        x = factor(Station_Cluster), # X: Station clusters
        y = factor(classification), # Y: Water mass types
        fill = .data[[fill_col]] # Fill: Trend magnitude
      ),
      color = "white", # White tile borders for clarity
      linewidth = 0.5 # Thin border lines
    ) +

    # Significance symbols overlaid on tiles
    geom_text(
      aes(
        x = factor(Station_Cluster), # X: Match tile positions
        y = factor(classification), # Y: Match tile positions
        label = p_value_signif # Text: Significance symbols
      ),
      size = 7.5, # Large, readable font size
      color = "black", # White text for contrast
      fontface = "bold" # Bold for emphasis
    ) +

    # Water mass ordering (reversed for conventional oceanographic display)
    scale_y_discrete(limits = rev(Water_order)) + # Deep waters at bottom

    # Diverging color scale for trend direction and magnitude
    colorspace::scale_fill_continuous_divergingx(
      palette = "Geyser", # Professional diverging palette
      limits = c(-max_absolute_trend, max_absolute_trend), # Symmetric about zero
      name = fill_lab, # Legend title
      na.value = "grey75" # Non-significant trends in grey
    ) +

    # Axis labels and plot title
    labs(
      x = "Station", # Clear station identification
      y = "Water Mass", # Water mass classification
      title = legend_label # Variable-specific title
    ) +

    # Consistent theme for trend heatmaps
    base_theme
}

#' Assemble multi-panel trend heatmap figure with dynamic layout
#'
#' Creates comprehensive figure showing temporal trends across all measured
#' oceanographic variables in organized grid layout. Optimized for manuscript
#' Figure 4 with professional spacing and consistent labeling that reveals
#' coherent patterns of environmental change across the NOW transect.
#'
#' @param plot_function Function to generate individual trend heatmap panels
#' @param dataset Processed trend dataset containing Sen's slopes and significance
#' @param layout_config List containing variables, positions, and grid dimensions
#' @param fill_col Column name for heatmap coloring (trend magnitude)
#' @param fill_lab Legend label for color scale description
#' @return Combined ggplot2 object with multiple panels and individual legends
#'
#' @details Dynamic grid organization for temporal trend analysis:
#' \itemize{
#'   \item Row 1: Physical properties (CT, SA) establishing framework
#'   \item Row 2: Primary nutrients (Nitrate, Phosphate, Silicate, Oxygen) showing biogeochemical shifts
#'   \item Row 3: Derived tracers (N*) indicating water mass provenance changes
#'   \item Individual legends: Each panel retains scale for cross-variable comparison
#'   \item Flexible positioning: Accommodates different variable sets and layouts
#' }
#'
#' @examples
#' # Standard 7-variable layout for comprehensive trend analysis
#' layout_config <- list(
#'   variables = c("CT", "SA", "Nitrate", "Phosphate", "Silicate", "Oxconc", "Nstar"),
#'   positions = c(1, 2, 5, 6, 7, 8, 9),
#'   nrow = 3, ncol = 4
#' )
#' heatmap <- create_trend_grid(plot_function, trends, layout_config)
#'
create_trend_grid <- function(plot_function, dataset, layout_config,
                              fill_col = "sen_slope_plot",
                              fill_lab = "Sen's slope") {
  # Create blank plot for empty grid positions
  # Essential for maintaining visual balance in multi-panel scientific figures
  blank_plot <- ggplot() +
    theme_void()

  # Extract dynamic layout configuration parameters
  variables <- layout_config$variables # Oceanographic variables for trend analysis
  positions <- layout_config$positions # Strategic grid positions for each variable
  nrow <- layout_config$nrow # Number of rows for thematic organization
  ncol <- layout_config$ncol # Number of columns for balanced layout

  # Initialize grid structure with calculated dimensions
  total_slots <- nrow * ncol
  plots_list <- rep(list(blank_plot), total_slots) # Fill with blanks initially
  labels <- rep("", total_slots) # Empty labels for all positions

  # Generate trend heatmaps for each specified variable
  # Maintains consistent color scaling across panels for comparison
  for (i in 1:length(variables)) {
    pos <- positions[i]

    # Validate position within grid boundaries
    if (!is.na(pos) && pos <= total_slots) {
      # Filter dataset for current variable and generate heatmap
      # Each heatmap shows station×water_mass trends for one variable
      variable_data <- filter(dataset, variable == variables[i])

      plots_list[[pos]] <- plot_function(
        variable_data,
        variable = variables[i], # Pass variable name for plot customization
        fill_col = fill_col, # Column containing trend magnitudes
        fill_lab = fill_lab # Legend label for scientific interpretation
      )

      # Assign sequential panel labels for manuscript referencing
      labels[pos] <- LETTERS[i]
    }
  }

  # Assemble multi-panel trend figure with scientific formatting
  # Individual legends preserved to enable cross-variable trend comparison
  do.call(ggpubr::ggarrange, c(
    plots_list,
    list(
      labels = labels, # Panel labels (A, B, C, etc.) for manuscript
      nrow = nrow, # Grid dimensions from layout configuration
      ncol = ncol,
      align = "hv" # Align both horizontally and vertically
      # Note: Individual legends maintained for trend magnitude comparison
      # Unlike Figure 3, each variable needs its own scale for proper interpretation
    )
  ))
}
# Custom correlation panel with color-coded background and significance stars
my_cor_panel <- function(data, mapping, ...) {
  x <- eval_data_col(data, mapping$x)
  y <- eval_data_col(data, mapping$y)
  corr <- cor(x, y, use = "pairwise.complete.obs")

  # Color background based on correlation strength
  col <- colorRampPalette(c("#6D9EC1", "white", "#E46726"))(100)[
    findInterval(corr, seq(-1, 1, length.out = 100), all.inside = TRUE)
  ]

  # Significance testing for annotation
  p_val <- cor.test(x, y)$p.value
  stars <- symnum(p_val,
    corr = FALSE, na = FALSE,
    cutpoints = c(0, 0.001, 0.01, 0.05, 1),
    symbols = c("***", "**", "*", "")
  )

  ggplot() +
    theme_void() +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = col) +
    annotate("text",
      x = 0, y = 0,
      label = sprintf("%.3f%s", corr, stars),
      size = 5.5, fontface = "bold", color = "black"
    )
}

# Scatterplot panel with regression line
scatter_panel <- function(data, mapping, ...) {
  ggplot(data = data, mapping = mapping) +
    geom_point(alpha = 0.3, size = 1.5) +
    geom_smooth(method = "lm", col = "#CC0033", linewidth = 1.1, se = TRUE) +
    theme(panel.background = element_blank())
}
