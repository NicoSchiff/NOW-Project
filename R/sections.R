# ==============================================================================
# Interpolated sections along the transect
# plot_section(), plot_watermass_section()
# ==============================================================================

## 2.9 Interpolated sections (single variable) --------------------------------

# ──────────────────────────────────────────────────────────────────────────────
# Section Plot Function for Oceanographic Data with Bathymetric Constraints
#
# plot_section(
#   df,
#   param = "Nstar",
#   contour_var = "Salinity",
#   year_select = NULL,
#   ngrid = 100
# )
#
# Description:
#   Generates a vertical section plot (longitude vs. depth) for any variable
#   using Thin Plate Spline interpolation with bathymetric constraints.
#
# Features:
#   - Uses TPS interpolation constrained by real bathymetry
#   - Facets by year if multiple years are present
#   - Overlays real seafloor topography
#   - Optional contours for another variable
#
# Dependencies: tidyverse, fields, ggplot2, metR, pals
#
# Author: Nicolas Schiffrine
# ──────────────────────────────────────────────────────────────────────────────

plot_section <- function(
    df,
    param = "Nstar",
    contour_var = NULL,   # "Salinity", "self", NULL, or "none"
    year_select = NULL,
    ngrid = 100
) {
  library(tidyverse)
  library(fields)
  library(ggplot2)
  library(metR)
  library(pals)

  var_labels <- list(
    Temperature = "Temperature (°C)",
    Salinity = "Salinity (PSU)",
    Nitrate = "Nitrate (µM)",
    Phosphate = "Phosphate (µM)",
    Silicate = "Silicate (µM)",
    Nstar = "N*",
    fPW = "fPW",
    ANP = "ANP",
    NO_PO = "NO/PO",
    POs_star = "POs*",
    NO = "NO",
    Oxconc = expression(O[2] ~ "(µM)")
  )

  # Colour palette for each variable
  var_palettes <- list(
    Temperature = pals::ocean.thermal(100),
    Salinity    = pals::ocean.haline(100),
    Nitrate     = rev(pals::parula(100)),
    Phosphate   = rev(pals::parula(100)),
    Silicate    = rev(pals::parula(100)),
    Nstar       = rev(pals::parula(100)),
    NO          = rev(pals::parula(100)),
    Oxconc      = pals::ocean.oxy(100)
  )

  fill_lab <- if (param %in% names(var_labels)) var_labels[[param]] else param
  fill_palette <- if (param %in% names(var_palettes)) var_palettes[[param]] else pals::parula(100)

  # ────────────────────────────────────────────────────────────────────────────
  # 0) Bathymetry
  # ────────────────────────────────────────────────────────────────────────────

  bathy_data <- read.csv(BATHY_FILE)

  # Seafloor depth at a given longitude
  get_seafloor_depth <- function(longitude) {
    approx(x = bathy_data$decimalLongitude,
           y = bathy_data$Depth,
           xout = longitude,
           rule = 2)$y
  }

  # Thin plate spline interpolation masked by the seafloor
  interpolate_with_bathy <- function(data, variable) {
    # TPS interpolation
    tps_fit <- Tps(
      x = data[, c("decimalLongitude", "Depth")],
      Y = data[[variable]],
      lambda = 0.005  # Smoothing parameter
    )

    # Prediction grid
    lon_range <- range(data$decimalLongitude)
    lon_seq <- seq(lon_range[1], lon_range[2], length.out = ngrid)
    depth_seq <- seq(0, max(bathy_data$Depth, na.rm = TRUE), length.out = ngrid)
    pred_grid <- expand_grid(decimalLongitude = lon_seq, Depth = depth_seq)

    # Predictions
    pred_values <- predict(tps_fit, pred_grid[, c("decimalLongitude", "Depth")])

    result <- pred_grid %>%
      mutate(
        Value = as.vector(pred_values),
        seafloor_depth = get_seafloor_depth(decimalLongitude)
      ) %>%
      # Bathymetric mask
      filter(
        Depth <= seafloor_depth,
        !is.na(Value)
      )

    return(result)
  }

  # Data filtering
  if (!is.null(year_select)) {
    df <- df %>% filter(year == year_select)
  }
  df <- df %>% select(decimalLongitude, Depth, year, Salinity, all_of(param)) %>% drop_na()

  # Interpolation by year
  interp_list <- df %>%
    group_by(year) %>%
    group_modify(~{
      if (nrow(.x) < 5) return(NULL)

      # Interpolation of the main variable
      interp_param <- interpolate_with_bathy(.x, param)
      interp_param$year <- unique(.x$year)

      # Interpolation of salinity for the contours
      if (!is.null(contour_var) && contour_var == "Salinity") {
        interp_sal <- interpolate_with_bathy(.x, "Salinity")
        interp_param <- interp_param %>%
          left_join(
            interp_sal %>% select(decimalLongitude, Depth, Salinity = Value),
            by = c("decimalLongitude", "Depth")
          )
      }

      return(interp_param)
    }) %>%
    ungroup() %>%
    filter(!is.na(Value))

  # ----------- CONTOURS -----------
  contour_plot <- FALSE
  if (!is.null(contour_var) && !(tolower(contour_var) %in% c("none", "null"))) {
    if (contour_var == "Salinity" && "Salinity" %in% colnames(interp_list)) {
      interp_list <- interp_list %>% mutate(Contour = Salinity)
      contour_lab <- "Salinity"
      contour_plot <- TRUE
    } else if (contour_var == "self") {
      interp_list <- interp_list %>% mutate(Contour = Value)
      contour_lab <- param
      contour_plot <- TRUE
    }

    if (contour_plot) {
      contour_breaks <- pretty(interp_list$Contour, n = 6)
    }
  }
  # ------------------------------------------

  # Base plot
  p <- ggplot() +
    # Interpolated section
    geom_tile(data = interp_list,
              aes(x = decimalLongitude, y = Depth, fill = Value)) +

    # Observation points
    geom_point(data = df,
               aes(x = decimalLongitude, y = Depth),
               size = 0.8, color = "white", alpha = 0.8, stroke = 0.2) +

    # Bathymetry
    geom_polygon(data = bathy_data %>%
                   bind_rows(
                     tibble(decimalLongitude = max(bathy_data$decimalLongitude),
                            Depth = max(bathy_data$Depth, na.rm = TRUE)),
                     tibble(decimalLongitude = min(bathy_data$decimalLongitude),
                            Depth = max(bathy_data$Depth, na.rm = TRUE))
                   ),
                 aes(x = decimalLongitude, y = Depth),
                 fill = "grey20", color = "black", size = 0.8) +

    # One panel per year
    ggh4x::facet_wrap2(~year,  axes = "x", strip = strip_vanilla(clip = "on")) +

    # Colour scale
    scale_fill_gradientn(colours = fill_palette, name = fill_lab, na.value = "transparent") +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +

    labs(
      x = "Longitude (°W)",
      y = "Depth (m)",
      fill = fill_lab
    ) +

    theme(
      # Text elements sized for publication readability
      axis.text = element_text(size = 15, colour = "black"),
      axis.title = element_text(size = 15, colour = "black"),
      strip.text = element_text(size = 17.5, face = "bold"),

      # Axis styling for professional appearance
      axis.ticks = element_line(linewidth = 0.75, colour = "black"),

      # Panel layout optimization
      panel.background = element_blank(), # Clean background
      panel.spacing = unit(2, "lines"), # Adequate spacing between panels
      panel.border = element_rect(color = "black", fill = NA, linewidth = 2), # Prominent border
      strip.background = element_rect(fill = "grey50", colour = "black", linewidth = 2), # Grey strip background
      axis.line = element_blank() # Remove axis lines (border sufficient)
    )

  # Add contours if requested
  if (contour_plot) {
    p <- p +
      geom_contour(data = interp_list,
                   aes(x = decimalLongitude, y = Depth, z = Contour),
                   breaks = contour_breaks,
                   colour = "white",
                   linewidth = 0.5) +
      metR::geom_text_contour(data = interp_list,
                              aes(x = decimalLongitude, y = Depth, z = Contour),
                              label.size = 10,
                              breaks = contour_breaks,
                              colour = "white",
                              skip = 0,
                              stroke = 0.25,
                              stroke.colour = "black")
  }

  return(p)
}

## 2.10 Interpolated water mass sections --------------------------------------

# ──────────────────────────────────────────────────────────────────────────────
# Multi-year water mass sections (sigma0 and spicity interpolated, then classified)
# ──────────────────────────────────────────────────────────────────────────────

plot_watermass_section <- function(
    data,
    year_select = NULL,
    ngrid = 100,
    lambda = 0.005,
    threshold = 0.6,
    comparable_ratio = 1.3,
    add_obs_points = TRUE,
    add_contours = TRUE,
    contour_variable = "fPW",
    contour_breaks = c(0.3, 0.5, 0.7),
    bathy_file = "NOW_bathymetry.csv",
    endmembers = wm_ref
) {
  library(tidyverse)
  library(fields)
  library(ggplot2)
  library(metR)
  library(pals)
  library(MBA)
  library(reshape2)  # needed for melt()

  # ────────────────────────────────────────────────────────────────────────────
  # 0) Bathymetry
  # ────────────────────────────────────────────────────────────────────────────

  bathy_data <- read.csv(BATHY_FILE)

  # ────────────────────────────────────────────────────────────────────────────
  # 1) Data preparation
  # ────────────────────────────────────────────────────────────────────────────

  if (!is.null(year_select)) {
    data <- data %>% filter(year %in% year_select)
  }

  clean_data <- data %>%
    filter(!is.na(sigma0), !is.na(spicity), !is.na(decimalLongitude), !is.na(Depth)) %>%
    arrange(year, decimalLongitude, Depth)

  # ────────────────────────────────────────────────────────────────────────────
  # 2) Contours of the overlay variable (MBA interpolation)
  # ────────────────────────────────────────────────────────────────────────────

  interp_contour_grid <- NULL
  contour_linetypes <- NULL

  if (add_contours && contour_variable %in% names(clean_data)) {

    interp_contour <- clean_data %>%
      select(decimalLongitude, Depth, year, contains(contour_variable)) %>%
      drop_na(contains(contour_variable)) %>%
      group_by(year) %>%
      group_split()

    interp_contour_raster <- lapply(interp_contour, function(df) {
      if (nrow(df) < 5) {
        return(NULL)
      }

      tryCatch({
        mba <- mba.surf(df[, c("decimalLongitude", "Depth", contour_variable)],
                        no.X = 100, no.Y = 100, extend = TRUE)
        zmat <- mba$xyz.est$z
        dimnames(zmat) <- list(mba$xyz.est$x, mba$xyz.est$y)

        reshape2::melt(zmat, varnames = c("decimalLongitude", "Depth"),
                       value.name = contour_variable) %>%
          mutate(year = df$year[1]) %>%
          filter(!is.na(.data[[contour_variable]]))
      }, error = function(e) {
        cat("Error for year", unique(df$year), ":", e$message, "\n")
        return(NULL)
      })
    })

    # Combine the results
    interp_contour_grid <- bind_rows(compact(interp_contour_raster))

    if (!is.null(interp_contour_grid) && nrow(interp_contour_grid) > 0) {
      cat("Contour data created:", nrow(interp_contour_grid), "points\n")

      # Line types
      contour_linetypes <- setNames(
        rep(c("dotted", "solid", "dashed"), length.out = length(contour_breaks)),
        as.character(contour_breaks)
      )
    } else {
      add_contours <- FALSE
      cat("No contour data created\n")
    }
  }

  # ────────────────────────────────────────────────────────────────────────────
  # 3) Water mass classification of the interpolated grid
  # ────────────────────────────────────────────────────────────────────────────

  get_seafloor_depth <- function(longitude) {
    approx(x = bathy_data$decimalLongitude, y = bathy_data$Depth,
           xout = longitude, rule = 2)$y
  }

  interpolate_with_bathy <- function(data_subset, variable) {
    tps_fit <- Tps(
      x = data_subset[, c("decimalLongitude", "Depth")],
      Y = data_subset[[variable]],
      lambda = lambda
    )

    lon_range <- range(data_subset$decimalLongitude)
    lon_seq <- seq(lon_range[1], lon_range[2], length.out = ngrid)
    depth_seq <- seq(0, max(bathy_data$Depth, na.rm = TRUE), length.out = ngrid)
    pred_grid <- expand_grid(decimalLongitude = lon_seq, Depth = depth_seq)

    pred_values <- predict(tps_fit, pred_grid[, c("decimalLongitude", "Depth")])

    result <- pred_grid %>%
      mutate(
        Value = as.vector(pred_values),
        seafloor_depth = get_seafloor_depth(decimalLongitude)
      ) %>%
      filter(Depth <= seafloor_depth, !is.na(Value))

    return(result)
  }

  # Classification by year
  all_classified <- list()

  for (selected_year in sort(unique(clean_data$year))) {
    cat("\nProcessing year:", selected_year, "\n")

    data_year <- clean_data %>% filter(year == selected_year)

    sigma0_grid <- interpolate_with_bathy(data_year, "sigma0") %>%
      rename(sigma0 = Value) %>% select(-seafloor_depth)

    spicity_grid <- interpolate_with_bathy(data_year, "spicity") %>%
      rename(spicity = Value) %>% select(-seafloor_depth)

    combined_grid <- sigma0_grid %>%
      full_join(spicity_grid, by = c("decimalLongitude", "Depth")) %>%
      filter(!is.na(sigma0) & !is.na(spicity)) %>%
      mutate(year = selected_year)

    classified_grid <- classify_watermass(
      data = combined_grid,
      endmembers = wm_ref,
      threshold = threshold,
      comparable_ratio = comparable_ratio,
      return_long = FALSE
    )

    all_classified[[as.character(selected_year)]] <- classified_grid
  }

  final_classified <- bind_rows(all_classified)

  # ────────────────────────────────────────────────────────────────────────────
  # 4) Visualisation
  # ────────────────────────────────────────────────────────────────────────────

  watermass_colors <- c(
    "PMW"  = "#5DA5DAFF",
    "UHW"  = "#FAA43AFF",
    # "CBAW" = "#F15854FF",
    "BBPW" = "#60BD68FF",
    "SPMW" = "#B276B2FF",
    "Mixed" = "grey25"
  )

  section.WaterMass_plot <- ggplot()

  for (mass in names(watermass_colors)) {
    subset_mass <- subset(final_classified, classification == mass)
    if(nrow(subset_mass) > 0) {
      section.WaterMass_plot <- section.WaterMass_plot +
        ggnewscale::new_scale_fill() +
        geom_raster(
          data = subset_mass,
          aes(x = decimalLongitude, y = Depth, fill = distance)
        ) +
        scale_fill_gradient(
          low = watermass_colors[mass],
          high = "white",
          limits = c(0, threshold),
          name = paste(mass, "dist."),
          na.value = "grey50",
          guide = guide_coloursteps(
            direction = "horizontal",
            title.position = "top",
            title.hjust = 0.5,
            barwidth = unit(3, "cm"),
            barheight = unit(0.5, "cm")
          )
        )
    }
  }

  # Contours
  if (add_contours && !is.null(interp_contour_grid)) {
    section.WaterMass_plot <- section.WaterMass_plot +
      geom_contour(
        data = interp_contour_grid,
        aes(
          x = decimalLongitude,
          y = Depth,
          z = .data[[contour_variable]],
          linetype = factor(after_stat(level))
        ),
        breaks = contour_breaks,
        color = "black"
      ) +
      scale_linetype_manual(
        values = contour_linetypes,
        name = paste0(contour_variable, " level")
      ) +
      metR::geom_text_contour(
        data = interp_contour_grid,
        aes(x = decimalLongitude, y = Depth, z = .data[[contour_variable]]),
        breaks = contour_breaks,
        stroke.colour = "white",
        stroke = 0.25,
        color = "black",
        skip = 0
      )
  }

  # Final layout
  p_final <- section.WaterMass_plot +
    geom_polygon(
      data = bathy_data %>%
        bind_rows(
          tibble(decimalLongitude = max(bathy_data$decimalLongitude),
                 Depth = max(bathy_data$Depth, na.rm = TRUE)),
          tibble(decimalLongitude = min(bathy_data$decimalLongitude),
                 Depth = max(bathy_data$Depth, na.rm = TRUE))
        ),
      aes(x = decimalLongitude, y = Depth),
      fill = "grey20", color = "black", size = 0.8
    ) +
    scale_x_continuous(
      expand = c(0, 0),
      breaks = seq(-78, -72, 2),
      labels = function(x) paste0(abs(x), "°W")
    ) +
    scale_y_reverse(expand = c(0, 0)) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(size = 11, colour = "black"),
      title = element_text(size = 12, face = "bold"),
      legend.position = "right",
      strip.text = element_text(size = 12, face = "bold")
    )

  if (add_obs_points) {
    p_final <- p_final +
      geom_point(
        data = clean_data,
        aes(x = decimalLongitude, y = Depth),
        size = 0.6, color = "white", alpha = 0.9
      )
  }

  if (length(unique(final_classified$year)) > 1) {
    p_final <- p_final + facet_wrap(~ year)
  }

  p_final <- p_final +
    labs(
      title = "Water Mass Classification - NOW Transect",
      x = "Longitude",
      y = "Depth (m)"
    )

  return(p_final)
}
