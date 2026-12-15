# ==============================================================================
# Shared plotting settings
# Water mass palette and order, variable order and labels, ggplot themes
# ==============================================================================

# GLOBAL PLOTTING CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# WATER MASS COLOR PALETTE
# ──────────────────────────────────────────────────────────────────────────────

#' Colorblind-friendly water mass palette following Okabe-Ito scheme
#'
#' Ensures accessibility while maintaining oceanographic conventions.
#' Colors selected for maximum contrast and scientific clarity in publications.
#'
#' @details Water mass abbreviations and oceanographic context:
#' \itemize{
#'   \item PMW:  Polar Mode water Water (shallow, Pacific-origin)
#'   \item UHW:  Upper Halocline Water (intermediate depth)
#'   \item BBPW: Baffin Bay Polar Water (local formation)
#'   \item SPMW: Sub-Polar Mode Water (deeper, Atlantic-influenced)
#'   \item CBAW: Canada Basin Atlantic Water (deepest, Atlantic-origin)
#' }
#'
#' @reference Generated using: paletteer_d("basetheme::clean", n = 10)
wm_palette <- c(
  "PMW"  = "#5DA5DAFF", # Light blue - Pacific waters
  "UHW"  = "#FAA43AFF", # Orange - Halocline waters
  # "CBAW" = "#F15854FF", # Red - Deep Atlantic waters
  "BBPW" = "#60BD68FF", # Green - Baffin Bay waters
  "SPMW" = "#B276B2FF" # Purple - Sub-polar waters
)

# ──────────────────────────────────────────────────────────────────────────────
# OCEANOGRAPHIC ORDERING AND LABELING SYSTEMS
# ──────────────────────────────────────────────────────────────────────────────

#' Water mass depth stratification order (surface → deep)
#'
#' Reflects typical Arctic Ocean vertical structure in the NOW region.
#' Order based on characteristic depth ranges and density stratification.
Water_order <- c("PMW", "UHW", "BBPW", "SPMW") # , "CBAW")

#' Biogeochemical variable hierarchy for consistent plotting
#'
#' Groups physical properties first, then nutrients in order of
#' Biogeochemical variable hierarchy for consistent plotting
#'
#' Groups physical properties first, then nutrients in order of
#' oceanographic importance for Arctic biogeochemical cycling.
var_levels <- c(
  "CT", "SA", # Physical properties (TEOS-10)
  "Nitrate", "Phosphate", "Silicate", # "Oxconc", # Major nutrients + oxygen
  "NP", "SiN", "SiP", # Nutrient stoichiometric ratios
  "Nstar", "fPW" # Derived nutrient tracers
)

#' Publication-ready variable labels with proper units and formatting
#'
#' Follows TEOS-10 (IOC et al., 2010) conventions for axis labels and legends.
#' Uses expression() for proper subscript/superscript rendering.
var_labels <- list(
  # Physical properties (TEOS-10)
  CT = expression(Theta ~ "(°C)"), # Conservative Temperature
  SA = expression(S[A] ~ "(g" ~ kg^-1 * ")"), # Absolute Salinity

  # Inorganic nutrients and dissolved oxygen (gravimetric units)
  Nitrate = expression(NO[3]^"-" ~ "(" * mu * "mol" ~ kg^-1 * ")"),
  Nitrite = expression(NO[2]^"-" ~ "(" * mu * "mol" ~ kg^-1 * ")"),
  Ammonium = expression(NH[4]^"+" ~ "(" * mu * "mol" ~ kg^-1 * ")"),
  TIN = expression("TIN (" * mu * "mol" ~ kg^-1 * ")"),
  Phosphate = expression(PO[4]^"3-" ~ "(" * mu * "mol" ~ kg^-1 * ")"),
  Silicate = expression(Si(OH)[4] ~ "(" * mu * "mol" ~ kg^-1 * ")"),
  Oxconc = expression(O[2] ~ "(" * mu * "mol" ~ kg^-1 * ")"),

  # Nutrient ratios (molar, dimensionless)
  NP = "N:P",
  SiN = "Si:N",
  SiP = "Si:P",

  # Derived tracers
  Nstar = expression(N^"*" ~ "(" * mu * "mol" ~ kg^-1 * ")"), # Gruber & Sarmiento (1997)
  NO = expression("NO (" * mu * "mol" ~ kg^-1 * ")"), # 9·NO3 + O2 (Broecker, 1974)
  PO = expression("PO (" * mu * "mol" ~ kg^-1 * ")"), # 135·PO4 + O2
  fPW = expression(f[PW]) # Pacific Water fraction (0–1)
)

# ──────────────────────────────────────────────────────────────────────────────
# PLOTTING THEMES AND UTILITIES
# ──────────────────────────────────────────────────────────────────────────────

#' Base theme for multi-panel oceanographic figures
#'
#' Optimized for readability in scientific publications with multiple subplots.
#' Emphasizes data over decorative elements following Tufte principles.
base_theme <- theme(
  # Text elements sized for publication readability
  axis.text.x = element_text(size = 15, colour = "black", angle = 45, hjust = 1),
  axis.text.y = element_text(size = 15, colour = "black"),
  axis.title = element_text(size = 15, colour = "black"),
  strip.text = element_text(size = 17.5, face = "bold"),

  # Axis styling for professional appearance
  axis.line = element_line(linewidth = 0.75, colour = "black"),
  axis.ticks = element_line(linewidth = 0.75, colour = "black"),

  # Panel layout optimization
  panel.background = element_blank(), # Clean background
  panel.spacing = unit(2, "lines") # Adequate spacing between panels
)

#' Standard theme for individual oceanographic plots
#'
#' Based on theme_classic() with modifications for oceanographic conventions.
#' Removes unnecessary elements while maintaining professional appearance.
plot_theme <- theme_classic(base_size = 20) +
  theme(
    axis.text        = element_text(colour = "black"), # Black text for better contrast
    axis.ticks.x.top = element_blank(), # Remove top axis ticks
    axis.line.x.top  = element_blank() # Remove top axis line
  )

#' Empty plot placeholder for grid arrangements
#'
#' Used to fill unused positions in multi-panel layouts (e.g., 3×3 grids).
#' Maintains consistent spacing while avoiding visual clutter.
blank_plot <- ggplot() +
  geom_blank(aes(1, 1)) +
  theme_void()
