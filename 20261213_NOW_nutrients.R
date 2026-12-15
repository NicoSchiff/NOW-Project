# ==============================================================================
# The North Water Polynya in transition: changes in hydrographic and nutrient
# conditions along the NOW transect (northern Baffin Bay), 2005-2023
# ==============================================================================
#
# Main script. Run it from the project root (open NOW-Project.Rproj, then
# source("20261213_NOW_nutrients.R")). It loads the packages, sources the
# functions in R/ and runs the analysis steps in analysis/ in order.
#
# Authors   : N. Schiffrine, G. Barut and J.-É. Tremblay
#             Québec-Océan and Takuvik International Research Laboratory
#             (IRL 3376), Université Laval, Québec, Canada
# Repository: https://github.com/NicoSchiff/NOW-Project
# Version   : 2026-12-13
# Tested    : R 4.5.0
#
# Project layout
#   20261213_NOW_nutrients.R   this file (setup + run everything)
#   R/                         functions only (nothing is executed)
#   analysis/01-08_*.R         one step per figure or table, run in order
#   data/                      input data (see README.md)
#   figures/, tables/          outputs, created by the script
#
# Outputs
#   Figure 1  NOW_overview          Figure S1  fpw_method_comparison
#   Figure 2  wm_plot               Figure S2  pw_correlation_matrix
#   Figure 3  wm_vertical_structure Figure S3  wm_dist
#   Figure 4  wm_trends             Figure S4  wm_depth
#   Table 3   pw_regime_table.xlsx  Figure S5  fpw_section
#                                   Figure S6  SiP
#                                   Figure S7  SPMW_SiP_fPW
# ==============================================================================


# ==============================================================================
# PART 1. SETUP (run options, paths, packages)
# ==============================================================================

## 1.1 Run options -------------------------------------------------------------

SAVE_OUTPUTS       <- TRUE   # write figures (FIG_DIR) and tables (TABLE_DIR)
RUN_WM_SENSITIVITY <- FALSE  # optional grid test of the classification parameters (slow)

## 1.2 Paths (relative to the project folder) ----------------------------------

DATA_DIR   <- "data"
BATHY_FILE <- file.path(DATA_DIR, "NOW_bathymetry.csv")
FIG_DIR    <- "figures"
TABLE_DIR  <- "tables"
FIG_EXT    <- ".png"

if (SAVE_OUTPUTS) {
  dir.create(FIG_DIR, showWarnings = FALSE)
  dir.create(TABLE_DIR, showWarnings = FALSE)
}

# The bathymetry file was generated once from ETOPO1 with marmap:
# Bathy <- tibble(
#   decimalLongitude = seq(round(min(unique(NOW$decimalLongitude)), 1),
#                          round(max(unique(NOW$decimalLongitude)), 1), by = 0.05),
#   decimalLatitude  = rep(mean(unique(NOW$decimalLatitude)))
# ) %>%
#   marmap::get_depth() %>%
#   rename(Depth = depth)
# write.csv(Bathy, BATHY_FILE, row.names = FALSE)

## 1.3 Packages ----------------------------------------------------------------
# Loaded in this order (the order sets which functions mask which).
# writexl and reshape2 are called with `::` or loaded inside functions.

required_packages <- c(
  "broom", "colorspace", "factoextra", "fields", "forcats",
  "GGally", "ggcorrplot", "ggh4x", "ggnewscale", "ggoce",
  "ggOceanMaps", "ggplot2", "ggpmisc", "ggpubr", "ggrepel",
  "ggspatial", "grid", "gridExtra", "gsw", "lubridate",
  "MBA", "metR", "pals", "RColorBrewer", "rstatix",
  "see", "tibble", "tidyverse", "trend", "legendry"
)
other_packages <- c("writexl", "reshape2")

missing_packages <- setdiff(c(required_packages, other_packages),
                            rownames(installed.packages()))
if (length(missing_packages) > 0) {
  stop("Install the missing packages first: install.packages(c(\"",
       paste(missing_packages, collapse = "\", \""), "\"))")
}

invisible(lapply(required_packages, library, character.only = TRUE))


# ==============================================================================
# PART 2. FUNCTIONS
# ==============================================================================

for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f, encoding = "UTF-8")


# ==============================================================================
# PART 3. ANALYSIS (run in this order; later steps reuse objects from earlier ones)
# ==============================================================================

steps <- c(
  "analysis/01_process_data.R",          # builds NOW
  "analysis/02_fig1_overview.R",         # Figure 1
  "analysis/03_fig2_water_masses.R",     # Figure 2, Figure S3
  "analysis/04_fig3_vertical_structure.R", # Figure 3, Figure S4
  "analysis/05_fig4_trends.R",           # Figure 4
  "analysis/06_pacific_water.R",         # Figures S1, S2, S5
  "analysis/07_table3_pw_regimes.R",     # Table 3
  "analysis/08_figS6_S7_silicate.R"      # Figures S6, S7
)

for (s in steps) {
  message("Running ", s)
  source(s, encoding = "UTF-8")
}


# ==============================================================================
# PART 4. SESSION INFORMATION
# ==============================================================================

sessionInfo()
