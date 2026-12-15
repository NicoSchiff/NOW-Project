# NOW-Project

Code for the manuscript **"The North Water Polynya in transition: changes in hydrographic and nutrient conditions along the NOW transect (northern Baffin Bay), 2005–2023"** by N. Schiffrine, G. Barut and J.-É. Tremblay (Québec-Océan and Takuvik, Université Laval), submitted to *Journal of Geophysical Research: Oceans*.

The scripts reproduce every figure and table of the paper from the bottle data (CTD and nutrients) collected on board the CCGS *Amundsen* along the NOW transect.

## Quick start

1. Put the three bottle-data files in `data/` (see [Data](#data)); `data/NOW_bathymetry.csv` is already in the repository.
2. Open `NOW-Project.Rproj` in RStudio (or set the working directory to this folder).
3. Run:

```r
source("20261213_NOW_nutrients.R")
```

Figures are written to `figures/` and tables to `tables/`. The script stops at the start with the list of missing packages, if any.

## Layout

```
20261213_NOW_nutrients.R    main script: options, paths, packages, then runs everything
R/                          functions only (sourced, nothing is executed)
  data_loading.R            load_data(), extract_transect()
  station_clustering.R      cluster_stations(), rename_clusters()
  spicity.R                 gsw_pspi(): potential spicity (Huang et al., 2018)
  water_masses.R            create_endmembers(), classify_watermass()
  nutrient_tracers.R        fpw(), ANP(), POs_star(), ratio_calc(), detection limits
  trends.R                  sen_slope(): Sen's slope + Mann-Kendall
  sections.R                plot_section(), plot_watermass_section()
  pw_regimes.R              pw_regime_calc(): dominance index, front, regimes
  plot_config.R             palettes, labels, themes
  plot_helpers.R            shared plotting functions
analysis/                   one step per figure or table, run in this order
  01_process_data.R         builds the analysis table NOW
  02_fig1_overview.R        Figure 1
  03_fig2_water_masses.R    Figure 2, Figure S3
  04_fig3_vertical_structure.R  Figure 3, Figure S4
  05_fig4_trends.R          Figure 4
  06_pacific_water.R        Figures S1, S2, S5
  07_table3_pw_regimes.R    Table 3
  08_figS6_S7_silicate.R    Figures S6, S7
data/                       input data (only the bathymetry is versioned, see below)
figures/, tables/           outputs (created by the script)
```

Steps 2–8 need the object `NOW` from step 1; step 8 also reuses `wm_stat` (step 4) and `temporal_trends_processed` (step 5). To rerun a single figure, run the main script once, then `source()` the step you need.

## Options

At the top of `20261213_NOW_nutrients.R`:

| Option | Default | Effect |
|---|---|---|
| `SAVE_OUTPUTS` | `TRUE` | write figures and tables to disk |
| `RUN_WM_SENSITIVITY` | `FALSE` | grid test of the water mass classification parameters (slow) |

## Data

| File | Content |
|---|---|
| `data/R_Database_dec2021.txt` | CTD and nutrient bottle data, 1997–2021 |
| `data/R_Data_2022.txt` | CTD and nutrient bottle data, 2022 |
| `data/R_Data_2023.txt` | CTD and nutrient bottle data, 2023 |
| `data/NOW_bathymetry.csv` | Bathymetry along the transect (ETOPO1, via `marmap`); included in the repository |

Tab-separated files with at least: `Cruise`, `Station`, `Type`, `eventDate`, `decimalLongitude` (0–360° E), `decimalLatitude`, `Depth`, `Bot.Depth`, `Temperature`, `Salinity`, `Nitrate`, `Nitrite`, `Ammonium`, `Oxconc`, `Phosphate`, `Silicate`. Nutrients are in µmol L-1 and converted to µmol kg-1 in step 1. The analysis keeps 2005–2023 and excludes 1997–1999, 2007 and 2008.

## Methods implemented

- Water masses classified in σ0–π0 space (potential density and potential spicity, TEOS-10) following Huang et al. (2018, 2024), with end-members from Barut et al. (2025).
- Pacific Water fraction (fPW) from N:P relationships: Jones et al. (2008) for Atlantic water and Yamamoto-Kawai et al. (2008) for Pacific water. The alternatives are compared in Figure S1.
- Trends: Mann–Kendall test (`trend`) and Sen's slope on decimal time with a bootstrap confidence interval.

## Software

Tested with R 4.5.0. The main packages are tidyverse, gsw, ggOceanMaps, ggoce, ggh4x, legendry, fields, MBA, metR, rstatix, trend and writexl; the full list is in the main script. Run `sessionInfo()` (printed at the end) to see the exact versions.

## Changes from the previous version (December 2026)

The flat scripts `20260209_*.R`, `20261006_NOW.R` and `20261006_NOW_Figure.R` were reorganised into this layout. They remain available in the Git history. The analysis code is unchanged; the differences are:

- paths are relative to the project folder (no `setwd()` or personal absolute paths), and `rm(list = ls())` was removed;
- `sen_slope.R` and `plot_section.R`, previously sourced from an external folder, are now in `R/`;
- figure and table exports are active and controlled by `SAVE_OUTPUTS`; interactive `View()` calls were removed;
- the commented-out legacy `sw_pspi()` was dropped; `gsw_pspi()` (R port of the MATLAB code of Huang et al., 2018) is in `R/spicity.R`;
- `extract_transect()` reports counts from its own argument instead of the global `raw_data`;
- the y-axis label of Figure 2B now reads potential spicity (π0) instead of potential density;
- exploratory scripts not used for the manuscript (`20260209_Depth-layer_test.R`, `20260209_query_wm.R`, `20260209_SensPlot.R`) were left out;
- comments were translated to English.

## Citation

If you use this code, please cite the article (reference to be added on publication).
