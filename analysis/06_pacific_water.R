# ==============================================================================
# Step 6. Pacific Water tracers: Figures S1, S2, S5 and additional fPW figures
# Needs: NOW and wm_ref (step 1).
# ==============================================================================

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: PACIFIC WATER TRACER INTERCOMPARISON AND SENSITIVITY ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

# ──────────────────────────────────────────────────────────────────────────────
# 5.1 fPW METHOD SENSITIVITY ANALYSIS (continued)
# ──────────────────────────────────────────────────────────────────────────────

# ── 5.1.1 fPW estimates for each end-member / nitrogen-pool configuration ────
fPW_methods <- NOW %>%
  transmute(
    "Present study"                 = fpw(Phosphate, TIN,     atlantic_ref = "Jones2008",      pacific_ref = "Yamamoto.Kawai2008"),
    "Jones et al. (2008) - Nitrate" = fpw(Phosphate, Nitrate, atlantic_ref = "Jones2008",      pacific_ref = "Jones2008"),
    "Jones et al. (2008) - TIN"     = fpw(Phosphate, TIN,     atlantic_ref = "Jones2008",      pacific_ref = "Jones2008"),
    "Sutherland et al. (2009)"      = fpw(Phosphate, TIN,     atlantic_ref = "Sutherland2009", pacific_ref = "Sutherland2009"),
    "Sherwood et al. (2021)"        = fpw(Phosphate, TIN,     atlantic_ref = "Sherwood2021",   pacific_ref = "Sherwood2021")
  )

# Method names and line-broken labels (used by both table and plots)
methods       <- names(fPW_methods)
method_labels <- setNames(gsub(" \\(", "\n(", methods), methods)
n             <- length(methods)

# ── 5.1.2 Pairwise sensitivity statistics (unique pairs only) ────────────────
# combn() returns pairs (j, i) with j < i, i.e. the lower-triangle order
pairs <- t(combn(methods, 2))

fPW_sensitivity <- tibble(
  reference = pairs[, 1],   # x-axis of panel
  compared  = pairs[, 2]    # y-axis of panel
) %>%
  rowwise() %>%
  mutate(
    abs_diff      = list(abs(fPW_methods[[compared]] - fPW_methods[[reference]])),
    mean_abs_diff = mean(abs_diff, na.rm = TRUE),
    sd_abs_diff   = sd(abs_diff,   na.rm = TRUE),
    correlation   = cor(fPW_methods[[reference]], fPW_methods[[compared]],
                        use = "pairwise.complete.obs")
  ) %>%
  ungroup() %>%
  select(-abs_diff)

print(fPW_sensitivity)

# ── 5.1.3 Formatted table for the figure ─────────────────────────────────────
fPW_table <- fPW_sensitivity %>%
  transmute(
    "Reference method" = reference,
    "Compared method"  = compared,
    "Mean |ΔfPW|"      = sprintf("%.3f", mean_abs_diff),
    "SD |ΔfPW|"        = sprintf("%.3f", sd_abs_diff),
    "Pearson r"        = sprintf("%.3f", correlation)
  )

fPW_table_grob <- ggpubr::ggtexttable(
  fPW_table,
  rows  = NULL,
  theme = ggpubr::ttheme("light", base_size = 9)
)

# ── 5.1.4 Lower-triangle scatterplot matrix ──────────────────────────────────
plot_method_pair <- function(x_method, y_method) {
  ggplot(fPW_methods, aes(x = .data[[x_method]], y = .data[[y_method]])) +
    geom_point(size = 2, alpha = 0.5) +
    geom_abline(intercept = 0, slope = 1, col = "#CC0033", linewidth = 0.7) +
    labs(x = method_labels[[x_method]], y = method_labels[[y_method]]) +
    theme_bw(base_size = 10)
}

plot_matrix <- matrix(list(ggplot() + theme_void()), n, n)  # blank by default
for (i in 2:n) {
  for (j in 1:(i - 1)) {
    plot_matrix[[i, j]] <- plot_method_pair(methods[j], methods[i])
  }
}

# ggarrange fills row-wise -> transpose before flattening
fPW_method_comparison <- ggarrange(
  plotlist = as.vector(t(plot_matrix)),
  ncol = n, nrow = n,
  align = "hv"
)

# ── 5.1.5 Combined figure: matrix (A) + table (B) ────────────────────────────
fPW_method_figure <- ggarrange(
  fPW_method_comparison, fPW_table_grob,
  ncol   = 2,
  widths = c(1.6, 1),
  labels = c("A", "B")
)

# Output: Figure S1 (fpw_method_comparison)
if (SAVE_OUTPUTS) {
  ggsave(
    plot     = fPW_method_figure,
    filename = paste0("fpw_method_comparison", FIG_EXT),
    path     = FIG_DIR,
    height   = 10, width = 20, dpi = 300
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 5.2 PACIFIC WATER TRACER CORRELATION MATRIX
# ──────────────────────────────────────────────────────────────────────────────

#' Evaluate relationships among Pacific Water tracers and assess method sensitivity
#' Supports tracer selection rationale and uncertainty quantification for manuscript

# Prepare tracer dataset with standardized variable names
pw_tracers <- NOW %>%
  select(Nstar, fPW, ANP, NO, PO, NO_PO, POs_star) %>%
  rename("N*" = "Nstar", "NO/PO" = "NO_PO", "POs*" = "POs_star")


# Generate correlation matrix plot for tracer comparison
pw_correlation_matrix <- ggpairs(
  pw_tracers,
  lower = list(continuous = scatter_panel),
  diag = list(continuous = "blankDiag"),
  upper = list(continuous = my_cor_panel),
  progress = FALSE
) +
  theme(
    axis.text = element_text(size = 10, colour = "black"),
    axis.title = element_text(size = 15, colour = "black"),
    axis.line = element_line(colour = "black", linewidth = 0.75),
    axis.ticks = element_line(colour = "black", linewidth = 0.75),
    strip.text = element_text(size = 17.5, face = "bold")
  )

pw_correlation_matrix

# Save high-resolution figure for supplementary materials
# Output: Figure S2 (pw_correlation_matrix)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = pw_correlation_matrix,
    filename = paste0("pw_correlation_matrix", FIG_EXT),
    path = FIG_DIR,
    height = 10, width = 15, dpi = 300
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 5.4 PACIFIC WATER FRACTION DISTRIBUTION BY WATER MASS
# ──────────────────────────────────────────────────────────────────────────────

# Analysis of Pacific Water fraction (fPW) distribution across water masses
# Higher fPW values indicate stronger Pacific Ocean influence
fpw_boxplot <- ggplot(data = NOW, aes(y = classification, x = fPW, fill = classification)) +
  geom_boxplot(
    outlier.shape = 21, outlier.size = 2, outlier.fill = "white", outlier.stroke = 1.5,
    linewidth = 1.5
  ) +
  # geom_jitter(width = 0, height = 0.15, alpha = 0.3, size = 0.5) +
  scale_fill_manual(values = wm_palette, name = "Water Mass") +
  scale_y_discrete(limits = rev(Water_order)) +
  labs(
    y = "Water Mass",
    x = "fPW",
    # title = "Distribution of Pacific Water Influence Across Water Masses"
  ) +
  plot_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
    axis.line = element_blank(),
    legend.position = "none"
  )

print(fpw_boxplot)

# Save high-resolution figure for supplementary materials
# Output: additional figure (not in the manuscript) (fpw_boxplot)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = fpw_boxplot,
    filename = paste0("fpw_boxplot", FIG_EXT),
    path = FIG_DIR,
    height = 7.5, width = 10, dpi = 300
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 5.5 SPATIAL DISTRIBUTION OF PACIFIC WATER FRACTION
# ──────────────────────────────────────────────────────────────────────────────

# Spatial distribution of median fPW values across the NOW transect
# Reveals geographic patterns of Pacific vs Atlantic water mass influence
# Calculate spatial distribution with additional statistics
spatial_fpw <- NOW %>%
  filter(!is.na(fPW)) %>% # Remove missing fPW values
  group_by(Station_Cluster, classification) %>%
  summarise(
    median_fPW = median(fPW, na.rm = TRUE), # Central tendency
    mean_fPW = mean(fPW, na.rm = TRUE), # Alternative measure
    iqr_fPW = IQR(fPW, na.rm = TRUE), # Variability
    n = n(), # Sample size per cell
    .groups = "drop"
  )

# Create annotated heatmap
fpw_spatial_distrib <- spatial_fpw %>%
  ggplot(aes(x = factor(Station_Cluster), y = classification, fill = median_fPW)) +
  geom_tile(color = "white", size = 0.75, alpha = 0.9) +
  geom_text(aes(label = round(median_fPW, 2)), size = 3, fontface = "bold") +

  # Color scale for Pacific water fraction
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0.5, name = "fPW",
    limits = c(0, 1)
  ) +

  # Labels and annotations
  labs(
    # title = "Spatial Distribution of Pacific Water Fraction Along NOW Transect",
    y = "Water Mass",
    x = "Station"
  ) +
  scale_y_discrete(limits = rev(Water_order)) +
  # Theme adjustments
  plot_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
    axis.line = element_blank()
  )

print(fpw_spatial_distrib)

# Save high-resolution figure for supplementary materials
# Output: additional figure (not in the manuscript) (fpw_spatial_distribution)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = fpw_spatial_distrib,
    filename = paste0("fpw_spatial_distribution", FIG_EXT),
    path = FIG_DIR,
    height = 5, width = 10, dpi = 300
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 5.6 CROSS-SECTIONAL WATER MASS DISTRIBUTION WITH PACIFIC INFLUENCE
# ──────────────────────────────────────────────────────────────────────────────

#' Generate multi-year composite section showing water mass distribution
#' with Pacific Water fraction isolines to illustrate Arctic-Pacific connectivity
wm_section <- plot_watermass_section(
  NOW,
  contour_variable = "fPW", # Pacific Water fraction isolines
  contour_breaks = c(0.5, 0.7), # Moderate (50%) and strong (70%) Pacific influence
  ngrid = 75 # High-resolution spatial interpolation
)

wm_section

# Save high-resolution figure for manuscript
# Output: additional figure (not in the manuscript) (wm_section)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = wm_section,
    filename = paste0("wm_section", FIG_EXT),
    path = FIG_DIR,
    width = 20,
    height = 10,
    dpi = 300
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# 5.7 CROSS-SECTIONAL fPW DISTRIBUTION
# ──────────────────────────────────────────────────────────────────────────────
fpw_section <- plot_section(NOW, param = "fPW", contour_var = "self")

# --- Display t   he plot
fpw_section

# Save high-resolution figure for manuscript
# Output: Figure S5 (fpw_section)
if (SAVE_OUTPUTS) {
  ggsave(
    plot = fpw_section,
    filename = paste0("fpw_section", FIG_EXT),
    path = FIG_DIR,
    width = 22.5,
    height = 12.5,
    dpi = 300
  )
}
