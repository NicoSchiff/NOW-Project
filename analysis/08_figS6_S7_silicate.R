# ==============================================================================
# Step 8. Figures S6 (Si:P structure and trends) and S7 (Si:P vs fPW in SPMW)
# Needs: NOW (step 1), wm_stat (step 4), temporal_trends_processed (step 5).
# ==============================================================================

# ──────────────────────────────────────────────────────────────────────────────
# SUPPLEMENTARY FIGURE — Si/P RATIO (SPATIAL & TEMPORAL SYNTHESIS)
# ──────────────────────────────────────────────────────────────────────────────

#' Panel A — Temporal trends of the Si/P ratio
#'
#' Heatmap of Sen's slopes for the Si/P ratio across stations and water masses.
#' Data are filtered to retain the single derived tracer of interest (SiP)
#' before being passed to the generic trend-heatmap constructor.
SiP_Sen <-
  temporal_trends_processed %>%
  filter(variable == "SiP") %>% # Keep Si/P tracer only
  create_trend_heatmap(
    fill_col = "sen_slope_plot", # Fill: Sen's slope magnitude
    fill_lab = "Sen's slope" # Legend title
  )

#' Panel B — Spatial distribution of the Si/P ratio
#'
#' Line-range plot summarizing the median Si/P ratio (with IQR) by water mass
#' along the NOW transect. Longitude axis enabled to anchor the spatial reading.
SiP_wm <- plot_linerange(
  wm_stat %>% filter(variable %in% "SiP"), # Subset Si/P statistics
  show_lon_axis = TRUE # Display longitude reference
) + theme(legend.position = "right")

# ── Compose the two-panel supplementary figure ───────────────────────────────
#' Combine temporal (A) and spatial (B) views into one publication-ready figure.
SiP <- ggpubr::ggarrange(
  SiP_wm, SiP_Sen, # Two main visualization panels
  # get_legend,                                                          # (optional shared legend)
  labels = LETTERS, # Scientific panel labels (A, B)
  nrow = 1, # Single-row layout
  ncol = 2, # Side-by-side columns
  widths = c(1, 1), # Equal panel widths
  heights = c(1, 1), # Equal panel heights
  align = "v" # Vertical alignment for clean look
)

# ── Export ────────────────────────────────────────────────────────────────────
#' Write the supplementary Si/P figure to disk at publication quality.
# Output: Figure S6 (SiP)
if (SAVE_OUTPUTS) {
  ggsave(
    plot     = SiP,
    filename = paste0("SiP", FIG_EXT), # Descriptive filename
    path     = FIG_DIR, # Global output directory
    width    = 20, # Wide format for side-by-side panels
    height   = 5, # Appropriate height for detail
    dpi      = 300 # Publication-quality resolution
  )
}

SPMW <- NOW %>%
  filter(classification == "SPMW",
         !is.na(SiP), !is.na(fPW), is.finite(SiP))

n_obs <- nrow(SPMW)

SPMW_SiP_fPW <-
  ggplot(SPMW, aes(x = SiP, y = fPW)) +
  geom_point(shape = 21,fill = "#B276B2FF", size = 2.5, stroke = 1) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.8) +
  stat_cor(method = "spearman", cor.coef.name = "rho",
           aes(label = paste(after_stat(r.label), after_stat(p.label),
                             paste0("italic(n)~`=`~", n_obs),
                             sep = "~`,`~")),
           label.x.npc = 0.70,                       # 0 = left, 1 = right
           label.y.npc = 0.98,
           r.digits = 2, p.accuracy = 0.001, size = 3.5) +
  # coord_cartesian(xlim = c(0, 25), ylim = c(0, 1)) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(x = "Si:P", y = expression(italic(f)[PW])) +
  plot_theme +
  theme(
    legend.position = "none",
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 2),
    strip.background = element_rect(fill = "grey50"),
    strip.text       = element_text(face = "bold"),
    axis.line        = element_blank() # Clean borders instead of axis lines
  )

# ── Export ────────────────────────────────────────────────────────────────────
#' Write the supplementary Si/P figure to disk at publication quality.
# Output: Figure S7 (SPMW_SiP_fPW)
if (SAVE_OUTPUTS) {
  ggsave(
    plot     = SPMW_SiP_fPW,
    filename = paste0("SPMW_SiP_fPW", FIG_EXT), # Descriptive filename
    path     = FIG_DIR, # Global output directory
    width    = 10, # Wide format for side-by-side panels
    height   = 5, # Appropriate height for detail
    dpi      = 300 # Publication-quality resolution
  )
}
