# ==============================================================================
# Step 7. Table 3: annual Pacific Water regimes
# Needs: NOW (step 1).
# ==============================================================================

# ══════════════════════════════════════════════════════════════════════════════
# 5.8 PACIFIC WATER REGIME CLASSIFICATION
# ══════════════════════════════════════════════════════════════════════════════
pw_regime_df <- NOW %>% filter(Depth <= 200, !is.na(fPW))


pw_regime_results <- pw_regime_calc(
  pw_regime_df,
  min_stations        = 5,
  fPW_cutoff          = 0.50,
  front_detection_thr = 0.50,
  western_limit       = -74,
  surface_only        = FALSE
)

# >>> SAMPLING-TIME SUMMARY (for figure captions or legends)
sampling_meta <- NOW %>%
  group_by(year) %>%
  summarise(
    mid_date = as.Date((min(DayOfYear) + max(DayOfYear)) / 2 - 1,
      origin = paste0(year[1], "-01-01")
    ),
    .groups = "drop"
  ) %>%
  mutate(
    period = case_when(
      as.integer(format(mid_date, "%d")) <= 10 ~ "Early",
      as.integer(format(mid_date, "%d")) <= 20 ~ "Mid",
      TRUE ~ "Late"
    ),
    month_period = paste(period, month.abb[as.integer(format(mid_date, "%m"))])
  ) %>%
  select(year, month_period)


# ──────────────────────────────────────────────────────────────────────────────
# REGIME CLASSIFICATION ANALYSIS
# ──────────────────────────────────────────────────────────────────────────────
# Apply 6-tier classification system:
# 1. Atlantic Dominance         - Complete Pacific collapse (< 5% influence)
# 2. Marginal Pacific Inflow    - Minimal Pacific presence (5-25% influence)
# 3. Mixed Dominance            - Transitional state (25-40% influence)
# 4. Western Accumulation       - High volume but spatially confined (≥40%, West of -74°W)
# 5. Pacific Expansion          - Moderate eastward extension (40-60% influence)
# 6. Pacific Saturation         - Extreme Pacific dominance (≥60% influence)

pw_regime_table <- pw_regime_results %>%
  left_join(sampling_meta, by = "year") %>%
  select(year, month_period, QC_Flag, Regime, Dominance_Index, Front_Lon) %>%
  mutate(
    Dominance_Index = if_else(QC_Flag == "Exclude", NA, round(Dominance_Index, 2)),
    Front_Lon = round(Front_Lon, 1)
  )

# ── Single-table export ──────────────────────────────────────────────────────
# Output: Table 3 (pw_regime_table)
if (SAVE_OUTPUTS) {
  writexl::write_xlsx(
    x = pw_regime_table, # Distance summary table
    path = file.path(TABLE_DIR, paste0("pw_regime_table", ".xlsx")
    ) # Descriptive filename
  )
}
