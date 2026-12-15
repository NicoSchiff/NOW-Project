# ==============================================================================
# Sen's slope and Mann-Kendall test
# sen_slope()
# ==============================================================================

## 2.8 Sen's slope and Mann-Kendall test --------------------------------------

#' -------------------------------------------------------------------------
#' Compute Sen’s slope & Mann–Kendall test on unevenly spaced time series
#'
#' @description
#'   This function computes
#'   1. Sen’s slope estimator on arbitrarily spaced timestamps (median of all pairwise Δy/Δt),
#'   2. a bootstrap‐based confidence interval for that slope,
#'   3. the Mann–Kendall Z‐score and p‐value (via trend::mk.test) on the raw series.
#'
#' @param data A data.frame or tibble containing at least a date/time column and a numeric value column.
#' @param date_col Unquoted column name in `data` holding either POSIX‐like timestamps or numeric time.
#' @param value_col Unquoted column name holding the numeric series on which to compute trends.
#' @param conf_level Numeric in (0,1). Desired coverage for the Sen’s slope CI (default 0.95).
#' @param n_boot Integer. Number of bootstrap replicates to approximate the CI (default 1000).
#' @param seed Integer. RNG seed for reproducibility of the bootstrap (default 42).
#'
#' @return A tibble with one row and columns:
#'   * `n_obs`     : number of observations used
#'   * `sen_slope` : median slope (units per year)
#'   * `ci_lower`  : lower bound of the bootstrap CI
#'   * `ci_upper`  : upper bound of the bootstrap CI
#'   * `z_mk`      : Mann–Kendall Z statistic
#'   * `p_value_mk`: Mann–Kendall p‐value
#'
#' @details
#'   - Dates are converted to “decimal years” so that irregular sampling is handled.
#'   - Mann–Kendall uses a continuity correction by default.
#'
#' @examples
#' library(dplyr)
#' df <- tibble(
#'   eventDate     = c("2005-08-18T11:58:00.000","2006-09-18T19:16:00.000"),
#'   Nstar_anomaly = c(-0.40, 0.55)
#' )
#'
#' # call by piping:
#' df %>%
#'   sens_slope(eventDate, Nstar_anomaly)
#'
#' # or call as function:
#' sens_slope(df, date_col = eventDate, value_col = Nstar_anomaly)
#'
#' @import dplyr lubridate rlang trend Kendall tibble
#' @export
#' -------------------------------------------------------------------------
sen_slope <- function(data, date_col, value_col,
                      conf_level = 0.95,
                      n_boot     = 1000,
                      seed       = 42) {
  library(dplyr)
  library(lubridate)
  library(tibble)
  library(trend)

  dc <- rlang::ensym(date_col)
  vc <- rlang::ensym(value_col)

  df2 <- data %>%
    mutate(
      .date_raw = !!dc,
      dec_year  = if (is.numeric(.date_raw)) {
        as.numeric(.date_raw)
      } else {
        dt <- ymd_hms(.date_raw)
        year(dt) +
          (yday(dt)-1 +
             (hour(dt)*3600 + minute(dt)*60 + second(dt)) / 86400) /
          if_else(leap_year(year(dt)), 366, 365)
      }
    ) %>%
    arrange(dec_year) %>%
    filter(!is.na(!!vc), !is.na(dec_year))

  times  <- df2$dec_year
  values <- df2[[rlang::as_name(vc)]]
  n      <- length(values)

  # 1) Sen's slope
  slopes <- vector("numeric", n*(n-1)/2)
  k <- 1L
  for(i in seq_len(n-1)){
    for(j in (i+1L):n){
      slopes[k] <- (values[j] - values[i]) / (times[j] - times[i])
      k <- k + 1L
    }
  }
  sen_est <- median(slopes, na.rm = TRUE)

  # 2) bootstrap CI for the Sen's slope
  set.seed(seed)
  boots <- replicate(n_boot, median(
    sample(slopes, length(slopes), replace = TRUE),
    na.rm = TRUE
  ))
  ci <- quantile(boots,
                 probs = c((1-conf_level)/2, 1-(1-conf_level)/2),
                 na.rm = TRUE)

  # 3) Mann–Kendall on the raw values (ignores actual Δt but matches trend::sens.slope)
  mk <- mk.test(values, continuity = TRUE)
  z_mk    <- mk$statistic
  p_mk    <- mk$p.value

  # 4) return a tibble
  tibble(
    n_obs        = n,
    sen_slope    = sen_est,
    ci_lower     = ci[1],
    ci_upper     = ci[2],
    z_mk         = z_mk,
    p_value_mk   = p_mk
  )
}
