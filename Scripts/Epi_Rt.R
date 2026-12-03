# Written by Ali Gharouni, edits by George S. Long
# =============================================================================
# Weekly R(t) estimation for influenza A(H1), Ontario
#
# Input : data/Weekly_case_counts_and_rates_of_influenzaA_H1_Ontario.xlsx
# Output: output/ (figures + CSV tables)
#
# Methods
#   1. EpiEstim (>= 2.4.0): estimate_R() with dt = 7L, which reconstructs daily
#      incidence from weekly counts and returns weekly sliding-window R(t).
#   2. EpiNow2  (>= 1.7.0): estimate_infections() on weekly data using
#      fill_missing(missing_dates = "accumulate") so that modelled daily
#      reports are summed into each weekly observation.
#
# Run from the repository root:  Rscript script/Rt_init.R
# =============================================================================
# 
# suppressPackageStartupMessages({
#   library(readxl)
#   library(dplyr)
#   library(ggplot2)
# })
#library(readxl)
library(dplyr)
library(ggplot2)
library(here)

# ---- User settings ----------------------------------------------------------
DATA_FILE  <- "H1CaseCounts.txt"
#SHEET      <- 1        # sheet name or index
#SKIP_ROWS  <- 0        # header/title rows to skip above the column names
DATE_COL   <- NULL     # e.g. "Week end date"; NULL = auto-detect
COUNT_COL  <- NULL     # e.g. "Case count";    NULL = auto-detect
WEEK_DATE_IS <- "end"  # "end" if dates are week-ending dates, "start" otherwise
OUT_DIR    <- "Results"

RUN_EPINOW2  <- TRUE   # Stan model: can take several minutes

# Influenza serial interval / generation time (days).
# Cowling et al. 2011 (Epidemiology 22:1) household study: mean 3.6, SD 1.6.

# Influenza serial interval (days).
# Cowling et al. 2009, Epidemiology 20(3):344-347:
# household serial interval, Weibull distribution;
# mean = 3.6 days, SD = 1.6 days (95% CI for mean: 2.9-4.3).
SI_MEAN <- 3.6
SI_SD   <- 1.6
SI_MAX  <- 14

# Influenza A incubation period (infection -> symptom onset).
# Lessler et al. 2009, Lancet Infect Dis 9(5):291-300:
# log-normal distribution; median = 1.4 days (95% CI: 1.3-1.5),
# dispersion = 1.51 days.
INCUB_MEANLOG <- log(1.4)
INCUB_SDLOG   <- log(1.51)
INCUB_MAX     <- 7

# Onset-to-report delay (days). PLACEHOLDER -- replace with Ontario-specific
# values if available.
REPORT_MEAN <- 3
REPORT_SD   <- 2
REPORT_MAX  <- 14


# Rt prior from George:################ 

# lognormal(-0.78125, 1.25) [0, 5]
# sampling rate was B(1, 1) and the death rate was fixed to 52.14
# R(t) prior from a phylogenetics study: lognormal(meanlog = -0.78125, sdlog = 1.25),
# truncated to [0, 5]. EpiEstim only accepts a gamma prior (set by mean and SD),
# so we use the gamma with the same mean and SD as that prior (moment matching).
#   Without truncation: mean = exp(-0.78125 + 1.25^2/2) = 1.00,
#                       SD   = sqrt(exp(1.25^2) - 1)   = 1.94
#   Truncated at 5:     mean = 0.77, SD = 0.88 (from 2e6 draws, discarding R > 5)
# The truncation removes the long right tail: the mean falls from 1.00 to 0.77 and
# the SD roughly halves. The resulting gamma (shape ~0.77, scale ~1.01) is close
# to the truncated prior: median 0.47 vs 0.44, P(R < 1) = 73% vs 75%.

# ---- Read data --------------------------------------------------------------
if (!file.exists(here("data", DATA_FILE)) ) {
  stop("Data file not found: ", DATA_FILE)
}


raw <- read.delim(here("Data", DATA_FILE))
#raw <- read_excel(here("data", DATA_FILE), sheet = SHEET, skip = SKIP_ROWS)
message("Columns found: ", paste(names(raw), collapse = " | "))

# Convert a column to Date: handles Date/POSIXct, Excel serial numbers, or text
# (tries common formats and uses the first that parses >80% of values; else all NA).
as_date_safe <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))  # Excel serial
  x <- trimws(as.character(x))
  for (fmt in c("%Y-%m-%d", "%d-%b-%Y", "%d/%m/%Y", "%m/%d/%Y", "%B %d, %Y",
                "%b %d, %Y", "%d %B %Y", "%Y/%m/%d")) {
    d <- as.Date(x, format = fmt)
    if (mean(!is.na(d[!is.na(x)])) > 0.8) return(d)
  }
  as.Date(rep(NA_character_, length(x)))
}

# Return the column name to use: the user-specified one if given, otherwise the first
# name matching `pattern` (case-insensitive), not matching `exclude`, and passing `check`.
pick_col <- function(df, user, pattern, exclude = NULL, check = NULL) {
  if (!is.null(user)) {
    if (!user %in% names(df)) stop("Column '", user, "' not found.")
    return(user)
  }
  cand <- grep(pattern, names(df), ignore.case = TRUE, value = TRUE)
  if (!is.null(exclude)) {
    cand <- cand[!grepl(exclude, cand, ignore.case = TRUE)]
  }
  if (!is.null(check)) cand <- Filter(function(n) check(df[[n]]), cand)
  if (length(cand) == 0) {
    stop("Could not auto-detect column matching '", pattern,
         "'. Set DATE_COL / COUNT_COL at the top of the script.")
  }
  cand[1]
}

date_col <- pick_col(raw, DATE_COL, "end",
                     check = function(x) mean(!is.na(as_date_safe(x))) > 0.5)
count_col <- pick_col(raw, COUNT_COL, "count|case|number|^n$",
                      exclude = "rate|per|100|date|week",
                      check = function(x) {
                        mean(!is.na(suppressWarnings(as.numeric(x)))) > 0.5
                      })
message("Using date column: '", date_col, "', count column: '", count_col, "'")

weekly <- raw %>%
  transmute(
    date  = as_date_safe(.data[[date_col]]),
    cases = suppressWarnings(as.numeric(gsub(",", "", .data[[count_col]])))
  ) %>%
  filter(!is.na(date)) %>%
  group_by(date) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop") %>%
  arrange(date)

# Use week-ending dates throughout (required by EpiNow2 accumulation)
if (WEEK_DATE_IS == "start") weekly$date <- weekly$date + 6

# Complete the weekly sequence; gaps are treated as zero counts
all_weeks <- tibble(date = seq(min(weekly$date), max(weekly$date), by = "week"))
if (any(!weekly$date %in% all_weeks$date)) {
  stop("Dates are not spaced exactly 7 days apart; check DATE_COL.")
}

# Fill gaps so every week from first to last date is present;
# weeks missing from the data are assumed to have 0 cases.
weekly <- all_weeks %>%
  left_join(weekly, by = "date") %>%
  mutate(cases = coalesce(cases, 0))

message(sprintf("%d weeks: %s to %s, total cases = %d",
                nrow(weekly), min(weekly$date), max(weekly$date),
                as.integer(sum(weekly$cases))))

# ---- Plot weekly counts -----------------------------------------------------
p_cases <- ggplot(weekly, aes(date, cases)) +
  geom_col(fill = "steelblue", width = 6) +
  scale_x_date(date_labels = "%b %Y", date_breaks = "1 month") +
  labs(title = "Weekly influenza A(H1) case counts, Ontario",
       x = "Week ending", y = "Cases") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_cases)
ggsave(file.path(here(OUT_DIR, "weekly_cases.png")), p_cases,
       width = 9, height = 5, dpi = 300)

rt_results <- list()

# ---- EpiNow2 ----------------------------------------------------------------
if (RUN_EPINOW2) {
  #pak::pkg_install("EpiNow2")
  library(EpiNow2)
  
  options(mc.cores = max(1L, min(4L, parallel::detectCores() - 1)))

  # Weekly totals placed on week-ending dates; intermediate days are added
  # and modelled reports are accumulated onto the next observed date.
  en2_data <- fill_missing(
    data.frame(date = weekly$date, confirm = weekly$cases),
    missing_dates      = "accumulate",
    initial_accumulate = 7
  )

  generation_time <- Gamma(mean = SI_MEAN, sd = SI_SD, max = SI_MAX)
  incubation      <- LogNormal(meanlog = INCUB_MEANLOG, sdlog = INCUB_SDLOG,
                               max = INCUB_MAX)
  reporting_delay <- LogNormal(mean = REPORT_MEAN, sd = REPORT_SD,
                               max = REPORT_MAX)

  en2 <- estimate_infections(
    data            = en2_data,
    generation_time = gt_opts(generation_time),
    delays          = delay_opts(incubation + reporting_delay),
    # rt              = rt_opts(prior = LogNormal(mean = 1, sd = 0.5)),
    rt = rt_opts(prior = LogNormal(meanlog = -0.78125, sdlog = 1.25, max = 5)),  # phylogenetics prior
    obs             = obs_opts(week_effect = FALSE),
    forecast        = forecast_opts(horizon = 0),
    stan            = stan_opts(samples = 2000, chains = 4,
                                control = list(adapt_delta = 0.95)),
    verbose         = interactive()
  )

  rt_daily <- summary(en2, type = "parameters", param = "R", CrIs = 0.95)
  # Keep the value at each week-ending date for a weekly R(t) series
  # rt_results$EpiNow2 <- as.data.frame(rt_daily) %>%
  #   filter(date %in% weekly$date) %>%
  #   transmute(date, median, lower = lower_90, upper = upper_90,
  #             method = "EpiNow2 (90% CrI)")

  rt_results$EpiNow2 <- as.data.frame(summary(en2, type = "parameters", CrIs = 0.95)) |>
    transmute(date, type = variable, median, lower = lower_95, upper = upper_95,
              method = "EpiNow2 (95% CrI)")
  
  write.csv(as.data.frame(rt_daily), file.path(here(OUT_DIR, "Rt_EpiNow2_daily.csv")),
            row.names = FALSE)
  write.csv(rt_results$EpiNow2, file.path(here(OUT_DIR, "Rt_EpiNow2_weekly.csv")),
            row.names = FALSE)

  p_en2 <- plot(en2)
  ggsave(here(OUT_DIR, "EpiNow2_summary.png"), p_en2, width = 10, height = 9, dpi = 300)
}

# ---- Compare weekly R(t) ----------------------------------------------------
if (length(rt_results) > 0) {
  rt_all <- bind_rows(rt_results)
  write.csv(rt_all, file.path(here(OUT_DIR, "Rt_weekly_all_methods.csv")), row.names = FALSE)

  p_rt <- ggplot(rt_all, aes(date, median, colour = method, fill = method)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    scale_x_date(date_labels = "%b %Y", date_breaks = "1 month") +
    coord_cartesian(ylim = c(0, min(4, max(rt_all$upper, na.rm = TRUE)))) +
    labs(title = "Weekly R(t), influenza A(H1), Ontario",
         x = "Week ending", y = "R(t)", colour = NULL, fill = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom",
          axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_rt)
  ggsave(file.path(here(OUT_DIR, "Rt_weekly_comparison.png")), p_rt, width = 9, height = 5, dpi = 300)
}
