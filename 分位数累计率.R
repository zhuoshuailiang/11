## ============================
##  Dependencies
## ============================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(timeEL)    # install.packages("timeEL") if not installed
})

## ============================
##  Parameters (edit column names / time window as needed)
## ============================
t_eval <- 15   # evaluation horizon (years)

# Endpoint 1: cirrhosis/complications
time_cirr_col   <- "CIRinter"   # event/censoring time
status_cirr_col <- "cirtotal"   # 0=censored, 1=target event, others=competing events

# Endpoint 2: liver-related death
time_ld_col     <- "deadinter"
status_ld_col   <- "liverdeath" # 0=censored, 1=target event, others=competing events

# Quantile labels (Decile1–9 + P90–94 + P95–98 + P≥99)
labels_12 <- c(paste0("Decile ", 1:9), "P90–94", "P95–98", "P≥99")

## ============================
##  Helper functions
## ============================

# Normalize status to {0,1,2}: 0=censored, 1=target event, 2=competing event
norm_status <- function(x){
  x <- suppressWarnings(as.integer(x))
  x[is.na(x)] <- 0L
  x[x < 0L]   <- 0L
  x[x == 1L]  <- 1L
  x[x > 1L]   <- 2L
  x
}

# Extract the first row/first 3 columns from timeEL::AalenJohansen()$table:
# col1 = point estimate, col2 = lower, col3 = upper
extract_AJ_from_table <- function(aj){
  if (is.null(aj) || is.null(aj$table) || nrow(aj$table) < 1) {
    return(c(est = NA_real_, lo = NA_real_, hi = NA_real_))
  }
  tab <- as.data.frame(aj$table)
  est <- suppressWarnings(as.numeric(tab[[1]][1]))
  lo  <- suppressWarnings(as.numeric(tab[[2]][1]))
  hi  <- suppressWarnings(as.numeric(tab[[3]][1]))
  c(est = est, lo = lo, hi = hi)
}

# Aalen–Johansen at a single time t_eval for one subgroup (cause=1)
AJ_one_group <- function(df, time_col, status_col, t_eval){
  time  <- suppressWarnings(as.numeric(df[[time_col]]))
  cause <- norm_status(df[[status_col]])
  ok <- is.finite(time) & !is.na(cause) & time >= 0
  time  <- time[ok]
  cause <- cause[ok]
  if (!length(time)) return(c(est=NA_real_, lo=NA_real_, hi=NA_real_))
  aj <- tryCatch(
    timeEL::AalenJohansen(cause = cause, time = time, t = t_eval,
                          contr = list(tol = 1e-05, k = 3, Trace = FALSE, method = "Wald")),
    error = function(e) NULL
  )
  extract_AJ_from_table(aj)
}

# Count target/competing events observed by t_eval (for reference only; not used in AJ)
count_events_by_t <- function(df, time_col, status_col, t_eval){
  time  <- suppressWarnings(as.numeric(df[[time_col]]))
  cause <- norm_status(df[[status_col]])
  ok <- is.finite(time) & !is.na(cause) & time >= 0
  time  <- time[ok]
  cause <- cause[ok]
  n_tgt <- sum(cause == 1L & time <= t_eval, na.rm = TRUE)
  n_cmp <- sum(cause == 2L & time <= t_eval, na.rm = TRUE)
  c(n_target = n_tgt, n_comp = n_cmp)
}

# Split IGFBP7 into 12 quantile-based groups using the raw values:
# Deciles 1–9, then P90–94, P95–98, and P≥99
cut_IGFBP7_by_value <- function(vec_IGFBP7){
  probs <- c(.10,.20,.30,.40,.50,.60,.70,.80,.90,.95,.99)
  qv <- as.numeric(quantile(vec_IGFBP7, probs = probs, na.rm = TRUE, type = 7))
  # Tweak ties to avoid empty intervals in cut()
  eps <- .Machine$double.eps * 100
  for (i in seq_along(qv)[-1]) {
    if (qv[i] <= qv[i-1]) qv[i] <- qv[i-1] + eps
  }
  breaks_val <- c(-Inf, qv, Inf)
  grp <- cut(vec_IGFBP7, breaks = breaks_val, labels = labels_12,
             right = FALSE, include.lowest = TRUE)
  list(group = grp, q_edges = qv)
}

# For a given endpoint (time/status columns), compute AJ + 95%CI + event counts
# across the 12 IGFBP7 groups
endpoint_by_IGFBP7 <- function(dat, time_col, status_col, t_eval){
  stopifnot(all(c(time_col, status_col, "IGFBP7") %in% names(dat)))
  dat <- dat %>%
    filter(!is.na(IGFBP7),
           is.finite(!!rlang::sym(time_col)),
           !!rlang::sym(time_col) >= 0)
  
  # Cut by IGFBP7 quantiles
  cut_res <- cut_IGFBP7_by_value(dat$IGFBP7)
  dat$igf7_group <- droplevels(cut_res$group)
  present_lvls <- levels(dat$igf7_group)[table(dat$igf7_group) > 0]
  if (length(present_lvls) < 2) stop("Fewer than 2 valid groups after cutting by IGFBP7.")
  
  # Compute AJ and event counts per group
  res_list <- lapply(present_lvls, function(g){
    df_g <- dat %>% filter(igf7_group == g)
    
    aj_est <- AJ_one_group(df_g, time_col, status_col, t_eval)
    cnt    <- count_events_by_t(df_g, time_col, status_col, t_eval)
    
    tibble(
      group     = g,
      x_IGFBP7  = median(df_g$IGFBP7, na.rm = TRUE),  # x-axis anchor: within-group IGFBP7 median
      N         = nrow(df_g),
      n_target  = cnt["n_target"],
      n_comp    = cnt["n_comp"],
      est       = aj_est["est"],
      lo        = aj_est["lo"],
      hi        = aj_est["hi"]
    )
  })
  
  out <- bind_rows(res_list) %>%
    mutate(
      est_pct = 100 * pmax(0, pmin(1, as.numeric(est))),
      lo_pct  = 100 * pmax(0, pmin(1, as.numeric(lo))),
      hi_pct  = 100 * pmax(0, pmin(1, as.numeric(hi)))
    ) %>%
    arrange(x_IGFBP7)
  
  list(table = out, q_edges = cut_res$q_edges)
}

## ============================
##  Main workflow: tables for two endpoints + combined plot
## ============================

# Endpoint 1: cirrhosis/complications
res_cirr <- endpoint_by_IGFBP7(d2, time_cirr_col, status_cirr_col, t_eval)
# Endpoint 2: liver-related mortality
res_ld   <- endpoint_by_IGFBP7(d2, time_ld_col,   status_ld_col,   t_eval)

# Print compact tables with N, event counts, and t-year CIF (%)
message("\n== Cirrhosis ==")
print(res_cirr$table %>%
        select(group, x_IGFBP7, N, n_target, n_comp, est_pct, lo_pct, hi_pct))

message("\n== Liver-related mortality ==")
print(res_ld$table %>%
        select(group, x_IGFBP7, N, n_target, n_comp, est_pct, lo_pct, hi_pct))

# Stack into long format for plotting
plot_long2 <- bind_rows(
  res_cirr$table %>%
    transmute(x = x_IGFBP7, y = est_pct, lo = lo_pct, hi = hi_pct,
              type = "Cirrhosis"),
  res_ld$table %>%
    transmute(x = x_IGFBP7, y = est_pct, lo = lo_pct, hi = hi_pct,
              type = "Liver-related mortality")
)

# Optional: vertical reference lines at IGFBP7 cut edges (using cirrhosis cuts)
q_edges <- res_cirr$q_edges

# Plot: both endpoints with 95% CIs
p_both <- ggplot(plot_long2, aes(x = x, y = y, color = type, group = type)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0) +
  scale_color_manual(values = c(
    "Cirrhosis"               = "#B2182B",
    "Liver-related mortality" = "#2166AC"
  )) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 8)) +
  scale_y_continuous(limits = c(0, 15)) +
  theme_bw() +
  labs(
    x = "IGFBP7 (group median)",
    y = sprintf("%d-year cumulative incidence (%%)", t_eval),
    color = "Endpoint"
  ) +
  theme(
    axis.title   = element_text(size = 16, face = "bold"),
    axis.text    = element_text(size = 13, face = "bold"),
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "top",
    legend.text  = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 15, face = "bold")
  )

print(p_both)

# Save tables (and optionally the figure)
setwd("C:\\Users\\LENOVO\\Desktop\\")
# ggsave("CIF_vs_IGFBP7_two_endpoints.png", p_both, width = 8.5, height = 5.5, dpi = 300)
write.csv(res_cirr$table, "CIF_IGFBP7_cirrhosis.csv", row.names = FALSE)
write.csv(res_ld$table,   "CIF_IGFBP7_liverdeath.csv", row.names = FALSE)
