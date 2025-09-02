suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cmprsk)
  library(riskRegression)
  library(pROC)
  library(patchwork)
  library(timeEL)
  library(mgcv)
  library(tibble)
})

#----------------------------------------------------------
# Endpoints and times
#----------------------------------------------------------
time_cirr   <- "CIRinter"   # Time-to-event or censoring for cirrhosis/complications (years)
status_cirr <- "cirtotal"   # 0/1/2 (1 = target event, 2 = competing event)
time_dead   <- "deadinter"  # Time for all-cause death
status_dead <- "dead"       # 0/1 (or 0/1/2)
status_ld   <- "liverdeath" # 0/1/2 (1 = liver-related death, 2 = competing)

# Candidate biomarkers/scores
biomarkers <- c("MFAP4","IGFBP7","ADAMTSL2","CLSTN2")
scores1    <- c("apri","fib4")          # APRI / FIB-4
scores2    <- c("modellab","score")     # e.g., CLivD / LiverRisk

#----------------------------------------------------------
# Helper: fit univariable CSC models (cause = 1)
#   rhs_terms is a character vector like c("IGFBP7", "MFAP4", "apri + IGFBP7")
#----------------------------------------------------------
fit_csc_list <- function(data, time_col, status_col, rhs_terms) {
  models <- lapply(rhs_terms, function(rhs) {
    frm <- as.formula(paste0("Hist(", time_col, ",", status_col, ") ~ ", rhs))
    CSC(frm, data = data, cause = 1)
  })
  names(models) <- rhs_terms
  models
}

#----------------------------------------------------------
# Helper: time-dependent AUCs (returns long data for plotting)
#----------------------------------------------------------
score_time_auc <- function(models, data, time_col, status_col, times, cause = 1) {
  res <- riskRegression::Score(
    object = models,
    formula = as.formula(paste0("Hist(", time_col, ",", status_col, ") ~ 1")),
    data    = data,
    metrics = "auc",
    times   = times,
    cause   = cause,
    null.model = FALSE,
    plots = "ROC"
  )
  plotAUC(res)  # returns long data.frame with times / AUC / model
}

#==========================================================
# A. Univariable CSC and time-dependent AUCs
#==========================================================
# Cirrhosis endpoint
csc_cirr_1 <- fit_csc_list(
  data = d2,
  time_col = time_cirr,
  status_col = status_cirr,
  rhs_terms = biomarkers
)
auc_cirr <- score_time_auc(csc_cirr_1, d2, time_cirr, status_cirr,
                           times = seq(3, 132, by = 1), cause = 1)

# All-cause mortality
csc_dead_1 <- fit_csc_list(d2, time_dead, status_dead, biomarkers)
auc_dead   <- score_time_auc(csc_dead_1, d2, time_dead, status_dead,
                             times = seq(3, 132, 1), cause = 1)

# Liver-related mortality
csc_ld_1   <- fit_csc_list(d2, time_dead, status_ld, biomarkers)
auc_ld     <- score_time_auc(csc_ld_1, d2, time_dead, status_ld,
                             times = seq(3, 132, 1), cause = 1)

#==========================================================
# B. Single vs combined predictors
#==========================================================
rhs_sets <- c(
  "IGFBP7", "MFAP4", "ADAMTSL2", "CLSTN2",
  "apri", "fib4",
  "apri + IGFBP7", "fib4 + IGFBP7"
)

# Cirrhosis
csc_cirr_2 <- fit_csc_list(d2, time_cirr, status_cirr, rhs_sets)
auc_cirr2  <- score_time_auc(csc_cirr_2, d2, time_cirr, status_cirr,
                             times = seq(3, 132, 1), cause = 1)

# All-cause mortality
csc_dead_2 <- fit_csc_list(d2, time_dead, status_dead, rhs_sets)
auc_dead2  <- score_time_auc(csc_dead_2, d2, time_dead, status_dead,
                             times = seq(3, 132, 1), cause = 1)

# Liver-related mortality
csc_ld_2   <- fit_csc_list(d2, time_dead, status_ld, rhs_sets)
auc_ld2    <- score_time_auc(csc_ld_2, d2, time_dead, status_ld,
                             times = seq(3, 132, 1), cause = 1)

#==========================================================
# C. Plot panels of time-dependent AUCs
#==========================================================
pal_models <- c(
  "IGFBP7"="#E74C3C","MFAP4"="green3","ADAMTSL2"="blue3","CLSTN2"="gold",
  "apri"="#3498DB","fib4"="#2ECC71","apri + IGFBP7"="#9B59B6","fib4 + IGFBP7"="#E67E22"
)

plot_auc_panel <- function(df_auc, title){
  ggplot(df_auc, aes(times, AUC, color = model, group = model)) +
    geom_line(size = 1) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = pal_models) +
    coord_cartesian(ylim = c(0.5, 1)) +
    labs(x = "Years", y = "AUC", title = title) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
}

p1 <- plot_auc_panel(auc_cirr2, "Cirrhosis")
p2 <- plot_auc_panel(auc_dead2, "All-cause mortality")
p3 <- plot_auc_panel(auc_ld2,   "Liver-related mortality")

legend_df <- data.frame(model = names(pal_models))
legend_plot <- ggplot(legend_df, aes(model, 1, fill = model)) +
  geom_col() +
  scale_fill_manual(values = pal_models) +
  theme_void() +
  theme(legend.position = "bottom", legend.title = element_blank())

(p1 | p2 | p3) + plot_layout(ncol = 3) + legend_plot

#==========================================================
# D. Aalen–Johansen CIF at a fixed time by group (cause = 1)
#==========================================================
aj_at_t_by_group <- function(data, group_var, time_col, status_col, t_eval){
  lvls <- levels(factor(data[[group_var]]))
  res <- lapply(lvls, function(g){
    dat_g <- dplyr::filter(data, .data[[group_var]] == g)
    stopifnot(nrow(dat_g) > 0)
    aj <- timeEL::AalenJohansen(
      cause = as.integer(dat_g[[status_col]]),
      time  = as.numeric(dat_g[[time_col]]),
      t     = t_eval,
      contr = list(tol = 1e-5, k = 3, Trace = FALSE, method = "Wald")
    )
    tibble(
      group = g,
      est = as.numeric(aj$table[1, 1]),
      lo  = as.numeric(aj$table[1, 2]),
      hi  = as.numeric(aj$table[1, 3])
    )
  })
  bind_rows(res)
}
# Example: CIF at 10 years across IGFBP7 tertiles
cif10 <- aj_at_t_by_group(d2, "igfbp7grp", time_cirr, status_cirr, t_eval = 10)

#==========================================================
# E. Multivariable CSC (biomarker + covariates) across endpoints
#==========================================================
run_csc_with_covariates <- function(data, outcomes, biomarkers, covars){
  out_tbl <- list()
  for (oc in outcomes){
    time_col   <- oc$time
    status_col <- oc$status
    nm         <- oc$name
    for (bm in biomarkers){
      rhs <- paste(bm, "+", paste(covars, collapse = " + "))
      fit <- CSC(as.formula(paste0("Hist(", time_col, ",", status_col, ") ~ ", rhs)),
                 data = data, cause = 1)
      cf  <- coef(fit)
      se  <- sqrt(diag(vcov(fit)))
      # pick the biomarker row
      ii  <- which(grepl(paste0("^", bm, "$"), rownames(cf)), arr.ind = TRUE)
      if (length(ii)) {
        beta <- cf[ii]
        se_b <- se[ii]
        HR   <- exp(beta); lo <- exp(beta - 1.96 * se_b); hi <- exp(beta + 1.96 * se_b)
        out_tbl[[length(out_tbl) + 1]] <- tibble(
          Outcome = nm, Biomarker = bm,
          HR = round(HR, 3),
          CI = paste0(round(lo, 3), "-", round(hi, 3))
        )
      }
    }
  }
  dplyr::bind_rows(out_tbl)
}

outcomes_def <- list(
  list(name = "Cirrhosis",           time = time_cirr, status = status_cirr),
  list(name = "All-cause death",     time = time_dead, status = status_dead),
  list(name = "Liver-related death", time = time_dead, status = status_ld)
)

covars <- c("age","sex","ethnic","WC","smoke","Diabetes","units","BMI","hyper",
            "AST","ALT","Platelet","TG","GGT","HDL")

hr_table <- run_csc_with_covariates(d2, outcomes_def, biomarkers, covars)
# write.csv(hr_table, "competing_risk_results.csv", row.names = FALSE)
