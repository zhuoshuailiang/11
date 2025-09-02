############################################################
# Setup
############################################################
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(rstatix)
  library(ggbeeswarm)
  library(viridis)
  library(nhanesR)   # for Recode(), drop_row()
  library(emmeans)
  library(broom)
  library(pROC)
})

# Reusable theme
theme_pub <- function(base_size = 12){
  theme_minimal(base_size = base_size) +
    theme(
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x  = element_text(size = 13, face = "bold"),
      axis.text.y  = element_text(size = 13, face = "bold"),
      plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 15, 10, 10)
    )
}

# Pretty group comparison (violin + box + beeswarm) with p-values
pretty_comp_plot <- function(df, xvar, yvar, xlab = NULL, ylab = NULL,
                             title = NULL, step_inc = 0.12,
                             p_label = c("star","p")){
  p_label <- match.arg(p_label)
  df <- df %>% filter(!is.na(.data[[xvar]]), !is.na(.data[[yvar]]))
  stopifnot(nrow(df) > 0)
  
  df[[xvar]] <- droplevels(df[[xvar]])
  lvls <- levels(df[[xvar]])
  cols <- setNames(viridis::viridis_pal(option = "C")(length(lvls)), lvls)
  
  ymax <- max(df[[yvar]], na.rm = TRUE) * 1.25
  
  base <- ggplot(df, aes(x = .data[[xvar]], y = .data[[yvar]], fill = .data[[xvar]])) +
    geom_violin(width = 0.9, trim = FALSE, alpha = 0.25, color = NA) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.95, color = "grey20") +
    geom_quasirandom(aes(color = .data[[xvar]]), varwidth = TRUE,
                     alpha = 0.5, size = 1.2, width = 0.15) +
    stat_summary(fun = median, geom = "point", size = 2.6, color = "black") +
    scale_fill_manual(values = cols) + scale_color_manual(values = cols) +
    labs(x = xlab, y = ylab, title = title) +
    coord_cartesian(ylim = c(NA, ymax), expand = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    theme_pub()
  
  if (nlevels(df[[xvar]]) >= 2 && all(table(df[[xvar]]) > 0)) {
    pw <- df %>%
      pairwise_wilcox_test(reformulate(xvar, yvar), p.adjust.method = "BH") %>%
      add_xy_position(x = xvar, step.increase = step_inc)
    base <- base + stat_pvalue_manual(
      pw,
      label = if (p_label == "p") "p.adj" else "p.adj.signif",
      hide.ns = (p_label == "star"),
      tip.length = 0.01
    )
  }
  base
}

############################################################
# Load & merge data
############################################################
a <- fread("C:\\Users\\LENOVO\\Desktop\\bigdata/instance2.csv")
b <- fread("C:\\Users\\LENOVO\\Desktop\\dd.csv")
d2 <- dplyr::left_join(a, b, by = "id")

setwd("C:\\Users\\LENOVO\\Desktop/bigdata/")

# Clean empty strings to NA
d2[d2 == ""] <- NA

# Alcohol frequency cleaning
d2 <- d2 %>%
  mutate(
    Alcoholfre2 = ifelse(Alcoholfre2 %in% c("", "Prefer not to answer"), NA, Alcoholfre2),
    Alcoholfre  = Alcoholfre2,
    al = case_when(
      Alcoholfre == "Never" ~ 0,
      Alcoholfre %in% c("Special occasions only", "One to three times a month") ~ 1,
      is.na(Alcoholfre) ~ NA_real_,
      TRUE ~ 2
    )
  )

# Replace special text with "0" for specific alcohol-intake columns then numeric
zero_levels <- c("", "Prefer not to answer", "Do not know")
for (nm in c("Average_monthly_red_wine_intake",
             "Average_monthly_champagne_plus_white_wine_intake",
             "Average_monthly_beer_plus_cider_intake",
             "Average_monthly_spirits_intake",
             "Average_monthly_fortified_wine_intake",
             "Average_monthly_intake_of_other_alcoholic_drinks",
             "Average_weekly_red_wine_intake",
             "Average_weekly_champagne_plus_white_wine_intake",
             "Average_weekly_beer_plus_cider_intake",
             "Average_weekly_spirits_intake",
             "Average_weekly_fortified_wine_intake",
             "Average_weekly_intake_of_other_alcoholic_drinks")) {
  d2[[nm]][d2[[nm]] %in% zero_levels] <- "0"
  d2[[nm]] <- as.numeric(d2[[nm]])
}

# Compute alcohol units (UK-style approximation in “units/week”; then grams/week)
d2 <- d2 %>%
  mutate(
    units = case_when(
      al == 0 ~ 0,
      al == 1 ~ (
        Average_monthly_red_wine_intake*1.5 +
          Average_monthly_champagne_plus_white_wine_intake*1.5 +
          Average_monthly_beer_plus_cider_intake*2 +
          Average_monthly_spirits_intake*1 +
          Average_monthly_fortified_wine_intake*1.5 +
          Average_monthly_intake_of_other_alcoholic_drinks*1.5
      ) / 4.3,                                  # monthly -> weekly
      al == 2 ~ (
        Average_weekly_red_wine_intake*1.5 +
          Average_weekly_champagne_plus_white_wine_intake*1.5 +
          Average_weekly_beer_plus_cider_intake*2 +
          Average_weekly_spirits_intake*1 +
          Average_weekly_fortified_wine_intake*1.5 +
          Average_weekly_intake_of_other_alcoholic_drinks*1.5
      ),
      TRUE ~ NA_real_
    ),
    drinkconti = units * 8                      # 1 unit ≈ 8 g ethanol
  ) %>%
  drop_row(is.na(drinkconti))

# Merge sex
sex <- fread("C:\\Users\\LENOVO\\Desktop\\bigdata/ZONG.csv")[, .(id, sex)]
d2  <- dplyr::left_join(d2, sex, by = "id")

# Merge proteins
pro <- fread("C:\\Users\\LENOVO\\Desktop\\待孵育/huizhen\\pro2/pro_imputed_total.csv")
d2  <- dplyr::left_join(d2, pro, by = "id")

# Keep complete cases for main analyses
d2 <- d2 %>% drop_row(is.na(IGFBP7)) %>% drop_row(is.na(PDFF)) %>% drop_row(is.na(Ct1))

############################################################
# Quick scatterplots: linear vs LOESS
############################################################
ggplot(d2, aes(PDFF, IGFBP7)) +
  geom_point(alpha = 0.35, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "blue", linewidth = 1.1) +
  theme_bw() +
  labs(x = "PDFF", y = "IGFBP7",
       title = "PDFF vs IGFBP7: linear (red dashed) vs LOESS (blue)") +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

ggplot(d2, aes(Ct1, IGFBP7)) +
  geom_point(alpha = 0.35, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "blue", linewidth = 1.1) +
  theme_bw() +
  labs(x = "cT1", y = "IGFBP7",
       title = "cT1 vs IGFBP7: linear (red dashed) vs LOESS (blue)") +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

ggplot(d2, aes(drinkconti, IGFBP7)) +
  geom_point(alpha = 0.35, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "blue", linewidth = 1.1) +
  theme_bw() +
  labs(x = "Alcohol (g/week)", y = "IGFBP7",
       title = "Alcohol intake vs IGFBP7: linear (red dashed) vs LOESS (blue)") +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

# Correlations
cor(d2$PDFF, d2$IGFBP7, use = "complete.obs", method = "pearson")
cor(d2$Ct1,  d2$IGFBP7, use = "complete.obs", method = "pearson")
cor.test(d2$drinkconti, d2$IGFBP7, use = "complete.obs", method = "pearson")

############################################################
# Clinical grouping
############################################################
male   <- d2$sex == "Male"
female <- d2$sex == "Female"

has_steatosis <- d2$PDFF >= 5.75
fibrosis_ct1  <- d2$Ct1  >= 825

# Alcohol strata by sex (g/week)
low_alc  <- (male & d2$drinkconti <= 210) | (female & d2$drinkconti <= 140)
mod_alc  <- (male & d2$drinkconti > 210  & d2$drinkconti <= 420) |
  (female & d2$drinkconti > 140 & d2$drinkconti <= 350)
high_alc <- (male & d2$drinkconti > 420) | (female & d2$drinkconti > 350)

d2 <- d2 %>%
  mutate(
    group4 = case_when(
      has_steatosis & high_alc ~ "ALD",
      has_steatosis & mod_alc  ~ "MetALD",
      has_steatosis & low_alc  ~ "MASLD",
      TRUE                     ~ "Other/No steatosis"
    ),
    group4 = factor(group4, levels = c("Other/No steatosis","MASLD","MetALD","ALD"))
  )
table(d2$group4, useNA = "ifany")

############################################################
# Figure 1: IGFBP7 across PDFF grades (if already present)
############################################################
# Ensure pdff_grade is ordered if it exists
if ("pdff_grade" %in% names(d2)) {
  d2$pdff_grade <- factor(
    d2$pdff_grade,
    levels = c("S0: <5.75%", "S1: 5.75–15.49%", "S2: 15.50–21.34%", "S3: ≥21.35%")
  )
  p_pdff <- pretty_comp_plot(
    df = d2, xvar = "pdff_grade", yvar = "IGFBP7",
    xlab = "MRI-PDFF steatosis grade (rule-in thresholds)",
    ylab = "IGFBP7",
    title = "IGFBP7 across PDFF-defined steatosis grades",
    step_inc = 0.12,
    p_label = "p"
  )
  print(p_pdff)
}

############################################################
# Figure 2: IGFBP7 by overall clinical groups (4 levels)
############################################################
p_group4 <- pretty_comp_plot(
  df = d2, xvar = "group4", yvar = "IGFBP7",
  xlab = "Group (Other/No steatosis / MASLD / MetALD / ALD)",
  ylab = "IGFBP7",
  title = "IGFBP7 by clinical groups",
  step_inc = 0.14,
  p_label = "star"
)
print(p_group4)

############################################################
# Slopes: IGFBP7 ~ cT1 in MASLD vs ALD/MetALD
############################################################
df_sub <- d2 %>%
  mutate(
    group3 = case_when(
      group4 == "MASLD" ~ "MASLD",
      group4 %in% c("MetALD","ALD") ~ "ALD/MetALD",
      TRUE ~ "Other/No steatosis"
    )
  ) %>%
  filter(group3 %in% c("MASLD","ALD/MetALD"))

p_line <- ggplot(df_sub, aes(x = Ct1, y = IGFBP7, color = group3)) +
  geom_point(alpha = 0.45, size = 1.4) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1.1) +
  scale_color_viridis_d(option = "C", end = 0.9) +
  theme_bw() +
  labs(x = "cT1 (ms)", y = "IGFBP7", color = "", title = "IGFBP7 vs cT1: MASLD vs ALD/MetALD") +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 13, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "top"
  )
print(p_line)

# Fit and compare slopes (this fixes the undefined 'fit_int')
fit_int <- lm(IGFBP7 ~ Ct1 * group3, data = df_sub)
em_trend  <- emtrends(fit_int, ~ group3, var = "Ct1")
trend_tab <- broom::tidy(em_trend)                # per-group slopes
pair_tab  <- broom::tidy(pairs(em_trend))         # pairwise slope differences
print(trend_tab)
print(pair_tab)

############################################################
# Optional alternative groupings (examples)
############################################################
# Example: FLI categories (if FLI exists)
if ("FLI" %in% names(d2)) {
  d2 <- d2 %>%
    mutate(
      FLI_cat = case_when(
        is.na(FLI)            ~ NA_character_,
        FLI < 30              ~ "FLI <30",
        FLI >= 30 & FLI < 60  ~ "FLI 30–59",
        FLI >= 60             ~ "FLI ≥60"
      ),
      FLI_cat = factor(FLI_cat, levels = c("FLI <30","FLI 30–59","FLI ≥60"))
    )
  p_fli <- pretty_comp_plot(
    df = d2, xvar = "FLI_cat", yvar = "IGFBP7",
    xlab = "FLI categories", ylab = "IGFBP7",
    title = "IGFBP7 across FLI-defined steatosis categories",
    step_inc = 0.12, p_label = "star"
  )
  print(p_fli)
}

# Example: age-adjusted FIB-4 categories must exist beforehand as 'FIB4_cat'
if ("FIB4_cat" %in% names(d2)) {
  p_fib4 <- pretty_comp_plot(
    df = d2, xvar = "FIB4_cat", yvar = "IGFBP7",
    xlab = "FIB-4 categories (age-adjusted cut-offs)",
    ylab = "IGFBP7",
    title = "IGFBP7 across FIB-4 risk categories",
    step_inc = 0.12, p_label = "star"
  )
  print(p_fib4)
}

############################################################
# Fibrosis subgroup (FIB-4 = High): MASLD vs MetALD vs ALD
############################################################
if ("FIB4_cat" %in% names(d2)) {
  df_fib_high <- d2 %>%
    filter(FIB4_cat == "High", group4 %in% c("MASLD","MetALD","ALD")) %>%
    mutate(group4 = factor(group4, levels = c("MASLD","MetALD","ALD"))) %>%
    filter(!is.na(IGFBP7))
  
  kw_fib <- kruskal_test(df_fib_high, IGFBP7 ~ group4)
  
  pw_fib <- df_fib_high %>%
    pairwise_wilcox_test(IGFBP7 ~ group4, p.adjust.method = "BH") %>%
    add_xy_position(x = "group4", step.increase = 0.14) %>%
    mutate(p.label = paste0("p = ", format.pval(p.adj, digits = 3, eps = 1e-4)))
  
  y_upper <- max(
    max(df_fib_high$IGFBP7, na.rm = TRUE),
    max(pw_fib$y.position, na.rm = TRUE)
  ) * 1.10
  
  p_fib_high <- ggplot(df_fib_high, aes(x = group4, y = IGFBP7, fill = group4)) +
    geom_violin(width = 0.9, trim = FALSE, alpha = 0.25, color = NA) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.95, color = "grey20") +
    geom_quasirandom(aes(color = group4), varwidth = TRUE,
                     alpha = 0.5, size = 1.2, width = 0.15) +
    stat_summary(fun = median, geom = "point", size = 2.6, color = "black") +
    scale_fill_viridis_d(option = "C", end = 0.9) +
    scale_color_viridis_d(option = "C", end = 0.9) +
    labs(
      x = "", y = "IGFBP7",
      title = "IGFBP7 among fibrosis by FIB-4 (High): MASLD vs MetALD vs ALD",
      subtitle = paste0("Global Kruskal–Wallis p = ",
                        format.pval(kw_fib$p, digits = 3, eps = 1e-4))
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x  = element_text(size = 13, face = "bold"),
      axis.text.y  = element_text(size = 13, face = "bold"),
      plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
      legend.position = "none"
    ) +
    coord_cartesian(ylim = c(NA, y_upper)) +
    ggpubr::stat_pvalue_manual(
      data = pw_fib, label = "p.label", hide.ns = FALSE, tip.length = 0.01
    )
  print(p_fib_high)
}

############################################################
# (Optional) Binary group recode example (only if you need it)
############################################################
# If you need a separate 'group' variable with 4 levels:
d2$group <- Recode(d2$group,
                   "No steatosis / Others::No steatosis",
                   "MASLD::MASLD",
                   "MetALD::MetALD",
                   "ALD::ALD",
                   to.numeric = FALSE
)
d2$group <- factor(d2$group, levels = c("No steatosis","MASLD","MetALD","ALD"))
