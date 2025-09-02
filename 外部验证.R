############################################################
# Setup
############################################################
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(RColorBrewer)
  library(patchwork)
  library(nhanesR)   # for Recode(), drop_row(), etc.
})

# Common aesthetics
protein_colors <- c(
  "IGFBP7"  = "#E74C3C",
  "MFAP4"   = "green3",
  "ADAMTSL2"= "blue3",
  "CLSTN2"  = "gold"
)

proteins <- c("ADAMTSL2", "CLSTN2", "IGFBP7", "MFAP4")


############################################################
# Part A. GSE135251 — Group comparison (Advanced vs Mild)
############################################################
# Load
d2 <- fread("C:\\Users\\LENOVO\\Desktop/GEO/GSE135251.csv")

# Recode fibrosis stage into two groups
d2$FIBRO <- Recode(d2$FIBRO,
                   "fibrosis stage: 0::Mild Fibrosis (F0-2)",
                   "fibrosis stage: 1::Mild Fibrosis (F0-2)",
                   "fibrosis stage: 2::Mild Fibrosis (F0-2)",
                   "fibrosis stage: 3::Advanced Fibrosis (F3-4)",
                   "fibrosis stage: 4::Advanced Fibrosis (F3-4)",
                   to.numeric = FALSE
)

# Drop controls if present
d2 <- drop_row(d2, d2$con == "disease: Control")

# Factor group
d2$Group <- factor(d2$FIBRO, levels = c("Mild Fibrosis (F0-2)", "Advanced Fibrosis (F3-4)"))

# Ensure numeric proteins
d2 <- d2 %>%
  mutate(across(all_of(proteins), ~ as.numeric(as.character(.))))

# Log2, long format, and Z-score by protein
expr_long <- d2 %>%
  select(Group, all_of(proteins)) %>%
  mutate(across(all_of(proteins), ~ log2(. + 1))) %>%
  pivot_longer(cols = -Group, names_to = "Protein", values_to = "Expression") %>%
  group_by(Protein) %>%
  mutate(Zscore = scale(Expression)[, 1]) %>%
  ungroup()

# Wilcoxon P-values (on log2 values)
pvals <- expr_long %>%
  group_by(Protein) %>%
  summarise(p.value = wilcox.test(Expression ~ Group)$p.value, .groups = "drop") %>%
  mutate(p.label = paste0("p = ", format(p.value, scientific = TRUE, digits = 3)))

expr_long <- left_join(expr_long, pvals, by = "Protein")

# Nature-like group palette
nature_groups <- c(
  "Mild Fibrosis (F0-2)"    = "#3C5488FF",
  "Advanced Fibrosis (F3-4)"= "#E64B35FF"
)

# Violin + boxplot per protein
p_violin <- ggplot(expr_long, aes(x = Group, y = Zscore, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA, color = "black") +
  geom_text(
    data = pvals, aes(x = 1.2, y = 4, label = p.label),
    inherit.aes = FALSE, size = 3.5, position = position_nudge(x = 0.3)
  ) +
  facet_wrap(~ Protein, scales = "free_y", ncol = 4) +
  labs(
    title = "Between-group differences",
    x = NULL,
    y = "Relative expression (Z-score)",
    fill = "Group"
  ) +
  scale_fill_manual(values = nature_groups) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title   = element_text(hjust = 0.5, size = 14, face = "bold"),
    strip.text   = element_text(face = "bold", size = 12),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line    = element_line(color = "black"),
    axis.title.y = element_text(size = 12),
    legend.position = "right"
  )

print(p_violin)

# ROC by protein (Advanced vs Mild)
d2$Group <- as.character(d2$Group)
d2$Group <- Recode(d2$Group,
                   "Mild Fibrosis (F0-2)::0",
                   "Advanced Fibrosis (F3-4)::1",
                   to.numeric = FALSE
)

# Compute ROC and AUCs
roc_results <- data.frame(Protein = character(), AUC = numeric(), CI_lower = numeric(), CI_upper = numeric())
roc_list <- list()

for (protein in proteins) {
  if (!protein %in% names(d2)) next
  roc_obj <- roc(
    response = d2$Group,
    predictor = d2[[protein]],
    levels = c(0, 1),
    direction = "<",    # higher marker -> higher risk
    quiet = TRUE
  )
  ci <- ci.auc(roc_obj)
  roc_results <- rbind(roc_results, data.frame(
    Protein = protein,
    AUC     = round(auc(roc_obj), 3),
    CI_lower= round(ci[1], 3),
    CI_upper= round(ci[3], 3)
  ))
  roc_list[[protein]] <- roc_obj
}

# ROC plot
roc_plot_135251 <- ggroc(roc_list, legacy.axes = TRUE, size = 1.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", size = 1) +
  scale_color_manual(
    name = NULL,
    values = protein_colors,
    labels = paste0(names(roc_list), " (AUC = ", sapply(roc_list, function(x) round(x$auc, 3)), ")")
  ) +
  labs(
    title = "Diagnostic performance of four DEGs",
    x = "1 - Specificity (False positive rate)",
    y = "Sensitivity (True positive rate)",
    caption = "Data source: GSE135251"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.caption = element_text(hjust = 1, color = "grey50", size = 11),
    panel.grid.major = element_line(color = "grey93", size = 0.3),
    axis.line    = element_line(color = "black", size = 0.8),
    axis.ticks   = element_line(color = "black", size = 0.8),
    legend.position = "right",
    legend.title    = element_text(size = 12, face = "bold"),
    legend.text     = element_text(size = 11),
    legend.key      = element_rect(fill = "white")
  ) +
  coord_equal(ratio = 0.8) +
  annotate("text", x = 0.7, y = 0.3, label = "Reference line (AUC = 0.5)", color = "black", size = 4.5) +
  guides(color = guide_legend(override.aes = list(size = 2), title.position = "top", title.hjust = 0.5))

print(roc_plot_135251)

# DeLong tests between ROC curves
delong_results <- data.frame()
for (i in 1:(length(proteins) - 1)) {
  for (j in (i + 1):length(proteins)) {
    p1 <- proteins[i]; p2 <- proteins[j]
    if (p1 %in% names(roc_list) && p2 %in% names(roc_list)) {
      test <- roc.test(roc_list[[p1]], roc_list[[p2]], method = "delong")
      delong_results <- rbind(delong_results, data.frame(
        Protein1 = p1, Protein2 = p2,
        Z = round(as.numeric(test$statistic), 3),
        p.value = signif(test$p.value, 4)
      ))
    }
  }
}
cat("\nDeLong test results (GSE135251):\n")
print(delong_results)


############################################################
# Part B. GSE135251 — Correlation vs fibrosis stage (0–4)
############################################################
d2 <- fread("C:\\Users\\LENOVO\\Desktop\\活检蛋白肝/GEO/GSE135251.csv")
d2$FIBRO <- Recode(d2$FIBRO,
                   "fibrosis stage: 0::0", "fibrosis stage: 1::1", "fibrosis stage: 2::2",
                   "fibrosis stage: 3::3", "fibrosis stage: 4::4",
                   to.numeric = FALSE
)
d2 <- d2 %>%
  mutate(Group = as.numeric(FIBRO)) %>%
  mutate(across(all_of(proteins), ~ as.numeric(as.character(.))))

expr_long <- d2 %>%
  select(Group, all_of(proteins)) %>%
  mutate(across(all_of(proteins), ~ log2(. + 1))) %>%
  pivot_longer(cols = -Group, names_to = "Protein", values_to = "Expression") %>%
  group_by(Protein) %>%
  mutate(Zscore = scale(Expression)[, 1]) %>%
  ungroup()

# Pearson correlations to stage
cor_results <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    cor    = cor.test(Expression, Group, method = "pearson")$estimate,
    p.value= cor.test(Expression, Group, method = "pearson")$p.value,
    .groups= "drop"
  )

# Positions for the correlation labels
cor_label_pos <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    y_pos = max(Zscore, na.rm = TRUE) * 0.95,
    x_pos = min(Group, na.rm = TRUE) + 0.1,
    .groups = "drop"
  )

cor_results <- cor_results %>%
  left_join(cor_label_pos, by = "Protein") %>%
  mutate(label = paste0("r = ", round(cor, 2), "\n",
                        ifelse(p.value < 0.001, "p < 0.001", paste0("p = ", round(p.value, 3)))))

# Plot per protein
p_corr_135251 <- ggplot(expr_long, aes(x = Group, y = Zscore)) +
  geom_point(alpha = 0.7, color = "#2C7BB6", size = 2.5,
             position = position_jitter(width = 0.1, height = 0)) +
  geom_smooth(method = "lm", color = "#D7191C", fill = "#FDECEC",
              se = TRUE, linewidth = 1.2, alpha = 0.3) +
  geom_text(
    data = cor_results,
    aes(x = x_pos, y = y_pos, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 4.5,
    color = "black", fontface = "bold", lineheight = 0.9
  ) +
  facet_wrap(~ Protein, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = 0:4, labels = 0:4) +
  labs(
    title   = "DEG expression correlation with liver fibrosis stage",
    x       = "Fibrosis stage (0–4)",
    y       = "Standardized expression (Z-score)",
    caption = "Data source: GSE135251"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

print(p_corr_135251)


############################################################
# Part C. GSE135251 — Correlation vs NAS (0–8)
############################################################
d2 <- fread("C:\\Users\\LENOVO\\Desktop\\活检蛋白肝/GEO/GSE135251.csv")
d2$NAS <- Recode(d2$NAS,
                 "nas score: 0::0","nas score: 1::1","nas score: 2::2","nas score: 3::3",
                 "nas score: 4::4","nas score: 5::5","nas score: 6::6","nas score: 7::7","nas score: 8::8",
                 to.numeric = FALSE
)

d2 <- d2 %>%
  mutate(Group = as.numeric(NAS)) %>%
  mutate(across(all_of(proteins), ~ as.numeric(as.character(.))))

expr_long <- d2 %>%
  select(Group, all_of(proteins)) %>%
  mutate(across(all_of(proteins), ~ log2(. + 1))) %>%
  pivot_longer(cols = -Group, names_to = "Protein", values_to = "Expression") %>%
  group_by(Protein) %>%
  mutate(Zscore = scale(Expression)[, 1]) %>%
  ungroup()

cor_results <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    cor    = cor.test(Expression, Group, method = "pearson")$estimate,
    p.value= cor.test(Expression, Group, method = "pearson")$p.value,
    .groups = "drop"
  )

cor_label_pos <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    y_pos = max(Zscore, na.rm = TRUE) * 0.95,
    x_pos = min(Group, na.rm = TRUE) + 0.1,
    .groups = "drop"
  )

cor_results <- cor_results %>%
  left_join(cor_label_pos, by = "Protein") %>%
  mutate(label = paste0("r = ", round(cor, 2), "\n",
                        ifelse(p.value < 0.001, "p < 0.001", paste0("p = ", round(p.value, 3)))))

p_corr_NAS <- ggplot(expr_long, aes(x = Group, y = Zscore)) +
  geom_point(alpha = 0.7, color = "#2C7BB6", size = 2.5,
             position = position_jitter(width = 0.1, height = 0)) +
  geom_smooth(method = "lm", color = "#D7191C", fill = "#FDECEC",
              se = TRUE, linewidth = 1.2, alpha = 0.3) +
  geom_text(
    data = cor_results,
    aes(x = x_pos, y = y_pos, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 4.5,
    color = "black", fontface = "bold", lineheight = 0.9
  ) +
  facet_wrap(~ Protein, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = 0:8, labels = 0:8) +
  labs(
    title   = "DEG expression correlation with NAS",
    x       = "NAS (0–8)",
    y       = "Standardized expression (Z-score)",
    caption = "Data source: GSE135251"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

print(p_corr_NAS)


############################################################
# Part D. GSE240729 — Correlation & ROC
############################################################
d2 <- fread("C:\\Users\\LENOVO\\Desktop\\活检蛋白肝/GEO/GSE240729.csv")
d2 <- drop_row(d2, d2$Group == "")

# Recode fibrosis stage to 0–4
d2$Group <- Recode(d2$Group, "F0::0", "F1::1", "F2::2", "F3::3", "F4::4", to.numeric = FALSE)

# Ensure numeric
d2 <- d2 %>%
  mutate(Group = as.numeric(Group)) %>%
  mutate(across(all_of(proteins), ~ as.numeric(as.character(.))))

# Long + Z-score
expr_long <- d2 %>%
  select(Group, all_of(proteins)) %>%
  mutate(across(all_of(proteins), ~ log2(. + 1))) %>%
  pivot_longer(cols = -Group, names_to = "Protein", values_to = "Expression") %>%
  group_by(Protein) %>%
  mutate(Zscore = scale(Expression)[, 1]) %>%
  ungroup()

# Correlations
cor_results <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    cor    = cor.test(Expression, Group, method = "pearson")$estimate,
    p.value= cor.test(Expression, Group, method = "pearson")$p.value,
    .groups = "drop"
  )

cor_label_pos <- expr_long %>%
  group_by(Protein) %>%
  summarise(
    y_pos = max(Zscore, na.rm = TRUE) * 0.95,
    x_pos = min(Group, na.rm = TRUE) + 0.1,
    .groups = "drop"
  )

cor_results <- cor_results %>%
  left_join(cor_label_pos, by = "Protein") %>%
  mutate(label = paste0("r = ", round(cor, 2), "\n",
                        ifelse(p.value < 0.001, "p < 0.001", paste0("p = ", round(p.value, 3)))))

p_corr_240729 <- ggplot(expr_long, aes(x = Group, y = Zscore)) +
  geom_point(alpha = 0.7, color = "#2C7BB6", size = 2.5,
             position = position_jitter(width = 0.1, height = 0)) +
  geom_smooth(method = "lm", color = "#D7191C", fill = "#FDECEC",
              se = TRUE, linewidth = 1.2, alpha = 0.3) +
  geom_text(
    data = cor_results,
    aes(x = x_pos, y = y_pos, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 4.5,
    color = "black", fontface = "bold", lineheight = 0.9
  ) +
  facet_wrap(~ Protein, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = 0:4, labels = 0:4) +
  labs(
    title   = "DEG expression correlation with liver fibrosis stage",
    x       = "Fibrosis stage (0–4)",
    y       = "Standardized expression (Z-score)",
    caption = "Data source: GSE240729"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 13),
    strip.text = element_text(face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

print(p_corr_240729)

# Binary grouping for ROC: 0–2 = 0 (mild), 3–4 = 1 (advanced)
d2$Group <- as.character(d2$Group)
d2$Group <- Recode(d2$Group, "0::0","1::0","2::0","3::1","4::1", to.numeric = FALSE)

# ROC for GSE240729
roc_results_240729 <- data.frame(Protein = character(), AUC = numeric(), CI_lower = numeric(), CI_upper = numeric())
roc_list_240729 <- list()

for (protein in proteins) {
  if (!protein %in% names(d2)) next
  roc_obj <- roc(
    response = d2$Group,
    predictor = d2[[protein]],
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  ci <- ci.auc(roc_obj)
  roc_results_240729 <- rbind(roc_results_240729, data.frame(
    Protein = protein,
    AUC     = round(auc(roc_obj), 3),
    CI_lower= round(ci[1], 3),
    CI_upper= round(ci[3], 3)
  ))
  roc_list_240729[[protein]] <- roc_obj
}

roc_plot_240729 <- ggroc(roc_list_240729, legacy.axes = TRUE, size = 1.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", size = 1) +
  scale_color_manual(
    name = NULL,
    values = protein_colors,
    labels = paste0(names(roc_list_240729), " (AUC = ", sapply(roc_list_240729, function(x) round(x$auc, 3)), ")")
  ) +
  labs(
    title = "Diagnostic performance of four DEGs",
    x = "1 - Specificity (False positive rate)",
    y = "Sensitivity (True positive rate)",
    caption = "Data source: GSE240729"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.caption = element_text(hjust = 1, color = "grey50", size = 11),
    panel.grid.major = element_line(color = "grey93", size = 0.3),
    axis.line    = element_line(color = "black", size = 0.8),
    axis.ticks   = element_line(color = "black", size = 0.8),
    legend.position = "right",
    legend.title    = element_text(size = 12, face = "bold"),
    legend.text     = element_text(size = 11),
    legend.key      = element_rect(fill = "white")
  ) +
  coord_equal(ratio = 0.8) +
  annotate("text", x = 0.7, y = 0.3, label = "Reference line (AUC = 0.5)", color = "black", size = 4.5) +
  guides(color = guide_legend(override.aes = list(size = 2), title.position = "top", title.hjust = 0.5))_
