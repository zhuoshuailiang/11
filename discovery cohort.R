####################################################
## =========================
##  Environment & Packages
## =========================
suppressPackageStartupMessages({
  library(limma)
  library(tidyverse)
  library(readr)
  library(pheatmap)
  library(data.table)
  library(pROC)
  library(glmnet)
  library(caret)
})

####################################################
## =========================
##  Part 1. limma: DEPs (Advanced vs Mild)
## =========================

# 1) Expression matrix: rows = proteins, columns = samples
#    Example columns: protein_id, S1, S2, ..., Sn
expr <- read_csv("proteomics_expression.csv")     # <-- replace with your file
expr_mat <- expr %>%
  column_to_rownames("protein_id") %>%
  as.matrix()

# 2) Sample metadata: must include sample_id and Group ("Advanced"/"Mild")
#    Optionally covariates: Age, Sex, BMI ...
pheno <- read_csv("sample_metadata.csv")          # <-- replace with your file

# Align sample order
expr_mat <- expr_mat[, pheno$sample_id]

# If your matrix is NOT log2 already, log2-transform once here:
# expr_mat <- log2(expr_mat + 1)

# Design: set "Mild" as reference, compare "Advanced" vs "Mild"
pheno$Group <- factor(pheno$Group, levels = c("Mild", "Advanced"))
design <- model.matrix(~ Group, data = pheno)
colnames(design)  # "(Intercept)", "GroupAdvanced"

# If you need covariate adjustment (example):
# pheno$Sex <- factor(pheno$Sex, levels = c("Female","Male"))
# design <- model.matrix(~ Group + Age + Sex + BMI, data = pheno)

# Optional: remove batch effect if pheno$Batch exists
# expr_mat <- removeBatchEffect(expr_mat, batch = pheno$Batch, design = design)

# Fit linear model + empirical Bayes
fit  <- lmFit(expr_mat, design)
fit2 <- eBayes(fit)

# Extract Advanced vs Mild using "GroupAdvanced"
tab <- topTable(fit2, coef = "GroupAdvanced", n = Inf, sort.by = "P") %>%
  rownames_to_column("Protein") %>%
  mutate(direction = ifelse(logFC > 0, "Up_in_Advanced", "Down_in_Advanced"))

# Thresholds
fdr_cut <- 0.05
lfc_cut <- 0.5
dep <- tab %>% filter(adj.P.Val < fdr_cut & abs(logFC) >= lfc_cut)

# Export results
write_csv(tab, "limma_all_proteins.csv")
write_csv(dep, "limma_DEPs_Advanced_vs_Mild.csv")

# Volcano plot
vol <- tab %>%
  mutate(sig = case_when(
    adj.P.Val < fdr_cut & logFC >=  lfc_cut ~ "Up",
    adj.P.Val < fdr_cut & logFC <= -lfc_cut ~ "Down",
    TRUE                                    ~ "NS"
  ))

ggplot(vol, aes(x = logFC, y = -log10(adj.P.Val), color = sig)) +
  geom_point(alpha = 0.7, size = 1.2) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed") +
  scale_color_manual(values = c(Up="#E64B35FF", Down="#4DBBD5FF", NS="grey70")) +
  labs(title = "DEPs: Advanced vs Mild (limma)",
       x = "log2 fold change (Advanced/Mild)",
       y = "-log10(FDR)") +
  theme_minimal(base_size = 12)

# Heatmap (Top N DEPs by FDR)
topN <- 40
top_prots <- dep %>% arrange(adj.P.Val) %>% slice_head(n = topN) %>% pull(Protein)
mat_top <- expr_mat[top_prots, ]
# Z-score by row for pattern visualization
mat_top <- t(scale(t(mat_top)))

ann_col <- data.frame(Group = pheno$Group)
rownames(ann_col) <- pheno$sample_id

pheatmap(mat_top,
         color = colorRampPalette(c("#3C5488FF","white","#E64B35FF"))(50),
         annotation_col = ann_col,
         show_rownames = TRUE, show_colnames = FALSE,
         fontsize_row = 7, fontsize_col = 8,
         main = sprintf("Top %d DEPs (Advanced vs Mild)", topN))

####################################################
## =========================
##  Part 2. Biopsy cohort ROC (IGFBP7, IGF1, Residual)
## =========================

# Load biopsy set (binary outcome: d2$fibro as 0/1)
d2 <- fread("roc.csv")  # <-- replace path if needed

# Residualize IGFBP7 by IGF1 (optional)
fit_resid <- lm(IGFBP7 ~ IGF1, data = d2)
d2$IGFBP7_resid <- residuals(fit_resid)

# Outcome as factor with levels 0/1 for pROC
d2$Group <- factor(d2$fibro, levels = c(0, 1))

protein_colors <- c(
  "IGFBP7"        = "#E74C3C",
  "IGFBP7_resid"  = "purple",
  "IGF1"          = "#3498DB"
)

proteins <- c("IGFBP7", "IGF1", "IGFBP7_resid")

# Compute ROC + 95% CI for each marker (allow opposite direction for IGF1)
roc_list <- list()
results  <- tibble(Protein = character(), AUC = double(), CI_lower = double(), CI_upper = double())

for (protein in proteins) {
  if (!protein %in% names(d2)) next
  dir_val <- ifelse(protein == "IGF1", ">", "<")  # assume higher IGF1 implies lower risk
  roc_obj <- roc(response = d2$Group,
                 predictor = d2[[protein]],
                 levels = c(0, 1),
                 direction = dir_val,
                 quiet = TRUE)
  ci <- ci.auc(roc_obj)
  
  results <- bind_rows(results,
                       tibble(Protein = protein,
                              AUC = round(as.numeric(auc(roc_obj)), 3),
                              CI_lower = round(ci[1], 3),
                              CI_upper = round(ci[3], 3)))
  roc_list[[protein]] <- roc_obj
}

print(results)

# ROC plot
ggroc(roc_list, legacy.axes = TRUE, size = 1.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              color = "grey60", size = 1) +
  scale_color_manual(
    name = NULL,
    values = protein_colors,
    labels = paste0(names(roc_list), " (AUC = ",
                    sapply(roc_list, function(x) round(as.numeric(x$auc), 3)), ")")
  ) +
  labs(
    title = "Diagnostic Performance of Candidate Markers",
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    panel.grid.major = element_line(color = "grey93", size = 0.3),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    legend.position = "right"
  ) +
  coord_equal(ratio = 0.8)

####################################################
## =========================
##  Part 3. ROC screen for a protein panel
## =========================

# Define the protein list to screen
proteins <- c(
  "FBLN5","FAP","THBS2","CXCL6","EFEMP1","LUM","JAG1","METTL24","LAMC2","C7",
  "SPON1","NFASC","CXCL8","ESRP1","PTK7","CCL21","CCL19","SVEP1","CHST4","VWF",
  "MFAP4","FLRT2","FSTL3","IGFBP7","AKR1B10","PLAU","CLSTN2","GOLM1","IGSF3","ITIH5",
  "SEMA7A","SLIT2","CHST9","TIMP1","DCN","FRZB","MFGE8","NQO1","GPC3","GDF15",
  "SLAMF8","NTS","CHI3L1","FSTL1","HTRA1","CHRDL2","MDK","CADM1","LRRC32","IL3RA",
  "PLXNC1","TNFSF15","ADAMTSL2","NEO1","MRC2","CA11","LRRC4C","CDCP1","ROBO1","SEMA4D",
  "C1QTNF5","TREM2","LOXL2","FUT3","SCARF2","FJX1","PCDH9","CD8A","UNC5B","A2M",
  "LTBP4","GALNT16","GZMA","S100A11","HEXB","FCN2","CLEC4G","PARP16","CCL23","IGFALS",
  "HHIP","APOA5","KDR","PCOLCE2","AZGP1","APOF","ALAD","EMC4","GOSR1","APOM","ANG",
  "CFHR4","IGFBP3","SERPINF2","SERPINC1","F10","NAT1","CEBPB","TGFBR3","RBP4","C1R",
  "CXCL16","ZHX3","CPB2","BLVRB","NDUFB4","CALCOCO2","GCK","MASP1","MARCKSL1","SNX17",
  "KDSR","AGT","APCS","ALDH5A1","PLG","CFD","LTBR","ST3GAL6","CDC42BPB","F7","SECTM1",
  "RAB3A"
)

# Compute ROC + 95% CI for each protein against d2$fibro
panel_res <- tibble(Protein = character(), AUC = double(), CI_lower = double(), CI_upper = double())
for (protein in proteins) {
  if (!protein %in% names(d2)) next
  roc_obj <- roc(response = d2$fibro, predictor = d2[[protein]], quiet = TRUE)
  ci <- ci.auc(roc_obj)
  panel_res <- bind_rows(panel_res,
                         tibble(Protein = protein,
                                AUC = round(as.numeric(auc(roc_obj)), 3),
                                CI_lower = round(ci[1], 3),
                                CI_upper = round(ci[3], 3)))
}
print(panel_res)

####################################################
## =========================
##  Part 4. LASSO with 10-fold CV (log2 first)
## =========================

# Matrix X (features) and outcome y
# IMPORTANT: log2-transform intensities BEFORE LASSO to stabilize variance
X <- as.matrix(d2[, ..proteins])
X <- log2(X)   # <-- log2 first
y <- d2[["fibro"]]  # binary outcome (0/1)

set.seed(4)
cv_fit <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10)  # LASSO (L1)

# Prepare CV curve data
cv_data <- data.frame(
  lambda = cv_fit$lambda,
  cvm    = cv_fit$cvm,
  cvup   = cv_fit$cvup,
  cvlo   = cv_fit$cvlo
) %>%
  mutate(log_lambda = log(lambda))

lambda_min  <- log(cv_fit$lambda.min)
lambda_1se  <- log(cv_fit$lambda.1se)

# CV plot
ggplot(cv_data, aes(x = log_lambda, y = cvm)) +
  geom_point(size = 2, color = "#0072B5") +
  geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.1, color = "#0072B5") +
  geom_vline(xintercept = lambda_min,  linetype = "dashed", color = "tomato2",  linewidth = 1) +
  geom_vline(xintercept = lambda_1se,  linetype = "dashed", color = "steelblue", linewidth = 1) +
  annotate("text", x = lambda_min, y = max(cv_data$cvm), label = "lambda.min",
           hjust = -0.1, color = "tomato2", size = 5) +
  annotate("text", x = lambda_1se, y = max(cv_data$cvm) - 0.01, label = "lambda.1se",
           hjust = -0.1, color = "steelblue", size = 5) +
  labs(title = "10-Fold Cross-Validation for LASSO",
       x = "log(lambda)",
       y = "Mean Cross-Validated Error") +
  theme_minimal(base_size = 13)

# Non-zero coefficients at lambda.1se
lasso_coef <- coef(cv_fit, s = "lambda.1se")
selected_lasso <- rownames(lasso_coef)[lasso_coef[, 1] != 0]
selected_lasso <- setdiff(selected_lasso, "(Intercept)")

# Coefficient path (all lambdas)
plot(cv_fit$glmnet.fit, xvar = "lambda", label = TRUE)
abline(v = log(cv_fit$lambda.1se), col = "red", lty = 2)
abline(v = log(cv_fit$lambda.min), col = "blue", lty = 2)
legend("topright", legend = c("lambda.1se", "lambda.min"),
       col = c("red", "blue"), lty = 2, cex = 0.8)

# Bar plot of non-zero coefficients at lambda.1se
coef_data <- coef(cv_fit, s = "lambda.1se") %>%
  as.matrix() %>%
  as.data.frame() %>%
  tibble::rownames_to_column("feature") %>%
  rename(coefficient = colnames(.)[2]) %>%
  filter(feature != "(Intercept)") %>%
  arrange(desc(abs(coefficient))) %>%
  filter(coefficient != 0)

ggplot(coef_data,
       aes(x = reorder(feature, coefficient),
           y = coefficient,
           fill = ifelse(coefficient > 0, "Positive", "Negative"))) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(coefficient, 3),
                hjust = ifelse(coefficient > 0, -0.2, 1.2)),
            size = 3.5) +
  scale_fill_manual(values = c("Positive" = "tomato2", "Negative" = "steelblue")) +
  coord_flip() +
  labs(title = "LASSO Coefficient Importance (lambda.1se)",
       subtitle = paste("Selected features:", paste(selected_lasso, collapse = ", ")),
       x = NULL, y = "Coefficient", fill = "Effect") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold", size = 13),
        legend.position = "top")

cat("Selected features by LASSO (lambda.1se):\n")
print(selected_lasso)

####################################################
## =========================
##  Part 5. Example “protein_score” & ROC
## =========================
# If you already have a pre-specified linear score from LASSO (example below),
# compute a combined score and evaluate ROC. Replace coefficients with yours.

# Example combined score (replace with your fitted coefficients)
# d2$protein_score <- 0.2089180*d2$MFAP4 + 0.3394340*d2$IGFBP7 +
#                     1.1297300*d2$ADAMTSL2 + 0.1307636*d2$CLSTN2 - 20.6226146

# Evaluate ROC for the combined score (if computed)
# roc_obj <- roc(d2$fibro, d2$protein_score)
# auc_value <- auc(roc_obj)
# ci_value  <- ci.auc(roc_obj)
# plot(roc_obj, main = paste("ROC Curve (AUC =", round(auc_value, 3), ")"))
