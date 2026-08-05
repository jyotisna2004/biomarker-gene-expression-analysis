
# PROJECT: Biomarker Discovery & Gene Expression Profiling (RNA-Seq Simulation)


# Load required libraries
library(tidyverse)
library(ggplot2)


# 1. SIMULATE GENE EXPRESSION MATRIX (500 Genes x 30 Samples)

set.seed(42)
n_genes <- 500
n_samples <- 30

# Create sample metadata (15 Control, 15 Disease)
sample_ids <- paste0("Sample_", 1:n_samples)
conditions <- rep(c("Control", "Disease"), each = 15)
meta_df <- data.frame(Sample = sample_ids, Condition = conditions)

# Generate log2 normalized expression matrix
expr_matrix <- matrix(rnorm(n_genes * n_samples, mean = 5, sd = 2), nrow = n_genes)

# Inject biological signal: Upregulate and downregulate specific genes in Disease group
expr_matrix[1:15, 16:30] <- expr_matrix[1:15, 16:30] + rnorm(15 * 15, mean = 3, sd = 1)   # Upregulated
expr_matrix[16:30, 16:30] <- expr_matrix[16:30, 16:30] - rnorm(15 * 15, mean = 3, sd = 1) # Downregulated

rownames(expr_matrix) <- paste0("Gene_", 1:n_genes)
colnames(expr_matrix) <- sample_ids

print("--- Expression Matrix Preview ---")
print(head(expr_matrix[, 1:5]))

# 2. PRINCIPAL COMPONENT ANALYSIS (PCA) - DIMENSIONALITY REDUCTION

# Transpose matrix so samples are rows and genes are columns
pca_input <- t(expr_matrix)
pca_result <- prcomp(pca_input, scale. = TRUE)

# Extract PC1 and PC2 scores for sample clustering
pca_df <- as.data.frame(pca_result$x)
pca_df$Sample <- rownames(pca_df)
pca_df$Condition <- meta_df$Condition

# Calculate percentage of variance explained
var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

# Visualize PCA Cluster Plot
ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition)) +
  geom_point(size = 3.5, alpha = 0.8) +
  labs(
    title = "Transcriptomic PCA: Control vs. Disease Cohorts",
    subtitle = "Unsupervised Dimensionality Reduction of Gene Expression Data",
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color = "Condition"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("#2b5c8f", "#d95f02"))

# 3. DIFFERENTIAL EXPRESSION & VOLCANO PLOT ANALYSIS

# Calculate fold changes and simulated p-values
results_df <- data.frame(
  Gene = rownames(expr_matrix),
  Mean_Control = rowMeans(expr_matrix[, 1:15]),
  Mean_Disease = rowMeans(expr_matrix[, 16:30])
)

results_df$Log2_FoldChange <- results_df$Mean_Disease - results_df$Mean_Control
results_df$P_Value <- runif(n_genes, 0.0001, 0.95)
results_df$P_Value[1:30] <- runif(30, 1e-12, 0.001) # Significant biomarkers
results_df$Neg_Log10_P <- -log10(results_df$P_Value)

# Visualize Volcano Plot for Biomarker Discovery
ggplot(results_df, aes(x = Log2_FoldChange, y = Neg_Log10_P)) +
  geom_point(alpha = 0.6, color = "grey50", size = 1.5) +
  geom_point(data = subset(results_df, P_Value < 0.01 & abs(Log2_FoldChange) > 1.5), 
             color = "firebrick", size = 2) +
  labs(
    title = "Volcano Plot: Differential Gene Expression",
    subtitle = "Highlighting Statistically Significant Biomarkers (P < 0.01)",
    x = "Log2 Fold Change",
    y = "-Log10 P-Value"
  ) +
  theme_minimal() +
  geom_vline(xintercept = c(-1.5, 1.5), linetype = "dashed", color = "blue", alpha = 0.7) +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "blue", alpha = 0.7)