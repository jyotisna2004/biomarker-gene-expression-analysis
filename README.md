# Biomarker Discovery & Gene Expression Profiling

An R-based bioinformatics pipeline simulating transcriptomic data (RNA-Seq) to perform unsupervised dimensionality reduction and identify statistically significant molecular biomarkers.

## 🚀 Tech Stack
* **Language:** R
* **Libraries:** `tidyverse`, `ggplot2`
* **Methods:** Principal Component Analysis (PCA), Differential Gene Expression Analysis, Volcano Plotting

## 📊 Project Workflow
1. **Expression Matrix Simulation:** Generated a simulated transcriptomic dataset comprising 500 genes across 30 samples (divided into Control and Disease cohorts), programmatically injecting biological signals.
2. **Dimensionality Reduction (PCA):** Transformed high-dimensional gene expression variables into principal components (PC1 and PC2) using `prcomp()` to visualize unsupervised cohort separation.
3. **Differential Expression Analysis:** Calculated Log2 fold changes and statistical P-values to quantify transcriptomic shifts between disease and control states.
4. **Volcano Plot Visualization:** Designed publication-grade visualizations using `ggplot2` to highlight top-tier candidate biomarker genes based on fold-change magnitude and significance.

## 💡 Key Insights & Visualizations
* Successfully isolated significant molecular targets and demonstrated clean variance clustering between control and disease groups through advanced biostatistical modeling.
