# Code for: Integrated multi-scale network analysis of proteomic and metabolomic profiles uncovers metabolic dysregulation module and candidate tissue-associated biomarkers for gastric cancer

## Overview
This repository contains R scripts for WGCNA, LASSO, and ROC analysis to identify candidate tissue-associated biomarkers in gastric cancer.

## Requirements & Dependencies
- R (version 4.3.2) and RStudio.
- Cytoscape (for network visualization).
- R packages: `WGCNA`, `glmnet`, `pROC`, `ggplot2`, `dplyr`, `tidyr`, `logistf`.

## Data Availability
Due to ethical restrictions, raw data cannot be shared. Processed, de-identified matrices are available in the Supplementary Materials (S1 Data, S2 Data, S3 Data).

## Network Construction of GC-specific functional multi-scale module(GCFM)
The GCFM was constructed by integrating prior knowledge and data-driven correlations:
1. The molecules within the brown module were mapped to the GC-specific MPI-PPI network to extract curated interactions.
2. Spearman correlation was calculated for proteins and metabolites within the module. Significant pairs (|r| > 0.75, FDR-adjusted p < 0.05) were extracted using `02_Correlation_Analysis.R`.
3. All edges (curated interactions and correlation pairs) were imported into **Cytoscape** to visualize and analyze the GCFM network.

## How to Run the Code
Run the scripts in the `scripts/` folder sequentially:
1. `01_WGCNA_Network_Analysis.R`: Builds the co-expression network and identifies the brown module.
2. `02_Correlation_Analysis.R`: Calculates Spearman correlations and exports the significant protein-metabolite edges.
3. `03_LASSO_and_Bootstrap_Analysis.R`: Prioritizes candidate markers using LASSO and performs bootstrap optimism correction to evaluate internal model performance.
4. `04_ROC_and_Expression_Validation.R`: Calculates AUCs and 95% CIs (DeLong method), and generates ROC curves and expression boxplots for external validation cohorts.

## License
This project is licensed under the MIT License - see the LICENSE file for details.








