####################差异蛋白与差异代谢物相关性分析################################
#########################筛选显著相关的蛋白代谢对##############################
library(tidyverse)
library(pheatmap)
library(openxlsx)
protein_expr <- read.csv("protein_expr.csv", row.names = 1, check.names = FALSE)
metabolite_expr <- read.csv("metabolite_expr.csv", row.names = 1, check.names = FALSE)
protein_expr <- as.matrix(protein_expr)
metabolite_expr <- as.matrix(metabolite_expr)
common_samples <- intersect(colnames(protein_expr), colnames(metabolite_expr))
protein_expr <- protein_expr[, common_samples]
metabolite_expr <- metabolite_expr[, common_samples]
cor_matrix <- cor(t(protein_expr), t(metabolite_expr), method = "spearman")
p_matrix <- matrix(NA, nrow = nrow(cor_matrix), ncol = ncol(cor_matrix),
                   dimnames = list(rownames(cor_matrix), colnames(cor_matrix)))
for (i in rownames(cor_matrix)) {
  for (j in colnames(cor_matrix)) {
    x <- as.numeric(unlist(protein_expr[i, ]))
    y <- as.numeric(unlist(metabolite_expr[j, ]))
    test <- suppressWarnings(cor.test(x, y, method = "spearman"))
    p_matrix[i, j] <- test$p.value
  }
}
cor_df <- as.data.frame(as.table(cor_matrix)) %>%
  rename(Protein = Var1, Metabolite = Var2, Correlation = Freq)

p_df <- as.data.frame(as.table(p_matrix)) %>%
  rename(Protein = Var1, Metabolite = Var2, Pvalue = Freq)
combined_df <- left_join(cor_df, p_df, by = c("Protein", "Metabolite"))%>%
  filter(!is.na(Correlation), !is.na(Pvalue))
combined_df <- combined_df %>%
  mutate(FDR = p.adjust(Pvalue, method = "BH"))
filtered_df <- combined_df %>%
  filter(abs(Correlation) > 0.75, FDR < 0.05) %>%
  arrange(desc(abs(Correlation)))

selected_proteins <- unique(filtered_df$Protein)
selected_metabolites <- unique(filtered_df$Metabolite)
cor_sub <- cor_matrix[selected_proteins, selected_metabolites, drop = FALSE]
# ---- 导出Excel：包含全部配对+筛选后的显著对+子矩阵 ----
write.xlsx(list(
  filtered_pairs = filtered_df,  
  all_pairs = combined_df,      
  cor_submatrix = as.data.frame(cor_sub) %>% rownames_to_column("Protein")
), file = "protein_metabolite_correlations.xlsx", rowNames = FALSE)
