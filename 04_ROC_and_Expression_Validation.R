######################### 发现集与外部数据集ROC分析 #########################
######################### 1.蛋白质数据集ROC曲线######################### 
library(pROC)
library(logistf)
library(RColorBrewer)
# 读取数据
data <- read.csv("protein.csv")
# 指定标签列和变量名
label <- data$cancer  # 标签列
vars <- c("ABCD1","MMP12","DMBT1","CGNL1","MICOS13","ND6") 
colors <- c("#00BFC4", "#B45100", "#4433BB",
            "#DD55BB", "#99D600", "#E6AB02")
# 设置图形参数
tiff(filename = "ROC Curves for 6 proteins in proteomic dataset with CI.tiff",
     width = 7, height = 7, units = "in",
     res = 300, compression = "lzw")
par(mfrow = c(1,1),
    cex.axis = 1.6,
    cex.lab  = 1.8,
    mgp = c(2.2, 0.7, 0))
plot(0, 0, type="n", xlab="1 - Specificity", ylab="Sensitivity", 
     xlim=c(0,1), ylim=c(0,1), main="ROC Curves in the proteomic dataset",
     cex.main=2, font.main=2)
axis(1, lwd = 2.5)
axis(2, lwd = 2.5)
box(lwd = 2.5)
abline(a=0, b=1, lty=2, col="gray",lwd=1.9)
legend_labels <- character(length(vars))
for (i in seq_along(vars)) {
  predictor <- data6[[vars[i]]]
  roc_obj <- roc(label, predictor, quiet=TRUE)
  lines(1 - roc_obj$specificities, roc_obj$sensitivities, col=colors[i], lwd=2.5)
  auc_val <- as.numeric(auc(roc_obj))
  ci_val <- as.numeric(ci.auc(roc_obj, method = "delong"))
  legend_labels[i] <- sprintf("%s: %.3f (%.3f-%.3f)", vars[i], auc_val, ci_val[1], ci_val[3])
  cat(sprintf("%s -> AUC: %.3f, 95%% CI: %.3f-%.3f\n", vars[i], auc_val, ci_val[1], ci_val[3]))
}
legend("bottomright",
       legend = legend_labels,
       col = colors,
       lwd = 2.5,
       cex = 1.15,          
       y.intersp = 1.2,  
       bty = "n")         
dev.off()
legend("bottomright",legend = legend_labels,col = legend_cols,lwd = legend_lwd,
       lty = legend_lty,cex = 1.15,bty = "n",bg = "white", inset = c(0, 0)) 

######################### 2.GEO数据集ROC曲线 ######################### 
# 读取数据
data <- read.csv("GEO.csv")
label <- data$cancer 
vars <- c("ABCD1","CGNL1","MICOS13", "MMP12","PLAAT3","DMBT1", "BMX") 
colors <- c("#00BFC4","#B45100","#4433BB","#DD55BB","#99D600","#1E90FF","#E6AB02")
# 设置图形参数
tiff(filename = "ROC Curves for 6 proteins in GEO with CI.tiff",
     width = 7, height = 7, units = "in",
     res = 300, compression = "lzw")
par(mfrow = c(1,1),
    cex.axis = 1.6,
    cex.lab  = 1.8,
    mgp = c(2, 0.6, 0))
plot(0, 0, type="n", xlab="1 - Specificity", ylab="Sensitivity", 
     xlim=c(0,1), ylim=c(0,1), main="ROC curves in the GEO dataset",
     cex.main=2, font.main=2)
axis(1, lwd = 2.5)
axis(2, lwd = 2.5)
box(lwd = 2.5)
abline(a=0, b=1, lty=2, col="gray", lwd=1.9)
legend_labels <- character(length(vars))
for (i in seq_along(vars)) {
  predictor <- data6[[vars[i]]]
  roc_obj <- roc(label, predictor, quiet=TRUE)
  lines(1 - roc_obj$specificities, roc_obj$sensitivities, col=colors[i], lwd=2.5)
  auc_val <- as.numeric(auc(roc_obj))
  ci_val <- as.numeric(ci.auc(roc_obj, method = "delong"))
  legend_labels[i] <- sprintf("%s: %.3f (%.3f-%.3f)", vars[i], auc_val, ci_val[1], ci_val[3])
  cat(sprintf("%s -> AUC: %.3f, 95%% CI: %.3f-%.3f\n", vars[i], auc_val, ci_val[1], ci_val[3]))
}
# 添加图例
legend("bottomright",legend = legend_labels,col = colors,lwd = 2.5,
       cex = 1.15,y.intersp = 1.1,bty = "n")
dev.off()

#########################  3.TCGA数据集ROC曲线 ######################### 
data <- read.csv("TCGA.csv")
# 指定标签列和变量名
label <- data$cancer  # 标签列
vars <- c("MMP12","ABCD1","PLAAT3","CGNL1","ND6","DMBT1","BMX","MICOS13") 
colors <- c("#00BFC4","#B45100","#4433BB","#DD55BB","#99D600","#1E90FF","#E6AB02","#E64B35")
# 设置图形参数
tiff(filename = "1ROC Curves for 8 proteins in TCGA with CI.tiff",
     width = 7, height = 7, units = "in",
     res = 300, compression = "lzw")
par(mfrow = c(1,1),
    cex.axis = 1.6,
    cex.lab  = 1.8) 
par(mgp = c(2, 0.6, 0)) 
plot(0, 0, type="n", xlab="1 - Specificity", ylab="Sensitivity", 
     xlim=c(0,1), ylim=c(0,1), main="ROC Curves in the TCGA and GTEx databases",
     cex.main=2, font.main=2)
axis(1, lwd = 2.5)
axis(2, lwd = 2.5)
box(lwd = 2.5)
abline(a=0, b=1, lty=2, col="gray", lwd=1.9)
legend_labels <- character(length(vars))
for (i in seq_along(vars)) {
  predictor <- data6[[vars[i]]]
  roc_obj <- roc(label, predictor, quiet=TRUE)
  lines(1 - roc_obj$specificities, roc_obj$sensitivities, col=colors[i], lwd=2.5)
  auc_val <- as.numeric(auc(roc_obj))
  ci_val <- as.numeric(ci.auc(roc_obj, method = "delong"))
  legend_labels[i] <- sprintf("%s: %.3f (%.3f-%.3f)", vars[i], auc_val, ci_val[1], ci_val[3])
  cat(sprintf("%s -> AUC: %.3f, 95%% CI: %.3f-%.3f\n", vars[i], auc_val, ci_val[1], ci_val[3]))
}
legend("bottomright",legend = legend_labels,col = colors,lwd = 2.5,
       cex = 1.12,y.intersp = 1.05,bty = "n")
dev.off()

#########################  4.TCGA(paired)数据集ROC曲线 ######################### 
data6 <- read.csv("E:/LASSO/TCGA-paired.csv")
# 指定标签列和变量名
label <- data$cancer 
vars <- c("MMP12","ABCD1","PLAAT3","CGNL1","ND6","DMBT1","BMX","MICOS13") 
colors <- c("#00BFC4","#B45100","#4433BB","#DD55BB","#99D600","#1E90FF","#E6AB02","#E64B35")
roc_list <- list()
auc_vals <- numeric(length(vars))
ci_lower <- numeric(length(vars))
ci_upper <- numeric(length(vars))
for (i in seq_along(vars)) {
  predictor <- data6[[vars[i]]]
  roc_obj <- roc(label, predictor, quiet=TRUE)
  roc_list[[i]] <- roc_obj
  auc_val <- as.numeric(auc(roc_obj))
  ci_val <- as.numeric(ci.auc(roc_obj, method = "delong"))
  auc_vals[i] <- auc_val
  ci_lower[i] <- ci_val[1]
  ci_upper[i] <- ci_val[3]
  cat(sprintf("%s -> AUC: %.3f, 95%% CI: %.3f-%.3f\n", vars[i], auc_val, ci_val[1], ci_val[3]))}
ord_draw <- order(auc_vals)
idx_abcd1 <- which(vars == "ABCD1")
ord_draw <- c(setdiff(ord_draw, idx_abcd1), idx_abcd1)
# 选AUC最高的4个作为Top4高亮
idx_top <- order(auc_vals, decreasing = TRUE)[1:4]
# 线型：Top5实线(1)，其余虚线(2)
lty_vec <- ifelse(seq_along(vars) %in% idx_top, 1, 2)
tiff(filename = "ROC Curves for 8 proteins in paired TCGA with CI.tiff",
     width = 7, height = 7, units = "in",
     res = 300, compression = "lzw")
par(mfrow = c(1,1),
    cex.axis = 1.6,
    cex.lab  = 1.8)
par(mgp = c(2, 0.6, 0))  
plot(0, 0, type="n", xlab="1 - Specificity", ylab="Sensitivity", 
     xlim=c(0,1), ylim=c(0,1), main="ROC Curves in paired TCGA databases",
     cex.main=2, font.main=2) 
axis(1, lwd = 2.5)
axis(2, lwd = 2.5)
box(lwd = 2.5)
abline(a=0, b=1, lty=2, col="gray", lwd=1.9)
for (k in ord_draw) {
  r <- roc_list[[k]]
  x <- 1 - r$specificities
  y <- r$sensitivities
  if (k %in% idx_top) {
    col_k <- adjustcolor(colors[k], alpha.f = 0.8)
    lwd_k <- 3} else {
      col_k <- adjustcolor(colors[k], alpha.f = 0.40)
      lwd_k <- 2}
  lines(x, y, col = col_k, lwd = lwd_k, lty = lty_vec[k])}
legend_labels <- sprintf("%s: %.3f (%.3f-%.3f)", vars, auc_vals, ci_lower, ci_upper)
legend_cols <- colors
legend_cols[idx_top] <- adjustcolor(colors[idx_top], alpha.f = 0.8)
legend_cols[!seq_along(vars) %in% idx_top] <- adjustcolor(colors[!seq_along(vars) %in% idx_top], alpha.f = 0.4)
legend_lwd <- ifelse(seq_along(vars) %in% idx_top, 3, 2)
legend_lty <- lty_vec
# 添加图例
legend("bottomright",legend = legend_labels,col = legend_cols,lwd = legend_lwd,
       lty = legend_lty,cex = 1.12,y.intersp = 1.05,bty = "n")
dev.off()

###################### 5.本数据集roc曲线+CI（合并绘制）########################
label <- factor(data$cancer)
vars <- c("CGNL1","ABCD1","MMP12","ND6","DMBT1","PLAAT3","MICOS13","BMX","C08362")

colors <- c("#B45100","#00BFC4","#4433BB","#DD55BB","#99D600",
            "#1E90FF","#E6AB02","#999999","#000000")
data_model <- data[, c("cancer", vars)]
colnames(data_model) <- make.names(colnames(data_model))
label_model <- factor(data_model$cancer)
form <- as.formula(paste("cancer ~", paste(colnames(data_model)[-1], collapse = " + ")))
# ===== 计算单分子的 AUC 与 95% CI =====
roc_list <- vector("list", length(vars))
auc_vals <- numeric(length(vars))
ci_lower <- numeric(length(vars))
ci_upper <- numeric(length(vars))
for (i in seq_along(vars)) {
  predictor <- data[[vars[i]]]
  roc_list[[i]] <- roc(label, predictor, quiet = TRUE)
  auc_val <- as.numeric(auc(roc_list[[i]]))
  # 使用 DeLong 方法计算 95% CI
  ci_val <- as.numeric(ci.auc(roc_list[[i]], method = "delong"))
  auc_vals[i] <- auc_val
  ci_lower[i] <- ci_val[1]
  ci_upper[i] <- ci_val[3]}
# Top5（按AUC最高）
idx_top <- order(auc_vals, decreasing = TRUE)[1:5]
# 线型：Top5实线，其余虚线
lty_vec <- ifelse(seq_along(vars) %in% idx_top, 1, 2)
# 输出TIFF
tiff("ROC_Top5_highlight_with_CI.tiff", width = 7, height = 7, units = "in",
     res = 300, compression = "lzw")
par(mfrow = c(1,1), 
    cex.axis = 1.6, 
    cex.lab = 1.8) 
par(mgp = c(2.2, 0.7, 0))  
plot(0, 0, type="n",
     xlab="1 - Specificity", ylab="Sensitivity",
     xlim=c(0,1), ylim=c(0,1),
     main="ROC curves in the discovery cohort",
     cex.main=2, font.main=2,
     axes = FALSE) 
axis(1, lwd = 2.5, lwd.tick = 1.6)
axis(2, lwd = 2.5, lwd.tick = 1.6)
abline(a=0, b=1,lty = 1,lwd = 1.9,      col = "grey")
box(lwd = 2.5)
# ===== 绘图：Top5高亮，其余淡化 =====
for (k in ord_draw) {
  r <- roc_list[[k]]
  x <- 1 - r$specificities
  y <- r$sensitivities
  if (k %in% idx_top) {
    col_k <- adjustcolor(colors[k], alpha.f = 0.8)
    lwd_k <- 3
  } else {
    col_k <- adjustcolor(colors[k], alpha.f = 0.40)
    lwd_k <- 2
  }
  lines(x, y, col = col_k, lwd = lwd_k, lty = lty_vec[k])}
legend_labels <- sprintf("%s: %.3f (%.3f-%.3f)", 
                         vars_disp, auc_vals, ci_lower, ci_upper)
legend_labels[idx_top] <- paste0("* ", legend_labels[idx_top])
legend_cols <- colors
legend_cols[idx_top] <- adjustcolor(colors[idx_top], alpha.f = 0.8)
legend_cols[!seq_along(vars) %in% idx_top] <- adjustcolor(colors[!seq_along(vars) %in% idx_top], alpha.f = 0.4)
legend_lwd <- ifelse(seq_along(vars) %in% idx_top, 3, 2)
legend_lty <- lty_vec
legend("bottomright",legend = legend_labels,col = legend_cols,lwd = legend_lwd,
       lty = legend_lty,cex = 1.15,bty = "n",bg = "white",inset = c(0, 0)) 
dev.off()

######################### 外部数据集验证 #########################
##################### 1.蛋白质数据集（合并绘图）(FDR) ######################### 
#采用配对t检验，补充FDR
#共194对样本，194个癌组织，194个癌旁组织
#data6是原始数据，下面代码中做log2（X+1）归一化
library(tidyverse)
library(ggplot2)
library(scales)
df <- read.csv("protein.csv", row.names = 1)
gene_order <- c("ABCD1","MMP12","CGNL1","DMBT1","ND6","MICOS13")
colnames(df) <- trimws(colnames(df))
df$patient_id <- sub("_(T|NAT)$", "", rownames(df))
df_long <- df %>%
  select(patient_id, cancer, all_of(gene_order)) %>%
  pivot_longer(cols = -c(patient_id, cancer),
               names_to = "Gene", values_to = "Expression") %>%
  mutate(
    Group     = factor(cancer, levels = c(0, 1), labels = c("NAT", "GC")),
    Gene      = factor(Gene, levels = gene_order),
    Expr_plot = log2(Expression+1))
####对原始数据进行log2(X+1)归一化
paired_df <- df_long %>%
  select(patient_id, Gene, Group, Expr_plot) %>%
  pivot_wider(names_from = Group, values_from = Expr_plot,
              values_fn = mean) %>%
  drop_na(NAT, GC)
# 配对 t 检验 + BH FDR
p_df <- paired_df %>%
  group_by(Gene) %>%
  summarise(
    n_pairs   = n(),
    mean_diff = mean(GC - NAT),
    p_raw     = tryCatch(t.test(GC, NAT, paired = TRUE)$p.value,error = function(e) NA_real_),
    .groups   = "drop"
  ) %>%
  mutate(p_fdr = p.adjust(p_raw, method = "BH"))
write.csv(p_df, "Dataset1_6proteins_paired_t_FDR.csv", row.names = FALSE)
whisk_df <- df_long %>%
  group_by(Gene, Group) %>%
  summarise(
    Q1 = quantile(Expr_plot, 0.25, na.rm = TRUE),
    Q3 = quantile(Expr_plot, 0.75, na.rm = TRUE),
    IQRv = IQR(Expr_plot, na.rm = TRUE),
    upper_whisker = pmin(max(Expr_plot, na.rm = TRUE), Q3 + 1.5 * IQRv),
    .groups = "drop"
  ) %>%
  group_by(Gene) %>%
  summarise(upper_whisker = max(upper_whisker, na.rm = TRUE), .groups = "drop")
yrange_df <- df_long %>%
  group_by(Gene) %>%
  summarise(y_range = diff(range(Expr_plot, na.rm = TRUE)), .groups = "drop")
format_p <- function(p) {
  ifelse(is.na(p), "P = NA",
         ifelse(p < 0.001,
                paste0("P = ", formatC(p, format = "e", digits = 1)),
                paste0("P = ", sprintf("%.3f", p))))}
p_df <- p_df %>%
  left_join(whisk_df,  by = "Gene") %>%
  left_join(yrange_df, by = "Gene") %>%
  mutate(label = format_p(p_fdr),
    y.position = upper_whisker + pmax(0.15 * y_range, 0.2))
# 括号参数
gene_levels <- levels(df_long$Gene)
gene_pos    <- setNames(seq_along(gene_levels), gene_levels)
star_raise  <- 0.23 
bracket_lwd <- 0.6
star_size   <- 3.9
dodge_w     <- 0.75
offset      <- dodge_w / 4
bracket_df <- p_df %>%
  mutate(
    x_center    = gene_pos[as.character(Gene)],
    xmin        = x_center - offset,
    xmax        = x_center + offset,
    xmid        = x_center,
    tick_drop_i = pmax(0.05 * y_range, 0.03),
    y_tick      = y.position - tick_drop_i,
    y_star      = y.position + star_raise)
# 绘图
tiff("Dataset1_6proteins_boxplot_log1p_paired_t_FDR3.tiff",
     width = 8, height = 5, units = "in", res = 300)
p <- ggplot(df_long, aes(x = Gene, y = Expr_plot, fill = Group)) +
  geom_boxplot(
    position = position_dodge(width = 0.75),
    width = 0.6, alpha = 0.75, outlier.shape = NA,
    linewidth = 0.6, median.colour = NA
  ) +
  stat_summary(
    aes(group = Group),
    fun = median, fun.min = median, fun.max = median,   # ← 修复：画中位线
    geom = "crossbar",
    position = position_dodge(width = 0.75),
    width = 0.6, linewidth = 0.3, color = "black"
  ) +
  geom_point(
    aes(fill = Group),
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),
    size = 1.4, alpha = 0.6, shape = 21, stroke = 0.25, color = "black"
  ) +
  scale_fill_manual(values = c("NAT" = "#66c2a5", "GC" = "#fc8d62")) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    labels = number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.05, 0.15))            # ← 顶部留白
  ) +
  labs(
    title = "Expression of 6 candidate proteins (Proteomics dataset)",
    x = NULL, y = "log2(Expression+1)"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 13),
    legend.text  = element_text(size = 13),
    axis.text.x  = element_text(size = 14, color = "black", angle = 30,
                                hjust = 0.6, margin = margin(t = 7)),
    axis.text.y  = element_text(size = 13, color = "black", margin = margin(t = 7)),
    axis.ticks = element_line(linewidth = 0.65, color = "black"),
    axis.ticks.length = unit(0.22, "cm"),
    axis.title   = element_text(size = 14, color = "black"),
    plot.title   = element_text(size = 16, face = "bold", hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
    panel.grid.major.x = element_blank()
  ) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
               linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmin, y = y.position, yend = y_tick),
               linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmax, xend = xmax, y = y.position, yend = y_tick),
               linewidth = bracket_lwd) +
  geom_text(data = bracket_df, inherit.aes = FALSE,
            aes(x = xmid, y = y_star, label = label),
            size = star_size) +
  coord_cartesian(clip = "off")
print(p)
dev.off()

################### 2.GEO数据库(合并绘图)（FDR）###################
#采用wilcoxon检验，补充FDR
#共15个正常样本，50个肿瘤样本
#已经过log2处理 
library(tidyverse)
library(ggplot2)
library(rstatix)
library(scales)
library(GEOquery)
genes7 <- c("ABCD1","MMP12","PLA2G16","CGNL1","DMBT1","BMX","C19orf70")
# ===== 1. 读表达矩阵 + GPL 注释 + 聚合到基因 =====
expr_data <- read.delim("GSE146996_series_matrix.txt", comment.char = "!",
                        header = TRUE, sep = "\t", check.names = FALSE)
expr_matrix <- as.matrix(expr_data[, -1])
rownames(expr_matrix) <- expr_data[, 1]
colnames(expr_matrix) <- trimws(colnames(expr_matrix))
stopifnot(max(expr_matrix, na.rm = TRUE) < 30)  
gpl_table <- Table(getGEO(filename = "GPL17586.soft"))
extract_sym <- function(x) {
  p <- trimws(unlist(strsplit(unlist(strsplit(x, "///"))[1], "//")))
  if (length(p) >= 2) p[2] else NA_character_
}
anno_df <- tibble(Probe  = gpl_table$ID,
                  Symbol = sapply(gpl_table$gene_assignment, extract_sym)) %>%
  filter(!is.na(Symbol), Symbol != "", Symbol %in% genes7) %>%
  distinct(Probe, .keep_all = TRUE)
group <- setNames(c(rep("Normal", 15), rep("GC", 50)), colnames(expr_matrix))
df_long <- expr_matrix[rownames(expr_matrix) %in% anno_df$Probe, , drop = FALSE] %>%
  as.data.frame() %>% rownames_to_column("Probe") %>%
  pivot_longer(-Probe, names_to = "Sample", values_to = "Expression") %>%
  left_join(anno_df, by = "Probe") %>%
  group_by(Symbol, Sample) %>%
  summarise(Expression = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  mutate(Gene      = factor(Symbol, levels = genes7),
         Group     = factor(group[Sample], levels = c("Normal","GC")),
         Expr_plot = Expression) %>%
  select(-Symbol)
stopifnot(all(table(df_long$Group) == c(105, 350)))   
# ===== 2. 统计（Welch t + Wilcoxon + Cohen's d + BH FDR）=====
stat_all <- list(
  df_long %>% group_by(Gene) %>% t_test(Expression ~ Group) %>%
    select(Gene, n1, n2, t_stat = statistic, p_t = p),
  df_long %>% group_by(Gene) %>% wilcox_test(Expression ~ Group) %>%
    select(Gene, w_stat = statistic, p_w = p),
  df_long %>% group_by(Gene) %>% cohens_d(Expression ~ Group) %>%
    select(Gene, cohens_d = effsize)
) %>% reduce(left_join, by = "Gene") %>%
  mutate(p_fdr_t = p.adjust(p_t, "BH"),
         p_fdr_w = p.adjust(p_w, "BH"))
write.csv(stat_all, "GSE146996_7genes_welch_wilcox_FDR.csv", row.names = FALSE)

format_p <- function(p) ifelse(is.na(p), "P = NA",
                               ifelse(p < 0.001, paste0("P = ", formatC(p, format = "e", digits = 1)),
                                      paste0("P = ", sprintf("%.3f", p))))
star_raise  <- 0.5 
bracket_lwd <- 0.6
star_size   <- 3.9 
dodge_w     <- 0.75
offset      <- dodge_w / 4 
p_df <- stat_all %>%
  left_join(
    df_long %>% group_by(Gene, Group) %>%
      summarise(uw = pmin(max(Expr_plot, na.rm = TRUE),
                          quantile(Expr_plot, .75, na.rm = TRUE) + 1.5 * IQR(Expr_plot, na.rm = TRUE)),
                .groups = "drop") %>%
      group_by(Gene) %>% summarise(upper_whisker = max(uw, na.rm = TRUE), .groups = "drop"),
    by = "Gene") %>%
  left_join(
    df_long %>% group_by(Gene) %>%
      summarise(y_range = diff(range(Expr_plot, na.rm = TRUE)), .groups = "drop"),
    by = "Gene") %>%
  mutate(
    label      = format_p(p_fdr_w), # Wilcoxon FDR
    y.position = upper_whisker + pmax(0.15 * y_range, 0.5), # 横线 y距离最高上须的距离，0.5兜底
    x_center   = as.numeric(Gene),
    xmin       = x_center - offset,
    xmax       = x_center + offset)
bracket_df <- p_df %>%
  mutate(
    xmid        = x_center,
    tick_drop_i = pmax(0.04 * y_range, 0.2),  # 小脚长短，0.2兜底
    y_tick      = y.position - tick_drop_i,
    y_star      = y.position + star_raise)
# 绘图
tiff("GSE146996_7genes_boxplot_expression_with_FDR.tiff",
     width = 8, height = 5, units = "in", res = 300)

p <- ggplot(df_long, aes(Gene, Expr_plot, fill = Group)) +
  geom_boxplot(position = position_dodge(dodge_w), width = 0.6, alpha = 0.75,
               outlier.shape = NA, linewidth = 0.6, median.colour = NA) +
  stat_summary(aes(group = Group),
               fun = median, fun.min = median, fun.max = median, na.rm = TRUE,
               geom = "crossbar", position = position_dodge(dodge_w),
               width = 0.6, linewidth = 0.3, color = "black") +
  geom_point(aes(fill = Group),
             position = position_jitterdodge(jitter.width = 0.2, dodge.width = dodge_w),
             size = 1.4, alpha = 0.6, shape = 21, stroke = 0.25, color = "black") +
  scale_fill_manual(values = c("Normal" = "#66c2a5", "GC" = "#fc8d62")) +
  scale_y_continuous(breaks = pretty_breaks(5), labels = number_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.15))) +
  scale_x_discrete(labels = c("PLA2G16" = "PLAAT3", "C19orf70" = "MICOS13")) +
  labs(title    = "Expression of 7 candidate proteins (GEO)",
       x = NULL, y = "log2 Expression") +
  theme_bw() +
  theme(
    legend.position    = "right",
    legend.title       = element_text(size = 13),
    legend.text        = element_text(size = 13),
    axis.text.x        = element_text(size = 14, color = "black", angle = 30,
                                      hjust = 0.6, margin = margin(t = 7)),
    axis.text.y        = element_text(size = 13, color = "black", margin = margin(t = 7)),
    axis.ticks         = element_line(linewidth = 0.65, color = "black"),
    axis.ticks.length  = unit(0.22, "cm"),
    axis.title         = element_text(size = 14, color = "black"),
    plot.title         = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle      = element_text(size = 11, hjust = 0.5, color = "grey30"),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.65),
    panel.grid.major.x = element_blank()
  ) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmax, y = y.position, yend = y.position), linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmin, y = y.position, yend = y_tick), linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmax, xend = xmax, y = y.position, yend = y_tick), linewidth = bracket_lwd) +
  geom_text(data = bracket_df, inherit.aes = FALSE,
            aes(x = xmid, y = y_star, label = label), size = star_size) +
  coord_cartesian(clip = "off")
print(p)
dev.off()

##############  3.TCGA据库 配对数据（合并绘图）（FDR）##############
#采用配对t检验,补充校正p值
#列 1–33 → TCGA 癌组织（Tumor）
#列 34–66 → TCGA 正常组织（Normal，TCGA）
expr <- read.csv("TCGA paired.csv",row.names = 1, check.names = FALSE)
expr_mat <- as.matrix(expr)
n_col <- ncol(expr_mat)
stopifnot(n_col == 66)  
tumor_cols  <- 1:33
normal_cols <- 34:66
genes8 <- c("ABCD1","MMP12","PLAAT3","CGNL1","DMBT1","MT-ND6","BMX","MICOS13")
genes_keep <- intersect(genes8, rownames(expr_mat))
if (length(genes_keep) < length(genes8))
  message("WARNING: missing genes: ", paste(setdiff(genes8, genes_keep), collapse = ", "))
paired_df <- do.call(rbind, lapply(genes_keep, function(g) {
  data.frame(
    pair_id = seq_along(tumor_cols),
    Gene    = g,
    Tumor   = as.numeric(expr_mat[g, tumor_cols]),
    Normal  = as.numeric(expr_mat[g, normal_cols]))}))
paired_df$Gene <- factor(paired_df$Gene, levels = genes_keep)
# ===== 配对 t + Wilcoxon signed-rank + BH FDR =====
stat_all <- paired_df %>%
  group_by(Gene) %>%
  summarise(
    n_pairs     = sum(!is.na(Tumor) & !is.na(Normal)),
    mean_diff   = mean(Tumor - Normal, na.rm = TRUE),
    median_diff = median(Tumor - Normal, na.rm = TRUE),
    p_t         = tryCatch(t.test(Tumor, Normal, paired = TRUE)$p.value,
                           error = function(e) NA_real_),
    p_w         = tryCatch(wilcox.test(Tumor, Normal, paired = TRUE)$p.value,
                           error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(p_fdr_t = p.adjust(p_t, "BH"),
         p_fdr_w = p.adjust(p_w, "BH"))
write.csv(stat_all, "TCGA_33pairs_paired_t_wilcox_FDR.csv", row.names = FALSE)
df_long <- paired_df %>%
  pivot_longer(cols = c(Tumor, Normal),
               names_to = "Group", values_to = "Expression") %>%
  mutate(Group     = factor(Group, levels = c("Normal","Tumor"),labels = c("NAT","GC")),
         Expr_plot = Expression,
         Gene      = factor(Gene, levels = genes_keep)) %>%
  filter(!is.na(Expression))
whisk_df <- df_long %>%
  group_by(Gene, Group) %>%
  summarise(uw = pmin(max(Expr_plot, na.rm = TRUE),
                      quantile(Expr_plot, .75, na.rm = TRUE) + 1.5 * IQR(Expr_plot, na.rm = TRUE)),
            .groups = "drop") %>%
  group_by(Gene) %>% summarise(upper_whisker = max(uw, na.rm = TRUE), .groups = "drop")

yrange_df <- df_long %>%
  group_by(Gene) %>% summarise(y_range = diff(range(Expr_plot, na.rm = TRUE)), .groups = "drop")

format_p <- function(p) ifelse(is.na(p), "P = NA",
                               ifelse(p < 0.001,
                                      paste0("P = ", formatC(p, format = "e", digits = 1)),
                                      paste0("P = ", sprintf("%.3f", p))))
p_df <- stat_all %>%
  left_join(whisk_df,  by = "Gene") %>%
  left_join(yrange_df, by = "Gene") %>%
  mutate(
    label      = format_p(p_fdr_t),                              
    y.position = upper_whisker + pmax(0.17 * y_range, 0.3) )
gene_levels <- levels(df_long$Gene)
gene_pos    <- setNames(seq_along(gene_levels), gene_levels)
star_raise  <- 0.45 
bracket_lwd <- 0.6
star_size   <- 3.9  
dodge_w     <- 0.75
offset      <- dodge_w / 4
bracket_df <- p_df %>%
  mutate(
    x_center    = gene_pos[as.character(Gene)],
    xmin        = x_center - offset,
    xmax        = x_center + offset,
    xmid        = x_center,
    tick_drop_i = pmax(0.05 * y_range, 0.25), 
    y_tick      = y.position - tick_drop_i,
    y_star      = y.position + star_raise)
#绘图
tiff("TCGA_33pairs_boxplot_log2TPM_with_FDR.tiff",
     width = 8, height = 5, units = "in", res = 300)
p <- ggplot(df_long, aes(x = Gene, y = Expr_plot, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.75),
               width = 0.6, alpha = 0.75, outlier.shape = NA,
               linewidth = 0.6, median.colour = NA) +
  stat_summary(aes(group = Group),
               fun = median, fun.min = median, fun.max = median, na.rm = TRUE,
               geom = "crossbar", position = position_dodge(width = 0.75),
               width = 0.6, linewidth = 0.3, color = "black") +
  geom_point(aes(fill = Group),
             position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),
             size = 1.4, alpha = 0.6, shape = 21, stroke = 0.25, color = "black") +
  scale_fill_manual(values = c("NAT" = "#66c2a5", "GC" = "#fc8d62")) +
  scale_y_continuous(breaks = pretty_breaks(n = 5),
                     labels = number_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.18))) +
  scale_x_discrete(labels = c("MT-ND6" = "ND6")) +
  labs(
    title    = "Expression of 8 candidate proteins (TCGA paired)",
    x = NULL, y = "log2(TPM + 1)"
  ) +
  theme_bw() + theme(
    legend.position    = "right",
    legend.title       = element_text(size = 13),
    legend.text        = element_text(size = 13),
    axis.text.x        = element_text(size = 14, color = "black", angle = 30,
                                      hjust = 0.6, margin = margin(t = 7)),
    axis.text.y        = element_text(size = 13, color = "black", margin = margin(r = 7)),
    axis.ticks         = element_line(linewidth = 0.65, color = "black"),
    axis.ticks.length  = unit(0.22, "cm"),
    axis.title         = element_text(size = 14, color = "black"),
    plot.title         = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle      = element_text(size = 11, hjust = 0.5, color = "grey30"),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.65),
    panel.grid.major.x = element_blank()
  ) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmax, y = y.position, yend = y.position), linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmin, y = y.position, yend = y_tick), linewidth = bracket_lwd) +
  geom_segment(data = bracket_df, inherit.aes = FALSE,
               aes(x = xmax, xend = xmax, y = y.position, yend = y_tick), linewidth = bracket_lwd) +
  geom_text(data = bracket_df, inherit.aes = FALSE,
            aes(x = xmid, y = y_star, label = label), size = star_size) +
  coord_cartesian(clip = "off")
print(p)
dev.off()
