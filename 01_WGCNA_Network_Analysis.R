library(WGCNA,warn.conflicts = F)
library(WGCNA)
library(tidyverse)
library(dplyr)
library(readxl)
library(ggplot2)
WGCNA.fpkm=read.csv("datExpr.csv",header = T,check.names = F)
dim(WGCNA.fpkm)
names(WGCNA.fpkm)
datExpr=as.data.frame(t(WGCNA.fpkm[,-1]))
names(datExpr)=WGCNA.fpkm$sample
rownames(datExpr)=names(WGCNA.fpkm[,-1])
datTraits=read.csv("datTraits.csv",row.names = 1)
########### 样本离群值评估
sampleTree = hclust(dist(datExpr), method = "average")
tiff(file = "Sample_clustering_optimized.tiff",
     width = 10, height = 7, units = "in", res = 300,
     compression = "lzw", type = "cairo")
par(mar = c(8, 4, 3, 1))
plot(sampleTree,
     main = "Sample clustering to detect outliers",
     sub = "",
     xlab = "",
     ylab = "Height",
     cex.main = 1.4,    
     cex.lab = 1.1,   
     cex.axis = 1,   
     cex = 0.9)       
dev.off()

############软阈值
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
par(mfrow = c(1,2));
cex1 = 0.9;
# 无尺度拓扑拟合指标作为软阈值能力的函数
png("软阈值.png",units="in", width=5, height=5,res=600)#报错
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red");
# 对应R^2截断高度h
abline(h=0.9,col="red")
dev.off()
png("软阈值2.png",units="in", width=5, height=5,res=600)
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()
##############分步法
softPower=sft$powerEstimate
softPower=7
adjacency=adjacency(datExpr,power=7)
TOM=TOMsimilarity(adjacency)
dissTOM=1-TOM
geneTree1=hclust(as.dist(dissTOM),method = "average")
sizeGrWindow(12,9)
plot(geneTree1,xlab = "",sub = "",main = "Gene clustering on TOM-based dissimilarity",
     labels = F,hang = 0.04)
minModuleSize=30
dynamicMods <- cutreeDynamic(dendro = geneTree1,distM = dissTOM,deepSplit = 2,
                             pamRespectsDendro = F,minClusterSize = minModuleSize)
table(dynamicMods)
dynamicColors <- labels2colors(dynamicMods)
table(dynamicColors)
sizeGrWindow(8,6)
png("模块图.png",units="in", width=6, height=5,res=600)
plotDendroAndColors(geneTree1,dynamicColors,"Dynamic Tree Cut",
                    dendroLabels = F,hang=0.03,
                    addGuide = T,guideHang = 0.05,
                    main="Gene dendrogram and module colors")
dev.off()

#######合并模块
MEList = moduleEigengenes(datExpr, colors = dynamicColors)
MEs = MEList$eigengenes
MEDiss = 1-cor(MEs);
METree = hclust(as.dist(MEDiss), method = "average")
pdf(file="Clustering of module eigengenes.pdf",width=7,height=6)
plot(METree, main = "Clustering of module eigengenes",
     xlab = "", sub = "")
MEDissThres = 0.2######剪切高度可修改
abline(h=MEDissThres, col = "red")
dev.off()
merge = mergeCloseModules(datExpr, dynamicColors, cutHeight = MEDissThres, verbose = 3)
mergedColors = merge$colors
mergedMEs = merge$newMEs
table(mergedColors)
#输出所有modules
color<-unique(mergedColors)
for (i  in 1:length(color)) {
  y=t(assign(paste(color[i],"expr",sep = "."),datExpr[mergedColors==color[i]]))
  write.csv(y,paste('6',color[i],"csv",sep = "."),quote = F)
}
##'@输出merge模块图形
pdf(file="merged dynamic.pdf", width = 8, height = 6)
plotDendroAndColors(geneTree1, cbind(dynamicColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

########### 模块与性状的关系：两套分析 ##########################
## 分析1：全样本（NC+TT, n = 30），性状 = sex / age / group
## 分析2：仅 TT 子集（n = 15），性状 = stage / T / N
nGenes   <- ncol(datExpr)
nSamples <- nrow(datExpr)                
datTraits <- datTraits[rownames(datExpr), , drop = FALSE]
stopifnot(identical(rownames(datTraits), rownames(datExpr)))
## ---- 1. 模块特征基因----
moduleColors <- mergedColors              
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs  <- orderMEs(MEs0)                  
## ---- 2. 统一配色，便于两图横向对比 ----
color_palette <- colorRampPalette(
  c("#1D3557", "#6BAED6", "white", "#E67E00", "#B22222"))(20)

## ===================== 分析1：全样本 n = 30 =====================
traits_all <- datTraits[, c("sex", "age", "group"), drop = FALSE]
cor_all <- cor(MEs, traits_all, use = "p")
p_all   <- corPvalueStudent(cor_all, nSamples)   # n = 30 ✅
textMatrix_all <- paste(signif(cor_all, 2), "\n(",
                        signif(p_all, 1), ")", sep = "")
dim(textMatrix_all) <- dim(cor_all)
tiff("ModuleTrait_all_n30.tiff", width = 6, height = 9.5,
     units = "in", res = 600, compression = "lzw")
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix      = cor_all,
               xLabels     = colnames(traits_all),
               yLabels     = names(MEs),
               ySymbols    = names(MEs),
               colorLabels = FALSE,
               colors      = color_palette,
               textMatrix  = textMatrix_all,
               setStdMargins = FALSE,
               cex.text    = 0.9,
               cex.lab.x   = 1.2,
               cex.lab.y   = 1.2,
               zlim        = c(-1, 1),
               main        = "Module-trait relationships (All samples)",
               yColorWidth = strwidth("M") * 0.5)
dev.off()

## ===================== 附加分析：对 group 的 FDR 校正 =====================
# 1. 仅提取 group 这一列
traits_group <- datTraits[, "group", drop = FALSE]
# 2. 计算相关系数和 P 值
cor_group <- cor(MEs, traits_group, use = "p")
p_group   <- corPvalueStudent(cor_group, nSamples)
# 3. 对所有模块针对 group 的 P 值进行 BH 校正
FDR_group <- matrix(
  p.adjust(as.vector(p_group), method = "BH"),
  nrow = nrow(p_group), ncol = ncol(p_group),
  dimnames = dimnames(p_group))
# 4. 提取 brown 模块的结果
brown_p <- p_group["MEbrown", "group"]
brown_fdr <- FDR_group["MEbrown", "group"]
cat("brown 模块原始 P 值:", signif(brown_p, 3), "\n")
cat("brown 模块(仅group校正) FDR:", signif(brown_fdr, 3), "\n")
# 绘图
textMatrix_group <- paste(signif(cor_group, 2), "\n(FDR ",
                          signif(FDR_group, 1), ")", sep = "")
dim(textMatrix_group) <- dim(cor_group)
tiff("ModuleTrait_GroupOnly_FDR.tiff", width = 6, height = 9.5,
     units = "in", res = 600, compression = "lzw")
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix      = cor_group,
               xLabels     = colnames(traits_group),
               yLabels     = names(MEs),
               ySymbols    = names(MEs),
               colorLabels = FALSE,
               colors      = color_palette,
               textMatrix  = textMatrix_group,
               setStdMargins = FALSE,
               cex.text    = 0.9,
               cex.lab.x   = 1.2,
               cex.lab.y   = 1.2,
               zlim        = c(-1, 1),
               main        = "Module-trait relationships (Only Group, BH-FDR)",
               yColorWidth = strwidth("M") * 0.5)
dev.off()

## ===================== 分析2：TT 子集 n = 15 =====================
tt_idx <- datTraits$group == 1
stopifnot(sum(tt_idx) == 15)
MEs_tt      <- MEs[tt_idx, , drop = FALSE]
traits_tt   <- datTraits[tt_idx, c("stage", "T", "N"), drop = FALSE]
nSamples_tt <- sum(tt_idx)                     
stopifnot(nrow(MEs_tt) == nrow(traits_tt),
          nrow(traits_tt) == nSamples_tt)
cor_tt <- cor(MEs_tt, traits_tt, use = "p")
p_tt   <- corPvalueStudent(cor_tt, nSamples_tt)  
textMatrix_tt <- paste(signif(cor_tt, 2), "\n(",
                       signif(p_tt, 1), ")", sep = "")
dim(textMatrix_tt) <- dim(cor_tt)
tiff("ModuleTrait_TT_n15.tiff", width = 6, height = 9.5,
     units = "in", res = 600, compression = "lzw")
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix      = cor_tt,
               xLabels     = colnames(traits_tt),
               yLabels     = names(MEs_tt),
               ySymbols    = names(MEs_tt),
               colorLabels = FALSE,
               colors      = color_palette,
               textMatrix  = textMatrix_tt,
               setStdMargins = FALSE,
               cex.text    = 0.9,
               cex.lab.x   = 1.2,
               cex.lab.y   = 1.2,
               zlim        = c(-1, 1),
               main        = "Module-trait relationships (GC samples)",
               yColorWidth = strwidth("M") * 0.5)
dev.off()

## ===================== 附加分析：对 stage 的 FDR 校正 =====================
# 1. 仅提取 stage 这一列
traits_stage <- datTraits[, "stage", drop = FALSE]
# 2. 计算相关系数和 P 值
cor_stage <- cor(MEs, traits_stage, use = "p")
p_stage   <- corPvalueStudent(cor_stage, nSamples)
# 3. 对所有模块针对 group 的 P 值进行 BH 校正
FDR_stage <- matrix(
  p.adjust(as.vector(p_stage), method = "BH"),
  nrow = nrow(p_stage), ncol = ncol(p_stage),
  dimnames = dimnames(p_stage))
# 4. 提取 brown 模块的结果
brown_p <- p_stage["MEbrown", "stage"]
brown_fdr <- FDR_stage["MEbrown", "stage"]
# 绘图
textMatrix_stage <- paste(signif(cor_stage, 2), "\n(FDR ",
                          signif(FDR_stage, 1), ")", sep = "")
dim(textMatrix_stage) <- dim(cor_stage)
tiff("ModuleTrait_StageOnly_FDR.tiff", width = 6, height = 9.5,
     units = "in", res = 600, compression = "lzw")
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix      = cor_stage,
               xLabels     = colnames(traits_stage),
               yLabels     = names(MEs),
               ySymbols    = names(MEs),
               colorLabels = FALSE,
               colors      = color_palette,
               textMatrix  = textMatrix_stage,
               setStdMargins = FALSE,
               cex.text    = 0.9,
               cex.lab.x   = 1.2,
               cex.lab.y   = 1.2,
               zlim        = c(-1, 1),
               main        = "Module-trait relationships (Only Stage, BH-FDR)",
               yColorWidth = strwidth("M") * 0.5)
dev.off()

######################### 模块成员度 MM 与基因显著性 GS #########################
## ---- 计算MM-----
modNames <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(
  corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) <- paste("MM", modNames, sep = "")
names(MMPvalue)             <- paste("p.MM", modNames, sep = "")
#-----MM的FDR----
MMFDR <- as.data.frame(
  apply(MMPvalue, 2, function(x) p.adjust(x, method = "BH")))
names(MMFDR) <- sub("^p\\.MM", "FDR.MM", names(MMPvalue))
write.csv(MMFDR, "MMFDR.csv")
## ---- 计算GS-----
## 1.全样本 GS（sex / age / group），n = 30
geneTraitSignificance_all <- as.data.frame(
  cor(datExpr, traits_all, use = "p"))
GSPvalue_all <- as.data.frame(
  corPvalueStudent(as.matrix(geneTraitSignificance_all), nSamples))
names(geneTraitSignificance_all) <- paste("GS.", names(traits_all), sep = "")
names(GSPvalue_all)              <- paste("p.GS.", names(traits_all), sep = "")
##---全样本GS的FDR---
GSFDR_all <- as.data.frame(
  apply(GSPvalue_all, 2, function(x) p.adjust(x, method = "BH")))
names(GSFDR_all) <- sub("^p\\.GS", "FDR.GS", names(GSPvalue_all))
write.csv(GSFDR_all, "GSPvalue_all_FDR.csv")
## 2.TT 子集 GS（stage / T / N），n = 15
geneTraitSignificance_tt <- as.data.frame(
  cor(datExpr[tt_idx, , drop = FALSE], traits_tt, use = "p"))
GSPvalue_tt <- as.data.frame(
  corPvalueStudent(as.matrix(geneTraitSignificance_tt), nSamples_tt))
names(geneTraitSignificance_tt) <- paste("GS.", names(traits_tt), sep = "")
names(GSPvalue_tt)              <- paste("p.GS.", names(traits_tt), sep = "")
##---TT子集GS的FDR---
GSFDR_tt <- as.data.frame(
  apply(GSPvalue_tt, 2, function(x) p.adjust(x, method = "BH")))
names(GSFDR_tt) <- sub("^p\\.GS", "FDR.GS", names(GSPvalue_tt))
write.csv(GSFDR_tt, "GSPvalue_TT_FDR.csv")
## ---- 导出 ----
write.csv(geneModuleMembership,          "geneModuleMembership.csv")
write.csv(MMPvalue,                      "MMPvalue.csv")
write.csv(geneTraitSignificance_all,     "geneTraitSignificance_all.csv")
write.csv(GSPvalue_all,                  "GSPvalue_all.csv")
write.csv(GSFDR_all,                     "GSPvalue_all_FDR.csv")
write.csv(geneTraitSignificance_tt,      "geneTraitSignificance_TT.csv")
write.csv(GSPvalue_tt,                   "GSPvalue_TT.csv")
write.csv(GSFDR_tt,                      "GSPvalue_TT_FDR.csv")

##############################模块稳定性分析#################################
############## 1.计算参数敏感性（Parameter Sensitivity Analysis）############
# minModuleSize 测试 20, 30(原始), 40, 50
# mergeCutHeight 测试 0.15, 0.20(原始), 0.25
test_sizes <- c(20, 30, 40, 50)
test_cuts <- c(0.15, 0.20, 0.25)
results_df <- data.frame(
  minModuleSize = numeric(),
  mergeCutHeight = numeric(),
  Brown_Nodes = numeric(),
  Jaccard_vs_Original = numeric())
# 获取原始 brown 模块的节点作为基准
original_brown <- colnames(datExpr)[mergedColors == "brown"]
cat("开始参数敏感性分析...\n")
# 开始双重循环测试
for (size in test_sizes) {
  for (cut in test_cuts) {
    mods <- cutreeDynamic(dendro = geneTree1, distM = dissTOM, 
                          deepSplit = 2, pamRespectsDendro = F, 
                          minClusterSize = size)
    colors <- labels2colors(mods)
    merge <- mergeCloseModules(datExpr, colors, cutHeight = cut, verbose = 0)
    merged_cols <- merge$colors
    current_brown <- colnames(datExpr)[merged_cols == "brown"]
    if(length(current_brown) > 0){
      intersect_len <- length(intersect(current_brown, original_brown))
      union_len <- length(union(current_brown, original_brown))
      jaccard <- intersect_len / union_len
    } else {
      jaccard <- 0 
    }
    results_df <- rbind(results_df, data.frame(
      minModuleSize = size,
      mergeCutHeight = cut,
      Brown_Nodes = length(current_brown),
      Jaccard_vs_Original = round(jaccard, 3)
    ))}}
print(results_df)
write.csv(results_df, "Parameter_Sensitivity_Results.csv", row.names = FALSE)
# 绘图
tiff(file = "Parameter_Sensitivity_Plot.tiff", 
     width = 7, height = 5, units = "in", res = 600, compression = "lzw")
par(mar = c(5, 5, 4, 2))
plot(results_df$minModuleSize[results_df$mergeCutHeight == 0.15], 
     results_df$Jaccard_vs_Original[results_df$mergeCutHeight == 0.15], 
     type = "b", pch = 16, col = "blue", ylim = c(0, 1.1),
     xlab = "minModuleSize", ylab = "Jaccard Similarity vs. Original Brown Module",
     main = "WGCNA Parameter Sensitivity Analysis", xaxt = "n",
     cex.lab = 1.2, cex.main = 1.3, cex.axis = 1.1)
axis(1, at = c(20, 30, 40, 50), labels = c(20, 30, 40, 50), cex.axis = 1.1)
lines(results_df$minModuleSize[results_df$mergeCutHeight == 0.20], 
      results_df$Jaccard_vs_Original[results_df$mergeCutHeight == 0.20], 
      type = "b", pch = 17, col = "darkred")
lines(results_df$minModuleSize[results_df$mergeCutHeight == 0.25], 
      results_df$Jaccard_vs_Original[results_df$mergeCutHeight == 0.25], 
      type = "b", pch = 15, col = "darkgreen")
# 添加图例
legend("bottomleft", 
       legend = c("mergeCutHeight = 0.15", "mergeCutHeight = 0.20 (Original)", "mergeCutHeight = 0.25"),
       col = c("blue", "darkred", "darkgreen"), 
       pch = c(16, 17, 15), lty = 1, bty = "n", cex = 1.1)
dev.off()

############ 2.置换检验 (brown 模块与组织类型的相关性)#########################
set.seed(123)
n_perm <- 1000
## 重新计算 ME 并提取 brown 模块
MEs <- moduleEigengenes(datExpr, colors = mergedColors)$eigengenes
me_brown <- as.numeric(MEs$MEbrown)
trait_vec <- as.numeric(datTraits$group)
# 计算真实相关性
real_cor <- as.numeric(cor(me_brown, trait_vec))
# 1000 次置换检验
perm_cors <- numeric(n_perm)
for (i in 1:n_perm) {
  perm_cors[i] <- as.numeric(cor(me_brown, sample(trait_vec)))
}
# 计算 P 值
p_value <- sum(abs(perm_cors) >= abs(real_cor)) / n_perm
cat("置换检验 P 值:", ifelse(p_value == 0, "< 0.001", round(p_value, 3)), "\n")
# 绘图
tiff("Permutation_Test_Plot.tiff", width = 7, height = 5.5, units = "in", res = 600, compression = "lzw")
hist(perm_cors, breaks = 30, col = "lightgray", border = "white",
     main = "Permutation Test (Brown Module vs. Group)",
     xlab = "Permuted Correlation", ylab = "Frequency",
     cex.main = 1.3,    
     cex.lab = 1.15,   
     cex.axis = 1.1)    
abline(v = real_cor, col = "red", lwd = 3)
legend("topleft", legend = paste0("Observed r = ", round(real_cor, 3), "\nPermutation p < 0.001"), 
       text.col = "red", bty = "n", inset = c(0.05, 0),cex = 1.15)
dev.off()

############################ 3.计算ME 相关性 ############################
# 1. 初始化参数
set.seed(123)           
n_iter = 30             
sample_ratio = 0.9      
power_val = 7           
min_mod_size = 30       
# 2. 计算基准数据
ref_MEs <- moduleEigengenes(datExpr, colors = mergedColors)$eigengenes
# 确保 ref_ME_brown 是一维向量
ref_ME_brown <- as.numeric(ref_MEs$MEbrown)
me_cor_scores <- numeric(n_iter)
cat("开始 ME 相关性稳定性评估，共需运行", n_iter, "次迭代...\n")
# 3. 开始循环
for (i in 1:n_iter) {
  cat("正在运行第", i, "次迭代...\n")
  idx <- sample(1:nrow(datExpr), size = round(nrow(datExpr) * sample_ratio))
  sub_expr <- datExpr[idx, ]
  sub_adj <- adjacency(sub_expr, power = power_val)
  sub_TOM <- TOMsimilarity(sub_adj)
  sub_dissTOM <- 1 - sub_TOM
  sub_tree <- hclust(as.dist(sub_dissTOM), method = "average")
  sub_mods <- cutreeDynamic(dendro = sub_tree, distM = sub_dissTOM, 
                            deepSplit = 2, pamRespectsDendro = F, minClusterSize = min_mod_size)
  sub_colors <- labels2colors(sub_mods)
  sub_merge <- mergeCloseModules(sub_expr, sub_colors, cutHeight = 0.2, verbose = 0)
  sub_merged_colors <- sub_merge$colors
  # --- 计算 ME 相关性 ---
  sub_MEs <- moduleEigengenes(sub_expr, colors = sub_merged_colors)$eigengenes
  cors <- cor(sub_MEs, ref_ME_brown[idx], use = "p")
  best_ME_cor <- max(abs(cors), na.rm = TRUE)
  me_cor_scores[i] <- best_ME_cor
  rm(sub_expr, sub_adj, sub_TOM, sub_dissTOM, sub_tree, sub_mods, sub_colors, sub_merge, sub_MEs)
  gc()
}
# 4. 输出结果
cat("Brown 模块平均 ME 相关性:", round(mean(me_cor_scores), 3), "\n")
# 5. 绘图
pdf("Module_Stability_ME_only.pdf", width = 5, height = 5)
par(mar = c(4, 5, 3, 1))
boxplot(me_cor_scores, ylim = c(0.5, 1), main = "ME Correlation Stability", 
        ylab = "Max Pearson Correlation", col = "lightblue", outline = FALSE)
stripchart(me_cor_scores, method = "jitter", vertical = TRUE, add = TRUE, pch = 16, col = "darkblue", cex = 0.8)
abline(h = mean(me_cor_scores), col = "red", lty = 2, lwd = 2)
dev.off()


###########################绘制Brown模块的ME表达箱线图##########################
library(ggplot2)
library(scales)
MEs <- moduleEigengenes(datExpr, colors = mergedColors)$eigengenes
plot_data <- data.frame(
  Sample = rownames(datExpr),
  MEbrown = as.numeric(MEs$MEbrown),
  Group = as.factor(datTraits$group)
)
levels(plot_data$Group) <- c("NAT", "GC")
plot_data$Patient_ID <- gsub("_[N|T].*$", "", plot_data$Sample) 
data_wide <- reshape(plot_data[, c("Patient_ID", "Group", "MEbrown")], 
                     idvar = "Patient_ID", timevar = "Group", direction = "wide")

p_val <- wilcox.test(data_wide$MEbrown.GC, data_wide$MEbrown.NAT, paired = TRUE)$p.value
p_label <- ifelse(p_val < 0.0001, "P < 0.0001", paste0("P = ", sprintf("%.4f", p_val)))
y_max <- max(plot_data$MEbrown)
y_min <- min(plot_data$MEbrown)
y_range <- y_max - y_min
bracket_df <- data.frame(
  xmin = 1,       
  xmax = 2,     
  y.position = y_max + y_range * 0.1, 
  y_tick = y_max + y_range * 0.07,
  xmid = 1.5,
  y_star = y_max + y_range * 0.15,
  p.signif = p_label
)
bracket_lwd <- 0.5
star_size <- 6.7
# 绘图
p <- ggplot(plot_data, aes(x = Group, y = MEbrown, fill = Group)) +
  geom_boxplot(
    width = 0.5, alpha = 0.75, outlier.shape = NA,
    linewidth = 0.6,
    median.colour = NA  
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.5,
    linewidth = 0.3,
    color = "black"
  ) +
  geom_point(
    position = position_jitter(width = 0.15),
    size = 4, alpha = 0.6, shape = 21, stroke = 0.8, color = "black"
  ) +
  scale_fill_manual(values = c("NAT" = "#6BAED6", "GC" = "#E67E00")) +
  scale_y_continuous(breaks = pretty_breaks(n = 5),
                     labels = number_format(accuracy = 0.1)) +
  labs(
    title = "Expression of MEbrown",
    x = NULL,
    y = "Module Eigengene of MEbrown"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 17),
    legend.text  = element_text(size = 18),
    axis.text.x  = element_text(size = 18, color = "black", margin = margin(t = 7)),
    axis.text.y  = element_text(size = 18, color = "black", margin = margin(t = 7)),
    axis.ticks = element_line(linewidth = 0.7, color = "black"),
    axis.ticks.length = unit(0.22, "cm"),
    axis.title   = element_text(size = 17, color = "black"),
    plot.title   = element_text(size = 17, face = "bold", hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  geom_segment(
    data = bracket_df, inherit.aes = FALSE,
    aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
    linewidth = bracket_lwd
  ) +
  geom_segment(
    data = bracket_df, inherit.aes = FALSE,
    aes(x = xmin, xend = xmin, y = y.position, yend = y_tick),
    linewidth = bracket_lwd
  ) +
  geom_segment(
    data = bracket_df, inherit.aes = FALSE,
    aes(x = xmax, xend = xmax, y = y.position, yend = y_tick),
    linewidth = bracket_lwd
  ) +
  geom_text(
    data = bracket_df, inherit.aes = FALSE,
    aes(x = xmid, y = y_star, label = p.signif),
    size = star_size
  ) +
  coord_cartesian(clip = "off") 
print(p)
tiff("Fig4_MEbrown_Boxplot_Final.tiff", width = 5, height = 5.5, units = "in", res = 300, compression = "lzw")
print(p)
dev.off()

################################brown模块MMGS图################################
module = "brown"
column = match(module, modNames)
moduleGenes = moduleColors == module
## 提取数据
brown_module <- as.data.frame(dimnames(data.frame(datExpr))[[2]][moduleGenes])
names(brown_module) = "genename"
group_col_idx <- grep("group", names(geneTraitSignificance_all), ignore.case = TRUE)[1]
MM <- abs(geneModuleMembership[moduleGenes, column])
GS <- abs(geneTraitSignificance_all[moduleGenes, group_col_idx]) 
MPvalue <- abs(MMPvalue[moduleGenes, column])
GPvalue <- abs(GSPvalue_all[moduleGenes, group_col_idx])
brown_MMGS <- data.frame(
  genename = brown_module$genename,
  ModuleMembership = MM,
  GeneSignificance = GS,
  MM_pvalue = MPvalue,
  GS_pvalue = GPvalue
)
rownames(brown_MMGS) <- brown_MMGS$genename
cor_test <- cor.test(brown_MMGS$ModuleMembership, brown_MMGS$GeneSignificance)
cor_val <- round(cor_test$estimate, 3)
p_val <- signif(cor_test$p.value, 3)
# 分组高亮 (阈值: MM > 0.5 且 GS > 0.6)
brown_MMGS$color_group <- ifelse(brown_MMGS$ModuleMembership > 0.5 & brown_MMGS$GeneSignificance > 0.6,
                                 "Above threshold", "Other")
# 绘图
p <- ggplot(brown_MMGS, aes(x = ModuleMembership, y = GeneSignificance, color = color_group)) +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_vline(xintercept = 0.5, color = "#D73027", linetype = "dashed", linewidth = 1) +
  geom_hline(yintercept = 0.6, color = "#D73027", linetype = "dashed", linewidth = 1) +
  scale_color_manual(values = c("Above threshold" = "#E17C05", "Other" = "#9CAFC5"), guide = "none") +
  labs(
    title = paste0("Module Membership vs Gene Significance\ncor = ", cor_val, ", p = ", p_val),
    x = paste("Module Membership in", module, "module"),
    y = "Gene Significance for Group"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, max(brown_MMGS$GeneSignificance) + 0.1)) +
  theme_bw(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18),
    axis.text = element_text(color = "black", size = 18),
    axis.title = element_text(size = 18),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "none"
  )
tiff("Fig4d_MM_vs_GS_brown.tiff", width = 6, height = 6, units = "in", res = 300, compression = "lzw")
print(p)
dev.off()