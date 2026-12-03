######################## lasso回归筛选变量 ########################
getwd()
setwd("E:/LASSO")
library(glmnet)  
library(pROC)  
library(logistf) 
library(Matrix) 
# 读取数据
data <- read.csv("E:/LASSO/data.csv")
x1 <- as.matrix(data[, -c(1:2)])  
y <- as.factor(data$cancer)     
x <- scale(x1, center = TRUE, scale = TRUE)
colnames(x) <- colnames(x1) 
set.seed(42)
lasso_fit <- cv.glmnet(x, y,family = "binomial",alpha = 1,nfolds = 5)
str(x1)
# 可视化
pdf("lambda_path.pdf", width = 7, height = 5)
plot(lasso_fit$glmnet.fit, xvar = "lambda")
dev.off()
pdf("cv_log_lambda.pdf", width = 7, height = 5)
plot(lasso_fit)
dev.off()
# 提取结果
lambda_min <- lasso_fit$lambda.min
lambda_min
lambda_1se <- lasso_fit$lambda.1se
lambda_1se
coef_lasso <- coef(lasso_fit, s = "lambda.min")
# 修正变量提取
active_index <- which(coef_lasso != 0)[-1]
active_index <- which(rownames(coef_lasso) != "(Intercept)" & coef_lasso != 0)
active_genes <- rownames(coef_lasso)[active_index]
active_coef <- coef_lasso[active_index]
# 保存结果
variable_info <- data.frame(
  variable = active_genes,
  coefficient = as.numeric(active_coef))
write.csv(variable_info, "selected_variables.csv", 
          row.names = FALSE, 
          fileEncoding = "UTF-8")
print(variable_info)

######################## Bootstrap 乐观校正 ########################
data_model <- data[, c("cancer", active_genes)]
colnames(data_model) <- make.names(colnames(data_model))
label_model <- factor(data_model$cancer)
form <- as.formula(paste("cancer ~", paste(colnames(data_model)[-1], collapse = " + ")))
# 拟合全量模型，计算表观 AUC
fit_full <- logistf(form, data = data_model, 
                    control = logistf.control(maxit = 1000),
                    plcontrol = logistpl.control(maxit = 1000))
data_model$pred_prob <- predict(fit_full, type = "response")
apparent_auc <- as.numeric(auc(roc(label_model, data_model$pred_prob, quiet = TRUE)))
# 3. 执行 1000 次 Bootstrap 重采样
set.seed(123)
B <- 1000
optimism <- numeric(B)
for (b in 1:B) {
  if(b %% 100 == 0) cat("正在执行第", b, "次重采样...\n")
  idx <- sample(1:nrow(data_model), nrow(data_model), replace = TRUE)
  boot_data <- data_model[idx, ]
  fit_boot <- tryCatch({ 
    logistf(form, data = boot_data, 
            control = logistf.control(maxit = 1000),
            plcontrol = logistpl.control(maxit = 1000)) 
  }, error = function(e) NULL)
  if (!is.null(fit_boot)) {
    # 计算训练集 AUC 
    pred_boot <- predict(fit_boot, newdata = boot_data, type = "response")
    auc_boot <- as.numeric(auc(roc(boot_data$cancer, pred_boot, quiet = TRUE)))
    pred_orig <- predict(fit_boot, newdata = data_model, type = "response")
    auc_orig <- as.numeric(auc(roc(data_model$cancer, pred_orig, quiet = TRUE)))
    # 记录乐观偏差
    optimism[b] <- auc_boot - auc_orig
  } else {
    optimism[b] <- NA
  }
}
# 4. 计算校正后 AUC
mean_optimism <- mean(optimism, na.rm = TRUE)
corrected_auc <- apparent_auc - mean_optimism
cat("多变量模型校正后 AUC:", round(corrected_auc, 3), "\n")
