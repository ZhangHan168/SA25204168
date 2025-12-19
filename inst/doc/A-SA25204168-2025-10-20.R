## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)

## -----------------------------------------------------------------------------
generate_pvalues <- function() {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), lsf.str()))
  
  N <- 1000
  n_null <- 950
  n_alt <- 50
  
  # 生成p值：零假设 ~ Uniform(0,1)，备择假设 ~ Beta(0.1, 1)
  pvals_null <- runif(n_null)
  pvals_alt <- rbeta(n_alt, 0.1, 1)
  
  # 合并所有p值
  pvals <- c(pvals_null, pvals_alt)
  
  # 创建真实状态向量：0表示零假设，1表示备择假设
  truth <- c(rep(0, n_null), rep(1, n_alt))
  
  return(list(pvals = pvals, truth = truth))
}

## -----------------------------------------------------------------------------
perform_inference <- function(data, alpha = 0.1) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("data", "alpha")))
  
  pvals <- data$pvals
  truth <- data$truth
  N <- length(pvals)
  
  # Bonferroni校正
  pvals_bonferroni <- p.adjust(pvals, method = "bonferroni")
  
  # B-H校正
  pvals_bh <- p.adjust(pvals, method = "fdr")
  
  # 计算决策结果
  decisions_bonferroni <- as.numeric(pvals_bonferroni <= alpha)
  decisions_bh <- as.numeric(pvals_bh <= alpha)
  
  # 计算性能指标
  results <- list()
  
  # Bonferroni方法指标
  rejected_bonf <- sum(decisions_bonferroni)
  if (rejected_bonf > 0) {
    false_positives_bonf <- sum(decisions_bonferroni[truth == 0])
    true_positives_bonf <- sum(decisions_bonferroni[truth == 1])
    
    results$bonferroni <- c(
      FWER = as.numeric(false_positives_bonf > 0),
      FDR = false_positives_bonf / rejected_bonf,
      TPR = true_positives_bonf / sum(truth)
    )
  } else {
    results$bonferroni <- c(FWER = 0, FDR = 0, TPR = 0)
  }
  
  # B-H方法指标
  rejected_bh <- sum(decisions_bh)
  if (rejected_bh > 0) {
    false_positives_bh <- sum(decisions_bh[truth == 0])
    true_positives_bh <- sum(decisions_bh[truth == 1])
    
    results$bh <- c(
      FWER = as.numeric(false_positives_bh > 0),
      FDR = false_positives_bh / rejected_bh,
      TPR = true_positives_bh / sum(truth)
    )
  } else {
    results$bh <- c(FWER = 0, FDR = 0, TPR = 0)
  }
  
  return(results)
}

## -----------------------------------------------------------------------------
run_simulation_study <- function(m = 10000, alpha = 0.1, save_results = TRUE) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("m", "alpha", "save_results")))
  
  # 初始化存储结果
  results_bonferroni <- matrix(0, nrow = m, ncol = 3)
  results_bh <- matrix(0, nrow = m, ncol = 3)
  colnames(results_bonferroni) <- colnames(results_bh) <- c("FWER", "FDR", "TPR")
  
  # 进行模拟
  cat("正在进行模拟研究，请稍候...\n")
  
  for (i in 1:m) {
    # 生成数据
    data <- generate_pvalues()
    
    # 进行统计推断
    inference_results <- perform_inference(data, alpha)
    
    # 存储结果
    results_bonferroni[i, ] <- inference_results$bonferroni
    results_bh[i, ] <- inference_results$bh
  }
  
  # 计算平均性能指标
  final_results <- matrix(0, nrow = 3, ncol = 2)
  rownames(final_results) <- c("FWER", "FDR", "TPR")
  colnames(final_results) <- c("Bonferroni correction", "B-H correction")
  
  final_results[, 1] <- colMeans(results_bonferroni)
  final_results[, 2] <- colMeans(results_bh)
  
  # 保存结果
  if (save_results) {
    save(results_bonferroni, results_bh, final_results, 
         file = "simulation_results.RData")
    cat("模拟完成！结果已保存到 simulation_results.RData\n")
  }
  
  return(final_results)
}

## -----------------------------------------------------------------------------
# 执行模拟（m = 10000次）
set.seed(123)
simulation_results <- run_simulation_study(m = 10000, alpha = 0.1)

## -----------------------------------------------------------------------------
# 显示最终结果表格
cat("模拟研究结果 (基于10,000次重复):\n")
print(round(simulation_results, 4))

# 格式化输出表格
library(knitr)
kable(simulation_results, caption = "多重检验校正方法的性能比较", digits = 4)

## -----------------------------------------------------------------------------
generate_bootstrap_sample <- function(data) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("data")))
  
  # 从原始数据中有放回地抽取与原始数据相同大小的样本
  bootstrap_sample <- sample(data, size = length(data), replace = TRUE)
  
  return(bootstrap_sample)
}

## -----------------------------------------------------------------------------
perform_inference <- function(data) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("data")))
  
  # 指数分布参数λ的MLE是样本均值的倒数
  lambda_mle <- 1 / mean(data)
  
  return(lambda_mle)
}

## -----------------------------------------------------------------------------
run_bootstrap_study <- function(original_data, m = 10000, save_results = TRUE) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("original_data", "m", "save_results")))
  
  # 计算原始数据的MLE
  original_lambda <- perform_inference(original_data)
  
  # 初始化存储bootstrap结果的向量
  bootstrap_lambdas <- numeric(m)
  
  # 进行bootstrap模拟
  cat("正在进行bootstrap模拟，请稍候...\n")
  
  for (i in 1:m) {
    # 生成bootstrap样本
    bootstrap_sample <- generate_bootstrap_sample(original_data)
    
    # 计算bootstrap样本的MLE
    bootstrap_lambdas[i] <- perform_inference(bootstrap_sample)
  }
  
  # 计算bootstrap统计量
  bias <- mean(bootstrap_lambdas) - original_lambda
  std_error <- sd(bootstrap_lambdas)
  
  # 创建结果列表
  results <- list(
    original_lambda = original_lambda,
    bootstrap_lambdas = bootstrap_lambdas,
    bias = bias,
    std_error = std_error
  )
  
  # 保存结果
  if (save_results) {
    save(results, file = "bootstrap_results.RData")
    cat("Bootstrap模拟完成！结果已保存到 bootstrap_results.RData\n")
  }
  
  return(results)
}

## -----------------------------------------------------------------------------
# 加载数据
aircondit_data <- c(3, 5, 7, 18, 43, 85, 91, 98, 100, 130, 230, 487)

# 执行bootstrap研究
set.seed(123)  # 设置随机种子保证结果可重现
bootstrap_results <- run_bootstrap_study(aircondit_data, m = 10000)

# 显示结果
cat("原始数据的λ MLE估计:", round(bootstrap_results$original_lambda, 6), "\n")
cat("Bootstrap估计的偏差:", round(bootstrap_results$bias, 6), "\n")
cat("Bootstrap估计的标准误:", round(bootstrap_results$std_error, 6), "\n")

## -----------------------------------------------------------------------------
# 绘制bootstrap分布直方图
hist(bootstrap_results$bootstrap_lambdas, breaks = 50, 
     main = "Bootstrap λ 估计值的分布",
     xlab = "λ 估计值", ylab = "频率",
     col = "lightblue", border = "black")

# 添加原始估计值的垂直线
abline(v = bootstrap_results$original_lambda, col = "red", lwd = 2, lty = 2)
legend("topright", legend = c("原始MLE"), col = c("red"), lty = 2, lwd = 2)

# 绘制Q-Q图检查正态性
qqnorm(bootstrap_results$bootstrap_lambdas, main = "Bootstrap估计值的Q-Q图")
qqline(bootstrap_results$bootstrap_lambdas, col = "red")

## -----------------------------------------------------------------------------
# 计算更多统计量
bootstrap_mean <- mean(bootstrap_results$bootstrap_lambdas)
bootstrap_median <- median(bootstrap_results$bootstrap_lambdas)
bootstrap_ci <- quantile(bootstrap_results$bootstrap_lambdas, c(0.025, 0.975))

cat("详细结果分析:\n")
cat("原始数据样本大小:", length(aircondit_data), "\n")
cat("原始数据均值:", round(mean(aircondit_data), 4), "\n")
cat("λ的MLE估计:", round(bootstrap_results$original_lambda, 6), "\n")
cat("Bootstrap λ 均值:", round(bootstrap_mean, 6), "\n")
cat("Bootstrap λ 中位数:", round(bootstrap_median, 6), "\n")
cat("Bootstrap估计的偏差:", round(bootstrap_results$bias, 6), "\n")
cat("Bootstrap估计的标准误:", round(bootstrap_results$std_error, 6), "\n")
cat("Bootstrap 95% 置信区间: [", 
    round(bootstrap_ci[1], 6), ", ", 
    round(bootstrap_ci[2], 6), "]\n", sep = "")

## -----------------------------------------------------------------------------
library(bootstrap)

# 加载scor数据集
data(scor)

# 显示数据的基本信息
cat("数据集维度:", dim(scor), "\n")
cat("变量名:", names(scor), "\n")
cat("前6行数据:\n")
print(head(scor))

## -----------------------------------------------------------------------------
generate_pca_bootstrap_sample <- function(data) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("data")))
  
  # 从原始数据中有放回地抽取与原始数据相同大小的样本
  n <- nrow(data)
  bootstrap_indices <- sample(1:n, size = n, replace = TRUE)
  bootstrap_sample <- data[bootstrap_indices, ]
  
  return(bootstrap_sample)
}

## -----------------------------------------------------------------------------
calculate_theta_estimate <- function(data) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("data")))
  
  # 计算样本协方差矩阵
  sample_cov <- cov(data)
  
  # 计算特征值
  eigenvalues <- eigen(sample_cov, only.values = TRUE)$values
  
  # 计算第一主成分解释的方差比例
  theta_hat <- eigenvalues[1] / sum(eigenvalues)
  
  return(theta_hat)
}

## -----------------------------------------------------------------------------
run_pca_bootstrap_study <- function(original_data, m = 10000, save_results = TRUE) {
  # 清理内存，确保函数独立执行
  rm(list = setdiff(ls(), c("original_data", "m", "save_results")))
  
  # 计算原始数据的theta估计
  original_theta <- calculate_theta_estimate(original_data)
  
  # 初始化存储bootstrap结果的向量
  bootstrap_thetas <- numeric(m)
  
  # 进行bootstrap模拟
  cat("正在进行PCA bootstrap模拟，请稍候...\n")
  
  for (i in 1:m) {
    # 生成bootstrap样本
    bootstrap_sample <- generate_pca_bootstrap_sample(original_data)
    
    # 计算bootstrap样本的theta估计
    bootstrap_thetas[i] <- calculate_theta_estimate(bootstrap_sample)
  }
  
  # 计算bootstrap统计量
  bias <- mean(bootstrap_thetas) - original_theta
  std_error <- sd(bootstrap_thetas)
  
  # 创建结果列表
  results <- list(
    original_theta = original_theta,
    bootstrap_thetas = bootstrap_thetas,
    bias = bias,
    std_error = std_error,
    original_eigenvalues = eigen(cov(original_data))$values
  )
  
  # 保存结果
  if (save_results) {
    save(results, file = "pca_bootstrap_results.RData")
    cat("PCA Bootstrap模拟完成！结果已保存到 pca_bootstrap_results.RData\n")
  }
  
  return(results)
}

## -----------------------------------------------------------------------------
# 执行bootstrap研究
set.seed(123)  # 设置随机种子保证结果可重现
pca_results <- run_pca_bootstrap_study(scor, m = 10000)

# 显示结果
cat("原始数据的θ估计:", round(pca_results$original_theta, 6), "\n")
cat("Bootstrap估计的偏差:", round(pca_results$bias, 6), "\n")
cat("Bootstrap估计的标准误:", round(pca_results$std_error, 6), "\n")

## -----------------------------------------------------------------------------
# 计算特征值和方差解释比例
eigenvalues <- pca_results$original_eigenvalues
variance_explained <- eigenvalues / sum(eigenvalues)
cumulative_variance <- cumsum(variance_explained)

cat("特征值分析:\n")
cat("特征值:", round(eigenvalues, 4), "\n")
cat("方差解释比例:", round(variance_explained, 4), "\n")
cat("累积方差解释比例:", round(cumulative_variance, 4), "\n")

## -----------------------------------------------------------------------------
# 绘制bootstrap分布直方图
par(mfrow = c(1, 2))

# Bootstrap theta分布
hist(pca_results$bootstrap_thetas, breaks = 50, 
     main = "Bootstrap θ 估计值的分布",
     xlab = "θ 估计值", ylab = "频率",
     col = "lightblue", border = "black")

# 添加原始估计值的垂直线
abline(v = pca_results$original_theta, col = "red", lwd = 2, lty = 2)
legend("topright", legend = c("原始θ估计"), col = c("red"), lty = 2, lwd = 2)

# 方差解释比例的碎石图
plot(1:5, variance_explained, type = "b", 
     main = "方差解释比例 - 碎石图",
     xlab = "主成分", ylab = "方差解释比例",
     pch = 19, col = "blue", lwd = 2)
grid()

par(mfrow = c(1, 1))

# 绘制Q-Q图检查正态性
qqnorm(pca_results$bootstrap_thetas, main = "Bootstrap θ 估计值的Q-Q图")
qqline(pca_results$bootstrap_thetas, col = "red")

## -----------------------------------------------------------------------------
# 计算更多统计量
bootstrap_mean <- mean(pca_results$bootstrap_thetas)
bootstrap_median <- median(pca_results$bootstrap_thetas)
bootstrap_ci <- quantile(pca_results$bootstrap_thetas, c(0.025, 0.975))

cat("详细结果分析:\n")
cat("原始数据样本大小:", nrow(scor), "\n")
cat("变量数量:", ncol(scor), "\n")
cat("θ的原始估计:", round(pca_results$original_theta, 6), "\n")
cat("Bootstrap θ 均值:", round(bootstrap_mean, 6), "\n")
cat("Bootstrap θ 中位数:", round(bootstrap_median, 6), "\n")
cat("Bootstrap估计的偏差:", round(pca_results$bias, 6), "\n")
cat("Bootstrap估计的标准误:", round(pca_results$std_error, 6), "\n")
cat("Bootstrap 95% 置信区间: [", 
    round(bootstrap_ci[1], 6), ", ", 
    round(bootstrap_ci[2], 6), "]\n", sep = "")

## -----------------------------------------------------------------------------
# 计算样本相关矩阵
cor_matrix <- cor(scor)
cat("样本相关矩阵:\n")
print(round(cor_matrix, 4))

# 计算题目8.6中要求的特定相关系数
cat("\n特定相关系数:\n")
cat("ρ(mec, vec):", round(cor_matrix[1, 2], 4), "\n")
cat("ρ(alg, ana):", round(cor_matrix[3, 4], 4), "\n")
cat("ρ(alg, sta):", round(cor_matrix[3, 5], 4), "\n")
cat("ρ(ana, sta):", round(cor_matrix[4, 5], 4), "\n")

## -----------------------------------------------------------------------------
# 绘制散点图矩阵
pairs(scor, main = "五门考试成绩的散点图矩阵",
      col = "blue", pch = 16, cex = 0.7)

