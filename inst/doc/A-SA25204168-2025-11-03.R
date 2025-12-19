## ----echo=FALSE---------------------------------------------------------------
# 手动加载数据
data(chickwts)
x_debug <- chickwts$weight[chickwts$feed == "soybean"]
y_debug <- chickwts$weight[chickwts$feed == "linseed"]

# 清理工作环境，确保独立性
rm(list = ls()) 
gc()

# 加载所需包
if (!require("datasets")) install.packages("datasets", quiet = TRUE)
if (!require("knitr")) install.packages("knitr", quiet = TRUE)
library(datasets) # 包含 chickwts 数据集
library(knitr)

 

prepare_data_chickwts <- function(feed_group1 = "soybean", feed_group2 = "linseed") {
  cat(paste0("准备 'chickwts' 数据集：提取 '", feed_group1, "' 和 '", feed_group2, "' 组...\n"))
  
  # 确保 chickwts 数据集可用
  data(chickwts) 
  
  x <- chickwts$weight[chickwts$feed == feed_group1]
  y <- chickwts$weight[chickwts$feed == feed_group2]
  
  if (length(x) == 0 || length(y) == 0) {
    stop("无法从 chickwts 数据集中找到指定的喂食组，请检查组名称。")
  }
  
  cat(paste0("样本 '", feed_group1, "' 大小 n = ", length(x), "\n"))
  cat(paste0("样本 '", feed_group2, "' 大小 m = ", length(y), "\n"))
  
  return(list(x = x, y = y))
}


# -------------------------------------------------------------------
# (Example 10.1) 
# -------------------------------------------------------------------
calculate_mean_difference <- function(x, y) {
  return(mean(x) - mean(y))
}


# -------------------------------------------------------------------
# (Example 10.1) 
# -------------------------------------------------------------------
perform_permutation_test_mean_diff <- function(x, y, num_permutations = 9999) {
  
  n <- length(x)
  m <- length(y)
  combined_data <- c(x, y)
  
  # 1. 计算观察到的均值差异统计量
  observed_stat <- calculate_mean_difference(x, y)
  cat(paste0("观察到的均值差异 = ", round(observed_stat, 5), "\n"))
  
  # 2. 初始化用于存储置换统计量的向量
  perm_stats <- numeric(num_permutations)
  
  # 3. 执行置换
  cat(paste0("执行 ", num_permutations, " 次置换...\n"))
  for (i in 1:num_permutations) {
    # 随机打乱合并数据
    perm_combined_data <- sample(combined_data)
    
    # 分割成新的 x* 和 y* 样本
    perm_x <- perm_combined_data[1:n]
    perm_y <- perm_combined_data[(n + 1):(n + m)]
    
    # 计算置换后的统计量
    perm_stats[i] <- calculate_mean_difference(perm_x, perm_y)
  }
  
  # 4. 计算双边 p 值 (因为我们检验的是 F=G vs F!=G)
  # p 值是置换统计量的绝对值 >= 观察统计量绝对值的比例
  p_value <- (sum(abs(perm_stats) >= abs(observed_stat)) + 1) / (num_permutations + 1)
  
  cat("均值差异置换检验完成。\n")
  return(list(
    observed_statistic = observed_stat,
    p_value = p_value,
    permutation_distribution = perm_stats
  ))
}


# -------------------------------------------------------------------
# (Example 10.2) 
# -------------------------------------------------------------------
calculate_ks_statistic <- function(x, y) {
  # 直接使用 R 内置的 ks.test 函数计算 K-S 统计量 D
  # alternative="two.sided" 是默认值，对应 H1: F != G
  ks_test_result <- ks.test(x, y)
  return(as.numeric(ks_test_result$statistic))
}


# -------------------------------------------------------------------
# (Example 10.2) 
# -------------------------------------------------------------------
perform_permutation_test_ks <- function(x, y, num_permutations = 9999) {
  
  n <- length(x)
  m <- length(y)
  combined_data <- c(x, y)
  
  # 1. 计算观察到的 K-S 统计量 D
  observed_stat <- calculate_ks_statistic(x, y)
  cat(paste0("观察到的 K-S 统计量 D = ", round(observed_stat, 5), "\n"))
  
  # 2. 初始化用于存储置换统计量的向量
  perm_stats <- numeric(num_permutations)
  
  # 3. 执行置换
  cat(paste0("执行 ", num_permutations, " 次置换...\n"))
  for (i in 1:num_permutations) {
    # 随机打乱合并数据
    perm_combined_data <- sample(combined_data)
    
    # 分割成新的 x* 和 y* 样本
    perm_x <- perm_combined_data[1:n]
    perm_y <- perm_combined_data[(n + 1):(n + m)]
    
    # 计算置换后的统计量
    perm_stats[i] <- calculate_ks_statistic(perm_x, perm_y)
  }
  
  # 4. 计算 p 值 (K-S 统计量 D 越大表示差异越大，所以是单边检验)
  p_value <- (sum(perm_stats >= observed_stat) + 1) / (num_permutations + 1)
  
  cat("K-S 置换检验完成。\n")
  return(list(
    observed_statistic = observed_stat,
    p_value = p_value,
    permutation_distribution = perm_stats
  ))
}


# -------------------------------------------------------------------
# 步骤 3: 结果报告函数
# -------------------------------------------------------------------
report_results <- function(test_results, title = "置换检验结果", stat_name = "统计量", test_type = "置换检验") {
  
  cat(paste0("\n### ", title, "\n\n"))
  
  summary_df <- data.frame(
    Statistic = c(paste0("观察到的 ", stat_name, " 统计量"), "置换检验 p 值"),
    Value = c(test_results$observed_statistic, test_results$p_value)
  )
  
  print(kable(summary_df, digits = 5,
              col.names = c("统计量", "估计值"),
              caption = paste0("双样本 ", test_type, " 结果 (", title, ")")))
  
  cat("\n#### 结果评论\n\n")
  cat(paste0("1.  **观察到的 ", stat_name, " 统计量**: 基于原始样本计算出的 ", stat_name, " 为 ", round(test_results$observed_statistic, 5), "。\n"))
  cat(paste0("2.  **置换检验 p 值**: 通过 ", length(test_results$permutation_distribution), " 次置换得到的 p 值为 ", round(test_results$p_value, 4), "。\n"))
  
  if (test_results$p_value < 0.05) {
    cat(paste0("3.  **结论**: 由于 p 值小于常用的显著性水平 0.05，我们**拒绝零假设**。这表明在 ", title, " 中，两个组的 ", stat_name, " 存在显著差异。\n"))
  } else {
    cat(paste0("3.  **结论**: 由于 p 值大于常用的显著性水平 0.05，我们**未能拒绝零假设**。这表明没有足够的证据证明在 ", title, " 中，两个组的 ", stat_name, " 存在显著差异。\n"))
  }
  
  # 绘制置换分布图
  hist_title <- paste0("置换分布图: ", title)
  hist(test_results$permutation_distribution, 
       main = hist_title,
       xlab = paste0("置换 ", stat_name, " 统计量"),
       ylab = "频率",
       col = "skyblue",
       border = "white")
  abline(v = test_results$observed_statistic, col = "red", lwd = 2, lty = 2)
  text(x = test_results$observed_statistic, y = max(hist(test_results$permutation_distribution, plot = FALSE)$counts) * 0.9,
       labels = "观察值", col = "red", pos = 4)
}

# -------------------------------------------------------------------
# 针对 Example 10.1 (均值差异) 的分析

cat("--- 执行 Example 10.1 (chickwts: soybean vs linseed 均值差异检验) ---\n")


# 1. 数据准备
data_10_1 <- prepare_data_chickwts(feed_group1 = "soybean", feed_group2 = "linseed")

# 2. 执行统计推断
mean_diff_results <- perform_permutation_test_mean_diff(data_10_1$x, data_10_1$y, num_permutations = 9999)

# 3. 保存中间结果
saveRDS(mean_diff_results, file = "mean_diff_results_10_1.Rds")
cat("Example 10.1 推断结果已保存至 'mean_diff_results_10_1.Rds'。\n")

# 4. 加载并报告结果
# 清理内存，模拟独立运行，仅保留 report_results 函数及相关数据
rm(list=setdiff(ls(), c("report_results", "calculate_mean_difference", "perform_permutation_test_mean_diff", "prepare_data_chickwts", "calculate_ks_statistic", "perform_permutation_test_ks")))
gc()
loaded_mean_diff_results <- readRDS("mean_diff_results_10_1.Rds")
report_results(loaded_mean_diff_results, 
               title = "Example 10.1 (chickwts: soybean vs linseed)", 
               stat_name = "均值差异", 
               test_type = "均值差异置换检验")

cat("\n\n") # 增加空行以便区分不同报告


# -------------------------------------------------------------------
# 针对 Example 10.2 (K-S 统计量) 的分析
# -------------------------------------------------------------------

cat("--- 执行 Example 10.2 (chickwts: soybean vs linseed K-S 检验) ---\n")

# 1. 数据准备
data_10_2 <- prepare_data_chickwts(feed_group1 = "soybean", feed_group2 = "linseed")

# 2. 执行统计推断
ks_results <- perform_permutation_test_ks(data_10_2$x, data_10_2$y, num_permutations = 9999)

# 3. 保存中间结果
saveRDS(ks_results, file = "ks_results_10_2.Rds")
cat("Example 10.2 推断结果已保存至 'ks_results_10_2.Rds'。\n")

# 4. 加载并报告结果
# 清理内存，模拟独立运行，仅保留 report_results 函数及相关数据
rm(list=setdiff(ls(), c("report_results", "calculate_mean_difference", "perform_permutation_test_mean_diff", "prepare_data_chickwts", "calculate_ks_statistic", "perform_permutation_test_ks")))
gc()
loaded_ks_results <- readRDS("ks_results_10_2.Rds")
report_results(loaded_ks_results, 
               title = "Example 10.2 (chickwts: soybean vs linseed)", 
               stat_name = "K-S D", 
               test_type = "Kolmogorov-Smirnov 置换检验")

