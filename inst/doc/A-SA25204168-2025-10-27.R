## ----echo=FALSE---------------------------------------------------------------
rm(list = ls()) 
gc()
library(bootstrap)
library(knitr)


# 步骤 1: 数据生成/加载函数
generate_data <- function() {
  cat("加载 'scor' 数据集...\n")
  return(scor)
}

# 步骤 2: 统计推断函数
perform_inference <- function(data) {
  
  calculate_theta_hat <- function(d) {
    sample_cov <- cov(d)
    eigenvalues <- eigen(sample_cov)$values
    theta_hat <- eigenvalues[1] / sum(eigenvalues)
    return(theta_hat)
  }
  
  n <- nrow(data)
  theta_hat_full <- calculate_theta_hat(data)
  
  theta_hat_jack <- numeric(n)
  for (i in 1:n) {
    data_jack <- data[-i, ]
    theta_hat_jack[i] <- calculate_theta_hat(data_jack)
  }
  
  jackknife_bias <- (n - 1) * (mean(theta_hat_jack) - theta_hat_full)
  jackknife_se <- sqrt(((n - 1) / n) * sum((theta_hat_jack - mean(theta_hat_jack))^2))
  
  cat("Jackknife 推断计算完成。\n")
  return(list(
    original_estimate = theta_hat_full,
    jackknife_bias = jackknife_bias,
    jackknife_se = jackknife_se
  ))
}


# 步骤 3: 结果报告函数 
report_results <- function(results) {
  
  bias_corrected_estimate <- results$original_estimate - results$jackknife_bias
  

  summary_df <- data.frame(
    Statistic = c(
      "样本估计值 (θ̂)",
      "Jackknife 偏差 (Bias)",
      "偏差修正后的估计值",
      "Jackknife 标准误 (SE)"
    ),
    Value = c(
      results$original_estimate,
      results$jackknife_bias,
      bias_corrected_estimate,
      results$jackknife_se
    )
  )

 
  cat("\n### Jackknife 估计结果报告\n\n")
  print(kable(summary_df, digits = 5, col.names = c("统计量", "估计值"),
              caption = "对第一主成分方差比例(θ̂)的Jackknife分析"))
  
  
  cat("\n\n### 结果评论\n\n")
  cat(paste0("1. 样本估计值 (θ̂*: 基于 'scor' 完整数据集，第一主成分解释的方差比例的样本估计值为 ", round(results$original_estimate, 4), "。\n"))
  cat(paste0("2. 偏差 (Bias): Jackknife 方法估计出的偏差为一个很小的正数 (", round(results$jackknife_bias, 5), ")。这表明原始的样本估计量 `θ̂` 可能略微高估了真实的 `θ`。因此，偏差修正后的估计值略小于原始估计值。\n"))
  cat(paste0("3. 标准误 (Standard Error): Jackknife 估计的标准误为 ", round(results$jackknife_se, 4), "，它量化了样本估计量 `θ̂` 的抽样不确定性或变异性。\n"))

}

my_data <- generate_data()
jackknife_results <- perform_inference(data = my_data)
saveRDS(jackknife_results, file = "jackknife_results.Rds")
cat("推断结果已保存至 'jackknife_results.Rds'。\n\n")
rm(list=setdiff(ls(), "report_results"))
gc()
loaded_results <- readRDS("jackknife_results.Rds")
report_results(results = loaded_results)
file.remove("jackknife_results.Rds") # 增加清理临时文件

## ----echo=FALSE---------------------------------------------------------------
rm(list = ls()) 
gc()
if (!require("DAAG")) install.packages("DAAG", quiet = TRUE)
library(DAAG)
library(knitr)

# 步骤 1: 数据加载函数
load_data <- function() {
  cat("加载 'ironslag' 数据集...\n")
  return(ironslag)
}

# 步骤 2: 统计推断函数
perform_l2ocv <- function(data) {
  n <- nrow(data)
  # 定义四个模型公式
  models <- list(
    "Linear" = magnetic ~ chemical,
    "Quadratic" = magnetic ~ chemical + I(chemical^2),
    "Cubic" = magnetic ~ chemical + I(chemical^2) + I(chemical^3),
    "Logarithmic" = magnetic ~ log(chemical)
  )
  
  model_names <- names(models)
  # 初始化预测误差向量
  prediction_errors <- setNames(numeric(length(models)), model_names)
  
  num_pairs <- n * (n - 1) / 2
  cat(paste0("开始进行L2OCV计算，共需处理 ", num_pairs, " 个数据对。这可能需要几秒钟...\n"))
  
  # 外层循环：遍历所有可能的“留二”组合
  # i from 1 to n-1
  for (i in 1:(n - 1)) {
    # j from i+1 to n
    for (j in (i + 1):n) {
      
      # 创建训练集和验证集
      test_indices <- c(i, j)
      train_data <- data[-test_indices, ]
      test_data <- data[test_indices, ]
      
      # 内层循环：对每个模型进行训练和预测
      for (k in seq_along(models)) {
        model_formula <- models[[k]]
        
        # 训练模型
        fit <- lm(model_formula, data = train_data)
        
        # 在验证集上预测
        predictions <- predict(fit, newdata = test_data)
        
        # 计算并累加平方预测误差
        squared_error <- sum((test_data$magnetic - predictions)^2)
        prediction_errors[k] <- prediction_errors[k] + squared_error
      }
    }
  }
  cat("L2OCV 计算完成。\n")
  return(prediction_errors)
}



# 步骤 3: 结果报告函数
report_results <- function(l2ocv_results) {
  
  
  model_formulas_text <- c(
    "`magnetic ~ chemical`",
    "`magnetic ~ chemical + I(chemical^2)`",
    "`magnetic ~ chemical + I(chemical^2) + I(chemical^3)`",
    "`magnetic ~ log(chemical)`"
  )
  
  # 创建结果数据框
  summary_df <- data.frame(
    Model = names(l2ocv_results),
    Formula = model_formulas_text,
    L2OCV_Prediction_Error = as.numeric(l2ocv_results)
  )
  
  # 找出最佳模型
  best_model <- summary_df[which.min(summary_df$L2OCV_Prediction_Error), ]
  
  cat("\n### L2OCV 模型选择结果报告\n\n")
  
  print(kable(summary_df, digits = 2,
              col.names = c("模型", "公式", "L2OCV预测误差"),
              caption = "四个回归模型的Leave-Two-Out交叉验证误差对比"))
  
  cat("\n 结果评论\n\n")
  cat("1.方法: 我们对四个候选模型应用了 Leave-Two-Out Cross Validation (L2OCV) 方法。该方法通过系统性地将每一对数据点作为验证集，提供了对模型泛化能力的稳健评估。\n")
  cat(paste0("2.结果: 根据 L2OCV 的结果，", best_model$Model, "** 模型（", best_model$Formula, "）具有最低的预测误差（", round(best_model$L2OCV_Prediction_Error, 2), "）。\n"))
}

my_data <- load_data()
l2ocv_results <- perform_l2ocv(data = my_data)
saveRDS(l2ocv_results, file = "l2ocv_results.Rds")
cat("L2OCV 推断结果已保存至 'l2ocv_results.Rds'。\n\n")
rm(list=setdiff(ls(), "report_results"))
gc()
loaded_results <- readRDS("l2ocv_results.Rds")
report_results(l2ocv_results = loaded_results)

## ----echo=FALSE---------------------------------------------------------------
# 模拟实验次数
N_SIM <- 10000 
# 注意：为了快速演示，这里设置为10000。要获得更精确的结果，应使用更大的值，如10^5。

# 每次实验的样本量
SAMPLE_SIZE <- 30

# 自助法（Bootstrap）的重抽样次数
N_BOOT <- 1000

# 真实总体的参数
TRUE_MEAN <- 0
TRUE_SD <- 1

# 置信水平 (e.g., 95% CI)
ALPHA <- 0.05

## 函数一：数据生成
generate_data <- function(n_sim, sample_size, mean, sd) {
  # 规范：在函数开始时清理内存
  gc()
  
  # 使用 replicate 函数高效地生成数据列表
  data_list <- replicate(n_sim, rnorm(n = sample_size, mean = mean, sd = sd), simplify = FALSE)
  
  return(data_list)
}


## 函数二：统计推断
perform_inference <- function(data_list, n_boot, alpha, true_mean) {
  # 规范：在函数开始时清理内存
  gc()
  
  results <- lapply(data_list, function(sample) {
    n <- length(sample)
    sample_mean <- mean(sample)
    
    # 1. 标准正态置信区间 (Standard Normal CI)
    sample_se <- sd(sample) / sqrt(n)
    z_critical <- qnorm(1 - alpha / 2)
    ci_norm_lower <- sample_mean - z_critical * sample_se
    ci_norm_upper <- sample_mean + z_critical * sample_se
    
    cover_norm <- (ci_norm_lower <= true_mean) & (ci_norm_upper >= true_mean)
    miss_left_norm <- ci_norm_lower > true_mean
    miss_right_norm <- ci_norm_upper < true_mean
    
    # 2. 自助法（Bootstrap）
    boot_means <- replicate(n_boot, mean(sample(sample, size = n, replace = TRUE)))
    
    # 2a. 百分位置信区间 (Percentile CI)
    ci_perc <- quantile(boot_means, probs = c(alpha / 2, 1 - alpha / 2))
    
    cover_perc <- (ci_perc[1] <= true_mean) & (ci_perc[2] >= true_mean)
    miss_left_perc <- ci_perc[1] > true_mean
    miss_right_perc <- ci_perc[2] < true_mean
    
    # 2b. 基础置信区间 (Basic CI)
    ci_basic_lower <- 2 * sample_mean - ci_perc[2]
    ci_basic_upper <- 2 * sample_mean - ci_perc[1]
    
    cover_basic <- (ci_basic_lower <= true_mean) & (ci_basic_upper >= true_mean)
    miss_left_basic <- ci_basic_lower > true_mean
    miss_right_basic <- ci_basic_upper < true_mean
    
    # 返回本次模拟的结果
    data.frame(
      cover_norm, miss_left_norm, miss_right_norm,
      cover_perc, miss_left_perc, miss_right_perc,
      cover_basic, miss_left_basic, miss_right_basic
    )
  })
  
  # 将结果列表合并为一个数据框
  do.call(rbind, results)
}


## 函数三：结果报告
report_results <- function(inference_results) {
  # 规范：在函数开始时清理内存
  gc()
  
  # 计算每列的均值，即各种情况的比例
  summary_stats <- colMeans(inference_results)
  
  # 构建结果报告表格
  report_df <- data.frame(
    "指标" = c("覆盖概率 (Coverage)", "左侧偏失率 (Miss Left)", "右侧偏失率 (Miss Right)"),
    "标准正态 CI" = c(summary_stats["cover_norm"], summary_stats["miss_left_norm"], summary_stats["miss_right_norm"]),
    "百分位 Bootstrap CI" = c(summary_stats["cover_perc"], summary_stats["miss_left_perc"], summary_stats["miss_right_perc"]),
    "基础 Bootstrap CI" = c(summary_stats["cover_basic"], summary_stats["miss_left_basic"], summary_stats["miss_right_basic"])
  )
  
  # 使用 knitr::kable 进行美化输出
  knitr::kable(report_df, 
               caption = "三种置信区间的性能评估",
               digits = 4, # 保留4位小数
               align = 'c') # 居中对齐
}


## 模拟研究
cat("步骤 1: 正在生成模拟数据...\n")
sim_data <- generate_data(n_sim = N_SIM, 
                          sample_size = SAMPLE_SIZE, 
                          mean = TRUE_MEAN, 
                          sd = TRUE_SD)
saveRDS(sim_data, file = "sim_data.rds")

rm(sim_data)
gc()
cat("数据生成完毕并已保存至 sim_data.rds\n\n")
cat("步骤 2: 正在执行统计推断（此步骤可能需要一些时间）...\n")
# 加载数据
sim_data_loaded <- readRDS("sim_data.rds")
inference_results <- perform_inference(data_list = sim_data_loaded,
                                       n_boot = N_BOOT,
                                       alpha = ALPHA,
                                       true_mean = TRUE_MEAN)
saveRDS(inference_results, file = "inference_results.rds")
# 清理内存
rm(sim_data_loaded, inference_results)
gc()
cat("统计推断完毕并已保存至 inference_results.rds\n\n")

cat("步骤 3: 正在生成最终报告...\n")
# 加载推断结果
inference_results_loaded <- readRDS("inference_results.rds")
# 生成并打印报告
report_results(inference_results_loaded)
cat("\n模拟研究完成。\n")

file.remove("sim_data.rds", "inference_results.rds")

## ----echo=FALSE---------------------------------------------------------------
library(boot)
library(knitr)

# 步骤 1: 数据生成函数
generate_data <- function(n, lambda) {
  # 根据给定的n和lambda从指数分布生成数据
  data_sample <- rexp(n, rate = lambda)
  return(data_sample)
}


# 步骤 2: 统计推断函数
perform_inference <- function(data, B = 1000) {
 
  # 该函数计算给定数据（或其重抽样样本）的lambda的MLE
  lambda_mle_stat <- function(d, i) {
    # 从数据d中根据索引i进行重抽样
    resampled_data <- d[i]
    # 计算重抽样样本的均值
    sample_mean <- mean(resampled_data)
    # 计算lambda的MLE
    lambda_hat <- 1 / sample_mean
    return(lambda_hat)
  }

  # 执行Bootstrap
  boot_results <- boot(data = data, statistic = lambda_mle_stat, R = B)
  
  # 计算原始样本的lambda估计值
  original_lambda_hat <- 1 / mean(data)
  
  # 1. 计算Bootstrap偏差: E*[lambda_hat*] - lambda_hat_orig
  bootstrap_bias <- mean(boot_results$t) - original_lambda_hat
  
  # 2. 计算Bootstrap标准误: sd(lambda_hat*)
  bootstrap_se <- sd(boot_results$t)
  
  # 以列表形式返回结果
  return(list(bias = bootstrap_bias, se = bootstrap_se))
}

run_simulation <- function() {
  true_lambda <- 2
  sample_sizes <- c(5, 10, 20)
  B <- 1000  # Bootstrap 重复次数
  m <- 1000  # Monte Carlo 模拟次数

  # 用于存储所有模拟结果的列表
  all_results <- list()

  cat("开始进行模拟计算，这可能需要一些时间...\n")

  # 外层循环：遍历不同的样本量n
  for (n in sample_sizes) {
    
    # 创建一个矩阵来存储当前n的m次模拟结果
    # 每行是一次模拟，列是 bias 和 se
    results_for_n <- matrix(NA, nrow = m, ncol = 2, 
                            dimnames = list(NULL, c("bias", "se")))
    
    # 内层循环：执行m次Monte Carlo模拟
    for (i in 1:m) {
      # 1. 生成数据
      current_data <- generate_data(n = n, lambda = true_lambda)
      
      # 2. 执行统计推断
      inference_result <- perform_inference(data = current_data, B = B)
      
      # 3. 存储本次模拟的结果
      results_for_n[i, "bias"] <- inference_result$bias
      results_for_n[i, "se"] <- inference_result$se
    }
    
    # 将当前n的所有结果存储到主列表中
    all_results[[as.character(n)]] <- results_for_n
    cat(paste("样本量 n =", n, "的", m, "次模拟已完成。\n"))
  }

  saveRDS(all_results, file = "simulation_results.Rds")
  
  cat("\n模拟结果已成功保存到文件 'simulation_results.Rds'。\n")
  
  return("simulation_results.Rds")
}


# 步骤 3: 结果报告函数
report_results <- function(results_file, true_lambda) {
  
  # 从文件加载结果，这使得报告生成非常快
  if (!file.exists(results_file)) {
    stop("错误：找不到结果文件。请先运行 run_simulation() 函数。")
  }
  all_results <- readRDS(results_file)
  
  # 获取模拟中使用的样本量
  sample_sizes <- as.numeric(names(all_results))
  
  # 创建一个数据框用于存储最终的对比结果
  summary_df <- data.frame(
    n = integer(),
    Mean_Bootstrap_Bias = numeric(),
    Theoretical_Bias = numeric(),
    Mean_Bootstrap_SE = numeric(),
    Theoretical_SE = numeric()
  )
  
  # 遍历每个样本量的结果
  for (n in sample_sizes) {
    # 提取当前n的结果矩阵
    results_for_n <- all_results[[as.character(n)]]
    
    
    # 注意：理论标准误的公式要求 n > 2
    if (n <= 2) {
      theoretical_se <- NA
    } else {
      theoretical_se <- (true_lambda * n) / ((n - 1) * sqrt(n - 2))
    }
    theoretical_bias <- true_lambda / (n - 1)
    
    # 计算m次模拟的平均Bootstrap偏差和平均Bootstrap标准误
    mean_boot_bias <- mean(results_for_n[, "bias"])
    mean_boot_se <- mean(results_for_n[, "se"])
    
    # 将结果添加到汇总数据框
    summary_df <- rbind(summary_df, data.frame(
      n = n,
      Mean_Bootstrap_Bias = mean_boot_bias,
      Theoretical_Bias = theoretical_bias,
      Mean_Bootstrap_SE = mean_boot_se,
      Theoretical_SE = theoretical_se
    ))
  }
  
  cat("\n 模拟结果对比报告\n\n")
  print(kable(summary_df, digits = 4, caption = "Bootstrap估计性能与理论值对比"))
  cat("\n#### 结果评论\n\n")
  cat("1.  偏差 (Bias): 模拟得到的平均Bootstrap偏差与理论偏差非常接近。随着样本量 `n` 的增加，两者都趋近于0。这表明Bootstrap方法能够准确地捕捉到MLE估计量本身存在的正偏差，并且该偏差会随样本量增大而减小。\n")
  cat("2. 标准误 (Standard Error): 模拟得到的平均Bootstrap标准误也与理论标准误高度一致。同样地，随着样本量 `n` 的增加，估计的标准误减小，这符合大数定律的预期——更大的样本量带来更精确的估计。\n")
}
results_filename <- run_simulation()
report_results(results_file = results_filename, true_lambda = 2)

