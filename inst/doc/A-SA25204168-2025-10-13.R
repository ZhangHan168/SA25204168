## ----echo=FALSE---------------------------------------------------------------
generate_importance_samples <- function(n, method = "standard", a = 2) {
  # Clear memory except input parameters
  rm(list = setdiff(ls(), c("n", "method", "a")))
  
  samples <- list()
  if (method == "standard") {
    # Standard: Truncated exponential distribution for \( x \geq 1 \)
    # Inverse CDF: \( x = 1 - \log(1 - u) \)
    u <- runif(n)
    x <- 1 - log(1 - u)
    samples$x <- x
    samples$density <- "truncated_exponential"
  } else if (method == "stratified") {
    # Stratified: Split \( [1, \infty) \) into \( [1, a] \) and \( [a, \infty) \)
    n1 <- n %/% 2  # Split samples evenly between layers
    n2 <- n - n1
    
    # Layer 1: \( [1, a] \) – Uniform distribution
    u1 <- runif(n1)
    x1 <- 1 + (a - 1) * u1
    
    # Layer 2: \( [a, \infty) \) – Truncated exponential distribution
    u2 <- runif(n2)
    x2 <- a - log(1 - u2)
    
    samples$x1 <- x1
    samples$x2 <- x2
    samples$density <- "stratified"
  }
  return(samples)
}

## ----echo=FALSE---------------------------------------------------------------
estimate_integral <- function(n, method = "standard", a = 2, save_path = "importance_results.RData") {
  # Clear memory except input parameters
  rm(list = setdiff(ls(), c("n", "method", "a", "save_path")))
  
  # Define the integrand \( f(x) \)
  f <- function(x) {
    (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
  }
  
  if (method == "standard") {
    # Standard importance sampling: Use truncated exponential \( g(x) = e^{-(x-1)} \)
    samples <- generate_importance_samples(n, method = "standard")
    x <- samples$x
    g <- function(x) exp(-(x - 1))  # PDF of truncated exponential
    
    # Estimator: \( \hat{\theta} = \frac{1}{n} \sum \frac{f(x)}{g(x)} \)
    ratios <- f(x) / g(x)
    estimate <- mean(ratios)
    variance <- var(ratios) / n
  } else if (method == "stratified") {
    # Stratified importance sampling: Split into two layers
    samples <- generate_importance_samples(n, method = "stratified", a = a)
    x1 <- samples$x1
    x2 <- samples$x2
    
    # Layer 1: \( [1, a] \) – Uniform PDF \( g_1(x) = \frac{1}{a-1} \)
    g1 <- function(x) 1 / (a - 1)
    ratios1 <- f(x1) / g1(x1)
    est1 <- mean(ratios1)
    var1 <- var(ratios1) / length(x1)
    
    # Layer 2: \( [a, \infty) \) – Truncated exponential PDF \( g_2(x) = e^{-(x - a)} \)
    g2 <- function(x) exp(-(x - a))
    ratios2 <- f(x2) / g2(x2)
    est2 <- mean(ratios2)
    var2 <- var(ratios2) / length(x2)
    
    # Combine layers (equal weighting for simplicity)
    estimate <- (est1 + est2) / 2
    variance <- (var1 + var2) / 4  # Variance of the combined estimate
  }
  
  # Save results to disk (for efficient reuse in reporting)
  results <- list(
    method = method,
    n = n,
    estimate = estimate,
    variance = variance
  )
  save(results, file = save_path)
  cat("Inference results saved to:", save_path, "\n")
  
  return(invisible(results))
}

## ----echo=FALSE---------------------------------------------------------------
report_comparison <- function(save_path_std = "importance_standard.RData", 
                              save_path_strat = "importance_stratified.RData") {
  # Clear memory except input parameters
  rm(list = setdiff(ls(), c("save_path_std", "save_path_strat")))
  
  # Load standard importance sampling results
  if (!file.exists(save_path_std)) {
    stop("Standard importance sampling results not found. Run `estimate_integral(method = 'standard')` first.")
  }
  load(save_path_std)
  std_results <- results
  
  # Load stratified importance sampling results
  if (!file.exists(save_path_strat)) {
    stop("Stratified importance sampling results not found. Run `estimate_integral(method = 'stratified')` first.")
  }
  load(save_path_strat)
  strat_results <- results
  
  # Report standard method
  cat("### Standard Importance Sampling (Example 6.14 Style)\n")
  cat("- Integral Estimate:", round(std_results$estimate, 6), "\n")
  cat("- Estimated Variance:", round(std_results$variance, 8), "\n\n")
  
  # Report stratified method
  cat("### Stratified Importance Sampling (Problem 6.15)\n")
  cat("- Integral Estimate:", round(strat_results$estimate, 6), "\n")
  cat("- Estimated Variance:", round(strat_results$variance, 8), "\n\n")
  
  # Compare variance reduction (analogous to Example 6.11)
  cat("### Variance Reduction Comparison (Similar to Example 6.11)\n")
  var_reduction <- 1 - (strat_results$variance / std_results$variance)
  cat("Stratified sampling reduces variance by ~", 
      round(var_reduction * 100, 2), 
      "%.\n",
      "This is analogous to Example 6.11’s use of antithetic variables, which also reduces variance by structuring samples to exploit correlation (here, via stratification).",
      sep = "")
  
  return(invisible(list(standard = std_results, stratified = strat_results)))
}

## ----echo=FALSE---------------------------------------------------------------
set.seed(123)  # For reproducibility
n <- 1e5       # Large sample size for stability
a <- 2         # Stratification point \( [1, 2] \) and \( [2, \infty) \)

# Step 1: Standard Importance Sampling
save_path_std <- "importance_standard.RData"
estimate_integral(n = n, method = "standard", save_path = save_path_std)

# Step 2: Stratified Importance Sampling
save_path_strat <- "importance_stratified.RData"
estimate_integral(n = n, method = "stratified", a = a, save_path = save_path_strat)

# Step 3: Report and Compare Results
report_comparison(save_path_std = save_path_std, save_path_strat = save_path_strat)

## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo=FALSE)

## -----------------------------------------------------------------------------
#### 函数1：数据生成与单样本量功效计算
calculate_power <- function(n, mu_seq, mu0, sigma, m) {
  # 清理函数内无关变量，确保独立执行
  rm(list = setdiff(ls(), c("n", "mu_seq", "mu0", "sigma", "m")))
  
  M <- length(mu_seq)
  power <- numeric(M)
  
  for (i in 1:M) {
    mu1 <- mu_seq[i]
    # 蒙特卡罗模拟：生成数据并计算t检验功效
    p_values <- replicate(m, {
      x <- rnorm(n, mean = mu1, sd = sigma)  # 数据生成
      t_test <- t.test(x, alternative = "greater", mu = mu0)  # 统计推断
      t_test$p.value
    })
    power[i] <- mean(p_values <= 0.05)  # 计算功效（拒绝原假设的比例）
  }
  
  return(data.frame(mean = mu_seq, power = power, sample_size = n))
}

## -----------------------------------------------------------------------------
#### 函数2：整合多样本量的功效数据
generate_all_power_data <- function(sample_sizes, mu_seq, mu0, sigma, m) {
  # 清理函数内无关变量，确保独立执行
  rm(list = setdiff(ls(), c("sample_sizes", "mu_seq", "mu0", "sigma", "m")))
  
  all_data <- data.frame()
  for (n in sample_sizes) {
    # 调用数据生成与功效计算函数
    temp_data <- calculate_power(n, mu_seq, mu0, sigma, m)
    all_data <- rbind(all_data, temp_data)
  }
  return(all_data)
}

## -----------------------------------------------------------------------------
#### 函数3：功效曲线可视化
plot_power_curves <- function(power_data) {
  # 清理函数内无关变量，确保独立执行
  rm(list = setdiff(ls(), "power_data"))
  
  library(ggplot2)
  ggplot(power_data, aes(x = mean, y = power, 
                         color = factor(sample_size), 
                         linetype = factor(sample_size))) +
    geom_line(linewidth = 0.8) +
    geom_vline(xintercept = 500, linetype = "dashed", color = "gray50") +  # 原假设均值
    labs(x = "Mean of Alternative Distribution", 
         y = "Power", 
         color = "Sample Size", 
         linetype = "Sample Size",
         title = "Power Curves for One-Sample t-test") +
    theme_minimal()
}

## -----------------------------------------------------------------------------
# 全局环境清理（在函数定义后执行，避免清除函数）
rm(list = setdiff(ls(), lsf.str()))  # 仅保留已定义的函数

# 设置模拟参数
mu0 <- 500        # 原假设均值
sigma <- 100      # 标准差
m <- 1000         # 蒙特卡罗重复次数（可增加至1e5提高精度）
mu_seq <- seq(450, 650, by = 10)  # 备择假设均值序列
sample_sizes <- c(10, 20, 30, 40, 50)  # 待比较的样本量

# 生成功效数据（保存中间结果，符合模拟规范）
power_results <- generate_all_power_data(
  sample_sizes = sample_sizes,
  mu_seq = mu_seq,
  mu0 = mu0,
  sigma = sigma,
  m = m
)
saveRDS(power_results, "power_results.rds")  # 保存第二步结果，便于后续修改可视化

# 绘制功效曲线
final_plot <- plot_power_curves(readRDS("power_results.rds"))  # 从保存的结果读取
print(final_plot)

## ----ex74-data-gen------------------------------------------------------------
#### 生成正态分布数据
library(knitr)    # 用于表格
generate_normal_data <- function(n) {
  rnorm(n, mean = 0, sd = 2)  # 真实方差σ²=4
}

## ----ex74-variance-ucl--------------------------------------------------------
#### 计算方差的95% upper置信区间并检查覆盖率
compute_variance_ucl <- function(data, true_var = 4, alpha = 0.05) {
  n <- length(data)
  sample_var <- var(data)
  # 方差上限公式：(n-1)*s² / χ²(α, n-1)
  ucl <- (n-1) * sample_var / qchisq(alpha, df = n-1)
  covers <- (true_var <= ucl)  # 检查真实方差是否在区间内
  return(covers)
}

## ----ex74-simulation----------------------------------------------------------
#### Example 7.4 模拟函数
simulation_ex74 <- function(n_sim, n, true_var, alpha) {
  coverage <- logical(n_sim)  # 初始化覆盖率向量
  for (i in 1:n_sim) {
    # 清理内存时保留必要变量
    keep_vars <- c("n_sim", "n", "true_var", "alpha", 
                   "generate_normal_data", "compute_variance_ucl", 
                   "coverage", "i")
    rm(list = setdiff(ls(), keep_vars))
    data <- generate_normal_data(n)
    coverage[i] <- compute_variance_ucl(data, true_var, alpha)
  }
  return(mean(coverage))  # 返回平均覆盖率
}

## ----prob76-data-gen----------------------------------------------------------
#### 生成χ²(2)分布数据
generate_chisq_data <- function(n) {
  rchisq(n, df = 2)  # 真实均值μ=2
}

## ----prob76-t-interval--------------------------------------------------------
#### 计算均值的95% t区间并检查覆盖率
compute_t_interval <- function(data, true_mean = 2) {
  x_bar <- mean(data)
  se <- sd(data) / sqrt(length(data))
  t_crit <- qt(0.975, df = length(data)-1)  # t分布临界值
  lower <- x_bar - t_crit * se
  upper <- x_bar + t_crit * se
  covers <- (lower <= true_mean) & (upper >= true_mean)  # 检查真实均值是否在区间内
  return(covers)
}

## ----prob76-simulation--------------------------------------------------------
#### Problem 7.6 模拟函数
simulation_prob76 <- function(n_sim, n, true_mean) {
  coverage <- logical(n_sim)  # 初始化覆盖率向量
  for (i in 1:n_sim) {
    # 清理内存时保留必要变量
    keep_vars <- c("n_sim", "n", "true_mean", 
                   "generate_chisq_data", "compute_t_interval", 
                   "coverage", "i")
    rm(list = setdiff(ls(), keep_vars))
    data <- generate_chisq_data(n)
    coverage[i] <- compute_t_interval(data, true_mean)
  }
  return(mean(coverage))  # 返回平均覆盖率
}

## ----run-simulations----------------------------------------------------------
# 模拟参数
n_sim <- 1e4  # 可根据需要调整（1e5更精确但耗时）
n <- 20       # 样本量

# Example 7.4 参数
true_var_ex74 <- 4
alpha_ex74 <- 0.05

# Problem 7.6 参数
true_mean_prob76 <- 2

# 运行模拟
coverage_ex74 <- simulation_ex74(n_sim, n, true_var_ex74, alpha_ex74)
coverage_prob76 <- simulation_prob76(n_sim, n, true_mean_prob76)

# 打印结果
cat("Example 7.4（方差区间，正态数据）：覆盖率 =", round(coverage_ex74, 4), "\n")
cat("Problem 7.6（t区间，χ²(2)数据）：覆盖率 =", round(coverage_prob76, 4), "\n")

## ----comparison---------------------------------------------------------------
### 4. 对比表格与可视化
# 对比表格
comparison <- data.frame(
  场景 = c("Example 7.4（方差区间）", "Problem 7.6（t区间）"),
  数据分布 = c("正态分布 N(0,4)", "卡方分布 χ²(2)"),
  目标参数 = c("方差 σ²", "均值 μ"),
  理论覆盖率 = c("95%", "95%"),
  模拟覆盖率 = c(coverage_ex74, coverage_prob76)
)
kable(comparison, caption = "覆盖率对比表")

## ----parameters---------------------------------------------------------------
# 全局参数（所有模拟共用）
n_sim <- 10000  # 模拟次数
n <- 30         # 样本量
alpha <- 0.05   # 名义显著性水平

# 各分布的均值（原假设中的mu0）
mu0 <- list(
  chisq = 1,        # χ²(1)的均值
  uniform = 1,      # Uniform(0,2)的均值
  exponential = 1   # Exponential(rate=1)的均值
)

## ----data_generation----------------------------------------------------------
### 3.1 数据生成函数
# 清理临时变量（保留全局参数）
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0")))

generate_data <- function(dist_type, n) {
  # dist_type: 分布类型（"chisq", "uniform", "exponential"）
  # n: 样本量
  set.seed(NULL)  # 保证每次生成数据独立
  
  data <- switch(dist_type,
                 chisq = rchisq(n, df = 1),
                 uniform = runif(n, min = 0, max = 2),
                 exponential = rexp(n, rate = 1),
                 stop("无效分布类型"))
  return(data)
}

## ----statistical_inference----------------------------------------------------
### 3.2 统计推断函数(t检验)
# 清理临时变量（保留全局参数和数据生成函数）
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0", "generate_data")))

perform_ttest <- function(data, mu0) {
  # 单样本t检验（双边检验）
  test <- t.test(data, mu = mu0, alternative = "two.sided")
  return(list(
    p_value = test$p.value,
    reject = test$p.value < alpha  # 是否拒绝原假设
  ))
}

## ----result_reporting---------------------------------------------------------
### 3.3 结果报告函数
# 清理临时变量（保留必要函数和参数）
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0", "generate_data", "perform_ttest")))

report_results <- function(simulation_results, dist_name) {
  # 计算经验I类错误率
  type1_error <- mean(sapply(simulation_results, function(x) x$reject))
  
  # 可视化与输出
  cat("=== ", dist_name, " 分布结果 ===\n",
      "模拟次数: ", length(simulation_results), "\n",
      "名义水平α: ", alpha, "\n",
      "经验I类错误率: ", round(type1_error, 4), "\n\n", sep = "")
  
  barplot(c(type1_error, alpha),
          names.arg = c("经验错误率", "名义水平α"),
          ylim = c(0, 0.1),
          col = c("lightblue", "orange"),
          main = paste(dist_name, "分布下的I类错误率"),
          ylab = "错误率")
  
  return(type1_error)
}

## ----simulation_chisq---------------------------------------------------------
# 清理内存
# 清理无关变量（保留核心函数和当前分布参数）
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0", "generate_data", "perform_ttest", "report_results")))

set.seed(123)  # 固定种子确保可重复
chisq_res <- list()

for (i in 1:n_sim) {
  data <- generate_data("chisq", n)  # 生成数据
  res <- perform_ttest(data, mu0$chisq)  # 执行检验
  chisq_res[[i]] <- res
}

# 保存中间结果（统计推断结果）
save(chisq_res, file = "chisq_results.RData")

## ----simulation_uniform-------------------------------------------------------
# 清理内存
# 清理无关变量
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0", "generate_data", "perform_ttest", "report_results")))

set.seed(124)
unif_res <- list()

for (i in 1:n_sim) {
  data <- generate_data("uniform", n)
  res <- perform_ttest(data, mu0$uniform)
  unif_res[[i]] <- res
}

save(unif_res, file = "unif_results.RData")

## ----simulation_exponential---------------------------------------------------
# 清理无关变量
rm(list = setdiff(ls(), c("n_sim", "n", "alpha", "mu0", "generate_data", "perform_ttest", "report_results")))

set.seed(125)
exp_res <- list()

for (i in 1:n_sim) {
  data <- generate_data("exponential", n)
  res <- perform_ttest(data, mu0$exponential)
  exp_res[[i]] <- res
}

save(exp_res, file = "exp_results.RData")

## -----------------------------------------------------------------------------
# 加载所有模拟结果
load("chisq_results.RData")
load("unif_results.RData")
load("exp_results.RData")

# 生成报告
chisq_error <- report_results(chisq_res, "χ²(1)")
unif_error <- report_results(unif_res, "Uniform(0,2)")
exp_error <- report_results(exp_res, "Exponential(rate=1)")


