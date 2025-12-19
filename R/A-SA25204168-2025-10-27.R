#' @title 第一主成分方差比例的 Jackknife 估计
#' @description 使用 Jackknife 方法估计 scor 数据集中第一主成分方差比例的偏差和标准误。
#' @param data 输入数据集（默认为 scor）
#' @return 包含原始估计、Jackknife 偏差和标准误的列表
#' @export
jackknife_pca_theta <- function(data) {
  calc_theta <- function(d) {
    ev <- eigen(stats::cov(d))$values
    ev[1] / sum(ev)
  }
  
  n <- nrow(data)
  theta_hat <- calc_theta(data)
  
  theta_jack <- sapply(1:n, function(i) calc_theta(data[-i, ]))
  
  bias_jack <- (n - 1) * (mean(theta_jack) - theta_hat)
  se_jack <- sqrt(((n - 1) / n) * sum((theta_jack - mean(theta_jack))^2))
  
  return(list(original = theta_hat, bias = bias_jack, se = se_jack))
}

#' @title 留二交叉验证 (L2OCV) 模型选择
#' @description 对 ironslag 数据集的四个回归模型进行 Leave-Two-Out 交叉验证。
#' @param data 输入数据集（默认为 ironslag）
#' @return 包含各模型 L2OCV 预测误差的命名向量
#' @importFrom stats lm predict
#' @export
l2ocv_ironslag <- function(data) {
  n <- nrow(data)
  models <- list(
    Linear = magnetic ~ chemical,
    Quadratic = magnetic ~ chemical + I(chemical^2),
    Cubic = magnetic ~ chemical + I(chemical^2) + I(chemical^3),
    Logarithmic = magnetic ~ log(chemical)
  )
  
  errors <- setNames(numeric(length(models)), names(models))
  
  # 生成所有留二组合
  combos <- combn(n, 2)
  
  for (k in seq_along(models)) {
    sq_err_sum <- 0
    for (idx in 1:ncol(combos)) {
      test_idx <- combos[, idx]
      train <- data[-test_idx, ]
      test <- data[test_idx, ]
      
      fit <- stats::lm(models[[k]], data = train)
      pred <- stats::predict(fit, newdata = test)
      sq_err_sum <- sq_err_sum + sum((test$magnetic - pred)^2)
    }
    errors[k] <- sq_err_sum
  }
  return(errors)
}

#' @title 置信区间性能模拟比较
#' @description 比较标准正态、百分位 Bootstrap 和基础 Bootstrap 置信区间的覆盖率。
#' @param n_sim 模拟次数
#' @param n 样本量
#' @param n_boot Bootstrap 重抽样次数
#' @param alpha 显著性水平
#' @return 包含各项性能指标的 data.frame
#' @importFrom stats rnorm qnorm sd quantile
#' @export
compare_ci_methods <- function(n_sim = 1000, n = 30, n_boot = 500, alpha = 0.05) {
  results <- replicate(n_sim, {
    x <- stats::rnorm(n)
    x_bar <- mean(x)
    se <- stats::sd(x) / sqrt(n)
    
    # 标准正态
    ci_norm <- x_bar + c(-1, 1) * stats::qnorm(1 - alpha/2) * se
    
    # Bootstrap
    b_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
    ci_perc <- stats::quantile(b_means, c(alpha/2, 1 - alpha/2))
    ci_basic <- 2 * x_bar - rev(ci_perc)
    
    check <- function(ci) {
      c(cover = ci[1] <= 0 && ci[2] >= 0, 
        left = ci[1] > 0, 
        right = ci[2] < 0)
    }
    
    c(norm = check(ci_norm), perc = check(ci_perc), basic = check(ci_basic))
  })
  
  final <- as.data.frame(t(rowMeans(results)))
  return(final)
}

#' @title 指数分布 Lambda 估计的模拟分析
#' @description 模拟不同样本量下 Bootstrap 偏差和标准误的准确性。
#' @param n_vals 样本量向量
#' @param m 蒙特卡洛模拟次数
#' @param B Bootstrap 重复次数
#' @param true_lambda 真实的 lambda 值
#' @return 各样本量下的模拟平均值与理论值对比
#' @export
simulate_boot_exp_lambda <- function(n_vals = c(5, 10, 20), m = 1000, B = 500, true_lambda = 2) {
  summary_list <- lapply(n_vals, function(n) {
    sim_res <- replicate(m, {
      x <- rexp(n, rate = true_lambda)
      lam_hat <- 1 / mean(x)
      b_reps <- replicate(B, 1 / mean(sample(x, replace = TRUE)))
      c(bias = mean(b_reps) - lam_hat, se = stats::sd(b_reps))
    })
    
    avg_res <- rowMeans(sim_res)
    # 理论值
    theo_bias <- true_lambda / (n - 1)
    theo_se <- if(n > 2) (true_lambda * n) / ((n - 1) * sqrt(n - 2)) else NA
    
    c(n = n, boot_bias = avg_res[1], theo_bias = theo_bias, 
      boot_se = avg_res[2], theo_se = theo_se)
  })
  
  return(as.data.frame(do.call(rbind, summary_list)))
}