#' @title 蒙特卡洛重要性采样估计
#' @description 使用标准和分层重要性采样估计积分。
#' @param n 样本量
#' @param method 方法类型 ("standard" 或 "stratified")
#' @param a 分层切分点，默认为 2
#' @return 返回包含估计值和方差的列表
#' @importFrom stats runif var
#' @export
estimate_importance_integral <- function(n, method = "standard", a = 2) {
  f <- function(x) (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
  
  if (method == "standard") {
    x <- 1 - log(1 - stats::runif(n))
    g <- function(x) exp(-(x - 1))
    ratios <- f(x) / g(x)
    return(list(estimate = mean(ratios), variance = stats::var(ratios) / n))
  } else {
    n1 <- n %/% 2; n2 <- n - n1
    x1 <- 1 + (a - 1) * stats::runif(n1)
    x2 <- a - log(1 - stats::runif(n2))
    ratios1 <- f(x1) / (1 / (a - 1))
    ratios2 <- f(x2) / exp(-(x2 - a))
    est <- (mean(ratios1) + mean(ratios2)) / 2
    vr <- (stats::var(ratios1)/n1 + stats::var(ratios2)/n2) / 4
    return(list(estimate = est, variance = vr))
  }
}

#' @title t 检验功效计算
#' @description 计算不同样本量和备择假设均值下的 t 检验功效。
#' @param n 样本量
#' @param mu_seq 备择假设均值序列
#' @param mu0 原假设均值
#' @param sigma 标准差
#' @param m 蒙特卡洛重复次数
#' @return 包含功效数据的数据框
#' @importFrom stats rnorm t.test
#' @export
calculate_ttest_power <- function(n, mu_seq, mu0, sigma, m) {
  power <- sapply(mu_seq, function(mu1) {
    p_values <- replicate(m, {
      x <- stats::rnorm(n, mean = mu1, sd = sigma)
      stats::t.test(x, alternative = "greater", mu = mu0)$p.value
    })
    mean(p_values <= 0.05)
  })
  return(data.frame(mean = mu_seq, power = power, sample_size = n))
}

#' @title 置信区间覆盖率模拟
#' @description 模拟不同场景下的置信区间覆盖率（方差 UCL 或均值 t 区间）。
#' @param type 场景类型 ("ex74" 或 "prob76")
#' @param n_sim 模拟次数
#' @param n 样本量
#' @return 经验覆盖率数值
#' @importFrom stats rnorm rchisq var qchisq qt sd
#' @export
simulate_coverage <- function(type, n_sim, n) {
  results <- replicate(n_sim, {
    if (type == "ex74") {
      data <- stats::rnorm(n, 0, 2)
      ucl <- (n-1) * stats::var(data) / stats::qchisq(0.05, df = n-1)
      return(4 <= ucl)
    } else {
      data <- stats::rchisq(n, df = 2)
      se <- stats::sd(data) / sqrt(n)
      t_crit <- stats::qt(0.975, df = n-1)
      return((mean(data) - t_crit * se <= 2) && (mean(data) + t_crit * se >= 2))
    }
  })
  return(mean(results))
}

#' @title I 类错误率稳健性模拟
#' @description 模拟不同分布下 t 检验的经验 I 类错误率。
#' @param dist 分布类型 ("chisq", "uniform", "exponential")
#' @param n_sim 模拟次数
#' @param n 样本量
#' @param mu0 对应分布的理论均值
#' @return 经验 I 类错误率
#' @importFrom stats rchisq runif rexp t.test
#' @export
simulate_type1_error <- function(dist, n_sim, n, mu0) {
  rejects <- replicate(n_sim, {
    data <- switch(dist,
                   chisq = stats::rchisq(n, df = 1),
                   uniform = stats::runif(n, 0, 2),
                   exponential = stats::rexp(n, 1))
    stats::t.test(data, mu = mu0)$p.value < 0.05
  })
  return(mean(rejects))
}