#' @title 蒙特卡洛估计 Beta 分布 CDF
#' @description 使用蒙特卡洛方法估计 Beta(3, 3) 的累积分布函数。
#' @param x 待估计的截止点
#' @param n 模拟次数
#' @return 估计的概率值
#' @importFrom stats rbeta
#' @export
monte_carlo_beta_cdf <- function(x, n = 10000) {
  samples <- stats::rbeta(n, shape1 = 3, shape2 = 3)
  return(mean(samples <= x))
}

#' @title 对偶变量法方差减少分析
#' @description 比较简单蒙特卡洛与对偶变量法在估计时的方差。
#' @param n 模拟次数
#' @return 包含理论值与模拟值的列表
#' @importFrom stats runif var
#' @export
antithetic_var_analysis <- function(n = 100000) {
  U <- stats::runif(n, 0, 1)
  expU <- exp(U)
  exp1mU <- exp(1 - U)
  
  sim_cov <- mean(expU * exp1mU) - mean(expU) * mean(exp1mU)
  sim_var_sum <- stats::var(expU + exp1mU)
  
  # 理论值计算
  e <- exp(1)
  var_expU <- ((e^2 - 1)/2) - (e - 1)^2
  
  list(
    sim_cov = sim_cov,
    sim_var_sum = sim_var_sum,
    var_reduction = (1 - (sim_var_sum/(4*n)) / (var_expU/n)) * 100
  )
}

#' @title 重要性采样估计积分
#' @description 使用不同的提议分布估计特定函数的积分。
#' @param n 模拟次数
#' @param type 分布类型 ("f1" 为指数分布, "f2" 为伽马分布)
#' @return 包含估计值、方差及权重的列表
#' @importFrom stats rexp rgamma dexp dgamma
#' @export
importance_sampling <- function(n = 10000, type = "f1") {
  g <- function(x) (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
  
  if (type == "f1") {
    samples <- stats::rexp(n, rate = 1) + 1
    weights <- g(samples) / stats::dexp(samples - 1, rate = 1)
  } else {
    samples <- stats::rgamma(n, shape = 3, rate = 1) + 1
    weights <- g(samples) / stats::dgamma(samples - 1, shape = 3, rate = 1)
  }
  
  list(estimate = mean(weights), variance = stats::var(weights), weights = weights, samples = samples)
}

#' @title 排序算法时间复杂度分析
#' @description 测量不同样本量下 sort 函数的耗时并返回回归所需数据。
#' @param n_values 样本量向量
#' @param reps 重复次数
#' @return 包含 n_log_n 和对应时间的 data.frame
#' @importFrom rbenchmark benchmark
#' @export
benchmark_sorting <- function(n_values, reps = 1000) {
  a_n <- numeric(length(n_values))
  for (i in seq_along(n_values)) {
    random_vec <- sample(1:n_values[i])
    res <- rbenchmark::benchmark(sort(random_vec), replications = reps)
    a_n[i] <- res$elapsed / reps
  }
  data.frame(n = n_values, a_n = a_n, t_n = n_values * log(n_values))
}