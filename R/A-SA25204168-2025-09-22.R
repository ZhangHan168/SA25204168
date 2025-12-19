#' @title Rayleigh 分布随机数生成器
#' @description 使用逆变换法生成 Rayleigh 分布的随机数样本。
#' @param n 样本量
#' @param sigma 尺度参数 sigma
#' @return 返回一个数值向量
#' @export
rayleigh_rng <- function(n, sigma) {
  sigma * sqrt(-2 * log(stats::runif(n)))
}

#' @title 离散随机变量逆变换抽样
#' @description 使用逆变换法从给定的离散概率分布中抽取样本。
#' @param n 样本量
#' @param p 概率分布向量
#' @param x 对应的取值向量
#' @return 返回一个包含样本及频率统计的数据框
#' @export
discrete_inverse_sampling <- function(n, p, x) {
  cdf <- cumsum(p)
  u <- stats::runif(n)
  sample_out <- findInterval(u, cdf)
  # 计算观测频率
  freq_table <- table(factor(sample_out, levels = 1:length(x)))
  rel_freq <- as.numeric(prop.table(freq_table))
  
  data.frame(x = x, theoretical = p, observed_freq = rel_freq)
}

#' @title 接受-拒绝法生成 Beta 分布样本
#' @description 使用接受-拒绝法生成 Beta(a, b) 分布的随机样本。
#' @param n 目标样本量
#' @param a 形状参数 a
#' @param b 形状参数 b
#' @return 返回一个列表，包含样本向量及接受率
#' @export
generate_beta_ar <- function(n, a, b) {
  mode_val <- (a - 1) / (a + b - 2)
  max_density <- stats::dbeta(mode_val, a, b)
  samples <- numeric(n)
  count <- 0
  i <- 1
  while (i <= n) {
    count <- count + 1
    x_cand <- stats::runif(1)
    y_cand <- stats::runif(1) * max_density
    if (y_cand <= stats::dbeta(x_cand, a, b)) {
      samples[i] <- x_cand
      i <- i + 1
    }
  }
  list(samples = samples, acceptance_rate = n / count)
}

#' @title 正态混合分布随机数生成
#' @description 生成两个正态分布 N(0,1) 和 N(3,1) 的混合分布样本。
#' @param n 样本量
#' @param p1 第一个成分的权重
#' @return 返回随机样本向量
#' @export
rmixnorm <- function(n, p1) {
  u <- stats::runif(n)
  ifelse(u < p1, stats::rnorm(n, 0, 1), stats::rnorm(n, 3, 1))
}

#' @title Exponential-Gamma 混合分布模拟
#' @description 实现层次模型：Lambda 遵循 Gamma 分布，Y 遵循以 Lambda 为参数的指数分布。
#' @param n 样本量
#' @param r Gamma 的形状参数
#' @param beta Gamma 的尺度参数
#' @return 返回一个包含 lambda 和 y 的数据框
#' @export
mix_exp_gamma <- function(n, r, beta) {
  u_lambda <- stats::runif(n)
  lambda <- stats::qgamma(u_lambda, shape = r, scale = beta)
  u_y <- stats::runif(n)
  y <- -log(1 - u_y) / lambda
  data.frame(lambda = lambda, y = y)
}