#' @title 随机游走 Metropolis 采样
#' @description 使用正态提议分布对标准拉普拉斯分布进行随机游走采样。
#' @param n_iter 采样迭代次数
#' @param sigma 提议分布的标准差 sigma
#' @param init_val 链的初始值
#' @return 包含采样链 (chain) 和接受率 (accept_rate) 的列表
#' @importFrom stats rnorm runif
#' @export
rw_metropolis <- function(n_iter, sigma, init_val) {
  laplace_pdf <- function(x) (1/2) * exp(-abs(x))
  chain <- numeric(n_iter)
  chain[1] <- init_val
  accept_count <- 0
  
  for (t in 2:n_iter) {
    # 生成候选点 [cite: 268]
    candidate <- chain[t-1] + stats::rnorm(1, mean = 0, sd = sqrt(sigma))
    accept_prob <- min(1, laplace_pdf(candidate) / laplace_pdf(chain[t-1]))
    if (stats::runif(1) < accept_prob) {
      chain[t] <- candidate
      accept_count <- accept_count + 1
    } else {
      chain[t] <- chain[t-1]
    }
  }
  return(list(chain = chain, accept_rate = accept_count / (n_iter - 1)))
}

#' @title 二元 Gibbs 采样
#' @description 对特定的二元分布 (Binomial-Beta) 进行 Gibbs 采样。
#' @param n_iter 迭代次数
#' @param init_x,init_y 初始值
#' @param n,a,b 分布参数
#' @return 包含 x 链和 y 链的列表
#' @importFrom stats rbinom rbeta
#' @export
gibbs_bivariate <- function(n_iter, init_x, init_y, n, a, b) {
  x_chain <- numeric(n_iter); y_chain <- numeric(n_iter)
  x_chain[1] <- init_x; y_chain[1] <- init_y
  for (i in 2:n_iter) {
    x_chain[i] <- stats::rbinom(n = 1, size = n, prob = y_chain[i-1])
    y_chain[i] <- stats::rbeta(n = 1, shape1 = x_chain[i] + a, shape2 = n - x_chain[i] + b)
  }
  return(list(x = x_chain, y = y_chain))
}

#' @title Gelman-Rubin 统计量计算
#' @description 计算多条链的 R-hat 统计量以诊断收敛性。
#' @param chains_list 包含多条链的列表
#' @param burn_in 预热期迭代次数
#' @return R-hat 统计量数值
#' @importFrom stats var
#' @export
gelman_rubin <- function(chains_list, burn_in) {
  m <- length(chains_list)
  n_total <- length(chains_list[[1]])
  n <- n_total - burn_in
  # 去除预热期 
  chains_burned <- lapply(chains_list, function(chain) chain[(burn_in + 1):n_total])
  chain_means <- sapply(chains_burned, mean)
  chain_vars <- sapply(chains_burned, stats::var)
  B <- n * stats::var(chain_means)
  W <- mean(chain_vars)
  V <- W * (n - 1) / n + B / n
  return(sqrt(V / W))
}

#' @title 逻辑回归截距求解 (find_alpha)
#' @description 求解方程以找到使逻辑回归均值概率等于预期值的 alpha。
#' @param N 样本量
#' @param b1,b2,b3 模型系数
#' @param f0 目标平均概率
#' @return alpha 的估计值
#' @importFrom stats rpois rexp uniroot
#' @export
find_alpha <- function(N, b1, b2, b3, f0) {
  X1 <- stats::rpois(N, lambda = 1)
  X2 <- stats::rexp(N, rate = 1)
  X3 <- sample(0:1, N, replace = TRUE)
  g <- function(alpha) {
    p <- 1 / (1 + exp(-(alpha + b1*X1 + b2*X2 + b3*X3)))
    mean(p) - f0
  }
  return(stats::uniroot(g, interval = c(-20, 10))$root)
}