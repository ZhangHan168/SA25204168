## ----functions,echo=FALSE-----------------------------------------------------
# 标准拉普拉斯分布的概率密度函数（未归一化不影响接受率计算）
laplace_pdf <- function(x) {
  (1/2) * exp(-abs(x))
}

# 随机游走Metropolis采样器
rw_metropolis <- function(n_iter, sigma, init_val) {
  chain <- numeric(n_iter)  # 存储采样链
  chain[1] <- init_val      # 初始值
  accept_count <- 0         # 接受次数计数
  
  for (t in 2:n_iter) {
    # 生成候选点：当前值 + 正态增量（N(0, sigma^2)）
    candidate <- chain[t-1] + rnorm(1, mean = 0, sd = sqrt(sigma))
    # 计算接受概率（因提议分布对称，无需考虑提议密度比）
    accept_prob <- min(1, laplace_pdf(candidate) / laplace_pdf(chain[t-1]))
    # 接受/拒绝决策
    if (runif(1) < accept_prob) {
      chain[t] <- candidate
      accept_count <- accept_count + 1
    } else {
      chain[t] <- chain[t-1]
    }
  }
  
  # 返回采样链和接受率
  list(chain = chain, accept_rate = accept_count / (n_iter - 1))
}

## ----gelman-rubin,echo=FALSE--------------------------------------------------
gelman_rubin <- function(chains, burn_in) {
  # 输入：chains为多条链的列表，burn_in为预热期迭代次数
  m <- length(chains)          # 链的数量
  n_total <- length(chains[[1]])  # 每条链的总迭代次数
  n <- n_total - burn_in       # 去除预热期后的迭代次数
  
  # 去除预热期
  chains_burned <- lapply(chains, function(chain) chain[(burn_in + 1):n_total])
  
  # 计算每条链的均值和方差
  chain_means <- sapply(chains_burned, mean)
  chain_vars <- sapply(chains_burned, var)
  
  # 计算整体均值
  grand_mean <- mean(chain_means)
  
  # 链间方差 (B) 和链内方差 (W)
  B <- n * var(chain_means)
  W <- mean(chain_vars)
  
  # 合并方差估计
  V <- W * (n - 1) / n + B / n
  
  # Gelman-Rubin统计量
  R_hat <- sqrt(V / W)
  return(R_hat)
}

## ----parameters,echo=FALSE----------------------------------------------------
sigma_list <- c(0.1, 1, 5, 10)  # 不同提议方差
n_chains <- 3                   # 每条方差对应的链数量
init_vals <- list(c(-5, 5, -10),  # 链1-3的初始值（远离目标分布中心）
                  c(10, -3, 7), 
                  c(-8, 2, -4), 
                  c(6, -6, 3))    # 与sigma_list一一对应
burn_in <- 1000                 # 预热期迭代次数

## ----sampling, message=FALSE,echo=FALSE---------------------------------------
# 存储结果：每条方差对应的链、接受率、R_hat
results <- list()

for (s in seq_along(sigma_list)) {
  sigma <- sigma_list[s]
  inits <- init_vals[[s]]  # 当前方差对应的初始值
  converged <- FALSE
  n_iter <- 5000           # 初始迭代次数
  
  # 循环直到收敛
  while (!converged) {
    # 运行n_chains条链
    chains <- list()
    accept_rates <- numeric(n_chains)
    for (c in 1:n_chains) {
      res <- rw_metropolis(n_iter, sigma, inits[c])
      chains[[c]] <- res$chain
      accept_rates[c] <- res$accept_rate
    }
    
    # 计算Gelman-Rubin统计量
    R_hat <- gelman_rubin(chains, burn_in)
    cat(sprintf("提议方差=%.1f, 迭代次数=%d, R_hat=%.3f\n", 
                sigma, n_iter, R_hat))
    
    # 检查收敛
    if (R_hat < 1.2) {
      converged <- TRUE
      results[[s]] <- list(
        sigma = sigma,
        chains = chains,
        accept_rate = mean(accept_rates),  # 平均接受率
        R_hat = R_hat,
        n_iter = n_iter
      )
    } else {
      # 未收敛则增加迭代次数
      n_iter <- n_iter + 5000
    }
  }
}

## ----accept-rates,echo=FALSE--------------------------------------------------
accept_df <- data.frame(
  sigma = sapply(results, function(x) x$sigma),
  accept_rate = sapply(results, function(x) x$accept_rate)
)
print(accept_df)

barplot(accept_df$accept_rate, 
        names.arg = accept_df$sigma,
        xlab = "提议方差 (σ²)",
        ylab = "接受率",
        main = "不同提议方差的接受率比较",
        col = "lightblue")

## ----trace-plots,echo=FALSE---------------------------------------------------
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (s in seq_along(results)) {
  res <- results[[s]]
  chains_burned <- lapply(res$chains, function(chain) {
    chain[(burn_in + 1):res$n_iter]
  })
  # 绘制每条链的轨迹
  matplot(do.call(cbind, chains_burned), type = "l",
          xlab = "迭代次数（去除预热期）",
          ylab = "采样值",
          main = sprintf("σ²=%.1f (R̂=%.3f)", res$sigma, res$R_hat),
          lty = 1, col = 1:n_chains)
  legend("topright", legend = paste("链", 1:n_chains), 
         col = 1:n_chains, lty = 1, cex = 0.7)
}

## ----density-plots,echo=FALSE-------------------------------------------------
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
x_grid <- seq(-5, 5, length.out = 100)
target_density <- laplace_pdf(x_grid)  # 目标分布密度

for (s in seq_along(results)) {
  res <- results[[s]]
  # 合并所有链（去除预热期）
  all_samples <- unlist(lapply(res$chains, function(chain) {
    chain[(burn_in + 1):res$n_iter]
  }))
  # 绘制核密度估计
  plot(density(all_samples), main = sprintf("σ²=%.1f", res$sigma),
       xlab = "x", ylim = c(0, 0.6))
  lines(x_grid, target_density, col = "red", lwd = 2)  # 目标分布
  legend("topright", legend = c("采样结果", "目标分布"),
         col = c("black", "red"), lty = 1, lwd = c(1, 2), cex = 0.7)
}

## ----echo=FALSE---------------------------------------------------------------
# 定义Gibbs采样函数：生成(x,y)的链，其中x|y~Binomial(n,y)，y|x~Beta(x+a, n-x+b)
gibbs_bivariate <- function(n_iter, init_x, init_y, n, a, b) {
  x_chain <- numeric(n_iter)
  y_chain <- numeric(n_iter)
  x_chain[1] <- init_x
  y_chain[1] <- init_y
  for (i in 2:n_iter) {
    # 从条件分布x|y ~ Binomial(n, y)采样
    x_chain[i] <- rbinom(n = 1, size = n, prob = y_chain[i-1])
    # 从条件分布y|x ~ Beta(x + a, n - x + b)采样
    y_chain[i] <- rbeta(n = 1, shape1 = x_chain[i] + a, shape2 = n - x_chain[i] + b)
  }
  list(x = x_chain, y = y_chain)
}

# 定义Gelman-Rubin统计量计算函数
gelman_rubin <- function(chains_list, burn_in) {
  m <- length(chains_list)  # 链的数量
  n <- length(chains_list[[1]])  # 每条链的迭代次数（已去burn-in）
  chain_means <- sapply(chains_list, mean)  # 各链均值
  chain_vars <- sapply(chains_list, var)    # 各链方差
  grand_mean <- mean(chain_means)          # 整体均值
  B <- n * var(chain_means)                # 链间方差的估计
  W <- mean(chain_vars)                    # 链内方差的估计
  V <- W * (n - 1)/n + B/n                 # 合并方差
  R_hat <- sqrt(V / W)                     # Gelman-Rubin统计量
  R_hat
}

# 设定参数
n <- 10        # Binomial的试验次数
a <- 1         # Beta分布的形状参数1
b <- 1         # Beta分布的形状参数2
n_chains <- 3  # 用于Gelman-Rubin的链数量
burn_in <- 1000  # burn-in迭代次数（前1000次舍弃）
init_list <- list(
  list(x = 2, y = 0.2),  # 链1的初始值
  list(x = 5, y = 0.5),  # 链2的初始值
  list(x = 8, y = 0.8)   # 链3的初始值
)

# 初始运行迭代次数
n_iter <- 5000  
chains_x <- list()
chains_y <- list()

# 运行多链Gibbs采样
for (c in 1:n_chains) {
  init_x <- init_list[[c]]$x
  init_y <- init_list[[c]]$y
  res <- gibbs_bivariate(n_iter, init_x, init_y, n, a, b)
  # 舍弃burn-in，保留后续迭代
  chains_x[[c]] <- res$x[(burn_in + 1):n_iter]
  chains_y[[c]] <- res$y[(burn_in + 1):n_iter]
}

# 计算初始Gelman-Rubin统计量
R_hat_x <- gelman_rubin(chains_x, burn_in)
R_hat_y <- gelman_rubin(chains_y, burn_in)
cat("初始Gelman-Rubin统计量（R̂）：\n")
cat("x变量：", round(R_hat_x, 3), "\n")
cat("y变量：", round(R_hat_y, 3), "\n")

# 若不满足R̂ < 1.2，增加迭代次数（这里调整为10000次演示）
n_iter <- 10000  
chains_x <- list()
chains_y <- list()
for (c in 1:n_chains) {
  init_x <- init_list[[c]]$x
  init_y <- init_list[[c]]$y
  res <- gibbs_bivariate(n_iter, init_x, init_y, n, a, b)
  chains_x[[c]] <- res$x[(burn_in + 1):n_iter]
  chains_y[[c]] <- res$y[(burn_in + 1):n_iter]
}

# 重新计算Gelman-Rubin统计量
R_hat_x <- gelman_rubin(chains_x, burn_in)
R_hat_y <- gelman_rubin(chains_y, burn_in)
cat("增加迭代次数后Gelman-Rubin统计量（R̂）：\n")
cat("x变量：", round(R_hat_x, 3), "\n")
cat("y变量：", round(R_hat_y, 3), "\n")

# 可视化各链的轨迹
par(mfrow = c(2, n_chains))  # 2行（x和y），n_chains列（各链）
for (c in 1:n_chains) {
  # 绘制x的链轨迹
  plot(chains_x[[c]], type = "l", xlab = "Iteration", ylab = "x", 
       main = paste("Chain", c, "| x"))
  # 绘制y的链轨迹
  plot(chains_y[[c]], type = "l", xlab = "Iteration", ylab = "y", 
       main = paste("Chain", c, "| y"))
}

# 汇总最终链的统计信息
final_chain_x <- unlist(chains_x)
final_chain_y <- unlist(chains_y)
cat("\nX变量链的统计：\n")
print(summary(final_chain_x))
cat("\nY变量链的统计：\n")
print(summary(final_chain_y))

## ----echo=FALSE---------------------------------------------------------------
# (1) 定义函数 `find_alpha` 
find_alpha <- function(N, b1, b2, b3, f0) {
  set.seed(12345)  # 设定随机种子以保证结果可重复
  X1 <- rpois(N, lambda = 1)       # 生成X1 ~ Poisson(1)
  X2 <- rexp(N, rate = 1)         # 生成X2 ~ Exponential(1)
  X3 <- sample(0:1, N, replace = TRUE)  # 生成X3 ~ Bernoulli(0.5)
  
  g <- function(alpha) {
    # 计算逻辑回归概率p，并返回“p的均值 - f0”
    p <- 1 / (1 + exp(-(alpha + b1*X1 + b2*X2 + b3*X3)))
    mean(p) - f0
  }
  
  # 用uniroot求解方程g(alpha) = 0的根
  solution <- uniroot(g, interval = c(-20, 10))  # 设定合适的区间覆盖根的范围
  solution$root  # 返回α的估计值
}

# (2) 调用函数，计算不同f0对应的α
N <- 1e6
b1 <- 1
b2 <- 1
b3 <- -1
f0_values <- c(0.1, 0.01, 0.001, 0.0001)
alpha_values <- sapply(f0_values, function(f0) find_alpha(N, b1, b2, b3, f0))

# 输出结果
result_df <- data.frame(f0 = f0_values, alpha = alpha_values)
print(result_df)

# (3) 绘制 -log(f0) vs α 的散点图
log_f0 <- -log(f0_values)
plot(log_f0, alpha_values, 
     xlab = "-log(f0)", 
     ylab = "alpha", 
     main = "Scatter Plot of -log(f0) and alpha", 
     pch = 16, 
     col = "blue")

