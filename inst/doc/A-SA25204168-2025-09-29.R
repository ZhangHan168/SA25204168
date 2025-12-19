## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# 定义蒙特卡洛估计 Beta(3, 3) cdf 的函数
monte_carlo_beta_cdf <- function(x, n = 10000) {
  # 生成 n 个 Beta(3, 3) 随机样本
  samples <- rbeta(n, shape1 = 3, shape2 = 3)
  # 计算样本中小于或等于 x 的比例
  mean(samples <= x)
}

# 设置 x 值序列
x_values <- seq(0.1, 0.9, by = 0.1)

# 计算蒙特卡洛估计值
mc_estimates <- sapply(x_values, monte_carlo_beta_cdf)

# 计算pbeta的真实值
true_values <- pbeta(x_values, shape1 = 3, shape2 = 3)

# 创建比较表格
comparison <- data.frame(
  x = x_values,
  Monte_Carlo = mc_estimates,
  pbeta = true_values,
  Difference = abs(mc_estimates - true_values)
)

# 打印比较结果
print(comparison)

# 绘制估计值与真实值的对比图
plot(x_values, mc_estimates, type = "b", col = "blue", ylim = c(0, 1),
     xlab = "x", ylab = "CDF", main = "Monte Carlo vs pbeta Estimates for Beta(3, 3)")
lines(x_values, true_values, type = "b", col = "red")
legend("topleft", legend = c("Monte Carlo", "pbeta"), col = c("blue", "red"), lty = 1)

## ----echo=FALSE---------------------------------------------------------------
# 1. 理论计算核心参数
e <- exp(1)  
E_expU <- e - 1  # E[e^U] = e-1≈1.7183
E_exp2U <- (e^2 - 1)/2  # E[e^(2U)]=(e²-1)/2≈3.1945
Var_expU <- E_exp2U - E_expU^2  # Var(e^U)≈0.2420

# 计算协方差Cov(e^U, e^(1-U))
E_product <- e  # E[e^U * e^(1-U)] = E[e] = e
Cov_exp <- E_product - E_expU * E_expU  # 协方差≈-0.2420

# 计算Var(e^U + e^(1-U))
Var_sum <- 2 * Var_expU + 2 * Cov_exp  # 方差≈0

# 2. 模拟验证（蒙特卡洛抽样）
set.seed(123)  # 固定随机种子，保证结果可复现
n <- 100000  # 抽样次数（越大越接近理论值）
U <- runif(n, 0, 1)  # 生成n个Uniform(0,1)随机数
expU <- exp(U)  # 计算e^U
exp1mU <- exp(1 - U)  # 计算e^(1-U)

# 模拟计算核心统计量
sim_E_expU <- mean(expU)  # 模拟E[e^U]
sim_E_exp1mU <- mean(exp1mU)  # 模拟E[e^(1-U)]
sim_E_product <- mean(expU * exp1mU)  # 模拟E[e^U * e^(1-U)]
sim_Cov_exp <- sim_E_product - sim_E_expU * sim_E_exp1mU  # 模拟协方差
sim_Var_sum <- var(expU + exp1mU)  # 模拟Var(e^U + e^(1-U))

# 3. 输出结果对比
cat("=== 理论计算结果 ===\n")
cat(sprintf("E[e^U] = %.4f\n", E_expU))
cat(sprintf("Var(e^U) = %.4f\n", Var_expU))
cat(sprintf("Cov(e^U, e^(1-U)) = %.4f\n", Cov_exp))
cat(sprintf("Var(e^U + e^(1-U)) = %.4f\n\n", Var_sum))

cat("=== 模拟计算结果（n=", n, "）===\n", sep="")
cat(sprintf("模拟E[e^U] = %.4f\n", sim_E_expU))
cat(sprintf("模拟E[e^(1-U)] = %.4f\n", sim_E_exp1mU))
cat(sprintf("模拟Cov(e^U, e^(1-U)) = %.4f\n", sim_Cov_exp))
cat(sprintf("模拟Var(e^U + e^(1-U)) = %.4f\n", sim_Var_sum))

# 4. 计算方差减少百分比
# 简单MC估计量方差：Var(hat(theta)_MC) = Var(e^U)/n
Var_MC <- Var_expU / n
# 对偶变量估计量方差：Var(hat(theta)_AV) = Var(e^U + e^(1-U))/(4n)
Var_AV <- Var_sum / (4 * n)
# 方差减少百分比
var_reduction <- (1 - Var_AV / Var_MC) * 100
cat(sprintf("\n=== 方差减少效果 ===\n"))
cat(sprintf("简单MC估计量方差：%.8f\n", Var_MC))
cat(sprintf("对偶变量估计量方差：%.8f\n", Var_AV))
cat(sprintf("方差减少百分比：%.2f%%\n", var_reduction))

## ----fig.width=8, fig.height=6,echo=FALSE-------------------------------------
# 定义目标函数 g(x)
g <- function(x) {
  (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
}

# 定义函数 f1：使用指数分布
# 指数分布是右偏的，适合模拟右尾行为
f1 <- function(x, lambda = 1) {
  dexp(x - 1, rate = lambda)  # 平移以确保支持在(1,∞)
}

# 定义函数 f2：使用伽马分布
f2 <- function(x, shape = 3, rate = 1) {
  dgamma(x - 1, shape = shape, rate = rate)  # 平移以确保支持在(1,∞)
}
# 重要性采样函数
importance_sampling <- function(n = 10000, f, f_name, ...) {
  # 从提议分布生成样本
  if (f_name == "f1") {
    # 指数分布：Y ~ Exp(1)，然后 X = Y + 1
    samples <- rexp(n, rate = 1) + 1
    weights <- g(samples) / f1(samples)
  } else if (f_name == "f2") {
    # 伽马分布：Y ~ Gamma(3,1)，然后 X = Y + 1
    samples <- rgamma(n, shape = 3, rate = 1) + 1
    weights <- g(samples) / f2(samples)
  }
  
  # 计算估计值和方差
  estimate <- mean(weights)
  variance <- var(weights)
  
  return(list(estimate = estimate, variance = variance, samples = samples, weights = weights))
}

# 运行模拟
set.seed(123)
n_sim <- 10000

# 使用f1进行重要性采样
result_f1 <- importance_sampling(n_sim, f1, "f1")

# 使用f2进行重要性采样  
result_f2 <- importance_sampling(n_sim, f2, "f2")

# 显示结果
cat("使用f1（指数分布）的结果：\n")
cat("积分估计值:", result_f1$estimate, "\n")
cat("方差:", result_f1$variance, "\n\n")

cat("使用f2（伽马分布）的结果：\n")
cat("积分估计值:", result_f2$estimate, "\n")
cat("方差:", result_f2$variance, "\n\n")

# 可视化结果
par(mfrow = c(2, 2))

# 绘制目标函数和重要性函数
x <- seq(1, 5, length.out = 1000)
plot(x, g(x), type = "l", lwd = 2, col = "black", 
     main = "目标函数和重要性函数", ylab = "密度", xlab = "x")
lines(x, f1(x), col = "red", lty = 2, lwd = 2)
lines(x, f2(x), col = "blue", lty = 3, lwd = 2)
legend("topright", legend = c("g(x)", "f1(x)-指数", "f2(x)-伽马"), 
       col = c("black", "red", "blue"), lty = 1:3, lwd = 2)

# 绘制权重分布
hist(result_f1$weights, breaks = 50, main = "f1的权重分布", 
     xlab = "权重", col = rgb(1,0,0,0.5))
hist(result_f2$weights, breaks = 50, main = "f2的权重分布", 
     xlab = "权重", col = rgb(0,0,1,0.5))

# 绘制样本分布
plot(density(result_f1$samples), col = "red", lwd = 2, 
     main = "样本分布", xlab = "x", ylab = "密度", xlim = c(1, 5))
lines(density(result_f2$samples), col = "blue", lwd = 2)
lines(x, g(x)/integrate(g, 1, Inf)$value, col = "black", lwd = 2, lty = 2)
legend("topright", legend = c("f1样本", "f2样本", "归一化g(x)"), 
       col = c("red", "blue", "black"), lty = c(1,1,2), lwd = 2)

## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# 加载必要的包
library(rbenchmark)
library(ggplot2)

# 定义n的值
n_values <- c(10^4, 2*10^4, 4*10^4, 6*10^4, 8*10^4)

# 初始化存储结果的向量
a_n <- numeric(length(n_values))

# 对每个n值进行基准测试
for (i in seq_along(n_values)) {
  n <- n_values[i]
  # 生成1到n的随机置换
  set.seed(123) 
  random_vec <- sample(1:n)
  
  # 基准测试：1000次排序
  benchmark_result <- benchmark(
    sort(random_vec),
    replications = 1000,
    columns = c("test", "elapsed")
  )
  
  # 存储平均耗时
  a_n[i] <- benchmark_result$elapsed / 1000
}

# 计算t_n = n * log(n)
t_n <- n_values * log(n_values)

# 创建数据框
results <- data.frame(n = n_values, a_n = a_n, t_n = t_n)

# 进行线性回归
regression <- lm(a_n ~ t_n, data = results)
cat("回归分析结果：\n")
print(summary(regression))

# 绘制散点图和回归线
ggplot(results, aes(x = t_n, y = a_n)) +
  geom_point(size = 3, color = "blue") +
  geom_abline(intercept = coef(regression)[1], 
              slope = coef(regression)[2], 
              color = "red", linetype = "dashed") +
  labs(x = "n * log(n)", y = "平均排序时间 (秒)", 
       title = "排序时间与n*log(n)的关系") +
  theme_minimal()

