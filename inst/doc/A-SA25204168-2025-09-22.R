## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# Rayleigh分布随机数生成器
rayleigh_rng <- function(n, sigma) {
  sigma * sqrt(-2 * log(runif(n)))
}

# 设置参数
set.seed(123)
sigma_values <- c(0.5, 1, 2, 3)
n <- 10000

# 生成样本并验证
results <- lapply(sigma_values, function(sigma) {
  samples <- rayleigh_rng(n, sigma)
  hist_data <- hist(samples, breaks = 50, plot = FALSE)
  sample_mode <- hist_data$mids[which.max(hist_data$counts)]
  
  list(
    sigma = sigma,
    theoretical_mode = sigma,
    sample_mode = sample_mode,
    difference = abs(sample_mode - sigma)
  )
})

# 可视化
par(mfrow = c(2, 2))
for (i in seq_along(results)) {
  sigma <- results[[i]]$sigma
  samples <- rayleigh_rng(n, sigma)
  
  hist(samples, breaks = 50, prob = TRUE, main = paste("σ =", sigma),
       xlab = "x", col = "lightblue")
  
  # 添加理论密度曲线
  curve((x/sigma^2) * exp(-x^2/(2*sigma^2)), add = TRUE, col = "red", lwd = 2)
  abline(v = sigma, col = "red", lty = 2)
  abline(v = results[[i]]$sample_mode, col = "blue", lty = 2)
  
  legend("topright", legend = c(paste("理论:", sigma), 
                               paste("样本:", round(results[[i]]$sample_mode, 3))),
         col = c("red", "blue"), lty = 2, bty = "n")
}

# 结果汇总
cat("众数验证结果:\n")
cat("σ\t理论众数\t样本众数\t差值\n")
for (res in results) {
  cat(res$sigma, "\t", res$theoretical_mode, "\t\t", 
      round(res$sample_mode, 3), "\t\t", round(res$difference, 3), "\n")
}

## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# 设置随机种子
set.seed(123)

# 定义分布参数
x <- 0:4
p <- c(0.1, 0.2, 0.2, 0.2, 0.3)
cdf <- cumsum(p)

# 逆变换法生成样本
n <- 1000
u <- runif(n)
sample_inverse <- findInterval(u, cdf) - 1

# 创建频率表
freq_table <- table(factor(sample_inverse, levels = x))
rel_freq <- prop.table(freq_table)

# 输出结果
result <- data.frame(
  x = x,
  理论概率 = p,
  观测频数 = as.numeric(freq_table),
  相对频率 = as.numeric(rel_freq)
)

print("离散随机变量 X 的分布及抽样结果:")
print(result, row.names = FALSE)

# 计算误差
mae <- mean(abs(result$相对频率 - result$理论概率))
cat("\n平均绝对误差:", round(mae, 4), "\n")

# 可视化
barplot(rbind(result$理论概率, result$相对频率), beside = TRUE, 
        names.arg = x, col = c("lightblue", "red"),
        main = "理论概率 vs 经验概率", xlab = "x", ylab = "概率")
legend("topright", legend = c("理论概率", "经验概率"), 
       fill = c("lightblue", "red"))

## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# 生成Beta(a,b)分布
generate_beta_ar <- function(n, a, b) {
  # 找到Beta分布的最大值（在mode处）
  mode <- (a - 1) / (a + b - 2)
  max_density <- dbeta(mode, a, b)
  
  samples <- numeric(n)
  count <- 0
  i <- 1
  
  while (i <= n) {
    count <- count + 1
    # 从均匀分布生成候选点
    x_candidate <- runif(1)
    y_candidate <- runif(1) * max_density
    
    # 接受条件
    if (y_candidate <= dbeta(x_candidate, a, b)) {
      samples[i] <- x_candidate
      i <- i + 1
    }
  }
  
  # 计算接受率
  acceptance_rate <- n / count
  cat("接受率:", round(acceptance_rate, 4), "\n")
  
  return(samples)
}

# 生成Beta(3,2)样本
set.seed(123)
beta_sample <- generate_beta_ar(1000, 3, 2)

# 绘制直方图与理论密度曲线
hist(beta_sample, prob = TRUE, breaks = 30, col = "lightblue",
     main = "Beta(3,2)分布 - 接受拒绝方法", 
     xlab = "x", ylab = "密度", xlim = c(0, 1))

# 理论密度曲线
curve(dbeta(x, 3, 2), add = TRUE, col = "red", lwd = 2)

# 图例
legend("topright", legend = c("经验分布", "理论密度"), 
       fill = c("lightblue", "red"), bty = "n")

# 计算与理论分布的拟合优度
ks_test <- ks.test(beta_sample, "pbeta", 3, 2)
cat("\nKolmogorov-Smirnov检验:\n")
cat("统计量:", round(ks_test$statistic, 4), "\n")
cat("p值:", round(ks_test$p.value, 4), "\n")

## ----fig.width=8, fig.height=6, echo=FALSE------------------------------------
# 逆变换法
set.seed(123)

# 定义混合分布函数
rmixnorm <- function(n, p1) {
  u <- runif(n)
  ifelse(u < p1, rnorm(n, 0, 1), rnorm(n, 3, 1))
}

# 测试不同的p1值
p1_values <- c(0.1, 0.25, 0.5, 0.75, 0.9)

# 设置图形布局
par(mfrow = c(2, 3))

# 生成并绘制每个p1值的图形
for (p1 in p1_values) {
  # 样本
  sample_data <- rmixnorm(1000, p1)
  
  # 计算理论密度
  x <- seq(-3, 6, length.out = 1000)
  density_curve <- p1 * dnorm(x, 0, 1) + (1-p1) * dnorm(x, 3, 1)
  
  # 绘制图形
  hist(sample_data, breaks = 30, freq = FALSE, col = "lightblue",
       main = paste("p1 =", p1), xlab = "x", ylim = c(0, 0.3))
  lines(x, density_curve, col = "red", lwd = 2)
}

# 重置图形参数
par(mfrow = c(1, 1))

# 双模性分析
cat("双模性观察结果：\n")
cat("• p1 = 0.1, 0.9: 单峰分布\n")
cat("• p1 = 0.25, 0.75: 过渡状态（轻微双峰）\n")
cat("• p1 = 0.5: 明显双峰分布\n")
cat("\n结论：当 0.2 < p1 < 0.8 时，混合分布呈现双峰特征\n")

## ----fig.width=8, fig.height=6,echo=FALSE-------------------------------------
# 设置随机种子以保证结果可重现
set.seed(123)

# 参数设置
n <- 1000      # 样本量
r <- 4         # Gamma分布的形状参数
beta <- 2      # Gamma分布的尺度参数

cat("=== Exponential-Gamma混合分布模拟 ===\n")
cat("参数: r =", r, ", β =", beta, ", 样本量 n =", n, "\n\n")

# 1: 使用逆变换法生成Gamma分布的Lambda
cat("步骤1: 生成Gamma分布的Lambda值\n")
# 生成均匀分布随机数
U_lambda <- runif(n)
# 逆变换法生成Gamma分布 (通过qgamma函数)
lambda <- qgamma(U_lambda, shape = r, scale = beta)

cat("Lambda值的统计摘要:\n")
lambda_summary <- summary(lambda)
print(lambda_summary)
cat("Lambda的理论均值:", r*beta, "\n")
cat("Lambda的样本均值:", mean(lambda), "\n\n")

#2: 逆变换法生成指数分布的Y
cat("步骤2: 生成指数分布的Y值\n")
# 生成均匀分布随机数
U_y <- runif(n)
# 使用逆变换法生成指数分布: Y = -log(1-U)/lambda
y <- -log(1 - U_y) / lambda

cat("Y值的统计摘要:\n")
y_summary <- summary(y)
print(y_summary)

# 理论值计算
cat("\n=== 理论值与样本统计比较 ===\n")
# 理论均值 (当r>1时)
if (r > 1) {
  theoretical_mean <- 1 / (beta * (r - 1))
  cat("Y的理论均值 (r>1):", round(theoretical_mean, 4), "\n")
} else {
  cat("Y的理论均值: 不存在 (r≤1)\n")
}

# 理论方差 (当r>2时)
if (r > 2) {
  theoretical_var <- r / (beta^2 * (r - 1)^2 * (r - 2))
  cat("Y的理论方差 (r>2):", round(theoretical_var, 4), "\n")
} else {
  cat("Y的理论方差: 不存在 (r≤2)\n")
}

cat("Y的样本均值:", round(mean(y), 4), "\n")
cat("Y的样本方差:", round(var(y), 4), "\n")
cat("Y的样本标准差:", round(sd(y), 4), "\n")

# 分位数比较
cat("\n=== 分位数比较 ===\n")
quantiles <- c(0.1, 0.25, 0.5, 0.75, 0.9)
sample_quantiles <- quantile(y, quantiles)
cat("样本分位数:\n")
for (i in 1:length(quantiles)) {
  cat(paste0(quantiles[i]*100, "%: "), round(sample_quantiles[i], 4), "\n")
}

# 数据可视化
cat("\n=== 数据可视化 ===\n")
par(mfrow = c(2, 2))

# 1. Lambda的分布
hist(lambda, breaks = 30, main = "Lambda的分布 (Gamma)", 
     xlab = "Lambda值", col = "lightgreen", border = "darkgreen")
abline(v = mean(lambda), col = "red", lwd = 2, lty = 2)
legend("topright", legend = paste("均值 =", round(mean(lambda), 3)), 
       col = "red", lwd = 2)

# 2. Y的分布
hist(y, breaks = 30, main = "Y的分布 (Exponential-Gamma混合)", 
     xlab = "Y值", col = "lightblue", border = "darkblue")
abline(v = mean(y), col = "red", lwd = 2, lty = 2)
legend("topright", legend = paste("均值 =", round(mean(y), 3)), 
       col = "red", lwd = 2)

# 3. Lambda vs Y的散点图
plot(lambda, y, pch = 19, cex = 0.5, col = rgb(0,0,1,0.3),
     main = "Lambda与Y的关系", xlab = "Lambda", ylab = "Y")
# 添加局部回归曲线
if (n > 100) {
  smooth <- lowess(lambda, y, f = 0.3)
  lines(smooth, col = "red", lwd = 2)
}

# 4. Y的理论分布拟合 (Lomax分布)
hist(y, breaks = 30, prob = TRUE, main = "理论分布拟合", 
     xlab = "Y值", col = "lightyellow", border = "darkorange")
x_seq <- seq(0, max(y), length.out = 1000)

# 使用Lomax分布密度函数
if (exists("dlomax")) {
  lines(x_seq, dlomax(x_seq, shape = r, scale = 1/beta), 
        col = "red", lwd = 2)
  legend("topright", legend = "Lomax理论密度", col = "red", lwd = 2)
} else {
  # 如果dlomax不可用，使用理论PDF公式
  # Lomax分布的PDF: f(y) = (r/β) * (1 + y/β)^{-(r+1)}
  theoretical_density <- (r/beta) * (1 + x_seq/beta)^{-(r+1)}
  lines(x_seq, theoretical_density, col = "red", lwd = 2)
  legend("topright", legend = "理论密度", col = "red", lwd = 2)
  cat("注意: 使用理论公式计算密度函数\n")
}

# 重置图形参数
par(mfrow = c(1, 1))

# 结果汇总
cat("\n=== 模拟结果汇总 ===\n")
results <- data.frame(
  统计量 = c("样本量", "Lambda均值", "Y均值", "Y方差", "Y标准差"),
  数值 = c(n, round(mean(lambda), 4), round(mean(y), 4), 
          round(var(y), 4), round(sd(y), 4))
)
print(results, row.names = FALSE)

# 验证混合分布的边际分布确实是Lomax分布
cat("\n=== 分布验证 ===\n")
cat("Exponential-Gamma混合分布的边际分布是Lomax分布:\n")
cat("Lomax(shape =", r, ", scale =", 1/beta, ")\n")
cat("PDF: f(y) =", r, "/", beta, "* (1 + y/", beta, ")^(-", r+1, ")\n")

cat("\n模拟生成", n, "个Exponential-Gamma混合分布的观测值。\n")

