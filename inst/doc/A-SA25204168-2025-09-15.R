## ----prob-calc, echo=FALSE----------------------------------------------------
n <- 15
p <- 0.1

# 计算不同次品数的概率
k_values <- 0:n
probabilities <- dbinom(k_values, size = n, prob = p)

# 显示前6个概率值
head(data.frame(次品数 = k_values, 概率 = probabilities), 6)

## ----prob-table, echo=FALSE---------------------------------------------------
# 创建完整概率分布表
prob_df <- data.frame(
  次品数 = k_values,
  概率 = probabilities,
  累积概率 = pbinom(k_values, size = n, prob = p)
)

# 显示美观表格
knitr::kable(prob_df, caption = "二项分布概率表 (n=15, p=0.1)", 
             digits = 4)

## ----visualization, echo=FALSE------------------------------------------------
library(ggplot2)

# 概率密度函数图
ggplot(prob_df, aes(x = 次品数, y = 概率)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  labs(title = "二项分布概率密度函数",
       subtitle = paste0("n = ", n, ", p = ", p),
       x = "次品数", y = "概率") +
  theme_minimal()

## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE, fig.align = "center")
set.seed(123)

## ----data_and_model-----------------------------------------------------------
n <- 100
car_age <- sample(1:10, n, replace = TRUE)
mileage <- round(runif(n, 1, 20), 1)
displacement <- round(runif(n, 1.0, 3.0), 1)
price <- 20 - 1.0 * car_age - 0.5 * mileage + 3.0 * displacement + rnorm(n, 0, 2)
car_data <- data.frame(price, car_age, mileage, displacement)
model <- lm(price ~ car_age + mileage + displacement, data = car_data)

## ----plots, fig.cap="图1：各变量与价格的关系", fig.width=8-------------------------------
par(mfrow = c(1, 3))
plot(price ~ car_age, data = car_data, main = "车龄与价格", xlab = "车龄（年）", ylab = "价格（万元）")
plot(price ~ mileage, data = car_data, main = "里程与价格", xlab = "里程（万公里）", ylab = "价格（万元）")
plot(price ~ displacement, data = car_data, main = "排量与价格", xlab = "排量（升）", ylab = "价格（万元）")

## ----table--------------------------------------------------------------------
knitr::kable(
  summary(model)$coefficients, 
  caption = "表1：回归系数估计结果",
  digits = 3
)

## ----diagnostics, fig.cap="图2：模型诊断图", fig.width=7, fig.height=6---------------
par(mfrow = c(2, 2))
plot(model)

## ----generate_plot, fig.cap="标准正态分布数据的直方图与密度曲线", fig.height=5, fig.width=7----
set.seed(123) # 设置随机种子确保结果可重现
norm_data <- rnorm(2000, mean = 0, sd = 1)

# 绘制图形
hist(norm_data, breaks = 30, freq = FALSE, main = "标准正态分布直方图与密度曲线", col = "lightblue", border = "white")
curve(dnorm(x, mean = 0, sd = 1), add = TRUE, col = "red", lwd = 2)
legend("topright", legend = "理论密度曲线", col = "red", lwd = 2)

## ----summary_table------------------------------------------------------------
data_summary <- data.frame(
  统计量 = c("均值", "标准差", "最小值", "最大值", "偏度", "峰度"),
  值 = c(mean(norm_data), sd(norm_data), min(norm_data), max(norm_data), 
        moments::skewness(norm_data), moments::kurtosis(norm_data))
)

# 使用kable生成美观的表格
knitr::kable(data_summary, caption = "描述性统计摘要", digits = 4)

