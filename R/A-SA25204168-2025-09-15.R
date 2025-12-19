#' @title 二项分布概率计算
#' @description 计算给定参数下的二项分布概率及其累积概率。
#' @param n 试验次数
#' @param p 成功概率
#' @return 返回一个包含次品数、概率和累积概率的数据框
#' @importFrom stats dbinom pbinom
#' @export
binom_calc <- function(n, p) {
  k_values <- 0:n
  probabilities <- stats::dbinom(k_values, size = n, prob = p)
  prob_df <- data.frame(
    次品数 = k_values,
    概率 = probabilities,
    累积概率 = stats::pbinom(k_values, size = n, prob = p)
  )
  return(prob_df)
}

#' @title 二手车价格模拟分析
#' @description 模拟生成二手车数据并进行线性回归分析。
#' @param $n$ 样本量
#' @return 返回一个 lm 线性回归模型对象
#' @importFrom stats rnorm runif lm
#' @export
car_regression <- function(n = 100) {
  car_age <- sample(1:10, n, replace = TRUE)
  mileage <- round(stats::runif(n, 1, 20), 1)
  displacement <- round(stats::runif(n, 1.0, 3.0), 1)
  price <- 20 - 1.0 * car_age - 0.5 * mileage + 3.0 * displacement + stats::rnorm(n, 0, 2)
  car_data <- data.frame(price, car_age, mileage, displacement)
  model <- stats::lm(price ~ car_age + mileage + displacement, data = car_data)
  return(model)
}

#' @title 正态分布描述性统计
#' @description 生成正态分布随机数并计算统计摘要。
#' @param $n$ 样本量
#' @param $seed$ 随机种子，默认$123$
#' @return 返回一个包含统计量及其对应值的数据框
#' @importFrom stats rnorm sd
#' @importFrom moments skewness kurtosis
#' @export
norm_stat_summary <- function(n = 2000, seed = 123) {
  set.seed(seed)
  norm_data <- stats::rnorm(n, mean = 0, sd = 1)
  
  data_summary <- data.frame(
    统计量 = c("均值", "标准差", "最小值", "最大值", "偏度", "峰度"),
    值 = c(mean(norm_data), stats::sd(norm_data), min(norm_data), max(norm_data), 
          moments::skewness(norm_data), moments::kurtosis(norm_data))
  )
  return(data_summary)
}
