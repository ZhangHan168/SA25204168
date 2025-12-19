## ----setup, include=FALSE-----------------------------------------------------
# R Markdown 全局设置
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)
library(Rcpp)
library(ggplot2)
library(dplyr)

## ----cpp_function-------------------------------------------------------------
library(Rcpp)
library(ggplot2)
library(dplyr)
library(microbenchmark)
library(knitr)
# 使用 cppFunction 定义和编译 C++ 函数
# 注意：这是整个文件中唯一一个名为 cpp_function 的代码块。
# 后续所有代码都可以调用这里定义的 log_posterior_cpp() 函数。
cppFunction('
  NumericVector log_posterior_cpp(NumericVector theta_vec, IntegerVector y) {
    int n = theta_vec.size();
    NumericVector log_p(n);

    double y1 = y[0];
    double y2 = y[1];
    double y3 = y[2];
    double y4 = y[3];

    for(int i = 0; i < n; ++i) {
      double theta = theta_vec[i];
      if (theta <= 0.0 || theta >= 1.0) {
        log_p[i] = R_NegInf; 
      } else {
        log_p[i] = y1 * log(2.0 + theta) + (y2 + y3) * log(1.0 - theta) + y4 * log(theta);
      }
    }
    return log_p;
  }
')

## ----find_mode_and_plot-------------------------------------------------------
# 观测数据
y_obs <- c(125, 18, 20, 34)

# 定义一个接受标量输入的函数，供 optimize 使用
log_post_scalar <- function(theta, y) {
  log_posterior_cpp(theta, y) # 直接调用 Rcpp 函数
}

# 使用 optimize 寻找最大值
opt_result <- optimize(
  f = log_post_scalar,
  interval = c(0, 1),
  y = y_obs,
  maximum = TRUE 
)

theta_mode <- opt_result$maximum
cat(sprintf("后验众数 (Posterior Mode) 是: theta = %.4f\n", theta_mode))

# --- 可视化 ---
theta_grid <- seq(0, 1, length.out = 1000)
log_post_values <- log_posterior_cpp(theta_grid, y_obs)
posterior_density <- exp(log_post_values - max(log_post_values, na.rm = TRUE))
plot_data <- data.frame(theta = theta_grid, density = posterior_density)

ggplot(plot_data, aes(x = theta, y = density)) +
  geom_line(color = "dodgerblue", size = 1.2) +
  geom_vline(
    xintercept = theta_mode, 
    color = "firebrick", 
    linetype = "dashed", 
    size = 1
  ) +
  annotate(
    "text", 
    x = theta_mode, 
    y = 0.6, 
    label = paste("后验众数\nθ =", round(theta_mode, 4)),
    hjust = -0.1,
    color = "firebrick",
    size = 4
  ) +
  labs(
    title = "参数 θ 的后验概率密度分布",
    subtitle = "基于遗传连锁数据和 U(0,1) 先验",
    x = expression(theta),
    y = "相对后验密度"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

## ----sampling_functions-------------------------------------------------------
# 方法一：纯 R 实现的抽样函数
sample_posterior_r <- function(n_samples, y, grid_size = 1000) {
  theta_grid <- seq(0, 1, length.out = grid_size)
  valid_grid <- theta_grid[theta_grid > 0 & theta_grid < 1]
  log_prob_vals <- sapply(valid_grid, function(th) {
    y[1] * log(2 + th) + (y[2] + y[3]) * log(1 - th) + y[4] * log(th)
  })
  prob_vals <- exp(log_prob_vals - max(log_prob_vals))
  prob_weights <- prob_vals / sum(prob_vals)
  sample(valid_grid, size = n_samples, replace = TRUE, prob = prob_weights)
}

# 方法二：Rcpp 辅助实现的抽样函数
sample_posterior_rcpp <- function(n_samples, y, grid_size = 1000) {
  theta_grid <- seq(0, 1, length.out = grid_size)
  # 直接调用已在文件开头定义的 Rcpp 函数
  log_prob_vals <- log_posterior_cpp(theta_grid, y)
  prob_vals <- exp(log_prob_vals - max(log_prob_vals, na.rm = TRUE))
  prob_weights <- prob_vals / sum(prob_vals, na.rm = TRUE)
 sample(theta_grid, size = n_samples, replace = TRUE, prob = prob_weights)
}

## ----qqplot_comparison--------------------------------------------------------
set.seed(123) # 保证结果可复现
n_gen <- 10000
samples_r <- sample_posterior_r(n_gen, y_obs)
samples_rcpp <- sample_posterior_rcpp(n_gen, y_obs)

# 创建 QQ-Plot
qqplot(
  samples_r, 
  samples_rcpp,
  xlab = "纯 R 实现生成的样本分位数",
  ylab = "Rcpp 辅助实现生成的样本分位数",
  main = "两种方法生成样本的 QQ-Plot"
)
abline(0, 1, col = "red", lwd = 2, lty = 2)
legend("topleft", legend = "y = x 参考线", col = "red", lty = 2, lwd = 2, bty = "n")

## ----microbenchmark_comparison------------------------------------------------
bm_results <- microbenchmark(
  "Pure R" = sample_posterior_r(1000, y_obs),
  "Rcpp-assisted" = sample_posterior_rcpp(1000, y_obs),
  times = 100
)

print(bm_results)

