#' @useDynLib SA25204168
#' @importFrom Rcpp evalCpp
NULL

#' @title 参数抽样函数 (基于 Rcpp 辅助)
#' @description 使用离散格点法根据后验密度生成 theta 的随机样本。
#' @param n_samples 抽样数量
#' @param y 观测数据向量
#' @param grid_size 格点精细度
#' @return 返回生成的样本向量
#' @export
sample_posterior_rcpp <- function(n_samples, y, grid_size = 1000) {
  theta_grid <- seq(0, 1, length.out = grid_size)
  # 调用自动导出的 C++ 函数
  log_prob_vals <- log_posterior_cpp(theta_grid, y)
  prob_vals <- exp(log_prob_vals - max(log_prob_vals, na.rm = TRUE))
  prob_weights <- prob_vals / sum(prob_vals, na.rm = TRUE)
  sample(theta_grid, size = n_samples, replace = TRUE, prob = prob_weights)
}