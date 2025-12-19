#' @title 均值差异置信置换检验
#' @description 对两个样本进行基于均值差异的置换检验。
#' @param x 第一个样本向量
#' @param y 第二个样本向量
#' @param num_permutations 置换次数，默认为 9999
#' @return 包含观察统计量、p 值和置换分布的列表
#' @importFrom stats dnorm
#' @export
perm_test_mean <- function(x, y, num_permutations = 9999) {
  observed <- mean(x) - mean(y)
  combined <- c(x, y)
  n <- length(x)
  
  perm_stats <- replicate(num_permutations, {
    perm_combined <- sample(combined)
    mean(perm_combined[1:n]) - mean(perm_combined[(n + 1):length(combined)])
  })
  
  p_val <- (sum(abs(perm_stats) >= abs(observed)) + 1) / (num_permutations + 1)
  return(list(observed = observed, p_value = p_val, dist = perm_stats))
}
