#' @title 多重检验校正模拟研究
#' @description 比较 Bonferroni 和 B-H 校正方法在不同指标下的表现。
#' @param m 模拟重复次数
#' @param alpha 显著性水平
#' @return 返回包含 FWER, FDR 和 TPR 平均性能指标的矩阵
#' @importFrom stats runif rbeta p.adjust
#' @export
run_multiple_testing_study <- function(m = 10000, alpha = 0.1) {
  results_bonf <- matrix(0, m, 3)
  results_bh <- matrix(0, m, 3)
  
  for (i in 1:m) {
    # 数据生成
    n_null <- 950; n_alt <- 50
    pvals <- c(stats::runif(n_null), stats::rbeta(n_alt, 0.1, 1))
    truth <- c(rep(0, n_null), rep(1, n_alt))
    
    # 校正并决策
    padj_bonf <- stats::p.adjust(pvals, method = "bonferroni")
    padj_bh <- stats::p.adjust(pvals, method = "fdr")
    
    # 性能计算 (封装内部逻辑以保持简洁)
    calc_metrics <- function(padj, truth, alpha) {
      decisions <- padj <= alpha
      rej <- sum(decisions)
      if (rej > 0) {
        fp <- sum(decisions[truth == 0])
        tp <- sum(decisions[truth == 1])
        return(c(FWER = as.numeric(fp > 0), FDR = fp / rej, TPR = tp / sum(truth)))
      }
      return(c(FWER = 0, FDR = 0, TPR = 0))
    }
    
    results_bonf[i,] <- calc_metrics(padj_bonf, truth, alpha)
    results_bh[i,] <- calc_metrics(padj_bh, truth, alpha)
  }
  
  final <- cbind(colMeans(results_bonf), colMeans(results_bh))
  colnames(final) <- c("Bonferroni", "B-H")
  rownames(final) <- c("FWER", "FDR", "TPR")
  return(final)
}

#' @title 指数分布参数 Lambda 的 Bootstrap 研究
#' @description 对给定的指数分布数据进行 Bootstrap 以估计偏差和标准误。
#' @param data 原始观测数据向量
#' @param m Bootstrap 重复次数
#' @return 返回包含原始估计、偏差、标准误及所有 Bootstrap 估计值的列表
#' @importFrom stats sd
#' @export
run_lambda_bootstrap <- function(data, m = 10000) {
  orig_lambda <- 1 / mean(data)
  boot_lambdas <- replicate(m, {
    boot_samp <- sample(data, size = length(data), replace = TRUE)
    1 / mean(boot_samp)
  })
  
  return(list(
    original_lambda = orig_lambda,
    bootstrap_lambdas = boot_lambdas,
    bias = mean(boot_lambdas) - orig_lambda,
    std_error = stats::sd(boot_lambdas)
  ))
}

#' @title 主成分分析 (PCA) 的 Bootstrap 研究
#' @description 针对 scor 数据集中第一主成分解释的方差比例进行 Bootstrap。
#' @param data 输入的数据框 (如 scor)
#' @param m Bootstrap 重复次数
#' @return 包含估计值、偏差、标准误及特征值的列表
#' @export
run_pca_bootstrap <- function(data, m = 10000) {
  calc_theta <- function(x) {
    ev <- eigen(stats::cov(x), only.values = TRUE)$values
    ev[1] / sum(ev)
  }
  
  orig_theta <- calc_theta(data)
  n <- nrow(data)
  boot_thetas <- replicate(m, {
    boot_idx <- sample(1:n, size = n, replace = TRUE)
    calc_theta(data[boot_idx, ])
  })
  
  return(list(
    original_theta = orig_theta,
    bootstrap_thetas = boot_thetas,
    bias = mean(boot_thetas) - orig_theta,
    std_error = stats::sd(boot_thetas),
    original_eigenvalues = eigen(stats::cov(data))$values
  ))
}