#' @title 几何分布寿命数据分析
#' @description 模拟几何分布下的平均剩余寿命 (MRL)。
#' @param n 样本量
#' @param p 单周期存活概率
#' @param ages_to_test 待测试的已达年龄向量
#' @return 包含已达年龄、模拟 MRL 和幸存者数量的数据框
#' @importFrom stats rgeom
#' @export
analyze_geom_lifetimes <- function(n, p, ages_to_test) {
  lifetimes <- stats::rgeom(n, prob = 1 - p)
  results <- lapply(ages_to_test, function(age) {
    survivors <- lifetimes[lifetimes >= age]
    mean_resid <- if (length(survivors) > 0) mean(survivors - age) else NA
    data.frame(attained_age = age, mean_residual_lifetime = mean_resid, n_survivors = length(survivors))
  })
  do.call(rbind, results)
}

#' @title 单纯形法求解线性规划
#' @description 手动实现单纯形法以求解线性规划的最小值问题。
#' @param c 目标函数系数向量
#' @param A 约束矩阵
#' @param b 约束右端向量
#' @return 包含最优解、最优值和迭代次数的列表
#' @export
simplex_method <- function(c, A, b) {
  n <- length(c); m <- nrow(A)
  table <- rbind(cbind(A, diag(m), b), c(c, rep(0, m), 0))
  iter <- 0
  while (TRUE) {
    if (all(table[nrow(table), -ncol(table)] <= 1e-10)) break
    iter <- iter + 1
    pivot_col <- which.max(table[nrow(table), -ncol(table)])
    ratios <- table[-nrow(table), ncol(table)] / table[-nrow(table), pivot_col]
    ratios[ratios < 0] <- Inf
    pivot_row <- which.min(ratios)
    table[pivot_row, ] <- table[pivot_row, ] / table[pivot_row, pivot_col]
    for (i in 1:nrow(table)) {
      if (i != pivot_row) table[i, ] <- table[i, ] - table[i, pivot_col] * table[pivot_row, ]
    }
  }
  sol <- rep(0, n)
  for (i in 1:n) {
    if (sum(table[, i] == 1) == 1 && sum(table[, i] != 0) == 1) {
      row <- which(table[, i] == 1)
      if (row <= m) sol[i] <- table[row, ncol(table)]
    }
  }
  list(solution = sol, objective = -table[nrow(table), ncol(table)], iterations = iter)
}

#' @title 区间删失数据的 MLE 求解 (N-R 与 EM)
#' @description 分别使用 Newton-Raphson 和 EM 算法求解指数分布在区间删失下的 MLE。
#' @param u,v 区间左端点和右端点向量
#' @param lambda0 初始值
#' @param eps 收敛阈值
#' @param method 算法类型 ("NR" 或 "EM")
#' @return 包含迭代序列和最终 MLE 的列表
#' @export
mle_interval_censored <- function(u, v, lambda0, eps, method = "NR") {
  n <- length(u); lam_seq <- lambda0; k <- 1
  while (TRUE) {
    lam <- lam_seq[k]
    if (method == "NR") {
      delta <- v - u; exp_d <- exp(-lam * delta)
      U <- -sum(u) + sum(delta * exp_d / (1 - exp_d))
      l_pp <- -sum(delta^2 * exp_d / (1 - exp_d)^2)
      lam_new <- lam - U / l_pp
    } else {
      mu_i <- (1 / lam) + (u * exp(-lam * u) - v * exp(-lam * v)) / (exp(-lam * u) - exp(-lam * v))
      lam_new <- n / sum(mu_i)
    }
    lam_seq <- c(lam_seq, lam_new)
    if (abs(lam_new - lam) < eps) break
    k <- k + 1
  }
  list(mle = tail(lam_seq, 1), seq = lam_seq, steps = length(lam_seq) - 1)
}