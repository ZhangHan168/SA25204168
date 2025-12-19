#' @title 生成定义的循环协方差矩阵
#' @description 根据给定的 rho 和相关范围生成循环协方差矩阵。
#' @param n_p 变量维度 p
#' @param rho 相关系数
#' @param n_corr 相关范围
#' @return 一个 p 乘 p 的协方差矩阵
#' @export
create_circulant_sigma <- function(n_p, rho = 0.1, n_corr = 5) {
  Sigma <- matrix(0, nrow = n_p, ncol = n_p)
  for (i in 1:n_p) {
    for (j in 1:n_p) {
      diff <- abs(i - j)
      if (diff == 0) {
        Sigma[i, j] <- 1
      } else if (min(diff, n_p - diff) <= n_corr) {
        Sigma[i, j] <- rho
      }
    }
  }
  return(Sigma)
}

#' @title 去偏 LASSO 模拟与推断
#' @description 执行去偏 LASSO 算法并返回统计推断结果（置信区间与 p 值）。
#' @param n 样本量
#' @param p 变量维度
#' @param s0 稀疏度
#' @param b 非零系数大小
#' @param sigma_val 噪声标准差
#' @param set_seed 是否设置随机种子
#' @return 包含真实参数、去偏估计值、置信区间及 Z 统计量的列表
#' @importFrom MASS mvrnorm
#' @importFrom glmnet glmnet
#' @importFrom flare slim
#' @importFrom stats qnorm pnorm rnorm coef
#' @export
run_debiased_lasso <- function(n, p, s0, b, sigma_val = 1, set_seed = TRUE) {
  if (set_seed) set.seed(123)
  
  # 1. 数据生成
  theta0 <- rep(0, p)
  support <- sample(1:p, s0)
  theta0[support] <- b
  Sigma <- create_circulant_sigma(p)
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  noise <- stats::rnorm(n, 0, sigma_val)
  Y <- as.vector(X %*% theta0 + noise)
  
  # 2. 初始估计与参数确定
  Sigma_hat <- crossprod(X) / n
  lambda_tilde <- 10 * sqrt(2 * log(p) / n)
  scaled_lasso_fit <- flare::slim(X, matrix(Y), lambda = lambda_tilde, method = "lq", q = 1)
  sigma_hat <- scaled_lasso_fit$sigma
  
  if (is.null(sigma_hat) || is.na(sigma_hat)) {
    lasso_init <- glmnet::glmnet(X, Y, alpha = 1, intercept = FALSE, standardize = FALSE)
    beta_init <- as.vector(lasso_init$beta[, ncol(lasso_init$beta)])
    sigma_hat <- sqrt(mean((Y - X %*% beta_init)^2))
  }
  
  lambda <- 4 * sigma_hat * sqrt(2 * log(p) / n)
  
  # 3. 构造去偏矩阵 M (Nodewise LASSO)
  M <- matrix(0, p, p)
  for (i in 1:p) {
    X_i <- X[, i]
    X_minus_i <- X[, -i, drop = FALSE]
    fit <- glmnet::glmnet(X_minus_i, X_i, alpha = 1, intercept = FALSE, standardize = FALSE)
    gamma_hat <- as.vector(stats::coef(fit, s = min(fit$lambda))[-1])
    r_i <- X_i - X_minus_i %*% gamma_hat
    tau_i_sq <- mean(r_i^2)
    
    m_i <- numeric(p)
    m_i[i] <- 1; m_i[-i] <- -gamma_hat
    M[i, ] <- m_i / tau_i_sq
  }
  
  # 4. 去偏估计与统计推断
  lasso_fit <- glmnet::glmnet(X, Y, alpha = 1, lambda = lambda, intercept = FALSE, standardize = FALSE)
  theta_hat_n <- as.vector(lasso_fit$beta)
  theta_hat_u <- theta_hat_n + as.vector(M %*% crossprod(X, (Y - X %*% theta_hat_n))) / n
  
  se_values <- sigma_hat * sqrt(diag(M %*% Sigma_hat %*% t(M)) / n)
  z_alpha_half <- stats::qnorm(1 - 0.05 / 2)
  
  return(list(
    theta0 = theta0,
    theta_hat_u = theta_hat_u,
    ci_lower = theta_hat_u - z_alpha_half * se_values,
    ci_upper = theta_hat_u + z_alpha_half * se_values,
    Z_stat = theta_hat_u / se_values,
    p_values = 2 * (1 - stats::pnorm(abs(theta_hat_u / se_values)))
  ))
}