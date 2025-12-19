## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.align = 'center')

# 安装和加载必要的包
library(MASS)        
library(glmnet)      
library(flare)       
library(ggplot2)     
library(dplyr)       
library(knitr)       
  

# --- 辅助函数：生成定义的循环协方差矩阵 ---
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

## ----main_simulation_function, cache=TRUE-------------------------------------
run_simulation <- function(n, p, s0, b, sigma_val = 1, set_seed = TRUE) {
  if (set_seed) set.seed(123)
  
  # ===============================
  # 1. 数据生成
  # ===============================
  
  theta0 <- rep(0, p)
  support <- sample(1:p, s0)
  theta0[support] <- b
  
  Sigma <- create_circulant_sigma(p)
  X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  
  noise <- rnorm(n, 0, sigma_val)
  Y <- as.vector(X %*% theta0 + noise)
  
  # ===============================
  # 2. 参数估计（sigma, lambda, mu）
  # ===============================
  
  Sigma_hat <- crossprod(X) / n
  
  lambda_tilde <- 10 * sqrt(2 * log(p) / n)
  scaled_lasso_fit <- slim(X, matrix(Y), lambda = lambda_tilde,
                           method = "lq", q = 1)
  sigma_hat <- scaled_lasso_fit$sigma
  
 
  if (is.null(sigma_hat) || !is.numeric(sigma_hat) || is.na(sigma_hat)) {
    lasso_init <- glmnet(X, Y, alpha = 1,
                         intercept = FALSE, standardize = FALSE)
    beta_init <- as.vector(lasso_init$beta[, ncol(lasso_init$beta)])
    resid_init <- Y - X %*% beta_init
    sigma_hat <- sqrt(mean(resid_init^2))
  }
  
  lambda <- 4 * sigma_hat * sqrt(2 * log(p) / n)
  mu <- 2 * sqrt(log(p) / n)
  
  # ===============================
  # 3. 使用 nodewise LASSO 构造去偏矩阵 M
  # ===============================
  
  M <- matrix(0, p, p)
  cat("构造去偏矩阵 M（nodewise LASSO），p =", p, "\n")
  
  for (i in 1:p) {
    
    if (i %% 50 == 0) {
      cat("  正在处理第", i, "/", p, "个变量\n")
    }
    
    X_i <- X[, i]
    X_minus_i <- X[, -i, drop = FALSE]
    
    fit <- glmnet(
      X_minus_i, X_i,
      alpha = 1,
      intercept = FALSE,
      standardize = FALSE
    )
    
    gamma_hat <- as.vector(coef(fit, s = min(fit$lambda))[-1])
    r_i <- X_i - X_minus_i %*% gamma_hat
    tau_i_sq <- mean(r_i^2)
    
    m_i <- numeric(p)
    m_i[i] <- 1
    m_i[-i] <- -gamma_hat
    m_i <- m_i / tau_i_sq
    
    M[i, ] <- m_i
  }
  
  # ===============================
  # 4. LASSO 初始估计 + 去偏估计
  # ===============================
  
  lasso_fit <- glmnet(
    X, Y,
    family = "gaussian",
    alpha = 1,
    lambda = lambda,
    intercept = FALSE,
    standardize = FALSE
  )
  
  theta_hat_n <- as.vector(lasso_fit$beta)
  
  residuals <- Y - X %*% theta_hat_n
  theta_hat_u <- theta_hat_n +
    as.vector(M %*% crossprod(X, residuals)) / n
  
  # ===============================
  # 5. 统计推断（置信区间 & p 值）
  # ===============================
  
  Q <- M %*% Sigma_hat %*% t(M)
  diag_Q <- diag(Q)
  diag_Q[diag_Q < 1e-8] <- 1e-8
  
  se_values <- sigma_hat * sqrt(diag_Q / n)
  
  z_alpha_half <- qnorm(1 - 0.05 / 2)
  ci_lower <- theta_hat_u - z_alpha_half * se_values
  ci_upper <- theta_hat_u + z_alpha_half * se_values
  
  Z_stat <- theta_hat_u / se_values
  p_values <- 2 * (1 - pnorm(abs(Z_stat)))
  
  return(list(
    theta0 = theta0,
    theta_hat_u = theta_hat_u,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    Z_stat = Z_stat,
    p_values = p_values,
    support = support
  ))
}

# ===============================
# 单次模拟测试
# ===============================

simulation_results <- run_simulation(
  n = 1000,
  p = 600,
  s0 = 10,
  b = 1,
  set_seed = TRUE
)

str(simulation_results)

## ----plot_figure1, fig.cap="Figure 1: 95%置信区间图 (前100个参数)"---------------------
# 准备绘图数据
plot_data_ci <- data.frame(
  index = 1:100,
  theta_hat_u = simulation_results$theta_hat_u[1:100],
  ci_lower = simulation_results$ci_lower[1:100],
  ci_upper = simulation_results$ci_upper[1:100],
  theta0 = simulation_results$theta0[1:100]
)

# 使用ggplot2绘图
ggplot(plot_data_ci, aes(x = index)) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.5, color = "gray50") +
  geom_point(aes(y = theta_hat_u, color = "Debiased Estimator (θ_u)"), size = 2) +
  geom_point(aes(y = theta0, color = "True Parameter (θ₀)"), size = 2, shape = 4, stroke = 1.2) +
  labs(
    title = "95% Confidence Intervals",
    subtitle = "Configuration (n,p,s₀,b) = (1000,600,10,1)",
    x = "Parameter Index",
    y = "Value"
  ) +
  scale_color_manual(
    name = "Legend",
    values = c("Debiased Estimator (θ_u)" = "black", "True Parameter (θ₀)" = "red"),
    labels = c(expression(paste("Debiased Estimator (", hat(theta)^u, ")")), expression(paste("True Parameter (", theta[0], ")")))
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

## ----plot_figure2, fig.cap="Figure 2: 标准化统计量 Z 的Q-Q图"-------------------------
# 准备数据
plot_data_qq <- data.frame(Z = simulation_results$Z_stat)

# 绘图
ggplot(plot_data_qq, aes(sample = Z)) +
  geom_qq(color = "blue") +
  geom_qq_line(color = "red", linetype = "dashed") +
  labs(
    title = "Q-Q Plot of Standardized Statistic Z",
    x = "Theoretical Quantiles (Standard Normal)",
    y = "Sample Quantiles of Z"
  ) +
  theme_bw()

## ----plot_figure3, fig.cap="Figure 3: 无关变量p值的ECDF图"---------------------------
# 准备数据 (只选择真实系数为0的p值)
plot_data_ecdf <- data.frame(
  p_values = simulation_results$p_values[simulation_results$theta0 == 0]
)

# 绘图
ggplot(plot_data_ecdf, aes(x = p_values)) +
  stat_ecdf(geom = "step", color = "blue") +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(
    title = "Empirical CDF of p-values (for true nulls)",
    x = "p-value",
    y = "Empirical CDF"
  ) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  coord_fixed() + # 保持x,y轴比例为1:1
  theme_bw()

