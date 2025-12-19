## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo =FALSE, message = FALSE, warning = FALSE)

## ----function_definitions-----------------------------------------------------
# 加载必要的包
library(knitr)
library(ggplot2)

#' @title 生成几何分布的寿命数据
#' @param n 样本量
#' @param p 单周期存活概率
#' @return 一个包含 n 个寿命值的向量
generate_data <- function(n, p) {
  lifetimes <- rgeom(n, prob = 1 - p)
  return(lifetimes)
}


#' @title 分析寿命数据，计算平均剩余寿命
#' @param lifetimes 从generate_data()得到的寿命数据向量
#' @param ages_to_test 需要进行检验的已达年龄向量
#' @return 一个数据框，包含每个年龄下的平均剩余寿命和幸存者数量
analyze_lifetimes <- function(lifetimes, ages_to_test) {
  
  results_list <- lapply(ages_to_test, function(age) {
    # 筛选出在该年龄仍然存活的个体 (T >= age)
    survivors <- lifetimes[lifetimes >= age]
    
    if (length(survivors) > 0) {
      # 计算这些幸存者的剩余寿命 (T - age)
      residual_lifetimes <- survivors - age
      # 计算平均剩余寿命
      mean_resid_lifetime <- mean(residual_lifetimes)
    } else {
      # 如果没有幸存者，则结果为NA
      mean_resid_lifetime <- NA 
    }
    
    data.frame(
      attained_age = age,
      mean_residual_lifetime = mean_resid_lifetime,
      n_survivors = length(survivors)
    )
  })
  
  # 将列表合并为数据框
  do.call(rbind, results_list)
}


#' @title 报告和可视化分析结果
#' @param analysis_results 从analyze_lifetimes()得到的数据框
#' @param p 真实的单周期存活概率，用于计算理论值
report_results <- function(analysis_results, p) {
  
  # 计算理论上的平均(剩余)寿命
  theoretical_mrl <- p / (1 - p)
  cat("理论上的平均剩余寿命 (p / (1-p)):", round(theoretical_mrl, 4), "\n\n")
  
  # 在结果中加入理论值以便对比
  analysis_results$theoretical_mrl <- theoretical_mrl
  
  # 使用kable生成美观的表格
  print(kable(analysis_results, 
              caption = "模拟的平均剩余寿命 (MRL) vs. 理论值",
              col.names = c("已达年龄(a)", "模拟的MRL", "幸存者数量", "理论MRL"),
              digits = 4))
  
  # 使用ggplot2进行可视化
  plot <- ggplot(analysis_results, aes(x = attained_age, y = mean_residual_lifetime)) +
    geom_point(aes(size = n_survivors), color = "steelblue", alpha = 0.8) +
    geom_hline(yintercept = theoretical_mrl, linetype = "dashed", color = "red", size = 1) +
    annotate("text", x = max(analysis_results$attained_age) * 0.8, y = theoretical_mrl, 
             label = paste("理论值 =", round(theoretical_mrl, 2)), vjust = -0.5, color="red") +
    labs(
      title = "模拟的平均剩余寿命 vs. 已达年龄",
      subtitle = paste("基于", nrow(analysis_results), "个年龄点和", format(max(analysis_results$n_survivors), big.mark=","), "次模拟"),
      x = "已达年龄 (a)",
      y = "平均剩余寿命 E[T-a | T>=a]",
      size = "幸存者数量",
      caption = "红虚线代表理论值。点的大小反映了用于计算平均值的幸存者数量。"
    ) +
    theme_minimal(base_size = 14)
  
  print(plot)
}

## ----simulation_execution-----------------------------------------------------
# 模拟参数设定
N_sim <- 10^6      
p_survival <- 0.95 
ages_to_test <- c(0, 5, 10, 20, 50, 70, 100) 

# --- 执行流程 ---

# 1. 生成数据
sim_data <- generate_data(n = N_sim, p = p_survival)

# 2. 分析数据
analysis_output <- analyze_lifetimes(lifetimes = sim_data, ages_to_test = ages_to_test)

# --- 遵循规范：保存耗时步骤的结果 ---
saveRDS(analysis_output, file = "analysis_results.rds")

# --- 遵循规范：演示函数间的独立性 ---
rm(sim_data, analysis_output)

# 3. 报告结果
final_results_to_report <- readRDS("analysis_results.rds")

# 调用报告函数
report_results(analysis_results = final_results_to_report, p = p_survival)

## -----------------------------------------------------------------------------
simplex_method <- function(c, A, b) {
  n <- length(c)       # 决策变量数量
  m <- nrow(A)         # 约束条件数量
  
  # 构建初始单纯形表（加入松弛变量）
  slack <- diag(m)
  table <- cbind(A, slack, b)
  obj_row <- c(c, rep(0, m), 0)  # 目标函数行
  table <- rbind(table, obj_row)
  rownames(table) <- c(paste0("约束", 1:m), "目标函数")
  colnames(table) <- c(paste0("x", 1:n), paste0("s", 1:m), "常数项")
  
  iter <- 0
  history <- list()  # 记录迭代过程
  
  while (TRUE) {
    iter <- iter + 1
    history[[iter]] <- table  # 保存当前表格
    
    # 检查最优性：目标行所有系数非正
    if (all(table[nrow(table), -ncol(table)] <= 1e-10)) {
      break
    }
    
    # 选择进基变量（最大正系数）
    pivot_col <- which.max(table[nrow(table), -ncol(table)])
    
    # 选择出基变量（最小非负比值）
    ratios <- table[-nrow(table), ncol(table)] / table[-nrow(table), pivot_col]
    ratios[ratios < 0] <- Inf  # 排除负数比值
    pivot_row <- which.min(ratios)
    
    # 旋转运算：规范化枢轴行
    pivot_val <- table[pivot_row, pivot_col]
    table[pivot_row, ] <- table[pivot_row, ] / pivot_val
    
    # 消去其他行的进基变量系数
    for (i in 1:nrow(table)) {
      if (i != pivot_row) {
        table[i, ] <- table[i, ] - table[i, pivot_col] * table[pivot_row, ]
      }
    }
  }
  
  # 提取最优解
  solution <- rep(0, n)
  for (i in 1:n) {
    col <- i
    # 检查是否为单位向量（基变量）
    if (sum(table[, col] == 1) == 1 && sum(table[, col] != 0) == 1) {
      row <- which(table[, col] == 1)
      if (row <= m) {  # 确保是约束行（非目标行）
        solution[i] <- table[row, ncol(table)]
      }
    }
  }
  
  list(
    solution = solution,
    objective = -table[nrow(table), ncol(table)],  # 注意符号（最小化）
    iterations = iter,
    history = history
  )
}

# 应用手动实现的单纯形法
manual_result <- simplex_method(
  c = c(4, 2, 9),
  A = matrix(c(2, 1, 1, 1, -1, 3), nrow = 2, byrow = TRUE),
  b = c(2, 3)
)

# 输出手动求解结果
cat("\n=== 手动实现单纯形法结果 ===\n")
cat("迭代次数：", manual_result$iterations, "\n")
cat("最优解：\n")
cat(sprintf("x = %.4f\n", manual_result$solution[1]))
cat(sprintf("y = %.4f\n", manual_result$solution[2]))
cat(sprintf("z = %.4f\n", manual_result$solution[3]))
cat(sprintf("目标函数最小值：%.4f\n", manual_result$objective))

## -----------------------------------------------------------------------------
# 1. 区间删失数据（u_i, v_i）
u <- c(11, 8, 27, 13, 16, 0, 23, 10, 24, 2)
v <- c(12, 9, 28, 14, 17, 1, 24, 11, 25, 3)
n <- length(u)  # 样本量n=10
eps <- 1e-8     # 迭代收敛阈值（精度要求）

# 2. 初始值（基于区间中点的矩估计）
mid_point <- (u + v) / 2  # 区间中点
lambda0 <- n / sum(mid_point)  # 初始值
cat("初始值 lambda0 =", round(lambda0, 6), "\n")

## -----------------------------------------------------------------------------
# 牛顿-拉夫逊法求解MLE
nr_algorithm <- function(u, v, lambda0, eps) {
  lambda_seq <- lambda0  # 存储迭代序列
  k <- 1
  
  while (TRUE) {
    lam <- lambda_seq[k]  # 当前迭代值
    delta <- v - u        # 区间长度 v_i - u_i
    exp_delta <- exp(-lam * delta)  # e^(-λ*(v_i - u_i))
    
    # 1. 一阶导数（score函数 U(λ)）
    term1 <- sum(u)
    term2 <- sum(delta * exp_delta / (1 - exp_delta))
    U <- -term1 + term2
    
    # 2. 二阶导数（l''(λ)）
    l_double_prime <- -sum(delta^2 * exp_delta / (1 - exp_delta)^2)
    
    # 3. N-R更新公式
    lam_new <- lam - U / l_double_prime
    lambda_seq <- c(lambda_seq, lam_new)
    
    # 4. 收敛判断
    if (abs(lam_new - lam) < eps) break
    k <- k + 1
  }
  
  # 返回结果：迭代序列、迭代次数、最终MLE
  list(
    lambda_seq = lambda_seq,
    iter_steps = length(lambda_seq) - 1,  # 初始值不算迭代步
    mle = tail(lambda_seq, 1)
  )
}

# 运行N-R算法
nr_result <- nr_algorithm(u, v, lambda0, eps)
cat("\n=== 牛顿-拉夫逊法结果 ===", "\n")
cat("最终MLE: λ_hat =", round(nr_result$mle, 8), "\n")
cat("迭代次数:", nr_result$iter_steps, "步", "\n")
cat("迭代序列（前5步）:", round(head(nr_result$lambda_seq, 5), 6), "\n")

## -----------------------------------------------------------------------------
# EM算法求解MLE
em_algorithm <- function(u, v, lambda0, eps) {
  lambda_seq <- lambda0  # 存储迭代序列
  k <- 1
  
  while (TRUE) {
    lam <- lambda_seq[k]  # 当前迭代值
    exp_u <- exp(-lam * u)  # e^(-λ*u_i)
    exp_v <- exp(-lam * v)  # e^(-λ*v_i)
    
    # 1. E步：计算 E[X_i | u_i < X_i < v_i, λ^(k)]
    mu_i <- (1 / lam) + (u * exp_u - v * exp_v) / (exp_u - exp_v)
    
    # 2. M步：极大化Q函数，更新λ
    lam_new <- n / sum(mu_i)
    lambda_seq <- c(lambda_seq, lam_new)
    
    # 3. 收敛判断
    if (abs(lam_new - lam) < eps) break
    k <- k + 1
  }
  
  # 返回结果：迭代序列、迭代次数、最终MLE
  list(
    lambda_seq = lambda_seq,
    iter_steps = length(lambda_seq) - 1,
    mle = tail(lambda_seq, 1)
  )
}

# 运行EM算法
em_result <- em_algorithm(u, v, lambda0, eps)
cat("\n=== EM算法结果 ===", "\n")
cat("最终MLE: λ_hat =", round(em_result$mle, 8), "\n")
cat("迭代次数:", em_result$iter_steps, "步", "\n")
cat("迭代序列（前5步）:", round(head(em_result$lambda_seq, 5), 6), "\n")

## -----------------------------------------------------------------------------
# 提取最终MLE（两种算法结果一致，取N-R的MLE）
lambda_mle <- nr_result$mle

# 计算两种算法的误差序列（迭代值与MLE的绝对误差）
nr_errors <- abs(nr_result$lambda_seq - lambda_mle)
em_errors <- abs(em_result$lambda_seq - lambda_mle)

# 计算误差衰减率（k+1步误差 / k步误差，排除最后一步0误差）
nr_ratio <- if (length(nr_errors) > 2) {
  nr_errors[2:(length(nr_errors)-1)] / nr_errors[1:(length(nr_errors)-2)]
} else NULL

em_ratio <- if (length(em_errors) > 2) {
  em_errors[2:(length(em_errors)-1)] / em_errors[1:(length(em_errors)-2)]
} else NULL

# 输出收敛速度关键指标
cat("\n=== 收敛速度对比 ===", "\n")
cat("1. 迭代次数（达到精度", eps, "）：\n")
cat("   N-R法:", nr_result$iter_steps, "步 | EM算法:", em_result$iter_steps, "步\n")

cat("\n2. 平均误差衰减率（稳定阶段）：\n")
cat("   N-R法:", round(mean(tail(nr_ratio, 3)), 6), "（二次收敛，衰减率递减）\n")
cat("   EM算法:", round(mean(tail(em_ratio, 5)), 6), "（线性收敛，衰减率近常数）\n")

cat("\n3. 初始误差（k=0）：", round(nr_errors[1], 6), "\n")
cat("   最终误差（k=最后一步）：", round(tail(nr_errors, 1), 10), "\n")

## -----------------------------------------------------------------------------
# 加载绘图包
library(ggplot2)
library(dplyr)

# 构造绘图数据框
iter_nr <- 0:(length(nr_errors)-1)  # N-R迭代步数（0为初始值）
iter_em <- 0:(length(em_errors)-1)  # EM迭代步数

plot_data <- rbind(
  data.frame(
    迭代步数 = iter_nr,
    对数误差 = log10(nr_errors + 1e-15),  # 加微小值避免log(0)
    算法 = "牛顿-拉夫逊法"
  ),
  data.frame(
    迭代步数 = iter_em,
    对数误差 = log10(em_errors + 1e-15),
    算法 = "EM算法"
  )
)

# 绘制对数误差收敛图
ggplot(plot_data, aes(x = 迭代步数, y = 对数误差, color = 算法, linetype = 算法)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "区间删失指数分布λ的MLE收敛过程",
    subtitle = "对数误差随迭代步数变化（误差越小收敛越快）",
    x = "迭代步数",
    y = "log10(绝对误差)",
    color = "算法",
    linetype = "算法"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  ) +
  scale_x_continuous(breaks = seq(0, max(iter_em), 5))

