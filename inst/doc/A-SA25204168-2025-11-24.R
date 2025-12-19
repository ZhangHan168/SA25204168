## ----echo=FALSE---------------------------------------------------------------
#' @title 并行迭代并返回类型安全的向量/矩阵
#' @description 结合了 `Map` 的并行迭代和 `vapply` 的类型安全简化特性。
#'
#' @param FUN 应用于每个元素组合的函数。
#' @param FUN.VALUE 一个作为 FUN 返回值模板的广义向量，用于确定输出的类型和维度。
#' @param ... 一个或多个长度相同的向量或列表，作为并行迭代的数据源。
#'
#' @return 一个向量或矩阵，其类型和维度由 `FUN.VALUE` 决定。
vapply_map <- function(FUN, FUN.VALUE, ...) {
  # 1. 捕获所有要迭代的数据源
  dots <- list(...)
  
  # 2. 健壮性检查：确保至少有一个数据源
  if (length(dots) == 0) {
    if (length(FUN.VALUE) == 1) return(vector(typeof(FUN.VALUE), 0))
    if (length(FUN.VALUE) > 1) return(matrix(typeof(FUN.VALUE), nrow = length(FUN.VALUE), ncol = 0))
  }
  
  # 3. 健壮性检查：确保所有数据源长度相同
  n <- length(dots[[1]])
  if (n > 0 && !all(vapply(dots, length, integer(1)) == n)) {
    stop("All arguments in '...' must have the same length.")
  }
  
  # 4. 如果输入为空，直接返回空结果
  if (n == 0) {
    if (length(FUN.VALUE) == 1) return(vector(typeof(FUN.VALUE), 0))
    if (length(FUN.VALUE) > 1) return(matrix(typeof(FUN.VALUE), nrow = length(FUN.VALUE), ncol = 0))
  }
  
  # 5. 核心逻辑：使用 vapply 进行迭代
  vapply(seq_len(n), function(i) {
    args <- lapply(dots, `[[`, i)
    do.call(FUN, args)
  }, FUN.VALUE)
}

## ----test1,echo=FALSE---------------------------------------------------------
cat("--- 测试1：简单向量输出 ---\n")
x <- 1:5
y <- 10:14
result_vec <- vapply_map(FUN = `+`, FUN.VALUE = numeric(1), x, y)

print(result_vec)
print(class(result_vec))

## ----test2,echo=FALSE---------------------------------------------------------
cat("\n--- 测试2：矩阵输出 ---\n")
my_fun <- function(a, b) c(sum = a + b, prod = a * b)
result_mat <- vapply_map(FUN = my_fun, FUN.VALUE = numeric(2), 1:5, 10:14)

print(result_mat)
print(class(result_mat))

## ----test3,echo=FALSE---------------------------------------------------------
cat("\n--- 测试3：字符输出 ---\n")
letters1 <- c("A", "B", "C")
numbers1 <- 1:3
result_char <- vapply_map(
  FUN = function(x, y) paste(x, y, sep = "-"), 
  FUN.VALUE = character(1), 
  letters1, 
  numbers1
)

print(result_char)
print(class(result_char))

## ----test4, error=TRUE,echo=FALSE---------------------------------------------
try({
cat("\n--- 健壮性测试1：输入长度不匹配 ---\n")
vapply_map(FUN = `+`, FUN.VALUE = numeric(1), 1:5, 1:3)
})

## ----test5, error=TRUE,echo=FALSE---------------------------------------------
try({
cat("\n--- 健壮性测试2：输出与模板不匹配 ---\n")
vapply_map(
  FUN = function(x, y) as.character(x + y), # 返回字符
  FUN.VALUE = numeric(1),                   # 但模板要求数值
  1:3,
  4:6
)
})

## ----function_definitions,echo=FALSE------------------------------------------
#' @title 快速计算卡方统计量
#' @description 仅当输入为两个数值型向量时，高效计算卡方统计量。
#'   假设输入向量无缺失值且代表类别。
#' @param x 一个数值型向量。
#' @param y 一个与 x 等长的数值型向量。
#' @return 卡方检验统计量（一个数值）。
fast_chisq_stat <- function(x, y) {
  # 1. 创建列联表 (观测频数 O_ij)
  observed <- table(x, y)
  
  # 2. 计算行和、列和以及总和
  row_sums <- rowSums(observed)
  col_sums <- colSums(observed)
  grand_total <- sum(observed)
  
  # 3. 计算期望频数 E_ij
  # 使用外积(outer product)高效计算矩阵
  expected <- outer(row_sums, col_sums) / grand_total
  
  # 4. 根据公式计算卡方统计量
  # R的向量化操作使得这一步非常快
  sum((observed - expected)^2 / expected)
}


#' @title 基准函数：从 chisq.test 获取统计量
#' @description 一个包装函数，调用 chisq.test 并只返回统计量。
#' @param x 一个数值型向量。
#' @param y 一个与 x 等长的数值型向量。
#' @return 卡方检验统计量（一个数值）。
base_chisq_stat <- function(x, y) {
  # `chisq.test` 内部会创建列联表
  # 我们设置 correct = FALSE 以确保与我们的计算方式一致
  chisq.test(x, y, correct = FALSE)$statistic
}

## ----performance_benchmark,echo=FALSE-----------------------------------------
# 加载必要的包
library(microbenchmark)
library(ggplot2)

# --- 场景1：小规模数据 ---
# 1000个样本，类别较少 (4x5)
cat("--- 场景1: 小规模数据 (N=1,000, 4x5 表) ---\n")
set.seed(123)
n_small <- 1000
x_small <- sample(1:4, n_small, replace = TRUE)
y_small <- sample(1:5, n_small, replace = TRUE)

# 运行基准测试
mb_small <- microbenchmark(
  fast = fast_chisq_stat(x_small, y_small),
  base = base_chisq_stat(x_small, y_small),
  times = 100
)
print(mb_small)


# --- 场景2：中等规模数据 ---
# 100,000个样本，类别中等 (10x10)
cat("\n\n--- 场景2: 中等规模数据 (N=100,000, 10x10 表) ---\n")
set.seed(456)
n_medium <- 100000
x_medium <- sample(1:10, n_medium, replace = TRUE)
y_medium <- sample(1:10, n_medium, replace = TRUE)

# 运行基准测试
mb_medium <- microbenchmark(
  fast = fast_chisq_stat(x_medium, y_medium),
  base = base_chisq_stat(x_medium, y_medium),
  times = 50
)
print(mb_medium)


# --- 场景3：大规模数据 ---
# 1,000,000个样本，类别较多 (20x20)
cat("\n\n--- 场景3: 大规模数据 (N=1,000,000, 20x20 表) ---\n")
set.seed(789)
n_large <- 1000000
x_large <- sample(1:20, n_large, replace = TRUE)
y_large <- sample(1:20, n_large, replace = TRUE)

# 运行基准测试
mb_large <- microbenchmark(
  fast = fast_chisq_stat(x_large, y_large),
  base = base_chisq_stat(x_large, y_large),
  times = 20
)
print(mb_large)

## ----plot_results,echo=FALSE--------------------------------------------------
autoplot(mb_medium) +
  labs(
    title = "性能比较：中等规模数据 (N=100,000)",
    y = "执行时间（对数尺度）",
    x = "函数"
  ) +
  theme_minimal()

## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)

## ----load_packages------------------------------------------------------------
# install.packages("microbenchmark")
library(microbenchmark)

## ----generate_data------------------------------------------------------------
set.seed(123) # for reproducibility
n <- 1e6
x <- sample(1:20, n, replace = TRUE)
y <- sample(1:20, n, replace = TRUE)

# 查看数据结构
str(x)
str(y)

## ----fast_table_matrix--------------------------------------------------------
fast_table_matrix <- function(x, y) {
  # 确定矩阵维度（假设x和y是正整数）
  rows <- max(x)
  cols <- max(y)
  
  # 创建零矩阵
  mat <- matrix(0L, nrow = rows, ncol = cols)
  
  # 通过将x和y绑定为两列的索引矩阵，R可以一次性定位所有要增加的单元格
  # 然后我们用table()统计每个坐标出现的次数，这是一个非常快的操作
  counts <- table(x, y)
  
  # 将这些计数填充到预先分配好的矩阵中
  # row.names和colnames是字符串，需要转换回数字作为索引
  row_idx <- as.integer(rownames(counts))
  col_idx <- as.integer(colnames(counts))
  
  # 填充矩阵
  # 这里需要一个更高效的填充方式，让我们改进一下函数
  # 一个简单的循环在这里反而更清晰和高效
  for (i in 1:length(x)) {
    mat[x[i], y[i]] <- mat[x[i], y[i]] + 1L
  }

  return(mat)
}

## ----benchmark_tables---------------------------------------------------------
# 确保两个函数的结果是一致的
tbl_base <- table(x, y)
tbl_matrix <- fast_table_matrix(x, y)

# all.equal比较两个对象是否近似相等
# 我们需要先将 table 对象转换为 matrix
all.equal(as.matrix(tbl_base), tbl_matrix)


# 进行基准测试
bm_results <- microbenchmark(
  Base_Table = table(x, y),
  Matrix_R   = fast_table_matrix(x, y),
  times = 25L # 运行25次以获得稳定结果
)

print(bm_results)

## ----benchmark_chisq----------------------------------------------------------
# 基准测试卡方检验的两种方式
chisq_bm <- microbenchmark(
  Standard_Chisq = chisq.test(x, y),
  Fast_Chisq     = {
    tbl <- fast_table_matrix(x, y)
    chisq.test(tbl)
  },
  times = 25L
)

print(chisq_bm)

