#' @title 类型安全的并行迭代器 (vapply_map)
#' @description 结合了 `Map` 的并行迭代和 `vapply` 的类型安全简化特性。
#' @param FUN 应用于每个元素组合的函数。
#' @param FUN.VALUE 一个作为 FUN 返回值模板的广义向量，用于确定输出的类型和维度。
#' @param ... 一个或多个长度相同的向量或列表，作为并行迭代的数据源。
#' @return 一个向量或矩阵，其类型和维度由 `FUN.VALUE` 决定。
#' @export
vapply_map <- function(FUN, FUN.VALUE, ...) {
  dots <- list(...)
  if (length(dots) == 0) {
    if (length(FUN.VALUE) == 1) return(vector(typeof(FUN.VALUE), 0))
    return(matrix(typeof(FUN.VALUE), nrow = length(FUN.VALUE), ncol = 0))
  }
  
  n <- length(dots[[1]])
  if (n > 0 && !all(vapply(dots, length, integer(1)) == n)) {
    stop("All arguments in '...' must have the same length.")
  }
  
  if (n == 0) {
    if (length(FUN.VALUE) == 1) return(vector(typeof(FUN.VALUE), 0))
    return(matrix(typeof(FUN.VALUE), nrow = length(FUN.VALUE), ncol = 0))
  }
  
  vapply(seq_len(n), function(i) {
    args <- lapply(dots, `[[`, i)
    do.call(FUN, args)
  }, FUN.VALUE)
}

#' @title 快速计算卡方统计量
#' @description 仅当输入为两个数值型向量时，高效计算卡方统计量。假设输入向量无缺失值。
#' @param x,y 两个等长的数值型向量，代表类别。
#' @return 卡方检验统计量（数值）。
#' @export
fast_chisq_stat <- function(x, y) {
  observed <- table(x, y)
  row_sums <- rowSums(observed)
  col_sums <- colSums(observed)
  grand_total <- sum(observed)
  
  expected <- outer(row_sums, col_sums) / grand_total
  return(sum((observed - expected)^2 / expected))
}

#' @title 快速列联表矩阵生成
#' @description 通过预分配矩阵快速生成两个正整数向量的列联表。
#' @param x,y 正整数向量。
#' @return 一个频数矩阵。
#' @export
fast_table_matrix <- function(x, y) {
  rows <- max(x)
  cols <- max(y)
  mat <- matrix(0L, nrow = rows, ncol = cols)
  
  # 内部循环填充
  for (i in seq_along(x)) {
    mat[x[i], y[i]] <- mat[x[i], y[i]] + 1L
  }
  return(mat)
}