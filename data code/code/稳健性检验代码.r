# 稳健性检验

# 1. 读取数据
library(readxl)
DATA <- read_excel("./最终波动率数据.xlsx")

# 2. 数据预处理
date_col <- DATA[, 1]
Y <- as.matrix(DATA[, -1])
colnames(Y) <- colnames(DATA)[-1]
n <- nrow(Y)
k <- ncol(Y)

# 3. 创建输出目录
output_dir <- "稳健性检验结果-终版"
dir.create(output_dir, showWarnings = FALSE)

# 4. 基础总溢出指数计算（相关系数法）
cor_matrix <- cor(Y, use = "pairwise.complete.obs")
total_correlation <- sum(abs(cor_matrix))
diag_correlation <- sum(abs(diag(cor_matrix)))
total_spillover <- 100 * (total_correlation - diag_correlation) / total_correlation

# 5. 分时期稳健性检验
period1 <- 1:floor(n/3)
period2 <- (floor(n/3)+1):floor(2*n/3)
period3 <- (floor(2*n/3)+1):n

calc_period_spillover <- function(period_indices) {
  period_data <- Y[period_indices, ]
  period_cor <- cor(period_data, use = "pairwise.complete.obs")
  total <- sum(abs(period_cor))
  diag_val <- sum(abs(diag(period_cor)))
  100 * (total - diag_val) / total
}

spillover_p1 <- calc_period_spillover(period1)
spillover_p2 <- calc_period_spillover(period2)
spillover_p3 <- calc_period_spillover(period3)

period_avg <- mean(c(spillover_p1, spillover_p2, spillover_p3))
period_sd <- sd(c(spillover_p1, spillover_p2, spillover_p3))
period_cv <- (period_sd / period_avg) * 100

# 6. 滚动窗口稳健性检验
window_size <- 200
if (n > window_size) {
  n_windows <- n - window_size + 1
  window_spillovers <- numeric(n_windows)
  
  for (i in 1:n_windows) {
    window_data <- Y[i:(i+window_size-1), ]
    window_cor <- cor(window_data, use = "pairwise.complete.obs")
    
    if (all(!is.na(window_cor))) {
      total_window <- sum(abs(window_cor))
      diag_window <- sum(abs(diag(window_cor)))
      window_spillovers[i] <- 100 * (total_window - diag_window) / total_window
    }
  }
  
  window_avg <- mean(window_spillovers, na.rm = TRUE)
  window_sd <- sd(window_spillovers, na.rm = TRUE)
  window_cv <- (window_sd / window_avg) * 100
}

# 7. 变量重要性分析
variable_contributions <- numeric(k)
names(variable_contributions) <- colnames(Y)

for (i in 1:k) {
  var_correlations <- abs(cor_matrix[i, -i])
  variable_contributions[i] <- mean(var_correlations, na.rm = TRUE)
}

sorted_vars <- sort(variable_contributions, decreasing = TRUE)

# 8. 数据扰动检验
set.seed(123)
perturbation_levels <- c(0.01, 0.05, 0.10)
perturb_results <- numeric(length(perturbation_levels))

for (i in seq_along(perturbation_levels)) {
  perturbation <- perturbation_levels[i]
  Y_perturbed <- Y * (1 + rnorm(length(Y), 0, perturbation))
  
  perturb_cor <- cor(Y_perturbed, use = "pairwise.complete.obs")
  total_perturb <- sum(abs(perturb_cor))
  diag_perturb <- sum(abs(diag(perturb_cor)))
  perturb_spillover <- 100 * (total_perturb - diag_perturb) / total_perturb
  
  perturb_results[i] <- abs(perturb_spillover - total_spillover)
}

# 9. 结果汇总
results_summary <- data.frame(
  检验项目 = c("基础总溢出指数", "时期1溢出指数", "时期2溢出指数", 
               "时期3溢出指数", "时期间变异系数", "最大扰动差异"),
  数值 = c(
    sprintf("%.2f%%", total_spillover),
    sprintf("%.2f%%", spillover_p1),
    sprintf("%.2f%%", spillover_p2),
    sprintf("%.2f%%", spillover_p3),
    sprintf("%.2f%%", period_cv),
    sprintf("%.4f", max(perturb_results))
  ),
  评估 = c(
    "基准值",
    ifelse(abs(spillover_p1 - total_spillover) < 5, "稳定", "关注"),
    ifelse(abs(spillover_p2 - total_spillover) < 5, "稳定", "关注"),
    ifelse(abs(spillover_p3 - total_spillover) < 5, "稳定", "关注"),
    ifelse(period_cv < 15, "稳定", ifelse(period_cv < 25, "一般", "不稳定")),
    ifelse(max(perturb_results) < 0.01, "非常稳健", 
           ifelse(max(perturb_results) < 0.05, "稳健", "敏感"))
  )
)

# 10. 保存结果
write.csv(results_summary, 
          file = paste0(output_dir, "/稳健性检验汇总.csv"), 
          row.names = FALSE)

detailed_results <- list(
  基础总溢出指数 = total_spillover,
  分时期结果 = data.frame(
    时期 = c("时期1", "时期2", "时期3"),
    溢出指数 = c(spillover_p1, spillover_p2, spillover_p3)
  ),
  变量重要性 = data.frame(
    变量 = names(sorted_vars),
    贡献度 = as.numeric(sorted_vars)
  )
)

save(detailed_results, 
     file = paste0(output_dir, "/详细结果.RData"))

# 11. 输出关键结果
cat("稳健性检验完成！\n")
cat("基础总溢出指数:", round(total_spillover, 2), "%\n")
cat("时期间变异系数:", round(period_cv, 2), "%\n")
if (exists("window_cv")) {
  cat("滚动窗口变异系数:", round(window_cv, 2), "%\n")
}
cat("结果已保存至:", output_dir, "\n")