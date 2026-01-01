
library(igraph)

# 交互式导入邻接矩阵格式的CSV文件
adj_data <- read.csv(file.choose(), header = TRUE, row.names = 1, check.names = FALSE)
cat("数据维度:", dim(adj_data), "\n")

# 提取前8行8列资产数据（排除汇总行）
n_assets <- nrow(adj_data) - 4
assets <- rownames(adj_data)[1:n_assets]
adj_matrix <- adj_data[1:n_assets, 1:n_assets]

# 节点名称中英文映射 & 节点顺序定义
cn_to_en <- c(
  "黄金" = "Gold", "债券" = "Bond", "绿色债券" = "Green Bond", "外汇" = "Foreign",
  "绿色股票" = "Green Stock", "大宗商品" = "Commodity", "房地产" = "Estate", "股票" = "Stock"
)
node_order <- c("Gold", "Bond", "Green Bond", "Foreign", "Green Stock", "Commodity", "Estate", "Stock")

# 邻接矩阵转边列表（去除自环，仅保留权重>0的边）
edge_list <- data.frame()
for (i in 1:n_assets) {
  for (j in 1:n_assets) {
    if (i == j) next  # 跳过自环
    weight <- as.numeric(adj_matrix[i, j])
    if (!is.na(weight) && weight > 0) {
      edge_list <- rbind(edge_list, data.frame(
        vi = assets[i], vj = assets[j], weight = weight
      ))
    }
  }
}

# 中文节点转英文 & 映射为数字节点ID
edge_list$vi_en <- cn_to_en[edge_list$vi]
edge_list$vj_en <- cn_to_en[edge_list$vj]
node_mapping <- setNames(seq_along(node_order), node_order)
edge_list$vi_id <- node_mapping[edge_list$vi_en]
edge_list$vj_id <- node_mapping[edge_list$vj_en]

# 创建无向图并添加边
g <- make_empty_graph(n = length(node_order), directed = FALSE)
for (i in 1:nrow(edge_list)) {
  g <- add_edges(g, c(edge_list$vi_id[i], edge_list$vj_id[i]), weight = edge_list$weight[i])
}
g <- simplify(g, remove.loops = TRUE)  # 确保无自环

# 节点样式设置：自定义颜色
custom_colors <- c("#E57373", "#81C784", "#1E88E5", "#FFD54F", "#BA68C8", "#4DD0E1", "#FF8A65", "#009401")
V(g)$color <- custom_colors
V(g)$label <- node_order  # 节点标签为英文
V(g)$shape <- "circle"
V(g)$size <- 40
V(g)$label.color <- "black"
V(g)$label.font <- 2
V(g)$frame.color <- "darkgray"
V(g)$frame.width <- 2

# 边样式设置：按权重分档（宽度/颜色/线型/透明度）
weights <- E(g)$weight
weight_range <- range(weights)
quantiles <- quantile(weights, probs = seq(0, 1, by = 0.2))
cat("权重分位数（20%间隔）:\n")
print(quantiles)

# 1. 边宽度（1-8分档）
E(g)$width <- sapply(weights, function(w) {
  if (w <= quantiles[2]) 1.0 else if (w <= quantiles[3]) 2.5 else if (w <= quantiles[4]) 4.0 else if (w <= quantiles[5]) 6.0 else 8.0
})

# 2. 边颜色（起始节点色+权重渐变黑）
get_weight_color <- function(w, start_color) {
  pos <- (w - weight_range[1]) / (weight_range[2] - weight_range[1])
  rgb_start <- col2rgb(start_color)
  rgb_end <- col2rgb("#000000")
  mixed_rgb <- round(rgb_start * (1 - pos) + rgb_end * pos)
  mixed_rgb <- pmin(pmax(mixed_rgb, 0), 255)
  return(rgb(mixed_rgb[1], mixed_rgb[2], mixed_rgb[3], maxColorValue = 255))
}

# 3. 边透明度（权重越高越不透明）
alphas <- 0.2 + 0.8 * (weights - weight_range[1]) / (weight_range[2] - weight_range[1])

# 批量设置边颜色（含透明度）
edge_colors <- sapply(1:ecount(g), function(i) {
  base_color <- V(g)$color[ends(g, i)[1]]
  weight_color <- get_weight_color(weights[i], base_color)
  rgb_col <- col2rgb(weight_color, alpha = TRUE)
  rgb_col[4, 1] <- alphas[i] * 255
  return(rgb(rgb_col[1], rgb_col[2], rgb_col[3], rgb_col[4], maxColorValue = 255))
})
E(g)$color <- edge_colors

# 4. 边线型（点线/虚线/实线）
E(g)$lty <- sapply(weights, function(w) {
  if (w <= quantiles[3]) 3 else if (w <= quantiles[5]) 2 else 1
})

png(
  filename = "Asset_Network_Spillover.png",
  width = 1200, height = 1000, res = 150
)
par(mar = c(0, 0, 0, 0))  # 无边距，布局更紧凑

# 圆形布局绘图
layout_circle <- layout_in_circle(g, order = order(match(node_order, node_order)))
plot(g, layout = layout_circle,
     edge.width = E(g)$width, edge.lty = E(g)$lty, edge.curved = 0)

# 添加图例
# 权重分档图例
legend("bottomright", 
       legend = c(
         paste0("最低20% (≤", round(quantiles[2], 2), ")"),
         paste0("20%-40% (≤", round(quantiles[3], 2), ")"),
         paste0("40%-60% (≤", round(quantiles[4], 2), ")"),
         paste0("60%-80% (≤", round(quantiles[5], 2), ")"),
         paste0("最高20% (>", round(quantiles[5], 2), ")")
       ),
       lwd = c(1.0, 2.5, 4.0, 6.0, 8.0),
       lty = c(3, 3, 2, 2, 1),
       col = "gray50", cex = 0.8, bty = "n",
       title = "边权重分类", title.adj = 0)

# 节点类型图例
legend("bottomleft", 
       legend = node_order,
       pch = 21, pt.bg = custom_colors, pt.cex = 1.5,
       cex = 0.8, bty = "n", title = "资产类型", title.adj = 0)

dev.off()
cat("图片已保存至:", getwd(), "/Asset_Network_Spillover.png\n")