library(ggplot2)
library(tidyr)
library(dplyr)

# ==========================================
# 第一部分：数据准备 (如果你的 plot_data_long 还在，可跳过)
# ==========================================
# 提取矩阵数据
expr_matrix <- as.matrix(expr_data$expr)
sub_expr <- log2(expr_matrix[c("Id3", "Tcf3"), ] + 1)
ratio <- sub_expr["Id3", ] - sub_expr["Tcf3", ]

plot_data <- data.frame(
  Time = colnames(sub_expr),
  Id3 = as.numeric(sub_expr["Id3", ]),
  Tcf3 = as.numeric(sub_expr["Tcf3", ]),
  Ratio = as.numeric(ratio)
)
plot_data$Time <- as.numeric(gsub("[^0-9.]", "", plot_data$Time))
plot_data <- plot_data[order(plot_data$Time), ]
plot_data_long <- pivot_longer(plot_data, cols = c("Id3", "Tcf3", "Ratio"), 
                               names_to = "Variable", values_to = "Expression")

# ==========================================
# 第二部分：画图与导出（完美版）
# ==========================================
p_final <- ggplot(plot_data_long, aes(x = Time, y = Expression, color = Variable)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # 分面设置：按基因分成三列，且 Y 轴各自独立
  facet_wrap(~ Variable, scales = "free_y", ncol = 3) +
  
  # 配色设置
  scale_color_manual(values = c("Id3" = "#E64B35", "Tcf3" = "#4DBBD5", "Ratio" = "#00A087")) +
  
  # X 轴刻度优化：只在关键节点显示数字
  scale_x_continuous(breaks = c(0, 8, 24, 48, 72, 100, 150, 200)) +
  
  # 添加 8h 的垂直虚线
  geom_vline(xintercept = 8, linetype = "dashed", color = "grey50", alpha = 0.7) +
  
  # 主题设置
  theme_bw() +
  labs(
    title = "Transcriptional Dynamics of Id3, Tcf3 and their Ratio",
    x = "Differentiation Time (Hours)",
    y = "log2 Expression (FPKM) / Ratio"
  ) +
  theme(
    legend.position = "none", # 分面图不需要图例
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(size = 11, color = "black"),
    # 【关键修复】倾斜 X 轴标签，解决拥挤重叠问题
    axis.text.x = element_text(angle = 45, hjust = 1), 
    axis.title = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  )

# 预览
print(p_final)

# 导出到 F 盘
ggsave("F:/mESC_project/Final_Id3_Tcf3_Faceted_Clean.pdf", plot = p_final, width = 10, height = 4.5)
ggsave("F:/mESC_project/Final_Id3_Tcf3_Faceted_Clean.png", plot = p_final, width = 10, height = 4.5, dpi = 300)