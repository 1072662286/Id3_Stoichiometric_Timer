# 准备数据 (复用上面的 plot_df_long，如果你在运行第三步时已经生成，可跳过这两行)
plot_df_long <- pivot_longer(plot_df_full, cols = c("Id3", "Pax6", "Neurod1"), names_to = "Gene", values_to = "Expression")
plot_df_long$Gene <- factor(plot_df_long$Gene, levels = c("Id3", "Pax6", "Neurod1"))

# 画图
p_trajectory_curve <- ggplot(plot_df_long, aes(x = pseudotime, y = Expression, color = Gene)) +
  # Loess 平滑曲线，加入 span 控制平滑度
  geom_smooth(method = "loess", se = TRUE, alpha = 0.2, linewidth = 1.5, span = 0.75) +
  # 真实散点
  geom_jitter(width = 0.15, size = 2, alpha = 0.4) +
  scale_color_manual(values = c("Id3" = "#E31A1C", "Pax6" = "#1F78B4", "Neurod1" = "#FF7F00")) +
  theme_classic(base_size = 15) +
  labs(
    x = "Differentiation Pseudotime (Batch 1-8)", 
    y = "Expression (log10 FPKM)",
    title = "Single-cell Expression Dynamics"
  ) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(p_trajectory_curve)