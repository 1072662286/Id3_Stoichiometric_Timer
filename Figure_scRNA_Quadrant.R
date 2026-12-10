# 画图
p2_optimized <- ggplot(plot_df, aes(x = Id3, y = Pax6, color = factor(pseudotime))) +
  geom_jitter(width = 0.05, height = 0.05, size = 3, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red", alpha = 0.5) +
  scale_color_viridis_d(name = "Pseudotime\n(Batch)", option = "D") +
  theme_classic(base_size = 14) +
  labs(
    x = "Id3 Expression (log10 FPKM)", 
    y = "Pax6 Expression (log10 FPKM)",
    title = "Single-cell expression of Id3 vs Pax6"
  ) +
  annotate("text", x = max(plot_df$Id3)*0.7, y = 0.2, 
           label = "Early state:\nId3 high / Pax6 low", color = "black", size = 4.5) +
  annotate("text", x = 0.2, y = max(plot_df$Pax6)*0.9, 
           label = "Late state:\nId3 low / Pax6 high", color = "black", size = 4.5)

print(p2_optimized)