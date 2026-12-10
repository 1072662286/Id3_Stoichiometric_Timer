library(ggplot2)
# 假设数据框叫 df_late（包含 >60h 的 Time, Gene, Expression）
df_late$Gene <- factor(df_late$Gene, levels = c("Id1", "Id2", "Id3"))
gene_colors <- c("Id1" = "#E41A1C", "Id2" = "#377EB8", "Id3" = "#4DAF4A")

p_fig1b <- ggplot(df_late, aes(x = Gene, y = Expression, fill = Gene)) +
  stat_summary(fun = mean, geom = "bar", width = 0.6, color = "black", linewidth = 0.5, alpha = 0.7) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, linewidth = 0.6) +
  geom_jitter(width = 0.15, size = 2.5, shape = 21, color = "black", stroke = 0.5, alpha = 0.8) +
  scale_fill_manual(values = gene_colors) +
  scale_y_continuous(limits = c(0, 8), expand = c(0, 0)) +
  # 添加显著性标记
  annotate("segment", x = 1, xend = 3, y = 7.2, yend = 7.2, color = "black", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1, y = 7.1, yend = 7.2, color = "black", linewidth = 0.5) +
  annotate("segment", x = 3, xend = 3, y = 7.1, yend = 7.2, color = "black", linewidth = 0.5) +
  annotate("text", x = 2, y = 7.4, label = "*", size = 8, fontface = "bold") +
  labs(x = "Gene", y = "Expression (log2 FPKM)") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(face = "bold", color = "black"))
print(p_fig1b)