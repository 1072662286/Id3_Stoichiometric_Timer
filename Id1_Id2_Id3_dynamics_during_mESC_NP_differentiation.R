library(ggplot2)
# 假设你的数据框叫 df_long1（包含 Time, Gene, Expression 列）
genes <- c("Id1", "Id2", "Id3")
df_long1$Gene <- factor(df_long1$Gene, levels = genes)

# 基础折线图
p1a <- ggplot(df_long1, aes(x = Time, y = Expression, color = Gene, group = Gene)) +
  geom_line(linewidth = 0.8) + 
  geom_point(size = 2.5) +
  scale_color_manual(values = c("Id1" = "#E41A1C", "Id2" = "#377EB8", "Id3" = "#4DAF4A")) +
  labs(x = "Differentiation time (hours)", y = "Expression (Cleaned Data)") +
  theme_classic(base_size = 14)

# 添加三个阶段的背景色块和文字
p1a_annotated <- p1a + 
  annotate("rect", xmin = 0, xmax = 24, ymin = -Inf, ymax = Inf, alpha = 0.1, fill = "blue") +
  annotate("text", x = 12, y = 5.5, label = "Exit pluripotency", size = 3.5, angle = 90, fontface = "bold") +
  annotate("rect", xmin = 24, xmax = 60, ymin = -Inf, ymax = Inf, alpha = 0.1, fill = "green") +
  annotate("text", x = 42, y = 5.5, label = "Neural induction", size = 3.5, angle = 90, fontface = "bold") +
  annotate("rect", xmin = 60, xmax = 220, ymin = -Inf, ymax = Inf, alpha = 0.1, fill = "orange") +
  annotate("text", x = 140, y = 6.8, label = "Neural progenitor maturation", size = 4, fontface = "bold")
print(p1a_annotated)