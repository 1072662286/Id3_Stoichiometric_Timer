library(ggplot2)
# 假设 df_sc 包含 Id3 和用 pseudotime 生成的 batch_new 列
df_sc$batch_new <- as.factor(ceiling(as.numeric(df_sc$pseudotime)))

p_batch_defense <- ggplot(df_sc, aes(x = batch_new, y = Id3)) +
  geom_boxplot(fill = "#FFB6C1", alpha = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 2, color = "#E41A1C", alpha = 0.6) +
  theme_classic(base_size = 14) +
  labs(title = "Id3 expression dynamics across 8 differentiation batches",
       subtitle = "Distribution of single-cell Id3 expression in each sequential timepoint",
       x = "Differentiation Pseudotime (Bins 1-8)",
       y = "Id3 Expression (log10 FPKM)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))
print(p_batch_defense)