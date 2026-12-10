library(ggplot2)
# 假设 null_df 是包含 Random_R 的数据框，observed_cor 是实际 R 值
p_fig3b <- ggplot(null_df, aes(x = Random_R)) +
  geom_histogram(bins = 35, fill = "#BDBDBD", color = "white", alpha = 0.8) +
  geom_vline(xintercept = observed_cor, color = "#E31A1C", linewidth = 1, linetype = "dashed") +
  annotate("text", x = observed_cor + 0.05, y = 100, 
           label = paste0("Observed R = ", round(observed_cor, 2)), 
           color = "#E31A1C", hjust = 0, fontface = "bold", size = 4.5) +
  labs(title = "Permutation Test (n = 1,000)", x = "Correlation Coefficient (R)", y = "Frequency") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))
print(p_fig3b)