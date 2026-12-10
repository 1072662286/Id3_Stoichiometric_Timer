library(ChIPseeker)
# 假设 peakAnno 是 annotatePeak 的结果
p_fig2b <- plotAnnoBar(peakAnno) + 
  labs(title = "Genomic Distribution of SMAD1/5 Peaks", x = "Percentage", y = "Feature") +
  theme_classic(base_size = 12) +
  theme(legend.title = element_blank())
print(p_fig2b)