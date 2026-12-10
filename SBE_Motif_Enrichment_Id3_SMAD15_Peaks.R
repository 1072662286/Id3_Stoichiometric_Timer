library(ggplot2)
library(tidyr)

motif_counts <- data.frame(
  Peak = factor(c("Distal enhancer\n(-43 kb)", "Proximal promoter\n(-3 kb)", "Proximal promoter\n(+2.8 kb)"),
                levels = c("Distal enhancer\n(-43 kb)", "Proximal promoter\n(-3 kb)", "Proximal promoter\n(+2.8 kb)")),
  Forward = c(4, 3, 3), Reverse = c(0, 1, 3)
)
motif_long <- pivot_longer(motif_counts, cols = c("Forward", "Reverse"), names_to = "Motif", values_to = "Count")

p2c <- ggplot(motif_long, aes(x = Peak, y = Count, fill = Motif)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = Count), position = position_dodge(width = 0.7), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("Forward" = "#E31A1C", "Reverse" = "#1F78B4"),
                    labels = c("Forward (GTCT)", "Reverse (AGAC)")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(title = "SBE Motif Enrichment at Id3 Peaks", x = NULL, y = "SBE Motif Count") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p2c)