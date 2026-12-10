# 1. 加载包（不需要 limma 了，直接算矩阵）
library(org.Mm.eg.db)
library(AnnotationDbi)

# 2. 设置路径
setwd("D:/mESC_project") 

# 3. 读取数据并提取 14 个单样本时序点
data_file <- "GSE85234_SFEB.CellPopulation.genes.fpkm.ComBat.txt.gz"
raw_data <- read.table(data_file, header = TRUE, row.names = 1, check.names = FALSE)

cols <- colnames(raw_data)
keep_cols <- grep("^t", cols, value = TRUE)
sfeb_bulk <- raw_data[, keep_cols]

time_str <- sub(".*t", "", keep_cols)       
time_str <- gsub("h", "", time_str)         
time_str <- gsub("-5", ".5", time_str)      
time_numeric <- as.numeric(time_str)

ord <- order(time_numeric)
sfeb_bulk <- sfeb_bulk[, ord]
time_numeric <- time_numeric[ord]

# 4. 清洗数据 (log2 + 基因名 + 过滤)
expr <- log2(as.matrix(sfeb_bulk) + 1)

if (grepl("ENSMUSG", rownames(expr)[1])) {
  symbols <- mapIds(org.Mm.eg.db, keys = rownames(expr), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  keep <- !is.na(symbols)
  expr <- expr[keep, ]
  rownames(expr) <- symbols[keep]
  expr <- expr[order(rowMeans(expr), decreasing = TRUE), ]
  expr <- expr[!duplicated(rownames(expr)), ]
}
keep_expressed <- rowSums(expr > 1) >= ceiling(0.7 * ncol(expr))
expr_filtered <- expr[keep_expressed, ]

# ==========================================
# 5. 核心分析：手工计算各时间点相对于 0h 的变化
# ==========================================
cat("\n开始计算时序变化（logFC 阈值设为 1，即变化 2 倍）...\n")

all_genes <- rownames(expr_filtered)
onset_time <- rep(Inf, length(all_genes)) 
direction <- rep("none", length(all_genes)) 

# 提取 0h 的表达量作为基线
baseline_0h <- expr_filtered[, 1]

# 从第 2 个时间点开始循环计算
for (i in 2:ncol(expr_filtered)) {
  # 计算该时间点与 0h 的差值 (这就是 logFC)
  current_logFC <- expr_filtered[, i] - baseline_0h
  current_time <- time_numeric[i]
  
  # 阈值：绝对值大于 1（即上调或下调 2 倍以上）
  sig_idx <- which(abs(current_logFC) > 1)
  
  for (idx in sig_idx) {
    if (onset_time[idx] == Inf) {
      onset_time[idx] <- current_time
      direction[idx] <- ifelse(current_logFC[idx] > 0, "Up", "Down")
    }
  }
}

onset_df <- data.frame(Gene = all_genes, OnsetTime = onset_time, Direction = direction)

# ==========================================
# 6. 寻找经典标志基因并筛选先行因子
# ==========================================
marker_genes <- c("Sox1", "Pax6", "Nestin")
marker_onset <- onset_df[onset_df$Gene %in% marker_genes, ]
cat("\n经典神经标志基因的变化起始时间 (h):\n")
print(marker_onset)

earliest_marker_time <- min(marker_onset$OnsetTime)
early_candidates <- onset_df[onset_df$OnsetTime < earliest_marker_time & onset_df$OnsetTime != Inf, ]

cat("\n早于经典标志基因", earliest_marker_time, "h 就发生显著变化(>2倍)的基因数量有:", nrow(early_candidates), "个\n")
cat("前 20 个最早变化的候选因子:\n")
print(head(early_candidates[order(early_candidates$OnsetTime), ], 20))

write.csv(onset_df, "Gene_onset_times.csv", row.names = FALSE)
cat("\n✔️ 所有基因的变化时间表已保存为 Gene_onset_times.csv\n")
# 把早于 8h 变化的候选因子全部保存出来，方便你在 Excel 里看
write.csv(early_candidates, "Early_candidates_480.csv", row.names = FALSE)

# 看看 1h 和 2h 变化的核心转录因子 (TF)
# 读取小鼠所有的转录因子列表（简单暴力的正则匹配，提取名字带有常见TF特征的）
# 这里我们直接过滤掉假基因、snoRNA，保留蛋白编码基因
clean_candidates <- early_candidates[!grepl("Rik|ps|Snor|Gt\\(|Mir", early_candidates$Gene), ]

cat("过滤掉假基因和小RNA后，剩下真正可干预的蛋白编码候选基因数量:", nrow(clean_candidates), "个\n")
cat("\n其中 1h-2h 内变化的最强候选前 50 个:\n")
print(head(clean_candidates[order(clean_candidates$OnsetTime), ], 50))

write.csv(clean_candidates, "Clean_Candidates.csv", row.names = FALSE)
# ==========================================
# 绘制核心“刹车因子”与“驱动因子”的时序表达折线图
# ==========================================
# 设定你要画的基因
plot_genes <- c("Id3", "Id4", "Hey1", "Pax6", "Sox1", "Neurod1")

# 从清洗好的矩阵中提取这些基因的数据
# 检查这些基因是否都在矩阵里
valid_genes <- plot_genes[plot_genes %in% rownames(expr_filtered)]

# 创建一个 PDF 文件用来保存图片
pdf("Brake_Factors_Expression.pdf", width = 8, height = 5)

# 画第一条线（Id3），并设置好坐标轴范围
plot(time_numeric, expr_filtered["Id3", ], type = "b", pch = 16, col = "red", lwd = 2,
     xlab = "Time (hours)", ylab = "Expression (log2 FPKM)", 
     main = "Expression Dynamics of Early Brake Factors",
     ylim = c(min(expr_filtered[valid_genes, ]), max(expr_filtered[valid_genes, ]) + 1),
     xaxt = "n") # 先不画X轴刻度

# 设置 X 轴刻度（把我们的 14 个时间点标出来）
axis(1, at = time_numeric, labels = time_numeric)

# 依次把其他基因的线加进去
colors <- c("red", "darkorange", "purple", "blue", "darkgreen", "black")
for (i in 2:length(valid_genes)) {
  lines(time_numeric, expr_filtered[valid_genes[i], ], type = "b", pch = 17, col = colors[i], lwd = 2)
}

# 添加图例
legend("topleft", legend = valid_genes, col = colors[1:length(valid_genes)], 
       pch = 16, lwd = 2, bty = "n")

# 关闭画布并保存
dev.off()

cat("✔️ 折线图已生成，保存在你的工作路径下：Brake_Factors_Expression.pdf\n")
