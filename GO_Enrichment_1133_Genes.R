# 1. 读取表达数据
# 确保你的工作目录正确，且 SFEB_cleaned_data.rds 文件在这个目录下
expr_data <- readRDS("SFEB_cleaned_data.rds")
expr_matrix <- as.matrix(expr_data$expr)

# 2. 清理数据：过滤掉全为 NA 的行
keep_rows <- rowSums(!is.na(expr_matrix)) > 1
expr_clean <- expr_matrix[keep_rows, ]

# 3. 计算所有基因之间的 Pearson 相关系数 (基于 14 个时间点)
cat("正在计算全基因组相关性矩阵，请稍候...\n")
cor_matrix <- cor(t(expr_clean), use = "pairwise.complete.obs")

# 4. 提取 Id3 与所有其他基因的相关系数
pcc_values <- cor_matrix["Id3", ]

# 剔除 Id3 与自己 (相关系数为 1)
pcc_values <- pcc_values[names(pcc_values) != "Id3"]

# 清理可能存在的 NaN 或 NA 值
pcc_values <- pcc_values[!is.na(pcc_values)]

# 5. 筛选出高度负相关的基因 (PCC < -0.6)
neg_module <- names(pcc_values)[pcc_values < -0.6]
print(paste("成功提取到", length(neg_module), "个与 Id3 高度负相关的基因。"))

# 6. 将基因名和对应的相关系数保存为一个表格，导出到 F 盘
# 这样不仅有了基因名，还有具体的 PCC 值，作为补充材料更严谨
neg_df <- data.frame(
  Gene = neg_module,
  PCC = as.numeric(pcc_values[neg_module])
)

# 按照相关性从强到弱排序 (PCC 越小越靠前)
neg_df <- neg_df[order(neg_df$PCC), ]

# 导出为 CSV 文件
write.csv(neg_df, "F:/mESC_project/Id3_Negative_Genes_1133.csv", row.names = FALSE)

print("🎉 基因列表及 PCC 值已成功保存到 F 盘：Id3_Negative_Genes_1133.csv")
# 加载所需的包
library(clusterProfiler)
library(org.Mm.eg.db)
library(ggplot2)

# 1. 将 1133 个基因的 Symbol 转换为 Entrez ID
# 这里的 neg_module 就是你之前跑出的 1133 个基因的列表
gene_df <- bitr(neg_module, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gene_list <- gene_df$ENTREZID

# 2. 进行 GO 富集分析 (重点关注生物学过程 Biological Process)
cat("正在进行 GO 富集分析，请稍候...\n")
ego <- enrichGO(gene          = gene_list,
                OrgDb         = org.Mm.eg.db,
                ont           = "BP",       # BP 代表 Biological Process
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.05,
                readable      = TRUE)       # 将结果里的 ID 转回基因名

# 3. 画出气泡图 (Dotplot)
# showCategory = 15 表示展示 p 值最小的前 15 个条目
p_go <- dotplot(ego, showCategory = 15) + 
  ggtitle("GO Enrichment: Id3 Negative Co-expression Module (1133 genes)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 4. 保存图片到 F 盘 (直接输出，不在屏幕上渲染)
ggsave("F:/mESC_project/GO_Enrichment_1133_Genes.pdf", plot = p_go, width = 8, height = 6)
ggsave("F:/mESC_project/GO_Enrichment_1133_Genes.png", plot = p_go, width = 8, height = 6, dpi = 300)

print("🎉 富集气泡图已保存到 F 盘！")