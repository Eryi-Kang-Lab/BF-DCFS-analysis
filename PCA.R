library(tidyverse)

# 读取标准化表达矩阵
expr <- read.delim("data/normalized_counts.xls", check.names = FALSE)

# 只保留24个样本列
sample_cols <- c(
  "Control.1", "Control.2", "Control.3", "Control.4",
  "LPS.1", "LPS.2", "LPS.3", "LPS.4",
  "DC2.1", "DC2.2", "DC2.3", "DC2.4",
  "DC3.1", "DC3.2", "DC3.3", "DC3.4",
  "PreDC2LPS.1", "PreDC2LPS.2", "PreDC2LPS.3", "PreDC2LPS.4",
  "PreDC3LPS.1", "PreDC3LPS.2", "PreDC3LPS.3", "PreDC3LPS.4"
)

# 检查这24列是否都在
setdiff(sample_cols, colnames(expr))

# 只保留 Gene + 24个样本列
expr_use <- expr %>%
  select(Gene, all_of(sample_cols))

# 转成矩阵
expr_mat <- expr_use %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# 检查维度：应该是 23581 x 24
dim(expr_mat)

# 分组信息
sample_group <- case_when(
  grepl("^Control", sample_cols) ~ "Control",
  grepl("^LPS", sample_cols) ~ "LPS",
  grepl("^DC2", sample_cols) ~ "DC2",
  grepl("^DC3", sample_cols) ~ "DC3",
  grepl("^PreDC2LPS", sample_cols) ~ "PreDC2LPS",
  grepl("^PreDC3LPS", sample_cols) ~ "PreDC3LPS",
  TRUE ~ "Other"
)

# 做PCA
pca <- prcomp(t(expr_mat), center = TRUE, scale. = TRUE)

# 提取PC1/PC2
pca_df <- as.data.frame(pca$x) %>%
  rownames_to_column("Sample") %>%
  mutate(Group = sample_group)

# 计算解释度
percent_var <- round(100 * (pca$sdev^2) / sum(pca$sdev^2), 2)

# 查看前5个主成分解释度
percent_var[1:5]

# 画图
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
  scale_color_manual(
    values = c(
      "Control" = "#BFBFBF",
      "LPS" = "#D95F59",
      "DC2" = "#8FB4D9",
      "DC3" = "#3D7EAA",
      "PreDC2LPS" = "#7BC796",
      "PreDC3LPS" = "#3F9E69"
    )
  ) +
  labs(
    title = "PCA of transcriptome samples",
    x = paste0("PC1 (", percent_var[1], "%)"),
    y = paste0("PC2 (", percent_var[2], "%)"),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10)
  )

print(p_pca)

# 保存PDF
ggsave(
  "figures/Fig4_PCA.pdf",
  p_pca,
  width = 6.8,
  height = 5.4,
  units = "in"
)

# 保存PNG
ggsave(
  "figures/Fig4_PCA.png",
  p_pca,
  width = 6.8,
  height = 5.4,
  units = "in",
  dpi = 600
)