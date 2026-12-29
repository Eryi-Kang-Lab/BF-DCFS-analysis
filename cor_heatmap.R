library(tidyverse)
library(pheatmap)
library(grid)

# ============================================================
# 0. 关闭所有遗留图形设备，避免图片相互覆盖或串图
# ============================================================

while (dev.cur() > 1) {
  dev.off()
}

# 自动建立输出文件夹
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取并检查相关性矩阵
# ============================================================

cor_raw <- read.delim(
  "data/cor_heatmap.xls",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 转换为矩阵
cor_mat <- cor_raw %>%
  tibble::column_to_rownames("Sample") %>%
  as.matrix()

storage.mode(cor_mat) <- "numeric"

# 查看矩阵维度，应为 24 × 24
cat("相关性矩阵维度：", dim(cor_mat), "\n")

if (nrow(cor_mat) != 24 || ncol(cor_mat) != 24) {
  stop("相关性矩阵不是 24 × 24，请检查 cor_heatmap.xls。")
}

# 检查行名和列名是否对应同一组样本
if (!setequal(rownames(cor_mat), colnames(cor_mat))) {
  stop("相关性矩阵的行名与列名不一致，请检查输入文件。")
}

# ============================================================
# 2. 样本分组注释：保持原来的设置
# ============================================================

sample_groups <- c(
  rep("Control", 4),
  rep("LPS", 4),
  rep("DC2", 4),
  rep("DC3", 4),
  rep("PreDC2LPS", 4),
  rep("PreDC3LPS", 4)
)

annotation_col <- data.frame(
  Group = sample_groups,
  row.names = colnames(cor_mat)
)

ann_colors <- list(
  Group = c(
    "Control" = "#BFBFBF",
    "LPS" = "#D95F59",
    "DC2" = "#8FB4D9",
    "DC3" = "#3D7EAA",
    "PreDC2LPS" = "#7BC796",
    "PreDC3LPS" = "#3F9E69"
  )
)

# ============================================================
# 3. 只生成一次相关性热图
#    数据、聚类方法、颜色和尺寸均与原图保持一致
# ============================================================

cor_heatmap <- pheatmap(
  cor_mat,
  color = colorRampPalette(
    c("#3D7EAA", "white", "#D95F59")
  )(100),
  clustering_method = "complete",
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 8,
  border_color = NA,
  main = "Sample correlation heatmap"
)

# ============================================================
# 4. 从同一个热图对象导出 PDF 和 PNG
# ============================================================

pdf_file <- file.path(
  getwd(), "figures", "Fig4_sample_correlation_heatmap.pdf"
)

png_file <- file.path(
  getwd(), "figures", "Fig4_sample_correlation_heatmap.png"
)

# ---------- 保存单页矢量 PDF ----------

grDevices::pdf(
  file = pdf_file,
  width = 7.2,
  height = 6.2,
  onefile = FALSE,
  useDingbats = FALSE
)

grid::grid.newpage()
grid::grid.draw(cor_heatmap$gtable)

grDevices::dev.off()

# ---------- 保存高分辨率 PNG ----------

grDevices::png(
  filename = png_file,
  width = 7.2,
  height = 6.2,
  units = "in",
  res = 600
)

grid::grid.newpage()
grid::grid.draw(cor_heatmap$gtable)

grDevices::dev.off()

# ============================================================
# 5. 输出实际保存路径，确认文件已更新
# ============================================================

cat("\n相关性热图 PDF 已保存至：\n")
cat(normalizePath(pdf_file), "\n")

cat("\n相关性热图 PNG 已保存至：\n")
cat(normalizePath(png_file), "\n")

cat("\nPDF 文件大小（字节）：", file.info(pdf_file)$size, "\n")
cat("PNG 文件大小（字节）：", file.info(png_file)$size, "\n")