library(tidyverse)
library(pheatmap)
library(grid)

# ============================================================
# 0. 关闭所有遗留图形设备，避免其他图被写入同一个 PDF
# ============================================================

while (dev.cur() > 1) {
  dev.off()
}

# 确认当前工作目录
getwd()

# 自动建立输出文件夹
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取标准化表达矩阵
# ============================================================

expr <- read.delim(
  "data/normalized_counts.xls",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 样本列：顺序与之前完全一致
sample_cols <- c(
  "Control.1", "Control.2", "Control.3", "Control.4",
  "LPS.1", "LPS.2", "LPS.3", "LPS.4",
  "DC2.1", "DC2.2", "DC2.3", "DC2.4",
  "DC3.1", "DC3.2", "DC3.3", "DC3.4",
  "PreDC2LPS.1", "PreDC2LPS.2", "PreDC2LPS.3", "PreDC2LPS.4",
  "PreDC3LPS.1", "PreDC3LPS.2", "PreDC3LPS.3", "PreDC3LPS.4"
)

# 关键基因：保持原来的 13 个基因
key_genes <- c(
  "Il6", "Tnf", "Cxcl2", "Il12b", "Il23a",
  "Socs3", "Hmox1", "Cat", "Gclm",
  "Pfkfb3", "Pdk1", "Scd2", "Fads2"
)

# 检查样本列是否全部存在
missing_samples <- setdiff(sample_cols, colnames(expr))

if (length(missing_samples) > 0) {
  stop(
    "以下样本列不存在：",
    paste(missing_samples, collapse = ", ")
  )
}

# ============================================================
# 2. 提取关键基因并检查是否完整
# ============================================================

expr_key <- expr %>%
  dplyr::filter(Gene %in% key_genes) %>%
  dplyr::select(Gene, dplyr::all_of(sample_cols))

# 显示实际找到的基因数，应为 13
cat("找到的关键基因数：", nrow(expr_key), "\n")

# 检查缺失基因
missing_genes <- setdiff(key_genes, expr_key$Gene)

if (length(missing_genes) > 0) {
  stop(
    "以下关键基因未匹配到：",
    paste(missing_genes, collapse = ", ")
  )
}

# 转换为表达矩阵
mat_key <- expr_key %>%
  tibble::column_to_rownames("Gene") %>%
  as.matrix()

# 确保为数值矩阵
storage.mode(mat_key) <- "numeric"

# 按基因进行 Z-score 标准化
mat_z <- t(scale(t(mat_key)))

# 检查是否存在无法计算 Z-score 的基因
if (any(!is.finite(mat_z))) {
  stop("Z-score 矩阵中存在 NA 或无穷值，请检查是否存在零方差基因。")
}

# ============================================================
# 3. 样本分组注释
# ============================================================

sample_group <- dplyr::case_when(
  grepl("^Control", sample_cols) ~ "Control",
  grepl("^LPS", sample_cols) ~ "LPS",
  grepl("^DC2", sample_cols) ~ "DC2",
  grepl("^DC3", sample_cols) ~ "DC3",
  grepl("^PreDC2LPS", sample_cols) ~ "PreDC2LPS",
  grepl("^PreDC3LPS", sample_cols) ~ "PreDC3LPS",
  TRUE ~ "Other"
)

annotation_col <- data.frame(
  Group = sample_group,
  row.names = sample_cols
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
# 4. 只生成一次热图对象
# ============================================================

heatmap_plot <- pheatmap(
  mat_z,
  color = colorRampPalette(
    c("#3D7EAA", "white", "#D95F59")
  )(100),
  clustering_method = "complete",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize = 9,
  fontsize_row = 9,
  fontsize_col = 8,
  border_color = NA,
  main = "Key gene expression heatmap"
)

# ============================================================
# 5. 从同一个热图对象导出 PDF 和 PNG
# ============================================================

pdf_file <- file.path(
  getwd(), "figures", "Fig4_key_gene_heatmap.pdf"
)

png_file <- file.path(
  getwd(), "figures", "Fig4_key_gene_heatmap.png"
)

# ---------- 保存单页矢量 PDF ----------

grDevices::pdf(
  file = pdf_file,
  width = 7.2,
  height = 5.6,
  onefile = FALSE,
  useDingbats = FALSE
)

grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)

grDevices::dev.off()

# ---------- 保存高分辨率 PNG ----------

grDevices::png(
  filename = png_file,
  width = 7.2,
  height = 5.6,
  units = "in",
  res = 600
)

grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)

grDevices::dev.off()

# ============================================================
# 6. 输出实际保存位置并检查文件
# ============================================================

cat("\n热图 PDF 已保存至：\n")
cat(normalizePath(pdf_file), "\n")

cat("\n热图 PNG 已保存至：\n")
cat(normalizePath(png_file), "\n")

cat("\nPDF 文件大小（字节）：", file.info(pdf_file)$size, "\n")
cat("PNG 文件大小（字节）：", file.info(png_file)$size, "\n")