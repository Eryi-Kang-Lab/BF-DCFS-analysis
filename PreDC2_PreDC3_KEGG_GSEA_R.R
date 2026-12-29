library(tidyverse)

# ============================================================
# 预处理组 KEGG-GSEA 新图：统一 R 流程结果
# 版式与旧版一致，图例使用审慎的富集方向表述
# 不覆盖旧版公司结果图
# ============================================================

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 1. 读取统一 R 流程的新结果
# ------------------------------------------------------------

dc2_file <- file.path(
  "results",
  "PreDC2LPS_vs_LPS_KEGG_GSEA_R_target_pathways.csv"
)

dc3_file <- file.path(
  "results",
  "PreDC3LPS_vs_LPS_KEGG_GSEA_R_target_pathways.csv"
)

dc2_raw <- readr::read_csv(
  dc2_file,
  show_col_types = FALSE
)

dc3_raw <- readr::read_csv(
  dc3_file,
  show_col_types = FALSE
)

# ------------------------------------------------------------
# 2. 保留与旧图相同的 11 条代表性通路
# ------------------------------------------------------------

selected_pathways <- c(
  "RIG-I-like receptor signaling pathway",
  "Toll-like receptor signaling pathway",
  "NF-kappa B signaling pathway",
  "TNF signaling pathway",
  "IL-17 signaling pathway",
  "NOD-like receptor signaling pathway",
  "Cytosolic DNA-sensing pathway",
  "JAK-STAT signaling pathway",
  "Biosynthesis of unsaturated fatty acids",
  "Peroxisome",
  "PPAR signaling pathway"
)

plot_data <- dplyr::bind_rows(
  dc2_raw %>% dplyr::mutate(Conc = "2%"),
  dc3_raw %>% dplyr::mutate(Conc = "3%")
) %>%
  dplyr::filter(
    Description %in% selected_pathways
  ) %>%
  dplyr::select(
    Pathway = Description,
    Conc,
    NES,
    FDRq = p.adjust
  )

# 检查每组是否都有 11 条通路
pathway_check <- plot_data %>%
  dplyr::count(Conc)

print(pathway_check)

if (
  nrow(pathway_check) != 2 ||
  any(pathway_check$n != 11)
) {
  stop("每个浓度应有 11 条代表性通路，请检查输入结果。")
}

# ------------------------------------------------------------
# 3. 固定旧版通路顺序、分面顺序及图例顺序
# ------------------------------------------------------------

plot_data <- plot_data %>%
  dplyr::mutate(
    # factor 水平反向设置，使图中从上到下与旧版一致
    Pathway = factor(
      Pathway,
      levels = rev(selected_pathways)
    ),
    Conc = factor(
      Conc,
      levels = c("2%", "3%")
    ),
    Direction = ifelse(
      NES < 0,
      "Negative enrichment after pretreatment",
      "Positive enrichment after pretreatment"
    ),
    Direction = factor(
      Direction,
      levels = c(
        "Negative enrichment after pretreatment",
        "Positive enrichment after pretreatment"
      )
    ),
    Label_y = ifelse(
      NES >= 0,
      NES + 0.04,
      NES - 0.04
    )
  )

# ------------------------------------------------------------
# 4. 绘图：恢复旧版标题、完整通路名、网格和外框
# ------------------------------------------------------------

gsea_plot <- ggplot(
  plot_data,
  aes(
    x = Pathway,
    y = NES,
    fill = Direction
  )
) +
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.65
  ) +
  geom_col(
    width = 0.65
  ) +
  geom_text(
    aes(
      y = Label_y,
      label = sprintf("%.2f", NES)
    ),
    hjust = ifelse(
      plot_data$NES >= 0,
      0,
      1
    ),
    size = 3.2,
    color = "black"
  ) +
  coord_flip(
    ylim = c(-2.25, 2.25),
    clip = "off"
  ) +
  facet_grid(
    . ~ Conc
  ) +
  scale_fill_manual(
    values = c(
      "Negative enrichment after pretreatment" = "#D94B45",
      "Positive enrichment after pretreatment" = "#2F6F9F"
    ),
    breaks = c(
      "Negative enrichment after pretreatment",
      "Positive enrichment after pretreatment"
    ),
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = c(-2, -1, 0, 1, 2),
    limits = c(-2.25, 2.25)
  ) +
  labs(
    title = paste0(
      "Representative GSEA of KEGG pathways ",
      "(PreDCxLPS versus LPS)"
    ),
    x = NULL,
    y = "Normalized enrichment score (NES)",
    fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 13,
      face = "bold",
      color = "black",
      margin = margin(b = 7)
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 11,
      color = "black",
      margin = margin(t = 5)
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.45
    ),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(
      size = 9,
      color = "black"
    ),
    legend.key = element_blank(),
    legend.key.size = grid::unit(0.45, "cm"),
    legend.spacing.x = grid::unit(0.25, "cm"),
    legend.margin = margin(b = 3),
    panel.grid.major.x = element_line(
      color = "#E8E8E8",
      linewidth = 0.45
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.55
    ),
    strip.background = element_rect(
      fill = "#E5E5E5",
      color = "black",
      linewidth = 0.55
    ),
    strip.text = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    panel.spacing = grid::unit(0.35, "lines"),
    plot.margin = margin(
      t = 7,
      r = 8,
      b = 7,
      l = 7
    )
  )

# 在 RStudio 中显示
print(gsea_plot)

# ------------------------------------------------------------
# 5. 另存为新文件，不覆盖旧图
# ------------------------------------------------------------

pdf_file <- file.path(
  getwd(),
  "figures",
  "Fig_PreDC2LPS_PreDC3LPS_KEGG_GSEA_R.pdf"
)

png_file <- file.path(
  getwd(),
  "figures",
  "Fig_PreDC2LPS_PreDC3LPS_KEGG_GSEA_R.png"
)

data_file <- file.path(
  getwd(),
  "results",
  "PreDC2LPS_PreDC3LPS_KEGG_GSEA_R_plot_data.csv"
)

# 与旧版相同的画布比例
ggplot2::ggsave(
  filename = pdf_file,
  plot = gsea_plot,
  width = 10.5,
  height = 5.6,
  units = "in",
  device = grDevices::cairo_pdf
)

ggplot2::ggsave(
  filename = png_file,
  plot = gsea_plot,
  width = 10.5,
  height = 5.6,
  units = "in",
  dpi = 600,
  bg = "white"
)

# 保存实际绘图数据，便于追溯
readr::write_csv(
  plot_data,
  data_file
)

cat("\n新版预处理组 KEGG-GSEA 图已保存：\n")
cat(normalizePath(pdf_file), "\n")
cat(normalizePath(png_file), "\n")

cat("\n实际绘图数据已保存：\n")
cat(normalizePath(data_file), "\n")

cat("\n旧版公司 GSEA 图没有被覆盖。\n")