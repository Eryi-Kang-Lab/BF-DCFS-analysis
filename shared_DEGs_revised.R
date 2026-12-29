# ============================================================
# Fig.4 预处理组差异基因及共同差异基因统计
# 投稿图视觉修订版
# 新建脚本，例如：04_Fig4_shared_DEGs_revised.R
# ============================================================

library(tidyverse)

# 1. 读取原始差异表达结果 -----------------------------------
deg_2 <- read.delim(
  "data/PreDC2LPS_vs_LPS.xls",
  check.names = FALSE
)

deg_3 <- read.delim(
  "data/PreDC3LPS_vs_LPS.xls",
  check.names = FALSE
)

# 2. 按统一标准筛选差异基因 ---------------------------------
deg_cutoff <- function(df, comparison) {
  df %>%
    mutate(
      Gene = as.character(Gene),
      log2FC = as.numeric(log2FC),
      FDR = as.numeric(FDR),
      comparison = comparison
    ) %>%
    filter(
      !is.na(Gene),
      Gene != "",
      !is.na(log2FC),
      !is.na(FDR),
      FDR < 0.05,
      abs(log2FC) >= 1
    ) %>%
    mutate(
      direction = if_else(
        log2FC > 0,
        "Upregulated",
        "Downregulated"
      )
    )
}

deg_2_sig <- deg_cutoff(
  deg_2,
  "PreDC2LPS vs LPS"
)

deg_3_sig <- deg_cutoff(
  deg_3,
  "PreDC3LPS vs LPS"
)

# 如果同一基因存在多行，先检查，避免静默重复计数
if (anyDuplicated(deg_2_sig$Gene) ||
    anyDuplicated(deg_3_sig$Gene)) {
  stop(
    "筛选结果中存在重复Gene，请先核对重复记录，再进行计数。"
  )
}

# 3. 计算共同上调和共同下调基因 -----------------------------
shared_up <- intersect(
  deg_2_sig %>% filter(direction == "Upregulated") %>% pull(Gene),
  deg_3_sig %>% filter(direction == "Upregulated") %>% pull(Gene)
)

shared_down <- intersect(
  deg_2_sig %>% filter(direction == "Downregulated") %>% pull(Gene),
  deg_3_sig %>% filter(direction == "Downregulated") %>% pull(Gene)
)

n_2_total <- nrow(deg_2_sig)
n_3_total <- nrow(deg_3_sig)
n_shared_up <- length(shared_up)
n_shared_down <- length(shared_down)

# 控制台输出用于核对
cat("PreDC2LPS vs LPS total DEGs:", n_2_total, "\n")
cat("PreDC3LPS vs LPS total DEGs:", n_3_total, "\n")
cat("Shared upregulated DEGs:", n_shared_up, "\n")
cat("Shared downregulated DEGs:", n_shared_down, "\n")

# 保存共同基因清单，便于追溯
write_csv(
  tibble(Gene = sort(shared_up)),
  "results/Shared_upregulated_DEGs_PreDC2LPS_PreDC3LPS.csv"
)

write_csv(
  tibble(Gene = sort(shared_down)),
  "results/Shared_downregulated_DEGs_PreDC2LPS_PreDC3LPS.csv"
)

# 4. 整理绘图数据 -------------------------------------------
x_levels <- c(
  "PreDC2LPS vs LPS\ntotal DEGs",
  "PreDC3LPS vs LPS\ntotal DEGs",
  "Shared\nupregulated DEGs",
  "Shared\ndownregulated DEGs"
)

plot_df <- tibble(
  group = factor(
    x_levels,
    levels = x_levels
  ),
  count = c(
    n_2_total,
    n_3_total,
    n_shared_up,
    n_shared_down
  )
)

# 颜色与旧版保持一致
cols <- c(
  "PreDC2LPS vs LPS\ntotal DEGs" = "#8FB4D9",
  "PreDC3LPS vs LPS\ntotal DEGs" = "#3D7EAA",
  "Shared\nupregulated DEGs" = "#D95F59",
  "Shared\ndownregulated DEGs" = "#6FA287"
)

# 5. 绘图 ---------------------------------------------------
y_upper <- max(plot_df$count) * 1.15

p_shared <- ggplot(
  plot_df,
  aes(x = group, y = count, fill = group)
) +
  geom_col(
    width = 0.62,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = count),
    vjust = -0.45,
    size = 3.8
  ) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(
    limits = c(0, y_upper),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = NULL,
    y = "Number of DEGs"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      size = 9,
      color = "black",
      lineheight = 1.1
    ),
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),
    axis.title.y = element_text(size = 11),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.4),
    plot.margin = margin(8, 10, 8, 8)
  )

print(p_shared)

# 6. 另存新文件，不覆盖旧图 ---------------------------------
ggsave(
  "figures/Fig4_shared_DEGs_barplot_revised.pdf",
  p_shared,
  width = 6.4,
  height = 4.8,
  units = "in"
)

ggsave(
  "figures/Fig4_shared_DEGs_barplot_revised.png",
  p_shared,
  width = 6.4,
  height = 4.8,
  units = "in",
  dpi = 600
)

cat(
  ">> 已保存：Fig4_shared_DEGs_barplot_revised.pdf/.png\n"
)