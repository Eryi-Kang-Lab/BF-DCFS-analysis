# ============================================================
# Fig.4D 火山图：LPS vs Control（仅将基因标注改为斜体）
# 数据、筛选标准、坐标范围、配色和版式均与原脚本保持一致
# ============================================================

library(tidyverse)
library(ggrepel)

# 1. 读入数据 ------------------------------------------------
deg_lps <- read.delim("data/LPS-vs-Control.xls")

# 2. 整理绘图数据 --------------------------------------------
deg_plot <- deg_lps %>%
  mutate(
    log2FC = as.numeric(log2FC),
    FDR = as.numeric(FDR),
    neg_log10_FDR = -log10(pmax(FDR, 1e-300)),
    group = case_when(
      FDR < 0.05 & log2FC >= 1  ~ "Upregulated",
      FDR < 0.05 & log2FC <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    group = factor(group, levels = c("Upregulated", "Downregulated", "Not significant"))
  )

n_up <- sum(deg_plot$group == "Upregulated")
n_down <- sum(deg_plot$group == "Downregulated")
cat("LPS vs Control: 上调", n_up, "个，下调", n_down, "个\n")

# 3. 标注 10 个基因 -----------------------------------------
label_genes <- c("Tnf", "Il6", "Il1b", "Il12b", "Il23a", 
                 "Nos2", "Cxcl2", "Cxcl10", "Ptgs2", "Nfkbia")

to_label <- deg_plot %>%
  filter(Gene %in% label_genes) %>%
  group_by(Gene) %>%
  slice(1) %>%
  ungroup()

# 4. 画图：仅新增 fontface = "italic" -----------------------
p_volcano <- ggplot(deg_plot, aes(x = log2FC, y = neg_log10_FDR, color = group)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_text_repel(
    data = to_label,
    aes(label = Gene),
    size = 3.5,
    fontface = "italic",
    color = "black",
    force = 8,
    force_pull = 0.1,
    box.padding = 1.5,
    point.padding = 1.0,
    min.segment.length = 0,
    segment.size = 0.3,
    segment.color = "grey50",
    segment.alpha = 0.6,
    direction = "both",
    max.iter = 10000,
    max.overlaps = Inf,
    seed = 42
  ) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  scale_color_manual(values = c(
    "Upregulated" = "#C93A3A",
    "Downregulated" = "#2E6F9E",
    "Not significant" = "#D6D6D6"
  )) +
  scale_x_continuous(limits = c(-25, 15)) +
  scale_y_continuous(limits = c(0, 420)) +
  labs(
    title = "LPS vs Control",
    x = expression(log[2] ~ "fold change"),
    y = expression(-log[10] ~ "(FDR)"),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(size = 13, face = "bold"),
    legend.position = "top",
    axis.text = element_text(color = "black")
  )

print(p_volcano)

# 5. 另存新图，不覆盖原图 -----------------------------------
ggsave("figures/Fig4_volcano_LPS_vs_Control_italic_labels.pdf",
       p_volcano, width = 6.2, height = 5.2)
ggsave("figures/Fig4_volcano_LPS_vs_Control_italic_labels.png",
       p_volcano, width = 6.2, height = 5.2, dpi = 600)

cat(">> figures/Fig4_volcano_LPS_vs_Control_italic_labels.pdf/.png 已保存\n")