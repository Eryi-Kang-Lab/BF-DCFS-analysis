library(tidyverse)
library(ggrepel)

# 读取数据
deg2 <- read.delim("data/PreDC2LPS_vs_LPS.xls", check.names = FALSE)

# 绘图数据
deg_plot <- deg2 %>%
  mutate(
    log2FC = as.numeric(log2FC),
    FDR = as.numeric(FDR),
    group = case_when(
      FDR < 0.05 & log2FC >= 1 ~ "Upregulated",
      FDR < 0.05 & log2FC <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    neg_log10_FDR = -log10(pmax(FDR, 1e-300))
  ) %>%
  mutate(
    group = factor(group, levels = c("Upregulated", "Downregulated", "Not significant"))
  )

# 差异基因统计
table(deg_plot$group)

# 要标注的基因
label_genes <- c(
  "Il6", "Tnf", "Cxcl2", "Il12b", "Il23a", "Atf3",
  "Hmox1", "Cat", "Gclm", "Socs3",
  "Pdk1", "Pfkfb3", "Scd2", "Fads2"
)

# 正式版火山图
p <- ggplot(deg_plot, aes(x = log2FC, y = neg_log10_FDR)) +
  geom_point(
    aes(color = group),
    size = 0.85,
    alpha = 0.68
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey45"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey45"
  ) +
  geom_text_repel(
    data = deg_plot %>%
      filter(Gene %in% label_genes, group != "Not significant"),
    aes(label = Gene),
    size = 3.1,
    fontface = "italic",
    max.overlaps = 40,
    box.padding = 0.45,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.color = "grey55",
    segment.size = 0.25
  ) +
  scale_color_manual(
    values = c(
      "Upregulated" = "#C93A3A",
      "Downregulated" = "#2E6F9E",
      "Not significant" = "#D6D6D6"
    ),
    breaks = c("Upregulated", "Downregulated", "Not significant")
  ) +
  labs(
    title = "PreDC2LPS vs LPS",
    x = expression(log[2]~"fold change"),
    y = expression(-log[10]~"(FDR)"),
    color = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.margin = margin(b = 2),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.45),
    plot.margin = margin(10, 18, 10, 10)
  )

print(p)

# 保存
ggsave(
  "figures/Fig4_volcano_PreDC2LPS_vs_LPS_final.pdf",
  p, width = 6.2, height = 5.2, units = "in"
)

ggsave(
  "figures/Fig4_volcano_PreDC2LPS_vs_LPS_final.png",
  p, width = 6.2, height = 5.2, units = "in", dpi = 600
)