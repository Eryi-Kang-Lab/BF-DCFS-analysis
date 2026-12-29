library(tidyverse)
library(clusterProfiler)
library(org.Mm.eg.db)

# ============================================================
# 统一方法重跑预处理组 KEGG-GSEA
# ============================================================

dir.create("results", showWarnings = FALSE, recursive = TRUE)

target_pathways <- c(
  "Cytokine-cytokine receptor interaction",
  "TNF signaling pathway",
  "IL-17 signaling pathway",
  "NOD-like receptor signaling pathway",
  "Cytosolic DNA-sensing pathway",
  "Toll-like receptor signaling pathway",
  "NF-kappa B signaling pathway",
  "Oxidative phosphorylation",
  "Chemokine signaling pathway",
  "JAK-STAT signaling pathway",
  "RIG-I-like receptor signaling pathway",
  "PPAR signaling pathway",
  "HIF-1 signaling pathway",
  "Fatty acid metabolism",
  "FoxO signaling pathway",
  "Biosynthesis of unsaturated fatty acids",
  "Glutathione metabolism",
  "Peroxisome"
)

run_kegg_gsea <- function(input_file, comparison_name) {
  
  cat("\n================================================\n")
  cat("开始分析：", comparison_name, "\n")
  cat("================================================\n")
  
  # 1. 读取差异分析表
  diff_data <- read.delim(
    input_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  required_cols <- c("Gene", "log2FC", "pvalue")
  
  if (!all(required_cols %in% colnames(diff_data))) {
    stop(
      "输入文件缺少必要列：",
      paste(
        setdiff(required_cols, colnames(diff_data)),
        collapse = ", "
      )
    )
  }
  
  # 2. 构建排序指标
  rank_table <- diff_data %>%
    dplyr::filter(
      !is.na(Gene),
      Gene != "",
      !is.na(log2FC),
      !is.na(pvalue)
    ) %>%
    dplyr::mutate(
      pvalue_rank = ifelse(
        pvalue <= 0,
        .Machine$double.xmin,
        pvalue
      ),
      ranking_score = sign(log2FC) * -log10(pvalue_rank)
    )
  
  # 3. Gene Symbol 转换为 Entrez ID
  gene_conversion <- bitr(
    rank_table$Gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  rank_entrez <- rank_table %>%
    dplyr::inner_join(
      gene_conversion,
      by = c("Gene" = "SYMBOL")
    ) %>%
    dplyr::filter(!is.na(ENTREZID)) %>%
    dplyr::group_by(ENTREZID) %>%
    dplyr::slice_max(
      order_by = abs(ranking_score),
      n = 1,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()
  
  # 4. 构建排序基因向量
  gene_list <- rank_entrez$ranking_score
  names(gene_list) <- rank_entrez$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  cat("进入 GSEA 的基因数：", length(gene_list), "\n")
  
  # 5. 运行 KEGG-GSEA
  gsea_kegg <- gseKEGG(
    geneList = gene_list,
    organism = "mmu",
    keyType = "ncbi-geneid",
    minGSSize = 10,
    maxGSSize = 800,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    verbose = TRUE,
    eps = 0,
    seed = 42
  )
  
  if (
    is.null(gsea_kegg) ||
    nrow(as.data.frame(gsea_kegg)) == 0
  ) {
    stop(comparison_name, " 未获得 KEGG-GSEA 结果。")
  }
  
  # 6. 转换核心基因为 Gene Symbol
  gsea_readable <- setReadable(
    gsea_kegg,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID"
  )
  
  # 7. 整理全部结果
  all_results <- as.data.frame(gsea_readable) %>%
    dplyr::arrange(p.adjust, pvalue)
  
  # 8. 提取目标通路
  target_results <- all_results %>%
    dplyr::filter(Description %in% target_pathways) %>%
    dplyr::arrange(p.adjust, pvalue)
  
  missing_pathways <- setdiff(
    target_pathways,
    target_results$Description
  )
  
  if (length(missing_pathways) > 0) {
    warning(
      comparison_name,
      " 以下目标通路未出现在结果中：",
      paste(missing_pathways, collapse = "; ")
    )
  }
  
  # 9. 保存结果，不覆盖公司旧结果
  all_output <- file.path(
    "results",
    paste0(
      comparison_name,
      "_KEGG_GSEA_R_all_results.csv"
    )
  )
  
  target_output <- file.path(
    "results",
    paste0(
      comparison_name,
      "_KEGG_GSEA_R_target_pathways.csv"
    )
  )
  
  readr::write_csv(all_results, all_output)
  readr::write_csv(target_results, target_output)
  
  # 10. 修正后的结果显示方式
  print_table <- target_results %>%
    dplyr::select(
      ID,
      Description,
      NES,
      pvalue,
      p.adjust,
      qvalue
    ) %>%
    dplyr::mutate(
      FDR_significant = p.adjust < 0.05
    ) %>%
    as.data.frame()
  
  cat("\n", comparison_name, "目标通路结果：\n")
  
  print(
    print_table,
    row.names = FALSE
  )
  
  cat("\n全部结果保存至：", normalizePath(all_output), "\n")
  cat("目标通路保存至：", normalizePath(target_output), "\n")
  
  return(
    list(
      gsea_object = gsea_readable,
      all_results = all_results,
      target_results = target_results
    )
  )
}

# ============================================================
# 依次运行两个预处理比较组
# ============================================================

pre_dc2_gsea <- run_kegg_gsea(
  input_file = "data/PreDC2LPS_vs_LPS.xls",
  comparison_name = "PreDC2LPS_vs_LPS"
)

pre_dc3_gsea <- run_kegg_gsea(
  input_file = "data/PreDC3LPS_vs_LPS.xls",
  comparison_name = "PreDC3LPS_vs_LPS"
)

cat("\n两个预处理组的统一方法 KEGG-GSEA 均已运行完成。\n")
cat("旧版公司结果和旧图未被覆盖。\n")