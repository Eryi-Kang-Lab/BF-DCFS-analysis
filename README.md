# BF-DCFS manuscript: analysis code

This repository contains R workflows for apical-medium metabolomics from Caco-2/RAW264.7 co-cultures, Caco-2 transcriptomics in the co-culture intervention experiment, and RAW264.7 pretreatment transcriptomics. Each workflow is documented below. Input datasets are not included in this repository.

## Contents

1. Apical-medium metabolomics from Caco-2/RAW264.7 co-cultures
2. Caco-2 transcriptome analysis in co-culture (V12.1)
3. RAW264.7 pretreatment transcriptome analysis

## Apical-medium metabolomics from Caco-2/RAW264.7 co-cultures

Run the scripts in R/RStudio using Source (UTF-8). The TXT files contain R source code and may be renamed to .R if preferred.

1. 01_AP_Metabolomics_R31_Analysis.txt

Select the 23 input tables in the order requested by the script, then select an output directory.

Required packages: readxl, dplyr, tidyr, ggplot2, ggrepel, pheatmap, openxlsx, stringr, tibble, patchwork, statmod, and limma. ggrastr is optional.

The RNA_V12_MODE setting is interactive by default. Use the same transcriptomic source as in the original analysis and record that choice when reproducing the integration. Input table names are listed in the script's r27_pick calls.

This script produces the statistical tables, PCA, and differential-feature counts used for Figures S12 and S14, as well as additional analysis and audit outputs.

2. 02_AP_Metabolomics_Chemical_Classification.txt

Select the R31 AP_class_shared_signatures CSV or Excel output from 10_Chemical_Class_R31, then select an output directory.

Required packages: ggplot2 and patchwork; readxl is required for Excel input.

Figure S13 corresponds to Figure5C2_Shared_Chemical_Subclass_Response. The superclass and combined plots are retained as additional outputs.

3. 03_AP_Metabolomics_Shared_Features_Heatmap.txt

Select the following six inputs in order, then select an output directory:

- combine.intensity.filter (processed MS2 matrix)
- identification.raw.intensity (original peak matrix)
- R31_LPS_vs_Control_all_MS2
- R31_LDC2_vs_LPS_all_MS2
- R31_LDC3_vs_LPS_all_MS2
- R31_leave_one_out_contrasts

Requires readxl and base R graphics; Cairo support is recommended. The last four inputs are R31 analysis outputs.

- Figure 1N: Figure5E_Bile_acid_heatmap
- Figure S15: Figure5D_FullMain (standalone heatmap)
- Figure S16: Supplement_all_shared_abundance
- Figure S17: Supplement_all_shared_raw_status (if included in the final supplement)

Retain feature keys, audit tables, and raw-status tables with the released data. Scripts 2 and 3 independently depend on script 1; neither depends on the other.

### Release notes

The statistical models, thresholds, random seed, feature selection, plot drawing functions, and audit outputs are retained. Main artwork export in script 3 is enabled; alternative plots remain available for transparency. English comments and manuscript figure references were clarified. No input data were modified.

Historical output filenames are retained for compatibility. Final manuscript layout edits, if any, are not reproduced by these scripts. Review generated manifests for local absolute paths before public release. Full numerical reproduction requires the original input tables and R environment.

The required input tables are not included in this repository.

## Caco-2 transcriptome analysis in co-culture (V12.1)

R workflow for downstream analysis of Caco-2 RNA-seq data in the apical BF-DCFS intervention experiment.

### Script and requirements

Caco2_Manuscript_Analysis_V12_1.txt contains UTF-8 R source code.

CRAN packages: readxl, dplyr (>= 1.1.0), tidyr, ggplot2, openxlsx, scales, ggrepel, patchwork, and ggrastr.

Bioconductor packages: fgsea and BiocParallel.

Install dependencies separately and retain the original R, package, and font environment.

### Inputs

A ZIP archive containing exactly one file for each numbered slot 1–44 (nested directories allowed), and the original MSigDB 2026.1 ZIP containing msigdb.2026.1.Hs.H.rds.

Numbered slots:

- 1–3: KEGG GSEA; 4–6: DEG; 7–9: GO ORA (all).
- 10: TPM matrix; 11: KEGG GMT; 12: annotation.
- 13–15: KEGG ORA (all); 16: GO GMT; 17: Reactome GMT.
- 18–20: GO GSEA; 21–23: Reactome GSEA; 24–26: Reactome ORA (all).
- 27–32: GO ORA (up/down); 33–38: KEGG ORA (up/down); 39–44: Reactome ORA (up/down).

Each comparison triple is ordered as LPS vs Control, LPS + 2% BF-DCFS vs LPS, and LPS + 3% BF-DCFS vs LPS. For directional ORA, the upregulated triple precedes the downregulated triple.

Supported table formats are CSV, XLS, XLSX, TSV, and TXT; gene-set slots require GMT. Optional FIG4_COUNTS points to an existing counts matrix for auditing.

### Execution

Source the TXT file as R code in RStudio and select the numbered ZIP, MSigDB ZIP, and output directory.

Alternatively, run the following command:

Rscript Caco2_Manuscript_Analysis_V12_1.txt numbered_inputs.zip msigdb.2026.1.zip output_directory

The output directory must already exist.

### Analysis

The workflow retains provider DESeq2 statistics without refitting the model. DEG thresholds are FDR < 0.05 and absolute log2FC >= 1.

Independent GSEA uses signed normal-equivalent Z scores derived from nominal two-sided P values and fold-change direction, not original Wald statistics. BH correction is performed across four size-eligible collections per contrast and ranking scheme. Sensitivity analyses and the data-informed candidate selection are retained.

### Outputs

Outputs include PCA, DEG counts, a representative expression heatmap (Figure 1K), volcano plots, selected NES summaries, and verified TNF-alpha signaling via NF-kappa B enrichment curves (Figure 1L–M), alongside full statistics and audit tables.

Historical Figure4 filenames are retained. Review Run_verification_summary.txt, V12_independent_status.txt, sessionInfo.txt, and the independent GSEA audit files before selecting figures. Candidate panels are not assembled manuscript figures.

### Reproducibility

Input data and MSigDB archives are not included in this repository. The supplied source identifies V12.1 as not executed after documentation cleanup. Compare retained outputs with the original analysis before deposition.

## RAW264.7 pretreatment transcriptome analysis

R scripts for downstream analysis and visualization of RAW264.7 RNA-seq data following BF-DCFS pretreatment and LPS stimulation.

### Requirements

R and RStudio are required.

CRAN packages: tidyverse, pheatmap, and ggrepel.

Bioconductor packages: clusterProfiler and org.Mm.eg.db.

The grid package is included with R. Use the original R and package environment and record sessionInfo(). KEGG retrieval may require internet access.

### Input data

Place the following tab-delimited tables (despite their .xls extensions) in a data/ subdirectory:

- normalized_counts.xls: normalized gene expression matrix.
- cor_heatmap.xls: sample correlation matrix.
- LPS-vs-Control.xls: differential expression results for LPS versus Control.
- PreDC2LPS_vs_LPS.xls and PreDC3LPS_vs_LPS.xls: differential expression results for 2% and 3% BF-DCFS pretreatment versus LPS.

Differential expression tables require Gene, log2FC, and FDR; GSEA additionally requires nominal pvalue. Preserve the original sample identifiers and column names.

### Scripts and execution

Set the working directory to this folder and create figures/ and results/ directories before running the scripts.

- check_deg.R: inspect input differential expression tables.
- PCA.R: principal component analysis of normalized expression.
- cor_heatmap.R: sample correlation heatmap.
- volcano_LPS_vs_Control.R: volcano plot for LPS versus Control.
- volcano_2pct.R and volcano_3pct.R: volcano plots for the two pretreatment comparisons.
- shared_DEGs_revised.R: count significant DEGs and identify shared upregulated and downregulated genes.
- key_gene_heatmap.R: heatmap of selected inflammatory, redox, and metabolic genes (Figure 2E).
- PreDC2_PreDC3_KEGG_GSEA.R: run mouse KEGG GSEA for both pretreatment comparisons.
- PreDC2_PreDC3_KEGG_GSEA_R.R: plot 11 representative pathways using the target-pathway CSV outputs from the preceding script (Figure 2F).

Run the GSEA analysis before its plotting script. Other plotting scripts can be run independently with their required inputs.

### Analysis and outputs

DEGs are defined by FDR < 0.05 and absolute log2FC >= 1. GSEA ranks genes by sign(log2FC) × -log10(nominal P), maps gene symbols to Entrez IDs, and uses gseKEGG with gene-set sizes of 10–800 and BH adjustment.

The plotted NES indicates enrichment direction, not direct pathway activation or inhibition.

Figures and result tables are saved in figures/ and results/. Historical figure filenames are retained. These scripts use existing differential expression results rather than refitting the RNA-seq model.

### Reproducibility

The original input tables are required and are not included in this repository. KEGG and annotation versions may affect results.

The documentation was prepared by source inspection; the workflows were not rerun during documentation review.

## Data availability

The RNA-seq datasets are currently being deposited in the NCBI Gene Expression Omnibus (GEO). Raw FASTQ files will be available through the linked Sequence Read Archive (SRA) records. Accession numbers will be added after completion and approval of the submission.

Other data supporting the findings of this study are available from the corresponding author upon reasonable request.
