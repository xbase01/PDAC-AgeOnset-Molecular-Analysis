###############################################################
#  04_TCGA_PAAD_differential_expression.R
#  Differential Gene Expression: YOPDAC vs AOPDAC
#  Objective 3: Identify molecular pathways distinguishing
#               young-onset vs average-onset PDAC
###############################################################

suppressMessages({
    library(TCGAbiolinks)
    library(SummarizedExperiment)
    library(DESeq2)
    library(data.table)
    library(dplyr)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
    library(RColorBrewer)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
    library(tibble)
})

set.seed(2026)

###############################################################
#  STEP 1: DOWNLOAD RNA-SEQ DATA (STAR-COUNTS)
###############################################################

cat("========================================\n")
cat("DOWNLOADING TCGA-PAAD RNA-SEQ DATA\n")
cat("========================================\n")

query_rna <- GDCquery(
    project       = "TCGA-PAAD",
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type   = "Primary Tumor"
)

GDCdownload(query_rna, method = "api", files.per.chunk = 20)

# Prepare into a SummarizedExperiment
rna_se <- GDCprepare(query_rna, summarizedExperiment = TRUE)

# Save raw counts object
saveRDS(rna_se, "TCGA_PAAD_RNASeq_SE.rds")

cat("\nRNA-Seq SummarizedExperiment object saved.\n")
cat("Total samples:", ncol(rna_se), "\n")
cat("Total genes:", nrow(rna_se), "\n")

###############################################################
#  STEP 2: LOAD CLINICAL COHORT ASSIGNMENTS
###############################################################

cat("\n========================================\n")
cat("MATCHING SAMPLES TO COHORT ASSIGNMENTS\n")
cat("========================================\n")

clinical <- fread("TCGA_PAAD_Cleaned_Age_Stratified.csv")
clinical[, patient_barcode := bcr_patient_barcode]

# Keep only Primary Cohort (YOPDAC vs AOPDAC)
clinical_use <- clinical[Primary_Cohort %in% c("YOPDAC", "AOPDAC")]
cat("Patients in YOPDAC:", sum(clinical_use$Primary_Cohort == "YOPDAC"), "\n")
cat("Patients in AOPDAC:", sum(clinical_use$Primary_Cohort == "AOPDAC"), "\n")

###############################################################
#  STEP 3: BUILD COUNT MATRIX + COLDATA FOR DESEQ2
###############################################################

# Extract raw counts
counts <- assay(rna_se, "unstranded")

# Map sample barcodes to patient barcodes
sample_barcodes <- colnames(counts)
patient_ids <- substr(sample_barcodes, 1, 12)

# Match to clinical cohort
match_idx <- match(patient_ids, clinical_use$patient_barcode)
keep_samples <- !is.na(match_idx)

counts_sub <- counts[, keep_samples]
coldata <- data.frame(
    sample_id       = colnames(counts_sub),
    patient_id      = patient_ids[keep_samples],
    Cohort          = factor(clinical_use$Primary_Cohort[match_idx[keep_samples]],
                              levels = c("AOPDAC", "YOPDAC")),
    gender          = factor(clinical_use$gender[match_idx[keep_samples]]),
    stage           = clinical_use$stage_event_pathologic_stage[match_idx[keep_samples]]
)
rownames(coldata) <- coldata$sample_id

# Remove samples missing key covariates
keep_complete <- complete.cases(coldata[, c("Cohort", "gender")])
counts_sub <- counts_sub[, keep_complete]
coldata <- coldata[keep_complete, ]

cat("\nFinal sample matrix:\n")
print(table(coldata$Cohort))

###############################################################
#  STEP 4: BUILD DESEQ2 DATASET + PRE-FILTER LOW COUNTS
###############################################################

cat("\n========================================\n")
cat("BUILDING DESeq2 DATASET\n")
cat("========================================\n")

# Standard practice: adjust for gender to control confounding
dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = coldata,
    design    = ~ gender + Cohort
)

# Pre-filter: keep genes with >=10 counts in >=10 samples
keep <- rowSums(counts(dds) >= 10) >= 10
dds <- dds[keep, ]
cat("Genes kept after filtering:", nrow(dds), "\n")

###############################################################
#  STEP 5: RUN DESEQ2
###############################################################

cat("\nRunning DESeq2 (Wald test)...\n")
dds <- DESeq(dds)

# Extract results: YOPDAC vs AOPDAC (reference = AOPDAC)
res <- results(dds, contrast = c("Cohort", "YOPDAC", "AOPDAC"),
               alpha = 0.05)

# Shrink log2FC for better ranking
res_shrunk <- lfcShrink(dds, coef = "Cohort_YOPDAC_vs_AOPDAC",
                         type = "apeglm", res = res)

cat("\nDESeq2 summary:\n")
summary(res_shrunk)

###############################################################
#  STEP 6: ANNOTATE + SAVE DEGs
###############################################################

# Map Ensembl IDs to gene symbols
res_df <- as.data.frame(res_shrunk) %>%
    rownames_to_column("ensembl_id") %>%
    mutate(ensembl_clean = sub("\\..*$", "", ensembl_id))

res_df$gene_symbol <- mapIds(
    org.Hs.eg.db,
    keys      = res_df$ensembl_clean,
    column    = "SYMBOL",
    keytype   = "ENSEMBL",
    multiVals = "first"
)

# Save full results
fwrite(res_df, "DESeq2_YOPDAC_vs_AOPDAC_all.csv")

# Significant DEGs (padj < 0.05, |log2FC| > 1)
deg_sig <- res_df %>%
    filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1) %>%
    arrange(padj)

fwrite(deg_sig, "DESeq2_YOPDAC_vs_AOPDAC_significant.csv")

cat("\nSignificant DEGs (padj<0.05, |log2FC|>1):", nrow(deg_sig), "\n")
cat("  Up in YOPDAC :", sum(deg_sig$log2FoldChange > 0), "\n")
cat("  Down in YOPDAC :", sum(deg_sig$log2FoldChange < 0), "\n")

###############################################################
#  STEP 7: VOLCANO PLOT
###############################################################

cat("\nGenerating volcano plot...\n")

volcano_df <- res_df %>%
    mutate(
        Significance = case_when(
            padj < 0.05 & log2FoldChange >  1 ~ "Up in YOPDAC",
            padj < 0.05 & log2FoldChange < -1 ~ "Down in YOPDAC",
            TRUE ~ "Not significant"
        )
    )

top_label <- volcano_df %>%
    filter(Significance != "Not significant") %>%
    arrange(padj) %>%
    head(20)

volcano <- ggplot(volcano_df,
                  aes(x = log2FoldChange, y = -log10(padj),
                      color = Significance)) +
    geom_point(alpha = 0.6, size = 1.4) +
    scale_color_manual(values = c("Up in YOPDAC"   = "#D55E00",
                                  "Down in YOPDAC" = "#0072B2",
                                  "Not significant"= "grey70")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = top_label, aes(label = gene_symbol),
                    size = 3, max.overlaps = 20) +
    labs(title = "Differential Expression: YOPDAC vs AOPDAC",
         subtitle = "TCGA-PAAD (Primary Cohort, gender-adjusted)",
         x = "log2 Fold Change (YOPDAC vs AOPDAC)",
         y = "-log10 Adjusted P-value") +
    theme_bw()

ggsave("Volcano_YOPDAC_vs_AOPDAC.png", volcano,
       width = 9, height = 7, dpi = 300)

###############################################################
#  STEP 8: PCA PLOT
###############################################################

cat("Generating PCA plot...\n")

vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "Cohort", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = Cohort)) +
    geom_point(size = 3, alpha = 0.8) +
    stat_ellipse(level = 0.95) +
    scale_color_manual(values = c("AOPDAC" = "#D55E00", "YOPDAC" = "#0072B2")) +
    labs(title = "PCA: YOPDAC vs AOPDAC (VST-normalized)",
         x = paste0("PC1 (", percent_var[1], "%)"),
         y = paste0("PC2 (", percent_var[2], "%)")) +
    theme_bw()

ggsave("PCA_YOPDAC_vs_AOPDAC.png", pca_plot,
       width = 8, height = 6, dpi = 300)

###############################################################
#  STEP 9: HEATMAP OF TOP 30 DEGs
###############################################################

if (nrow(deg_sig) >= 5) {
    cat("Generating heatmap of top DEGs...\n")
    top_genes <- head(deg_sig$ensembl_id, 30)
    mat <- assay(vsd)[top_genes, ]
    rownames(mat) <- deg_sig$gene_symbol[match(top_genes, deg_sig$ensembl_id)]
    mat <- mat - rowMeans(mat)

    annot_col <- data.frame(Cohort = coldata$Cohort)
    rownames(annot_col) <- coldata$sample_id

    pheatmap(mat,
             annotation_col = annot_col,
             show_colnames  = FALSE,
             color          = colorRampPalette(rev(brewer.pal(11, "RdBu")))(50),
             filename       = "Heatmap_Top30_DEGs.png",
             width = 10, height = 8)
}

###############################################################
#  STEP 10: PATHWAY ENRICHMENT (GO + KEGG)
###############################################################

cat("\n========================================\n")
cat("PATHWAY ENRICHMENT ANALYSIS\n")
cat("========================================\n")

# Convert significant gene symbols to Entrez IDs
deg_entrez <- bitr(deg_sig$gene_symbol,
                   fromType = "SYMBOL",
                   toType   = "ENTREZID",
                   OrgDb    = org.Hs.eg.db) %>%
              filter(!is.na(ENTREZID))

# --- GO Biological Process ---
ego <- enrichGO(gene          = deg_entrez$ENTREZID,
                OrgDb         = org.Hs.eg.db,
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                readable      = TRUE)

if (!is.null(ego) && nrow(ego) > 0) {
    fwrite(as.data.frame(ego), "GO_BP_Enrichment.csv")
    p_go <- dotplot(ego, showCategory = 15) +
        ggtitle("GO Biological Process Enrichment")
    ggsave("GO_BP_dotplot.png", p_go, width = 10, height = 8, dpi = 300)
}

# --- KEGG Pathways ---
ekegg <- enrichKEGG(gene          = deg_entrez$ENTREZID,
                    organism      = "hsa",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05)

if (!is.null(ekegg) && nrow(ekegg) > 0) {
    fwrite(as.data.frame(ekegg), "KEGG_Enrichment.csv")
    p_kegg <- dotplot(ekegg, showCategory = 15) +
        ggtitle("KEGG Pathway Enrichment")
    ggsave("KEGG_dotplot.png", p_kegg, width = 10, height = 8, dpi = 300)
}

###############################################################
#  SESSION COMPLETE
###############################################################

cat("\n========================================\n")
cat("DIFFERENTIAL EXPRESSION ANALYSIS COMPLETE\n")
cat("========================================\n")
cat("\nFiles generated:\n")
cat("  - TCGA_PAAD_RNASeq_SE.rds\n")
cat("  - DESeq2_YOPDAC_vs_AOPDAC_all.csv\n")
cat("  - DESeq2_YOPDAC_vs_AOPDAC_significant.csv\n")
cat("  - Volcano_YOPDAC_vs_AOPDAC.png\n")
cat("  - PCA_YOPDAC_vs_AOPDAC.png\n")
cat("  - Heatmap_Top30_DEGs.png\n")
cat("  - GO_BP_Enrichment.csv + GO_BP_dotplot.png\n")
cat("  - KEGG_Enrichment.csv + KEGG_dotplot.png\n")
