############################################################
# TABLE 3: TOP 30 DIFFERENTIALLY EXPRESSED GENES
# TCGA-PAAD: YOPDAC vs. AOPDAC
#
# Source file: DESeq2_YOPDAC_vs_AOPDAC_all.csv
#
# Notes on 968 NA padj rows:
#   DESeq2 assigns NA padj to genes that were:
#     (a) filtered by independent filtering (low counts)
#     (b) flagged as outliers by Cook's distance
#   These are excluded via filter(!is.na(padj)) —
#   this is correct and expected behaviour
#
# Output:
#   Table3_Top_DEGs.csv
############################################################

library(data.table)
library(dplyr)

############################################################
# LOAD DATA
############################################################

res_df <- fread("DESeq2_YOPDAC_vs_AOPDAC_all.csv")

############################################################
# VERIFICATION
############################################################

cat("========================================\n")
cat("PRE-TABLE VERIFICATION\n")
cat("========================================\n\n")

cat("Total genes tested:          ", nrow(res_df),                        "\n")
cat("Genes with valid padj:       ", sum(!is.na(res_df$padj)),            "\n")
cat("Genes excluded (NA padj):    ", sum(is.na(res_df$padj)),             "\n")
cat("Significant (padj < 0.05):   ",
    sum(res_df$padj < 0.05, na.rm = TRUE),                                "\n")
cat("Significant (padj < 0.01):   ",
    sum(res_df$padj < 0.01, na.rm = TRUE),                                "\n\n")

cat("Direction breakdown (padj < 0.05):\n")
print(
    res_df %>%
        filter(padj < 0.05) %>%
        mutate(
            Direction = ifelse(
                log2FoldChange > 0,
                "Up in YOPDAC",
                "Down in YOPDAC"
            )
        ) %>%
        count(Direction)
)

############################################################
# BUILD TOP 30 TABLE
############################################################

top_deg_table <- res_df %>%

    # Match deg_sig filter from 04_ exactly
    filter(
        !is.na(padj),
        padj < 0.05,                  # ADD — significance threshold
        abs(log2FoldChange) > 1,      # ADD — biological significance
        !is.na(gene_symbol),          # ADD — remove unmapped genes
        gene_symbol != ""             # ADD — remove blank symbols
    ) %>%

    arrange(padj) %>%

    mutate(
        Direction = ifelse(
            log2FoldChange > 0,
            "Up in YOPDAC",
            "Down in YOPDAC"
        )
    ) %>%

    select(
        gene_symbol,
        baseMean,
        log2FoldChange,
        padj,
        Direction
    ) %>%

    head(30)

############################################################
# RENAME COLUMNS
############################################################

colnames(top_deg_table) <- c(
    "Gene",
    "Base_Mean",
    "log2FC",
    "Adjusted_P",
    "Direction"
)

############################################################
# FORMAT COLUMNS
############################################################

# Round baseMean to 1 decimal — provides expression
# magnitude context without excessive precision
top_deg_table$Base_Mean <- round(
    top_deg_table$Base_Mean,
    1
)

# Round log2FC to 2 decimal places
top_deg_table$log2FC <- round(
    top_deg_table$log2FC,
    2
)

# Format adjusted p-values
# DESeq2 padj values can be extremely small
# format.pval handles this cleanly
top_deg_table$Adjusted_P <- format.pval(
    top_deg_table$Adjusted_P,
    digits = 3,
    eps    = 1e-300
)

############################################################
# FINAL VERIFICATION
############################################################

cat("\n========================================\n")
cat("TABLE 3 PREVIEW\n")
cat("========================================\n\n")

print(top_deg_table, row.names = FALSE)

cat("\nTop gene check:\n")
cat("Most significant gene:  ", top_deg_table$Gene[1],      "\n")
cat("Most significant padj:  ", top_deg_table$Adjusted_P[1],"\n")
cat("Total rows in table:    ", nrow(top_deg_table),         "\n")

cat("\nDirection split in top 30:\n")
print(table(top_deg_table$Direction))

############################################################
# SAVE
############################################################

write.csv(
    top_deg_table,
    "Table3_Top_DEGs.csv",
    row.names = FALSE
)

cat("\n========================================\n")
cat("TABLE 3 COMPLETE\n")
cat("========================================\n")
cat("\nFile saved:\n")
cat("1. Table3_Top_DEGs.csv\n")
