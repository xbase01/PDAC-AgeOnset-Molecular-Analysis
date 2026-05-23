############################################################
# TABLE 4: GO BIOLOGICAL PROCESS ENRICHMENT
# TCGA-PAAD: YOPDAC vs. AOPDAC
#
# Self-contained — loads directly from saved CSV.
# No session dependency on 04_TCGA_PAAD_differential_expression.R
#
# KEGG excluded — only 2 significant terms (hsa04082,
# hsa04723) at padj < 0.05, insufficient for pathway-level
# interpretation. Reported in manuscript text only.
#
# Source file: GO_BP_Enrichment.csv
# Output:      Table4_GO_BP_Enrichment.csv
############################################################

library(data.table)
library(dplyr)

############################################################
# LOAD DATA
############################################################

go_df <- fread("GO_BP_Enrichment.csv")

############################################################
# VERIFICATION
############################################################

cat("========================================\n")
cat("PRE-TABLE VERIFICATION\n")
cat("========================================\n\n")

cat("Total GO BP terms available:   ", nrow(go_df),                      "\n")
cat("Terms with padj < 0.05:        ",
    sum(go_df$p.adjust < 0.05, na.rm = TRUE),                            "\n")
cat("Terms with padj < 0.01:        ",
    sum(go_df$p.adjust < 0.01, na.rm = TRUE),                            "\n")
cat("NA in p.adjust:                ", sum(is.na(go_df$p.adjust)),        "\n")
cat("NA in Count:                   ", sum(is.na(go_df$Count)),           "\n")
cat("NA in geneID:                  ", sum(is.na(go_df$geneID)),          "\n\n")

# Confirm GeneRatio format
cat("GeneRatio format sample:       ", go_df$GeneRatio[1],               "\n")

# Confirm geneID separator
cat("geneID separator check:        ", go_df$geneID[1],                  "\n\n")

# Confirm top 10 is feasible
cat("Rows available for top 10:     ",
    min(nrow(go_df), 10), "of 10 requested\n\n")

############################################################
# BUILD TABLE 4
############################################################

table4 <- go_df %>%

    # Already sorted by p.adjust from clusterProfiler
    # but enforce explicitly for safety
    arrange(p.adjust) %>%

    # Take top 10 most significant terms
    head(10) %>%

    # Truncate geneID to 5 representative gene symbols
    # geneID confirmed as "/" separated gene symbols
    # (readable = TRUE was set in enrichGO)
    mutate(
        Representative_Genes = sapply(
            strsplit(geneID, "/"),
            function(x)
                paste(head(x, 5), collapse = ", ")
        )
    ) %>%

    # Select columns for manuscript
    select(
        ID,
        Description,
        Count,
        GeneRatio,
        p.adjust,
        Representative_Genes
    )

############################################################
# RENAME COLUMNS
############################################################

colnames(table4) <- c(
    "GO_ID",
    "Pathway",
    "Gene_Count",
    "Gene_Ratio",
    "Adjusted_P",
    "Representative_Genes"
)

############################################################
# FORMAT COLUMNS
############################################################

# Format adjusted p-values
# Use signif() here — enrichment p-values sit in a
# moderate range (not astronomically small like DEG padj)
# signif(3) gives clean scientific notation where needed
table4$Adjusted_P <- signif(
    table4$Adjusted_P,
    3
)

############################################################
# FINAL VERIFICATION
############################################################

cat("========================================\n")
cat("TABLE 4 PREVIEW\n")
cat("========================================\n\n")

print(table4, row.names = FALSE)

cat("\nRow count:                     ", nrow(table4),                    "\n")
cat("Most significant term:         ", table4$Pathway[1],                "\n")
cat("Most significant padj:         ", table4$Adjusted_P[1],             "\n")
cat("Least significant padj:        ", table4$Adjusted_P[nrow(table4)],  "\n")

# Confirm no raw geneID strings leaked through
# (i.e., confirm truncation worked on all rows)
gene_col_check <- all(
    !grepl("/", table4$Representative_Genes)
)

if (gene_col_check) {
    message("Representative_Genes: all entries clean — no raw strings.")
} else {
    warning(
        "Representative_Genes: some entries still contain '/' separator.",
        " Check strsplit logic."
    )
}

############################################################
# SAVE
############################################################

write.csv(
    table4,
    "Table4_GO_BP_Enrichment.csv",
    row.names = FALSE
)

cat("\n========================================\n")
cat("TABLE 4 COMPLETE\n")
cat("========================================\n")
cat("\nFile saved:\n")
cat("1. Table4_GO_BP_Enrichment.csv\n")
cat("\nKEGG note for manuscript:\n")
cat("KEGG enrichment yielded only 2 significant\n")
cat("pathways (hsa04082, hsa04723) at padj < 0.05,\n")
cat("insufficient for pathway-level interpretation.\n")
cat("Results reported in manuscript text only.\n")
