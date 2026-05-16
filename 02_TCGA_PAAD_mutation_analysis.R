###############################################################
#         TCGA-PAAD YOPDAC vs AOPDAC ANALYSIS PIPELINE
#   Clinical + Somatic Mutation Frequency Statistical Analysis
###############################################################

# ==========================
# Load Required Libraries
# ==========================

library(TCGAbiolinks)
library(maftools)
library(data.table)
library(dplyr)

###############################################################
#                 SECTION 1: CLINICAL DATA
###############################################################

cat("========================================\n")
cat("DOWNLOADING CLINICAL DATA\n")
cat("========================================\n")

query_clin <- GDCquery(
    project = "TCGA-PAAD",
    data.category = "Clinical",
    data.type = "Clinical Supplement",
    data.format = "BCR XML"
)

GDCdownload(query_clin, method = "api", files.per.chunk = 10)

# Prepare raw clinical object
clinical_raw <- GDCprepare(query_clin)

# Extract patient-level clinical data
clinical_paad <- GDCprepare_clinic(
    query_clin,
    clinical.info = "patient"
)

# Save raw clinical file
fwrite(clinical_paad, "TCGA_PAAD_Clinical_Raw.csv")

###############################################################
#                 FILTER TRUE PDAC CASES
###############################################################

cat("\nFiltering for true PDAC histologies...\n")

pdac_patients <- clinical_paad[
    !is.na(clinical_paad$histological_type) &
    grepl(
        "adenocarcinoma|ductal",
       clinical_paad$histological_type,
        ignore.case = TRUE
    ),
]

# Verify histologies retained
cat("\nHistological subtypes retained:\n")
print(sort(table(pdac_patients$histological_type), decreasing = TRUE))

###############################################################
#                 AGE STRATIFICATION
###############################################################

cat("\nCreating age cohorts...\n")

pdac_patients$age_at_diagnosis_years <-
    as.numeric(pdac_patients$age_at_initial_pathologic_diagnosis)

# ---------- PRIMARY COHORT ----------
# YOPDAC <=55
# AOPDAC >=70

pdac_patients$Primary_Cohort <- "Excluded"

pdac_patients$Primary_Cohort[
    pdac_patients$age_at_diagnosis_years <= 55
] <- "YOPDAC"

pdac_patients$Primary_Cohort[
    pdac_patients$age_at_diagnosis_years >= 70
] <- "AOPDAC"

# ---------- SECONDARY / SENSITIVITY ----------
# YOPDAC <=50
# AOPDAC >=65

pdac_patients$Secondary_Cohort <- "Excluded"

pdac_patients$Secondary_Cohort[
    pdac_patients$age_at_diagnosis_years <= 50
] <- "YOPDAC"

pdac_patients$Secondary_Cohort[
    pdac_patients$age_at_diagnosis_years >= 65
] <- "AOPDAC"

# Create patient ID for matching mutations
pdac_patients$patient_id_short <-
    substr(pdac_patients$bcr_patient_barcode, 1, 12)

###############################################################
#                 SAVE CLEANED CLINICAL
###############################################################

fwrite(
    pdac_patients,
    "TCGA_PAAD_Cleaned_Age_Stratified.csv"
)

cat("\n========================================\n")
cat("PRIMARY COHORT SUMMARY\n")
cat("========================================\n")

print(table(pdac_patients$Primary_Cohort))

cat("\n========================================\n")
cat("SECONDARY COHORT SUMMARY\n")
cat("========================================\n")

print(table(pdac_patients$Secondary_Cohort))

###############################################################
#                 SECTION 2: MUTATION DATA
###############################################################

cat("\n========================================\n")
cat("DOWNLOADING MUTATION DATA\n")
cat("========================================\n")

query_mut <- GDCquery(
    project = "TCGA-PAAD",
    data.category = "Simple Nucleotide Variation",
    data.type = "Masked Somatic Mutation",
    workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

GDCdownload(query_mut, method = "api")

###############################################################
#                 READ ALL MAF FILES
###############################################################

maf_list <- lapply(maf_files, function(f) {

    fread(
        cmd = paste("zcat", shQuote(f)),
        sep = "\t",
        skip = "Hugo_Symbol",  
        header = TRUE,
        data.table = TRUE
    )
})

maf_df <- rbindlist(maf_list, fill = TRUE)

"""comment out because the first line started #version to remove the warnings

maf_files <- list.files(
    "GDCdata",
    pattern = "\\.maf\\.gz$",
    full.names = TRUE,
    recursive = TRUE
)

cat("\nFound", length(maf_files), "MAF files.\n")

maf_list <- lapply(maf_files, function(f) {
    fread(
        cmd = paste("zcat", shQuote(f)),
        sep = "\t",
        stringsAsFactors = FALSE,
        data.table = TRUE
    )
})

maf_df <- rbindlist(maf_list, fill = TRUE)"""

###############################################################
#             KEEP PRIMARY TUMORS ONLY
###############################################################

cat("\nFiltering primary tumors only...\n")

maf_df <- maf_df[
    substr(Tumor_Sample_Barcode, 14, 15) == "01"
]

###############################################################
#             KEEP NON-SILENT MUTATIONS ONLY
###############################################################

cat("Filtering non-silent mutations only...\n")

non_silent <- c(
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
    "In_Frame_Del",
    "In_Frame_Ins"
)

maf_df <- maf_df[
    Variant_Classification %in% non_silent
]

###############################################################
#                 SAVE FILTERED MAF
###############################################################

fwrite(maf_df, "TCGA_PAAD_Filtered_MAF.csv")
saveRDS(maf_df, "TCGA_PAAD_Filtered_MAF.rds")

cat("\n========================================\n")
cat("MUTATION DATA SUMMARY\n")
cat("========================================\n")

cat("Total mutations:", nrow(maf_df), "\n")
cat("Unique tumor samples:",
    length(unique(maf_df$Tumor_Sample_Barcode)), "\n")

###############################################################
#                 KEY DRIVER GENES
###############################################################

genes_of_interest <- c(
    "KRAS",
    "TP53",
    "SMAD4",
    "CDKN2A"
)

cat("\nMutation counts in key genes:\n")

print(
    maf_df[
        Hugo_Symbol %in% genes_of_interest,
        .N,
        by = Hugo_Symbol
    ]
)

###############################################################
#       CREATE PATIENT LISTS FOR EACH GENE
###############################################################

cat("\nExtracting unique patients per gene...\n")

mut_patients_by_gene <- setNames(
    lapply(genes_of_interest, function(gene) {

        samples <- maf_df[
            Hugo_Symbol == gene,
            Tumor_Sample_Barcode
        ]

        unique(substr(samples, 1, 12))

    }),
    genes_of_interest
)

###############################################################
#             MUTATION FREQUENCY ANALYSIS
###############################################################

analyze_mutation_cohort <- function(
    gene,
    cohort_var,
    df_clinical,
    df_mut_list
) {

    mut_pats <- df_mut_list[[gene]]

    ###########################################################
    # YOPDAC
    ###########################################################

    yopdac_patients <- df_clinical[
    	df_clinical[[cohort_var]] == "YOPDAC",
    	"patient_id_short",
    	drop = TRUE
    ]

    yopdac_total <- length(yopdac_patients)

    yopdac_mut <- sum(yopdac_patients %in% mut_pats)

    yopdac_freq <- round(
        (yopdac_mut / yopdac_total) * 100,
        2
    )

    ###########################################################
    # AOPDAC
    ###########################################################

    aopdac_patients <- df_clinical[
    	df_clinical[[cohort_var]] == "AOPDAC",
    	"patient_id_short",
    	drop = TRUE
    ]
    
    aopdac_total <- length(aopdac_patients)

    aopdac_mut <- sum(aopdac_patients %in% mut_pats)

    aopdac_freq <- round(
        (aopdac_mut / aopdac_total) * 100,
        2
    )

    ###########################################################
    # FISHER'S EXACT TEST
    ###########################################################

    contingency_table <- matrix(
        c(
            yopdac_mut,
            yopdac_total - yopdac_mut,
            aopdac_mut,
            aopdac_total - aopdac_mut
        ),
        nrow = 2,
        byrow = TRUE,
        dimnames = list(
            Group = c("YOPDAC", "AOPDAC"),
            Status = c("Mutated", "Not_Mutated")
        )
    )

    fisher_result <- fisher.test(contingency_table)

    ###########################################################
    # EXTRACT STATISTICS
    ###########################################################

    p_val <- fisher_result$p.value

    or_est <- fisher_result$estimate

    ci_lower <- fisher_result$conf.int[1]

    ci_upper <- fisher_result$conf.int[2]

    significant <- ifelse(
        p_val < 0.05,
        "Yes",
        "No"
    )

    ###########################################################
    # HANDLE INFINITE ORs
    ###########################################################

    or_display <- ifelse(
        is.finite(or_est),
        round(or_est, 3),
        "Inf"
    )

    ###########################################################
    # RESULT TABLES
    ###########################################################

    freq_table <- data.frame(
        Gene = gene,
        Cohort = c("YOPDAC", "AOPDAC"),
        Mutated = c(yopdac_mut, aopdac_mut),
        Total = c(yopdac_total, aopdac_total),
        Frequency_Percent = c(yopdac_freq, aopdac_freq),
        stringsAsFactors = FALSE
    )

    stats_table <- data.frame(
        Gene = gene,
        P_Value = p_val,
        Odds_Ratio = or_display,
        CI_Lower = round(ci_lower, 3),
        CI_Upper = round(ci_upper, 3),
        Significant = significant,
        stringsAsFactors = FALSE
    )

    return(list(
        Freq_Table = freq_table,
        Stats_Table = stats_table
    ))
}

###############################################################
#                 PRIMARY COHORT ANALYSIS
###############################################################

cat("\n=====================================================\n")
cat("PRIMARY ANALYSIS: YOPDAC <=55 vs AOPDAC >=70\n")
cat("=====================================================\n")

primary_freq_all <- data.frame()
primary_stats_all <- data.frame()

for (gene in genes_of_interest) {

    cat("\n-----------------------------------\n")
    cat("GENE:", gene, "\n")
    cat("-----------------------------------\n")

    results <- analyze_mutation_cohort(
        gene,
        "Primary_Cohort",
        pdac_patients,
        mut_patients_by_gene
    )

    print(results$Freq_Table)
    print(results$Stats_Table)

    primary_freq_all <-
        rbind(primary_freq_all, results$Freq_Table)

    primary_stats_all <-
        rbind(primary_stats_all, results$Stats_Table)
}

###############################################################
#                 MULTIPLE TESTING CORRECTION
###############################################################

primary_stats_all$FDR_Adjusted_P <-
    p.adjust(
        primary_stats_all$P_Value,
        method = "fdr"
    )

###############################################################
#                 SAVE PRIMARY RESULTS
###############################################################

fwrite(
    primary_freq_all,
    "Mutation_Frequencies_Primary.csv"
)

fwrite(
    primary_stats_all,
    "Fisher_Test_Primary.csv"
)

###############################################################
#             SECONDARY / SENSITIVITY ANALYSIS
###############################################################

cat("\n=====================================================\n")
cat("SENSITIVITY ANALYSIS: YOPDAC <=50 vs AOPDAC >=65\n")
cat("=====================================================\n")

secondary_freq_all <- data.frame()
secondary_stats_all <- data.frame()

for (gene in genes_of_interest) {

    cat("\n-----------------------------------\n")
    cat("GENE:", gene, "\n")
    cat("-----------------------------------\n")

    results <- analyze_mutation_cohort(
        gene,
        "Secondary_Cohort",
        pdac_patients,
        mut_patients_by_gene
    )

    print(results$Freq_Table)
    print(results$Stats_Table)

    secondary_freq_all <-
        rbind(secondary_freq_all, results$Freq_Table)

    secondary_stats_all <-
        rbind(secondary_stats_all, results$Stats_Table)
}

###############################################################
#                 MULTIPLE TESTING CORRECTION
###############################################################

secondary_stats_all$FDR_Adjusted_P <-
    p.adjust(
        secondary_stats_all$P_Value,
        method = "fdr"
    )

###############################################################
#                 SAVE SECONDARY RESULTS
###############################################################

fwrite(
    secondary_freq_all,
    "Mutation_Frequencies_Secondary.csv"
)

fwrite(
    secondary_stats_all,
    "Fisher_Test_Secondary.csv"
)

###############################################################
#                 FINAL SUMMARY
###############################################################

cat("\n========================================\n")
cat("ANALYSIS COMPLETE\n")
cat("========================================\n")

cat("\nFiles generated:\n")

cat("- TCGA_PAAD_Clinical_Raw.csv\n")
cat("- TCGA_PAAD_Cleaned_Age_Stratified.csv\n")
cat("- TCGA_PAAD_Filtered_MAF.csv\n")
cat("- TCGA_PAAD_Filtered_MAF.rds\n")
cat("- Mutation_Frequencies_Primary.csv\n")
cat("- Fisher_Test_Primary.csv\n")
cat("- Mutation_Frequencies_Secondary.csv\n")
cat("- Fisher_Test_Secondary.csv\n")
