library(TCGAbiolinks)
library(maftools)
library(data.table)

#########################################################
#   Download/Prepare the Clinical Data from TCGA-PAAD   #
#########################################################

query <- GDCquery(
    project = "TCGA-PAAD",
    data.category = "Clinical",
    data.type = "Clinical Supplement",
    data.format = "BCR XML"
)

GDCdownload(query, method = "api", files.per.chunk = 10)

# Prepare the data
clinical_raw <- GDCprepare(query)

# Extract the patient-level clinical information
clinical_paad <- GDCprepare_clinic(query, clinical.info = "patient")

# Save the raw clinical data
fwrite(clinical_paad, "TCGA_PAAD_Clinical_Raw.csv")

# ====================== FILTER FOR TRUE PDAC ======================
pdac_patients <- clinical_paad[grep("adenocarcinoma|ductal", 
                                   clinical_paad$histological_type, 
                                   ignore.case = TRUE, perl = TRUE), ]

# Confirm the historical PDAC types left
print(sort(table(pdac_patients$histological_type), decreasing = TRUE))

# ====================== AGE COHORTS ======================
pdac_patients$age_at_diagnosis_years <- pdac_patients$age_at_initial_pathologic_diagnosis

pdac_patients$Primary_Cohort <- "Excluded (56-69 years)"
pdac_patients$Primary_Cohort[pdac_patients$age_at_diagnosis_years <= 55] <- "YOPDAC (<= 55)"
pdac_patients$Primary_Cohort[pdac_patients$age_at_diagnosis_years >= 70] <- "AOPDAC (>= 70)"

pdac_patients$Secondary_Cohort <- "Excluded (51-64 years)"
pdac_patients$Secondary_Cohort[pdac_patients$age_at_diagnosis_years <= 50] <- "YOPDAC_Sens (<= 50)"
pdac_patients$Secondary_Cohort[pdac_patients$age_at_diagnosis_years >= 65] <- "AOPDAC_Sens (>= 65)"

# Save the cleaned data
fwrite(pdac_patients, "TCGA_PAAD_Cleaned_Age_Stratified.csv")

# Final summary
cat("\n--- PRIMARY COHORTS (Main Analysis) ---\n")
print(table(pdac_patients$Primary_Cohort, useNA = "ifany"))

cat("\n--- SECONDARY COHORTS (Sensitivity Analysis) ---\n")
print(table(pdac_patients$Secondary_Cohort, useNA = "ifany"))


#########################################################
#   Download/Prepare the Mutation Data from TCGA-PAAD   #
#########################################################

query_mut <- GDCquery(
    project = "TCGA-PAAD",
    data.category = "Simple Nucleotide Variation",
    data.type = "Masked Somatic Mutation",
    workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

# Download
GDCdownload(query_mut, method = "api")

# Get only the .maf.gz files
maf_files <- list.files("GDCdata", pattern = "\\.maf\\.gz$", 
                       full.names = TRUE, recursive = TRUE)

cat("Found", length(maf_files), "MAF files. Reading them now...\n")

# Read all compressed MAF files and combine
maf_list <- lapply(maf_files, function(f) {
    fread(cmd = paste("zcat", shQuote(f)), sep = "\t", stringsAsFactors = FALSE)
})

maf_df <- rbindlist(maf_list, fill = TRUE)

# Save the combined MAF
fwrite(maf_df, "TCGA_PAAD_Mutect2_MAF.csv")
saveRDS(maf_df, "TCGA_PAAD_Mutect2_MAF.rds")

cat("\nSuccess! Combined MAF file created.\n")
cat("Total mutations:", nrow(maf_df), "\n")
cat("Unique samples:", length(unique(maf_df$Tumor_Sample_Barcode)), "\n")


# Quick Mutation File checks

# 1. Check key columns
colnames(maf_df)

# 2. Check how many unique patients we have
cat("Unique tumor samples in MAF:", length(unique(maf_df$Tumor_Sample_Barcode)), "\n")

# 3. Check if our 4 key genes are present
genes_of_interest <- c("KRAS", "TP53", "SMAD4", "CDKN2A")
print(maf_df[Hugo_Symbol %in% genes_of_interest, .N, by = Hugo_Symbol])

# 4. View first few mutations in our key genes
maf_df[Hugo_Symbol %in% genes_of_interest,
       .(Hugo_Symbol, Variant_Classification, Tumor_Sample_Barcode)][1:10]


#########################################################################
#           Mutation Frequency Analysis in Key Genes                    #       
#########################################################################
#  Objective: Compare KRAS, TP53, SMAD4, CDKN2A mutation frequencies    #
#            between YOPDAC (Young-Onset) and AOPDAC (Average-Onset)    #
#  Statistical Test: Fisher's Exact Test                                #
#########################################################################

library(data.table)
library(dplyr)

# --- 1. Load Cleaned Clinical Data ---
cat("Loading clinical data...\n")
clinical <- fread("TCGA_PAAD_Cleaned_Age_Stratified.csv")

# Create short patient barcode (first 12 chars) for matching MAF data
clinical$patient_id_short <- substr(clinical$bcr_patient_barcode, 1, 12)

# Define key driver genes of interest
genes_of_interest <- c("KRAS", "TP53", "SMAD4", "CDKN2A")

# --- 2. Extract Unique Patients With Mutations Per Gene ---
cat("Extracting unique patients per gene from MAF data...\n")
mut_patients_by_gene <- setNames(
    lapply(genes_of_interest, function(gene) {
        # Get all samples with mutations in this gene
        samples <- maf_df[maf_df$Hugo_Symbol == gene, Tumor_Sample_Barcode]
        # Convert to patient ID and keep unique values only
        unique(substr(samples, 1, 12))
    }), genes_of_interest)

# --- 3. Combined Function: Calculate Frequencies + Run Fisher's Test ---
analyze_mutation_cohort <- function(gene, cohort_var, df_clinical, df_mut_list) {
    
    mut_pats <- df_mut_list[[gene]]
    
    # Identify YOPDAC patients
    yopdac_idx <- df_clinical[[cohort_var]] %in% 
                  grep("^YOPDAC", df_clinical[[cohort_var]], value = TRUE)
    yopdac_total <- sum(yopdac_idx)
    yopdac_patients <- df_clinical$patient_id_short[yopdac_idx]
    yopdac_mut <- sum(yopdac_patients %in% mut_pats)
    yopdac_freq <- ifelse(yopdac_total > 0, round(yopdac_mut / yopdac_total * 100, 2), 0)
    
    # Identify AOPDAC patients
    aopdac_idx <- df_clinical[[cohort_var]] %in% 
                  grep("^AOPDAC", df_clinical[[cohort_var]], value = TRUE)
    aopdac_total <- sum(aopdac_idx)
    aopdac_patients <- df_clinical$patient_id_short[aopdac_idx]
    aopdac_mut <- sum(aopdac_patients %in% mut_pats)
    aopdac_freq <- ifelse(aopdac_total > 0, round(aopdac_mut / aopdac_total * 100, 2), 0)
    
    # --- FISHER'S EXACT TEST ---
    contingency_table <- matrix(c(yopdac_mut, yopdac_total - yopdac_mut,
                                  aopdac_mut, aopdac_total - aopdac_mut), 
                                nrow = 2, byrow = TRUE,
                                dimnames = list(Group = c("YOPDAC", "AOPDAC"),
                                                Status = c("Mutated", "Not_Mutated")))
    
    tryCatch({
        fisher_result <- fisher.test(contingency_table)
        p_val <- fisher_result$p.value
        or_est <- fisher_result$estimate
        
        # Handle NA Confidence Intervals gracefully
        ci_lower <- ifelse(is.na(fisher_result$conf.int[1]), 
                           "-", fisher_result$conf.int[1])
        ci_upper <- ifelse(is.na(fisher_result$conf.int[3]), 
                           "-", fisher_result$conf.int[3])
        significant <- ifelse(p_val < 0.05, "Yes", "No")
    }, error = function(e) {
        # Fallback in case test fails
        p_val <- NA; or_est <- NA; ci_lower <- NA; ci_upper <- NA; significant <- "Error"
    })
    
    # Return organized results table
    result_table <- data.frame(
        Gene = gene,
        Cohort = c("YOPDAC", "AOPDAC"),
        Mutated = c(yopdac_mut, aopdac_mut),
        Total = c(yopdac_total, aopdac_total),
        Frequency_Percent = c(yopdac_freq, aopdac_freq),
        stringsAsFactors = FALSE
    )
    
    stats_summary <- data.frame(
        Gene = gene,
        P_Value = p_val,
        Odds_Ratio = or_est,
        CI_Lower = ci_lower,
        CI_Upper = ci_upper,
        Significant = significant,
        stringsAsFactors = FALSE
    )
    
    return(list(Freq_Table = result_table, Stats_Table = stats_summary))
}

# --- 4. EXECUTE PRIMARY COHORTS (≤55 vs ≥70 years) ---
cat("\n=================================================================\n")
cat("PRIMARY COHORTS: YOPDAC (<= 55 yrs) vs AOPDAC (>= 70 yrs)\n")
cat("=================================================================\n\n")

primary_freq_all <- data.frame()
primary_stats_all <- data.frame()

for (gene in genes_of_interest) {
    cat(sprintf("--- %s ---\n", gene))
    
    results <- analyze_mutation_cohort(gene, "Primary_Cohort", clinical, mut_patients_by_gene)
    print(results$Freq_Table)
    
    cat(sprintf("Fisher's Exact Test: P=%.4f | OR=%.2f (%s - %s) | Sig=%s\n", 
                results$Stats_Table$P_Value, results$Stats_Table$Odds_Ratio,
                results$Stats_Table$CI_Lower, results$Stats_Table$CI_Upper,
                results$Stats_Table$Significant))
    cat("\n")
    
    primary_freq_all <- rbind(primary_freq_all, results$Freq_Table)
    primary_stats_all <- rbind(primary_stats_all, results$Stats_Table)
}

fwrite(primary_freq_all, "Mutation_Frequencies_Primary_Cohorts.csv")
fwrite(primary_stats_all, "Fisher_Test_Primary_Cohorts.csv")
cat("Results saved to CSV files.\n")

# --- 5. EXECUTE SECONDARY COHORTS (Johnson's Sensitivity: ≤50 vs ≥65 years) ---
cat("\n=================================================================\n")
cat("SECONDARY COHORTS (SENSITIVITY): YOPDAC (<= 50 yrs) vs AOPDAC (>= 65 yrs)\n")
cat("=================================================================\n\n")

secondary_freq_all <- data.frame()
secondary_stats_all <- data.frame()

for (gene in genes_of_interest) {
    cat(sprintf("--- %s ---\n", gene))
    
    results <- analyze_mutation_cohort(gene, "Secondary_Cohort", clinical, mut_patients_by_gene)
    print(results$Freq_Table)
    
    cat(sprintf("Fisher's Exact Test: P=%.4f | OR=%.2f (%s - %s) | Sig=%s\n", 
                results$Stats_Table$P_Value, results$Stats_Table$Odds_Ratio,
                results$Stats_Table$CI_Lower, results$Stats_Table$CI_Upper,
                results$Stats_Table$Significant))
    cat("\n")
    
    secondary_freq_all <- rbind(secondary_freq_all, results$Freq_Table)
    secondary_stats_all <- rbind(secondary_stats_all, results$Stats_Table)
}

fwrite(secondary_freq_all, "Mutation_Frequencies_Secondary_Cohorts.csv")
fwrite(secondary_stats_all, "Fisher_Test_Secondary_Cohorts.csv")
cat("All analyses complete! Files saved.\n")

