############################################################
# TABLE 2: MULTIVARIABLE COX REGRESSION
# TCGA-PAAD: YOPDAC vs. AOPDAC
#
# Self-contained script — refits models directly from
# source data. No dependency on saved session objects.
#
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly:
#   - Same data source
#   - Same OS time construction
#   - Same cohort filter
#   - Same stage/grade collapse logic
#   - Same factor reference levels
#   - Same model specifications
#
# Outputs:
#   Table2_Cox_Regression.csv
#   Table2_Supplementary_Stratified_Cox.csv
############################################################

library(data.table)
library(dplyr)
library(survival)
library(broom)

############################################################
# LOAD DATA
############################################################

clinical <- fread("TCGA_PAAD_Cleaned_Age_Stratified.csv")

############################################################
# CONSTRUCT OVERALL SURVIVAL VARIABLES
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly
############################################################

clinical$OS_time <- ifelse(
    !is.na(clinical$days_to_death),
    clinical$days_to_death,
    clinical$days_to_last_followup
)

clinical$OS_event <- ifelse(
    clinical$vital_status == "Dead",
    1,
    0
)

############################################################
# FILTER TO PRIMARY ANALYSIS COHORTS
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly
############################################################

surv_data <- clinical %>%
    filter(
        Primary_Cohort %in% c("YOPDAC", "AOPDAC"),
        !is.na(OS_time),
        !is.na(OS_event)
    )

############################################################
# STAGE COLLAPSE
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly
############################################################

surv_data$Stage_Group <- case_when(

    surv_data$stage_event_pathologic_stage %in%
        c(
            "Stage IA",
            "Stage IB",
            "Stage IIA",
            "Stage IIB"
        ) ~ "Localized",

    surv_data$stage_event_pathologic_stage %in%
        c(
            "Stage III",
            "Stage IV"
        ) ~ "Advanced",

    TRUE ~ NA_character_
)

############################################################
# GRADE COLLAPSE
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly
############################################################

surv_data$Grade_Group <- case_when(

    surv_data$neoplasm_histologic_grade ==
        "G1" ~ "G1",

    surv_data$neoplasm_histologic_grade ==
        "G2" ~ "G2",

    surv_data$neoplasm_histologic_grade %in%
        c("G3", "G4") ~ "G3_G4",

    TRUE ~ NA_character_
)

############################################################
# FACTOR LEVELS
# Mirrors 03_TCGA_PAAD_survival_analysis.R exactly
# Reference levels:
#   Primary_Cohort → AOPDAC
#   gender         → Female (alphabetical default)
#   Stage_Group    → Localized
#   Grade_Group    → G1
############################################################

surv_data$Primary_Cohort <- factor(
    surv_data$Primary_Cohort,
    levels = c("AOPDAC", "YOPDAC")
)

surv_data$gender <- factor(
    surv_data$gender
)

surv_data$Stage_Group <- factor(
    surv_data$Stage_Group,
    levels = c("Localized", "Advanced")
)

surv_data$Grade_Group <- factor(
    surv_data$Grade_Group,
    levels = c("G1", "G2", "G3_G4")
)

############################################################
# VERIFICATION CHECKS
############################################################

cat("========================================\n")
cat("PRE-MODEL VERIFICATION\n")
cat("========================================\n\n")

cat("Cohort N:\n")
print(table(surv_data$Primary_Cohort))

cat("\nFactor reference levels:\n")
cat("Primary_Cohort ref:", levels(surv_data$Primary_Cohort)[1], "\n")
cat("gender ref:",         levels(surv_data$gender)[1],         "\n")
cat("Stage_Group ref:",    levels(surv_data$Stage_Group)[1],    "\n")
cat("Grade_Group ref:",    levels(surv_data$Grade_Group)[1],    "\n")

cat("\nStage distribution:\n")
print(table(surv_data$Stage_Group, useNA = "ifany"))

cat("\nGrade distribution:\n")
print(table(surv_data$Grade_Group, useNA = "ifany"))

############################################################
# SURVIVAL OBJECT
############################################################

surv_object <- Surv(
    time  = surv_data$OS_time,
    event = surv_data$OS_event
)

############################################################
# FIT MAIN COX MODEL
############################################################

cox_model <- coxph(
    surv_object ~
        Primary_Cohort +
        gender +
        Stage_Group +
        Grade_Group,
    data = surv_data
)

cat("\n========================================\n")
cat("MAIN COX MODEL SUMMARY\n")
cat("========================================\n\n")

print(summary(cox_model))

cat("\nConfirmed model terms:\n")
print(tidy(cox_model)$term)

############################################################
# PROPORTIONAL HAZARDS CHECK — MAIN MODEL
############################################################

cat("\n========================================\n")
cat("PH ASSUMPTION TEST — MAIN MODEL\n")
cat("========================================\n\n")

ph_test <- cox.zph(cox_model)
print(ph_test)

############################################################
# FIT STRATIFIED COX MODEL
# Stage_Group violated PH assumption (p = 0.036)
# in the main model — refitted with Stage as stratum
############################################################

cox_model_strat <- coxph(
    Surv(OS_time, OS_event) ~
        Primary_Cohort +
        gender +
        Grade_Group +
        strata(Stage_Group),
    data = surv_data
)

cat("\n========================================\n")
cat("STRATIFIED COX MODEL SUMMARY\n")
cat("========================================\n\n")

print(summary(cox_model_strat))

cat("\nConfirmed stratified model terms:\n")
print(tidy(cox_model_strat)$term)

############################################################
# PH CHECK — STRATIFIED MODEL
############################################################

cat("\n========================================\n")
cat("PH ASSUMPTION TEST — STRATIFIED MODEL\n")
cat("========================================\n\n")

ph_strat <- cox.zph(cox_model_strat)
print(ph_strat)

############################################################
# HELPER FUNCTIONS
############################################################

# ----------------------------------------------------------
# Section header + reference row builder
# Creates two rows:
#   Row 1 → covariate section label (blank HR/CI/P)
#   Row 2 → reference category label with em-dash
# ----------------------------------------------------------

make_ref_section <- function(section_header, ref_label) {
    data.frame(
        Variable     = c(
            section_header,
            paste0("  ", ref_label, " (ref)")
        ),
        Hazard_Ratio = c(NA,   NA),
        CI_95        = c("",   "\u2014"),
        P_Value      = c("",   "\u2014"),
        stringsAsFactors = FALSE
    )
}

# ----------------------------------------------------------
# Term mapper
# Applies case_when() mapping and formats columns
# ----------------------------------------------------------

format_cox_table <- function(model, term_map) {

    tidy(
        model,
        exponentiate = TRUE,
        conf.int     = TRUE
    ) %>%
        mutate(
            Variable = case_when(
                !!!term_map,
                TRUE ~ term           # safety fallback
            )
        ) %>%
        mutate(
            Hazard_Ratio = round(estimate, 2),

            CI_95 = paste0(
                round(conf.low,  2),
                "\u2013",             # en-dash
                round(conf.high, 2)
            ),

            P_Value = format.pval(
                p.value,
                digits = 3,
                eps    = 0.001
            )
        ) %>%
        select(Variable, Hazard_Ratio, CI_95, P_Value)
}

# ----------------------------------------------------------
# Unmapped term checker
# Warns if any term fell through to the safety fallback
# ----------------------------------------------------------

check_unmapped <- function(tbl, model, model_name) {
    raw <- tbl$Variable[tbl$Variable %in% tidy(model)$term]
    if (length(raw) > 0) {
        warning(
            "Unmapped terms in ",
            model_name,
            " — update case_when(): ",
            paste(raw, collapse = ", ")
        )
    } else {
        message(
            "All terms mapped successfully in ",
            model_name,
            "."
        )
    }
}

############################################################
# TERM MAPS
############################################################

# Main model term map
main_term_map <- rlang::exprs(
    term == "Primary_CohortYOPDAC" ~ "YOPDAC vs. AOPDAC",
    term == "genderMALE"           ~ "Male sex",
    term == "Stage_GroupAdvanced"  ~ "Advanced stage",
    term == "Grade_GroupG2"        ~ "Intermediate grade (G2)",
    term == "Grade_GroupG3_G4"     ~
        paste0("High grade (G3\u2013G4)")
)

# Stratified model term map
# Stage_Group removed — it is now a stratum, not a covariate
strat_term_map <- rlang::exprs(
    term == "Primary_CohortYOPDAC" ~ "YOPDAC vs. AOPDAC",
    term == "genderMALE"           ~ "Male sex",
    term == "Grade_GroupG2"        ~ "Intermediate grade (G2)",
    term == "Grade_GroupG3_G4"     ~
        paste0("High grade (G3\u2013G4)")
)

############################################################
# BUILD MAIN MODEL TABLE
############################################################

cox_table <- format_cox_table(
    cox_model,
    main_term_map
)

check_unmapped(cox_table, cox_model, "main Cox model")

# Indent all data rows for visual alignment under headers
cox_table$Variable <- paste0("  ", cox_table$Variable)

############################################################
# ASSEMBLE TABLE 2 WITH HEADERS AND REFERENCE ROWS
############################################################

table2_final <- rbind(

    # Age cohort
    make_ref_section(
        "Age cohort",
        "AOPDAC (\u226570 years)"
    ),
    cox_table[
        cox_table$Variable ==
            "  YOPDAC vs. AOPDAC", ],

    # Sex
    make_ref_section(
        "Sex",
        "Female"
    ),
    cox_table[
        cox_table$Variable ==
            "  Male sex", ],

    # Pathologic stage
    make_ref_section(
        "Pathologic stage",
        "Localized (Stage I\u2013II)"
    ),
    cox_table[
        cox_table$Variable ==
            "  Advanced stage", ],

    # Histologic grade
    make_ref_section(
        "Histologic grade",
        "Well differentiated (G1)"
    ),
    cox_table[
        cox_table$Variable ==
            "  Intermediate grade (G2)", ],
    cox_table[
        cox_table$Variable ==
            paste0("  High grade (G3\u2013G4)"), ]
)

############################################################
# BUILD SUPPLEMENTARY STRATIFIED MODEL TABLE
############################################################

cox_strat_table <- format_cox_table(
    cox_model_strat,
    strat_term_map
)

check_unmapped(
    cox_strat_table,
    cox_model_strat,
    "stratified Cox model"
)

cox_strat_table$Variable <- paste0(
    "  ",
    cox_strat_table$Variable
)

table2_supp <- rbind(

    # Age cohort
    make_ref_section(
        "Age cohort",
        "AOPDAC (\u226570 years)"
    ),
    cox_strat_table[
        cox_strat_table$Variable ==
            "  YOPDAC vs. AOPDAC", ],

    # Sex
    make_ref_section(
        "Sex",
        "Female"
    ),
    cox_strat_table[
        cox_strat_table$Variable ==
            "  Male sex", ],

    # Grade — Stage is a stratum here, not a row
    make_ref_section(
        "Histologic grade (Stage stratified)",
        "Well differentiated (G1)"
    ),
    cox_strat_table[
        cox_strat_table$Variable ==
            "  Intermediate grade (G2)", ],
    cox_strat_table[
        cox_strat_table$Variable ==
            paste0("  High grade (G3\u2013G4)"), ]
)

############################################################
# PRINT RESULTS
############################################################

cat("\n========================================\n")
cat("TABLE 2: MAIN COX MODEL\n")
cat("========================================\n\n")

print(table2_final, row.names = FALSE)

cat("\n========================================\n")
cat("SUPPLEMENTARY: STRATIFIED COX MODEL\n")
cat("(Stage_Group violated PH: p = 0.036)\n")
cat("========================================\n\n")

print(table2_supp, row.names = FALSE)

############################################################
# SAVE
############################################################

write.csv(
    table2_final,
    "Table2_Cox_Regression.csv",
    row.names = FALSE,
    na        = ""
)

write.csv(
    table2_supp,
    "Table2_Supplementary_Stratified_Cox.csv",
    row.names = FALSE,
    na        = ""
)

cat("\n========================================\n")
cat("TABLE 2 COMPLETE\n")
cat("========================================\n")
cat("\nFiles saved:\n")
cat("1. Table2_Cox_Regression.csv\n")
cat("2. Table2_Supplementary_Stratified_Cox.csv\n")
