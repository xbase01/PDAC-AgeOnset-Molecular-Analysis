############################################################
# LOAD LIBRARIES
############################################################

library(data.table)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
library(broom)

############################################################
# LOAD DATA
############################################################

clinical <- fread("TCGA_PAAD_Cleaned_Age_Stratified.csv")

############################################################
# CREATE OVERALL SURVIVAL VARIABLES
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
# FILTER PRIMARY ANALYSIS COHORTS
############################################################

surv_data <- clinical %>%
    filter(
        Primary_Cohort %in% c("YOPDAC", "AOPDAC"),
        !is.na(OS_time),
        !is.na(OS_event)
    )

############################################################
# CLEAN PATHOLOGIC STAGE
# COLLAPSE INTO BIOLOGICALLY STABLE GROUPS
############################################################

surv_data$Stage_Group <- case_when(

    surv_data$stage_event_pathologic_stage %in%
        c("Stage IA", "Stage IB",
          "Stage IIA", "Stage IIB") ~ "Localized",

    surv_data$stage_event_pathologic_stage %in%
        c("Stage III", "Stage IV") ~ "Advanced",

    TRUE ~ NA_character_
)

############################################################
# CLEAN HISTOLOGIC GRADE
############################################################

surv_data$Grade_Group <- case_when(

    surv_data$neoplasm_histologic_grade == "G1" ~ "G1",

    surv_data$neoplasm_histologic_grade == "G2" ~ "G2",

    surv_data$neoplasm_histologic_grade %in%
        c("G3", "G4") ~ "G3_G4",

    TRUE ~ NA_character_
)

############################################################
# CONVERT TO FACTORS
############################################################

surv_data$Primary_Cohort <- factor(
    surv_data$Primary_Cohort,
    levels = c("AOPDAC", "YOPDAC")
)

surv_data$gender <- factor(surv_data$gender)

surv_data$Stage_Group <- factor(
    surv_data$Stage_Group,
    levels = c("Localized", "Advanced")
)

surv_data$Grade_Group <- factor(
    surv_data$Grade_Group,
    levels = c("G1", "G2", "G3_G4")
)

############################################################
# DATA VALIDATION
############################################################

cat("========================================\n")
cat("SURVIVAL DATA SUMMARY\n")
cat("========================================\n\n")

cat("Total patients:", nrow(surv_data), "\n\n")

cat("Cohort distribution:\n")
print(table(surv_data$Primary_Cohort))

cat("\nGender distribution:\n")
print(table(surv_data$gender))

cat("\nStage distribution:\n")
print(table(surv_data$Stage_Group, useNA = "ifany"))

cat("\nGrade distribution:\n")
print(table(surv_data$Grade_Group, useNA = "ifany"))

############################################################
# CREATE SURVIVAL OBJECT
############################################################

surv_object <- Surv(
    time = surv_data$OS_time,
    event = surv_data$OS_event
)

############################################################
# KAPLAN-MEIER SURVIVAL ANALYSIS
############################################################

km_fit <- survfit(
    surv_object ~ Primary_Cohort,
    data = surv_data
)

############################################################
# LOG-RANK TEST
############################################################

logrank_test <- survdiff(
    surv_object ~ Primary_Cohort,
    data = surv_data
)

cat("\n========================================\n")
cat("LOG-RANK TEST\n")
cat("========================================\n\n")

print(logrank_test)

############################################################
# KAPLAN-MEIER PLOT
############################################################

km_plot <- ggsurvplot(
    km_fit,
    data = surv_data,
    pval = TRUE,
    conf.int = TRUE,
    risk.table = TRUE,
    surv.median.line = "hv",
    censor = TRUE,

    xlab = "Time (Days)",
    ylab = "Overall Survival Probability",

    title = "Kaplan-Meier Overall Survival Analysis",
    subtitle = "YOPDAC vs AOPDAC",

    legend.title = "Cohort",
    legend.labs = c("AOPDAC", "YOPDAC"),

    palette = c("#D55E00", "#0072B2"),

    risk.table.height = 0.25,

    ggtheme = theme_bw()
)

print(km_plot)

############################################################
# MULTIVARIABLE COX PROPORTIONAL HAZARDS MODEL
############################################################

cox_model <- coxph(
    surv_object ~
        Primary_Cohort +
        gender +
        Stage_Group +
        Grade_Group,
    data = surv_data
)

############################################################
# COX MODEL SUMMARY
############################################################

cat("\n========================================\n")
cat("MULTIVARIABLE COX MODEL\n")
cat("========================================\n\n")

summary(cox_model)

############################################################
# PROPORTIONAL HAZARDS ASSUMPTION
############################################################

cat("\n========================================\n")
cat("PROPORTIONAL HAZARDS TEST\n")
cat("========================================\n\n")

ph_test <- cox.zph(cox_model)

print(ph_test)

############################################################
# EXTRACT PUBLICATION-READY RESULTS TABLE
############################################################

cox_results <- tidy(
    cox_model,
    exponentiate = TRUE,
    conf.int = TRUE
)

cox_results <- cox_results %>%
    select(
        term,
        estimate,
        conf.low,
        conf.high,
        p.value
    )

colnames(cox_results) <- c(
    "Variable",
    "Hazard_Ratio",
    "CI_Lower",
    "CI_Upper",
    "P_Value"
)

############################################################
# ROUND RESULTS
############################################################

cox_results$Hazard_Ratio <- round(
    cox_results$Hazard_Ratio,
    3
)

cox_results$CI_Lower <- round(
    cox_results$CI_Lower,
    3
)

cox_results$CI_Upper <- round(
    cox_results$CI_Upper,
    3
)

cox_results$P_Value <- round(
    cox_results$P_Value,
    4
)

############################################################
# DISPLAY RESULTS
############################################################

cat("\n========================================\n")
cat("PUBLICATION-READY COX RESULTS\n")
cat("========================================\n\n")

print(cox_results)

############################################################
# SAVE RESULTS
############################################################

write.csv(
    cox_results,
    "Cox_Model_Results.csv",
    row.names = FALSE
)

############################################################
# SAVE KAPLAN-MEIER FIGURE
############################################################

ggsave(
    filename = "KM_Age_Cohorts.png",
    plot = km_plot$plot,
    width = 8,
    height = 6,
    dpi = 300
)

############################################################
# SAVE RISK TABLE FIGURE
############################################################

ggsave(
    filename = "KM_Age_Cohorts_With_RiskTable.png",
    plot = print(
        km_plot,
        newpage = FALSE
    ),
    width = 8,
    height = 8,
    dpi = 300
)
############################################################
# SESSION COMPLETE
############################################################

cat("\n========================================\n")
cat("SURVIVAL ANALYSIS COMPLETE\n")
cat("========================================\n")

cat("\nFiles generated:\n")
cat("1. Cox_Model_Results.csv\n")
cat("2. KM_Age_Cohorts.png\n")
cat("3. KM_Age_Cohorts_With_RiskTable.png\n")


###########################################################
# SENSITIVITY CHECK: Stratified Cox Model (by Stage)
###########################################################
# Rationale: Stage_Group violated the proportional hazards
# assumption (p = 0.036) in the main model. We refit using
# Stage as a stratum to validate robustness of findings.
###########################################################

cox_model_strat <- coxph(
  Surv(OS_time, OS_event) ~ Primary_Cohort + gender + Grade_Group + strata(Stage_Group),
  data = surv_data
)

strat_sum <- summary(cox_model_strat)
print(strat_sum)

ph_strat <- cox.zph(cox_model_strat)
print(ph_strat)

# Optional: save output
sink("Cox_Model_Stratified_ByStage_Summary.txt")
print(strat_sum)
cat("\n--- PH test ---\n")
print(ph_strat)
sink()

