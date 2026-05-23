############################################################
# TABLE 1: BASELINE CLINICAL CHARACTERISTICS
# TCGA-PAAD: YOPDAC vs. AOPDAC
############################################################

library(data.table)
library(dplyr)
library(survival)

############################################################
# LOAD DATA
############################################################

clinical <- fread(
    "TCGA_PAAD_Cleaned_Age_Stratified.csv"
)

table_data <- clinical %>%
    filter(
        Primary_Cohort %in% c(
            "AOPDAC",
            "YOPDAC"
        )
    )

############################################################
# VERIFY KEY COLUMNS BEFORE PROCEEDING
############################################################

# Confirm stage levels present
message("--- Stage levels ---")
print(
    table(
        table_data$stage_event_pathologic_stage,
        table_data$Primary_Cohort,
        useNA = "ifany"
    )
)

# Confirm grade levels present
message("--- Grade levels ---")
print(
    table(
        table_data$neoplasm_histologic_grade,
        useNA = "ifany"
    )
)

# Confirm smoking codes present
message("--- Smoking codes ---")
print(
    table(
        table_data$tobacco_smoking_history,
        useNA = "ifany"
    )
)

# Confirm survival columns exist and are not all NA
message("--- OS time summary ---")
print(
    summary(table_data$days_to_death)
)
print(
    summary(table_data$days_to_last_followup)
)

# Confirm race column name
message("--- Race/Ethnicity column check ---")
print(
    names(table_data)[
        grepl(
            "race|ethnic",
            names(table_data),
            ignore.case = TRUE
        )
    ]
)

############################################################
# CLEAN VARIABLES
############################################################

# ----------------------------------------------------------
# Stage collapse
# FIX: ordered from most specific to least specific
# to prevent "^Stage I" from swallowing Stage III and IV
# ----------------------------------------------------------
table_data$Stage_Group <- case_when(
    grepl(
        "^Stage IV",
        table_data$stage_event_pathologic_stage
    ) ~ "Advanced",

    grepl(
        "^Stage III",
        table_data$stage_event_pathologic_stage
    ) ~ "Advanced",

    grepl(
        "^Stage II",
        table_data$stage_event_pathologic_stage
    ) ~ "Localized",

    grepl(
        "^Stage I",
        table_data$stage_event_pathologic_stage
    ) ~ "Localized",

    TRUE ~ NA_character_
)

# Verify fix worked
message("--- Stage_Group after fix ---")
print(
    table(
        table_data$Stage_Group,
        table_data$Primary_Cohort,
        useNA = "ifany"
    )
)

# ----------------------------------------------------------
# Grade collapse
# ----------------------------------------------------------
table_data$Grade_Group <- case_when(
    table_data$neoplasm_histologic_grade %in%
        c("G1", "G2") ~ "G1/G2",

    table_data$neoplasm_histologic_grade %in%
        c("G3", "G4") ~ "G3/G4",

    TRUE ~ NA_character_
)

# ----------------------------------------------------------
# Tumor site collapse
# ----------------------------------------------------------
table_data$Tumor_Site <- case_when(
    grepl(
        "Head",
        table_data$anatomic_neoplasm_subdivision,
        ignore.case = TRUE
    ) ~ "Head",

    grepl(
        "Body|Tail",
        table_data$anatomic_neoplasm_subdivision,
        ignore.case = TRUE
    ) ~ "Body/Tail",

    TRUE ~ NA_character_
)

# ----------------------------------------------------------
# Smoking history collapse
# TCGA codes:
#   1 = Lifelong Non-Smoker                         → Never
#   2 = Current Smoker                              → Ever
#   3 = Current Reformed Smoker > 15 years          → Ever
#   4 = Current Reformed Smoker ≤ 15 years          → Ever
#   5 = Current Reformed Smoker, duration unknown   → Ever
# ----------------------------------------------------------
table_data$Smoking_Group <- case_when(
    as.character(
        table_data$tobacco_smoking_history
    ) %in% c("1") ~ "Never",

    as.character(
        table_data$tobacco_smoking_history
    ) %in% c("2", "3", "4", "5") ~ "Ever",

    TRUE ~ NA_character_
)

# ----------------------------------------------------------
# Diabetes history
# ----------------------------------------------------------
table_data$Diabetes_Group <- case_when(
    table_data$history_of_diabetes == "YES" ~ "Yes",
    table_data$history_of_diabetes == "NO"  ~ "No",
    TRUE ~ NA_character_
)

# ----------------------------------------------------------
# Race/Ethnicity
# NOTE: update column name below if your verification
# above returned a different column name
# ----------------------------------------------------------
table_data$Race_Group <- case_when(
    grepl(
        "WHITE",
        table_data$race,
        ignore.case = TRUE
    ) ~ "White",

    grepl(
        "BLACK|AFRICAN",
        table_data$race,
        ignore.case = TRUE
    ) ~ "Black/African American",

    grepl(
        "ASIAN",
        table_data$race,
        ignore.case = TRUE
    ) ~ "Asian",

    grepl(
        "HISPANIC|LATINO",
        table_data$race,
        ignore.case = TRUE
    ) ~ "Hispanic/Latino",

    TRUE ~ NA_character_
)

# ----------------------------------------------------------
# Vital status
# ----------------------------------------------------------
table_data$Vital_Status <- case_when(
    table_data$vital_status == "Dead"  ~ "Dead",
    table_data$vital_status == "Alive" ~ "Alive",
    TRUE ~ NA_character_
)

############################################################
# SURVIVAL TIME CONSTRUCTION
############################################################

table_data$OS_time <- ifelse(
    !is.na(table_data$days_to_death),
    table_data$days_to_death,
    table_data$days_to_last_followup
)

table_data$OS_event <- ifelse(
    table_data$vital_status == "Dead",
    1,
    0
)

############################################################
# HELPER FUNCTIONS
############################################################

# ----------------------------------------------------------
# Categorical variable row builder
# ----------------------------------------------------------
make_cat_row <- function(var, label) {

    temp <- table_data %>%
        filter(!is.na(.data[[var]]))

    # Report missing counts as a check
    n_miss_ao <- sum(
        is.na(
            table_data[[var]][
                table_data$Primary_Cohort == "AOPDAC"
            ]
        )
    )
    n_miss_yo <- sum(
        is.na(
            table_data[[var]][
                table_data$Primary_Cohort == "YOPDAC"
            ]
        )
    )

    if (n_miss_ao > 0 | n_miss_yo > 0) {
        message(
            "Missing in [", label, "]: ",
            "AOPDAC = ", n_miss_ao,
            ", YOPDAC = ", n_miss_yo
        )
    }

    tab <- table(
        temp[[var]],
        temp$Primary_Cohort
    )

    # Simulation used for sparse tables to ensure
    # p-value is always computable
    p <- tryCatch(
        fisher.test(
            tab,
            simulate.p.value = TRUE,
            B = 10000
        )$p.value,
        error = function(e) NA_real_
    )

    vals <- rownames(tab)

    out <- data.frame()

    for (v in vals) {

        a_n <- tab[v, "AOPDAC"]
        y_n <- tab[v, "YOPDAC"]

        a_total <- sum(temp$Primary_Cohort == "AOPDAC")
        y_total <- sum(temp$Primary_Cohort == "YOPDAC")

        a_pct <- round(a_n / a_total * 100, 1)
        y_pct <- round(y_n / y_total * 100, 1)

        out <- rbind(
            out,
            data.frame(
                Variable = paste0("  ", label, ": ", v),
                AOPDAC   = paste0(a_n, " (", a_pct, "%)"),
                YOPDAC   = paste0(y_n, " (", y_pct, "%)"),
                P_Value  = format.pval(
                    p,
                    digits = 3,
                    eps    = 0.001
                ),
                stringsAsFactors = FALSE
            )
        )
    }

    return(out)
}

# ----------------------------------------------------------
# Section header row builder
# (for visual grouping in the final table)
# ----------------------------------------------------------
make_header_row <- function(label) {
    data.frame(
        Variable = label,
        AOPDAC   = "",
        YOPDAC   = "",
        P_Value  = "",
        stringsAsFactors = FALSE
    )
}

############################################################
# TOTAL N ROW
############################################################

n_ao <- sum(table_data$Primary_Cohort == "AOPDAC")
n_yo <- sum(table_data$Primary_Cohort == "YOPDAC")
n_total <- n_ao + n_yo

n_row <- data.frame(
    Variable = paste0("Total N = ", n_total),
    AOPDAC   = paste0("N = ", n_ao),
    YOPDAC   = paste0("N = ", n_yo),
    P_Value  = "",
    stringsAsFactors = FALSE
)

############################################################
# AGE ROW — Median (IQR)
############################################################

ao_age <- table_data$age_at_diagnosis_years[
    table_data$Primary_Cohort == "AOPDAC"
]

yo_age <- table_data$age_at_diagnosis_years[
    table_data$Primary_Cohort == "YOPDAC"
]

age_p <- wilcox.test(
    age_at_diagnosis_years ~ Primary_Cohort,
    data = table_data
)$p.value

age_row <- data.frame(
    Variable = "Age at diagnosis, median (IQR)",

    AOPDAC = paste0(
        median(ao_age, na.rm = TRUE),
        " (",
        quantile(ao_age, 0.25, na.rm = TRUE),
        "\u2013",                               # en-dash
        quantile(ao_age, 0.75, na.rm = TRUE),
        ")"
    ),

    YOPDAC = paste0(
        median(yo_age, na.rm = TRUE),
        " (",
        quantile(yo_age, 0.25, na.rm = TRUE),
        "\u2013",
        quantile(yo_age, 0.75, na.rm = TRUE),
        ")"
    ),

    P_Value = format.pval(
        age_p,
        digits = 3,
        eps    = 0.001
    ),

    stringsAsFactors = FALSE
)

############################################################
# MEDIAN OS ROW
############################################################

os_data <- table_data %>%
    filter(
        !is.na(OS_time),
        !is.na(OS_event)
    )

logrank <- survdiff(
    Surv(OS_time, OS_event) ~ Primary_Cohort,
    data = os_data
)

os_p <- 1 - pchisq(logrank$chisq, df = 1)

ao_os_med <- round(
    median(
        os_data$OS_time[os_data$Primary_Cohort == "AOPDAC"],
        na.rm = TRUE
    ) / 30.44,
    1
)

yo_os_med <- round(
    median(
        os_data$OS_time[os_data$Primary_Cohort == "YOPDAC"],
        na.rm = TRUE
    ) / 30.44,
    1
)

# IQR for OS in months
ao_os_q1 <- round(
    quantile(
        os_data$OS_time[os_data$Primary_Cohort == "AOPDAC"],
        0.25, na.rm = TRUE
    ) / 30.44,
    1
)
ao_os_q3 <- round(
    quantile(
        os_data$OS_time[os_data$Primary_Cohort == "AOPDAC"],
        0.75, na.rm = TRUE
    ) / 30.44,
    1
)

yo_os_q1 <- round(
    quantile(
        os_data$OS_time[os_data$Primary_Cohort == "YOPDAC"],
        0.25, na.rm = TRUE
    ) / 30.44,
    1
)
yo_os_q3 <- round(
    quantile(
        os_data$OS_time[os_data$Primary_Cohort == "YOPDAC"],
        0.75, na.rm = TRUE
    ) / 30.44,
    1
)

os_row <- data.frame(
    Variable = "Median OS in months (IQR)",

    AOPDAC = paste0(
        ao_os_med,
        " (",
        ao_os_q1,
        "\u2013",
        ao_os_q3,
        ")"
    ),

    YOPDAC = paste0(
        yo_os_med,
        " (",
        yo_os_q1,
        "\u2013",
        yo_os_q3,
        ")"
    ),

    P_Value = format.pval(
        os_p,
        digits = 3,
        eps    = 0.001
    ),

    stringsAsFactors = FALSE
)

############################################################
# BUILD TABLE 1
############################################################

table1 <- rbind(

    # --- Header ---
    n_row,

    # --- Demographics ---
    make_header_row("Demographics"),
    age_row,
    make_cat_row("gender",     "Sex"),
    make_cat_row("Race_Group", "Race/Ethnicity"),

    # --- Tumor Characteristics ---
    make_header_row("Tumor Characteristics"),
    make_cat_row("Grade_Group", "Histologic grade"),
    make_cat_row("Stage_Group", "Pathologic stage"),
    make_cat_row("Tumor_Site",  "Tumor site"),

    # --- Risk Factors ---
    make_header_row("Risk Factors"),
    make_cat_row("Diabetes_Group", "Diabetes history"),
    make_cat_row("Smoking_Group",  "Smoking history"),

    # --- Outcomes ---
    make_header_row("Outcomes"),
    make_cat_row("Vital_Status", "Vital status"),
    os_row
)

############################################################
# FINAL PRINT & SAVE
############################################################

print(table1, row.names = FALSE)

write.csv(
    table1,
    "Table1_Baseline_Characteristics.csv",
    row.names = FALSE
)

message("Table 1 saved to Table1_Baseline_Characteristics.csv")
