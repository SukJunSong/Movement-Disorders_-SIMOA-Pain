# ============================================================
# PPMI 5-MARKER ANALYSIS -- 3 COHORTS x 3 ADJUSTMENTS
#
# Run AFTER the original working 5-marker script has created `dat`.
#
# This file is an extension of the previously successful v2 motor-adjustment patch.
# The original data/model logic is retained; only the requested cohort and
# covariate scenarios are added.
#
# Cohorts:
#   1) TOTAL
#   2) PD_DRUG_NAIVE
#   3) PD_DRUG_NAIVE_PAINMED_EXCLUDED
#
# Adjustments:
#   1) BASE   = Age + Sex
#   2) UPDRS3 = Age + Sex + NP3TOT
#   3) HY     = Age + Sex + NHY
#
# Uses:
#   - existing `dat` ONLY for expression, Age, Sex, PainRaw, Marker
#   - metaData BL.xlsx to restore diagnosis by PATNO
#   - medication flag CSV for V02 PD-drug exposure
#   - medication audit CSV for active pain-related analgesic exposure
#   - MDS-UPDRS Part III CSV for NP3TOT and NHY
#
# Does NOT use:
#   - dat$Diagnosis
#   - person_status
#   - scenario_data
#   - any RDS/cache
#   - Salmon files
# ============================================================

needed <- c(
  "dplyr", "readr", "readxl",
  "lme4", "lmerTest", "emmeans", "openxlsx"
)

missing_pkg <- needed[
  !vapply(needed, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkg) > 0) {
  stop("Missing packages: ", paste(missing_pkg, collapse = ", "))
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(openxlsx)
})


# ============================================================
# 1. Required existing expression object
# ============================================================

if (!exists("dat", inherits = TRUE)) {
  stop("`dat` is missing. Run the ORIGINAL working 5-marker script first.")
}

base_dat <- get("dat", inherits = TRUE)

required_dat <- c(
  "PATNO", "Visit", "Marker", "Gene",
  "Log2TPM", "Age", "Sex", "PainRaw"
)

miss_dat <- setdiff(required_dat, names(base_dat))

if (length(miss_dat) > 0) {
  stop("`dat` missing: ", paste(miss_dat, collapse = ", "))
}

if (nrow(base_dat) == 0) {
  stop("`dat` has 0 rows.")
}


# ============================================================
# 2. Exact input paths from your existing project
# ============================================================

META_PATH_CANDIDATES <- c(
  "D:/Song/PPMI_RNAseq_IR3_Analysis/PPMI/metaData BL.xlsx",
  "D:/Song/PPMI_RNAseq_IR3_Analysis/metaData BL.xlsx"
)

FLAGS_PATH_CANDIDATES <- c(
  "D:/Song/PPMI_RNAseq_IR3_Analysis/V02_DESeq2_Original_vs_Medication/05_V02_medication_patient_flags_ALL_groups.csv",
  "D:/Song/PPMI_RNAseq_IR3_Analysis/PPMI/V02_DESeq2_Original_vs_Medication/05_V02_medication_patient_flags_ALL_groups.csv"
)

AUDIT_PATH_CANDIDATES <- c(
  "D:/Song/PPMI_RNAseq_IR3_Analysis/V02_DESeq2_Original_vs_Medication/04_V02_medication_drug_audit.csv",
  "D:/Song/PPMI_RNAseq_IR3_Analysis/PPMI/V02_DESeq2_Original_vs_Medication/04_V02_medication_drug_audit.csv"
)

MOTOR_PATH_CANDIDATES <- c(
  "D:/Song/PPMI/MDS-UPDRS_Part_III_21Mar2025.csv",
  "D:/Song/PPMI/MDS-UPDRS_Part_III_21Mar2025(1).csv"
)

META_PATH <- META_PATH_CANDIDATES[file.exists(META_PATH_CANDIDATES)][1]
FLAGS_PATH <- FLAGS_PATH_CANDIDATES[file.exists(FLAGS_PATH_CANDIDATES)][1]
AUDIT_PATH <- AUDIT_PATH_CANDIDATES[file.exists(AUDIT_PATH_CANDIDATES)][1]
MOTOR_PATH <- MOTOR_PATH_CANDIDATES[file.exists(MOTOR_PATH_CANDIDATES)][1]

if (is.na(META_PATH)) {
  stop(
    "metaData BL.xlsx not found at:\n",
    paste(META_PATH_CANDIDATES, collapse = "\n")
  )
}

if (is.na(FLAGS_PATH)) {
  stop(
    "Medication flag file not found at:\n",
    paste(FLAGS_PATH_CANDIDATES, collapse = "\n")
  )
}

if (is.na(AUDIT_PATH)) {
  stop(
    "Medication audit file not found at:\n",
    paste(AUDIT_PATH_CANDIDATES, collapse = "\n")
  )
}

if (is.na(MOTOR_PATH)) {
  stop(
    "Motor file not found at:\n",
    paste(MOTOR_PATH_CANDIDATES, collapse = "\n")
  )
}


# ============================================================
# 3. Helpers
# ============================================================

norm_id <- function(x) {
  trimws(as.character(x))
}

norm_sex <- function(x) {
  z <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    z %in% c("female", "f") ~ "Female",
    z %in% c("male", "m") ~ "Male",
    TRUE ~ NA_character_
  )
}

to_bool <- function(x) {
  z <- toupper(trimws(as.character(x)))
  dplyr::case_when(
    z %in% c("TRUE", "T", "1") ~ TRUE,
    z %in% c("FALSE", "F", "0") ~ FALSE,
    TRUE ~ NA
  )
}


# ============================================================
# 4. Restore diagnosis from the uploaded/verified metadata
#
# Verified values in metaData BL.xlsx:
#   PD
#   Control
# ============================================================

meta <- readxl::read_excel(META_PATH)

required_meta <- c(
  "PATNO", "GENDER", "DIAGNOSIS", "CLINICAL_EVENT"
)

miss_meta <- setdiff(required_meta, names(meta))

if (length(miss_meta) > 0) {
  stop("Metadata missing: ", paste(miss_meta, collapse = ", "))
}

meta_dx <- meta %>%
  transmute(
    PATNO = norm_id(PATNO),
    CLINICAL_EVENT = toupper(trimws(as.character(CLINICAL_EVENT))),
    Diagnosis_meta = trimws(as.character(DIAGNOSIS)),
    Sex_meta = norm_sex(GENDER)
  ) %>%
  filter(
    CLINICAL_EVENT == "BL"
  ) %>%
  mutate(
    Diagnosis_meta = case_when(
      toupper(Diagnosis_meta) == "PD" ~ "PD",
      toupper(Diagnosis_meta) == "CONTROL" ~ "HC",
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    PATNO,
    Diagnosis_meta,
    Sex_meta
  ) %>%
  distinct()

if (anyDuplicated(meta_dx$PATNO)) {
  stop("Duplicate PATNO in metadata.")
}


# ============================================================
# 5. Clean existing dat and replace diagnosis from metadata
# ============================================================

d0 <- base_dat %>%
  transmute(
    PATNO = norm_id(PATNO),

    Visit = toupper(
      trimws(
        as.character(Visit)
      )
    ),

    Marker = case_when(
      as.character(Gene) == "NEFL" ~ "NfL",
      as.character(Gene) == "GFAP" ~ "GFAP",
      as.character(Gene) == "UCHL1" ~ "UCHL1",
      as.character(Gene) == "MAPT" ~ "total tau",
      as.character(Gene) == "BDNF" ~ "BDNF",
      TRUE ~ as.character(Marker)
    ),

    Gene = as.character(Gene),

    Log2TPM = suppressWarnings(
      as.numeric(Log2TPM)
    ),

    Age = suppressWarnings(
      as.numeric(Age)
    ),

    Sex_dat = norm_sex(Sex),

    PainRaw = suppressWarnings(
      as.numeric(PainRaw)
    )
  ) %>%
  filter(
    Visit %in% c("BL", "V02"),
    Marker %in% c(
      "NfL", "GFAP", "UCHL1", "total tau", "BDNF"
    ),
    is.finite(Log2TPM)
  ) %>%
  left_join(
    meta_dx,
    by = "PATNO"
  ) %>%
  mutate(
    Diagnosis = Diagnosis_meta,

    Sex = case_when(
      !is.na(Sex_dat) ~ Sex_dat,
      TRUE ~ Sex_meta
    ),

    Sex = factor(Sex)
  )


cat("\n================ METADATA-RESTORED DATA QC ================\n")
cat("Rows:", nrow(d0), "\n")
cat("Subjects:", n_distinct(d0$PATNO), "\n")
cat("PD subjects:", n_distinct(d0$PATNO[d0$Diagnosis == "PD"]), "\n")
cat("HC subjects:", n_distinct(d0$PATNO[d0$Diagnosis == "HC"]), "\n")

cat("\nDiagnosis from metadata:\n")
print(
  d0 %>%
    distinct(PATNO, Diagnosis) %>%
    count(Diagnosis)
)

if (n_distinct(d0$PATNO[d0$Diagnosis == "PD"]) == 0) {
  stop("Metadata-restored diagnosis still has 0 PD subjects.")
}


# ============================================================
# 6. V02 pain groups from PainRaw directly
#
# 0  = No pain
# 1  = Low pain
# >=2 = High pain
# ============================================================

v02_group_map <- d0 %>%
  filter(
    Visit == "V02",
    Diagnosis == "PD",
    is.finite(PainRaw)
  ) %>%
  transmute(
    PATNO,

    V02_Group = case_when(
      PainRaw == 0 ~ "No pain",
      PainRaw == 1 ~ "Low pain",
      PainRaw >= 2 ~ "High pain",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(V02_Group)
  ) %>%
  distinct()

conflict <- v02_group_map %>%
  count(PATNO, name = "N") %>%
  filter(N > 1)

if (nrow(conflict) > 0) {
  stop("Conflicting V02 pain group from PainRaw.")
}

cat("\nV02 PD pain groups from PainRaw:\n")
print(
  v02_group_map %>%
    count(V02_Group)
)


# ============================================================
# 7. Define the THREE requested cohorts
#
# TOTAL
#   - all PD participants with a valid V02 pain group
#
# PD_DRUG_NAIVE
#   - V02 month known
#   - PD_drug_possible == 0
#
# PD_DRUG_NAIVE_PAINMED_EXCLUDED
#   - same PD-drug-naive cohort
#   - additionally exclude a participant only when the medication
#     audit shows an analgesic candidate that is active at V02 AND
#     its recorded indication is explicitly pain-related.
#
# IMPORTANT:
#   The broad `analgesic_possible` flag is intentionally NOT used
#   for the third cohort. This prevents non-pain aspirin prophylaxis
#   from being excluded solely because the drug name is ASPIRIN.
# ============================================================

flags <- readr::read_csv(
  FLAGS_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

required_flags <- c(
  "PATNO",
  "V02_month",
  "PD_drug_possible"
)

miss_flags <- setdiff(required_flags, names(flags))

if (length(miss_flags) > 0) {
  stop("Flags missing: ", paste(miss_flags, collapse = ", "))
}

flags <- flags %>%
  transmute(
    PATNO = norm_id(PATNO),
    V02_month = trimws(as.character(V02_month)),
    PD_drug_possible = suppressWarnings(
      as.integer(PD_drug_possible)
    )
  ) %>%
  distinct()

if (anyDuplicated(flags$PATNO)) {
  stop("Duplicate PATNO in medication flag file.")
}


audit <- readr::read_csv(
  AUDIT_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

required_audit <- c(
  "PATNO",
  "indication",
  "analgesic_candidate",
  "active_inclusive"
)

miss_audit <- setdiff(required_audit, names(audit))

if (length(miss_audit) > 0) {
  stop(
    "Medication audit missing: ",
    paste(miss_audit, collapse = ", ")
  )
}

pain_indication_regex <-
  "PAIN|HEADACHE|MIGRAINE|NEURALGIA|ARTHRALGIA|SCIATICA|BACKACHE|BACK ACHE"

pain_active_ids <- audit %>%
  transmute(
    PATNO = norm_id(PATNO),
    indication_up = toupper(trimws(as.character(indication))),
    analgesic_candidate_flag = to_bool(analgesic_candidate),
    active_inclusive_flag = to_bool(active_inclusive)
  ) %>%
  filter(
    analgesic_candidate_flag %in% TRUE,
    active_inclusive_flag %in% TRUE,
    grepl(pain_indication_regex, indication_up)
  ) %>%
  distinct(PATNO) %>%
  pull(PATNO) %>%
  unique()

# TOTAL is anchored to the exact V02 pain-group analysis cohort.
total_pd_ids <- v02_group_map %>%
  pull(PATNO) %>%
  unique()

pd_drug_naive_ids <- flags %>%
  filter(
    PATNO %in% total_pd_ids,
    !is.na(V02_month),
    nzchar(V02_month),
    !is.na(PD_drug_possible),
    PD_drug_possible == 0L
  ) %>%
  pull(PATNO) %>%
  unique()

pd_drug_naive_painmed_excluded_ids <- setdiff(
  pd_drug_naive_ids,
  pain_active_ids
)

cohort_ids <- list(
  TOTAL = total_pd_ids,
  PD_DRUG_NAIVE = pd_drug_naive_ids,
  PD_DRUG_NAIVE_PAINMED_EXCLUDED =
    pd_drug_naive_painmed_excluded_ids
)

cat("\n================ COHORT QC ================\n")
cat("TOTAL PD: ", length(total_pd_ids), "\n", sep = "")
cat("PD DRUG NAIVE: ", length(pd_drug_naive_ids), "\n", sep = "")
cat(
  "Pain-related active analgesic among PD-drug-naive: ",
  length(intersect(pd_drug_naive_ids, pain_active_ids)),
  "\n",
  sep = ""
)
cat(
  "PD DRUG NAIVE + PAIN-MED EXCLUDED: ",
  length(pd_drug_naive_painmed_excluded_ids),
  "\n",
  sep = ""
)

# Current verified files should produce 255 / 207 / 164.
reference_counts <- c(
  TOTAL = 255L,
  PD_DRUG_NAIVE = 207L,
  PD_DRUG_NAIVE_PAINMED_EXCLUDED = 164L
)

observed_counts <- c(
  TOTAL = length(total_pd_ids),
  PD_DRUG_NAIVE = length(pd_drug_naive_ids),
  PD_DRUG_NAIVE_PAINMED_EXCLUDED =
    length(pd_drug_naive_painmed_excluded_ids)
)

if (any(observed_counts != reference_counts)) {
  stop(
    paste0(
      "COHORT QC FAILED. Observed: ",
      paste(
        names(observed_counts),
        observed_counts,
        sep = "=",
        collapse = ", "
      ),
      ". Expected from the verified uploaded files: ",
      "TOTAL=255, PD_DRUG_NAIVE=207, ",
      "PD_DRUG_NAIVE_PAINMED_EXCLUDED=164."
    )
  )
}

# Additional medication-QC counts from the verified uploaded files.
pd_drug_active_ids <- setdiff(total_pd_ids, pd_drug_naive_ids)
pain_active_total_ids <- intersect(total_pd_ids, pain_active_ids)
pain_active_drug_naive_ids <- intersect(pd_drug_naive_ids, pain_active_ids)
pain_active_pd_drug_active_ids <- intersect(pd_drug_active_ids, pain_active_ids)

cat("PD DRUG ACTIVE: ", length(pd_drug_active_ids), "\n", sep = "")
cat(
  "Active pain-related analgesic in TOTAL: ",
  length(pain_active_total_ids),
  "\n",
  sep = ""
)
cat(
  "Overlap: PD drug active + active pain-related analgesic: ",
  length(pain_active_pd_drug_active_ids),
  "\n",
  sep = ""
)
cat(
  "Additional pain-med exclusion among PD-drug-naive: ",
  length(pain_active_drug_naive_ids),
  "\n",
  sep = ""
)

med_qc_observed <- c(
  PD_DRUG_ACTIVE = length(pd_drug_active_ids),
  PAIN_ACTIVE_TOTAL = length(pain_active_total_ids),
  OVERLAP_PD_DRUG_AND_PAIN_ACTIVE = length(pain_active_pd_drug_active_ids),
  PAIN_ACTIVE_AMONG_PD_DRUG_NAIVE = length(pain_active_drug_naive_ids)
)

med_qc_expected <- c(
  PD_DRUG_ACTIVE = 48L,
  PAIN_ACTIVE_TOTAL = 53L,
  OVERLAP_PD_DRUG_AND_PAIN_ACTIVE = 10L,
  PAIN_ACTIVE_AMONG_PD_DRUG_NAIVE = 43L
)

if (any(med_qc_observed != med_qc_expected)) {
  stop(
    paste0(
      "MEDICATION QC FAILED. Observed: ",
      paste(
        names(med_qc_observed),
        med_qc_observed,
        sep = "=",
        collapse = ", "
      ),
      ". Expected: PD_DRUG_ACTIVE=48, PAIN_ACTIVE_TOTAL=53, ",
      "OVERLAP=10, PAIN_ACTIVE_AMONG_PD_DRUG_NAIVE=43."
    )
  )
}

cohort_group_check <- bind_rows(
  lapply(
    names(cohort_ids),
    function(cohort_name) {
      v02_group_map %>%
        filter(PATNO %in% cohort_ids[[cohort_name]]) %>%
        count(V02_Group, name = "N") %>%
        mutate(Cohort = cohort_name, .before = 1)
    }
  )
)

cat("\nPain-group counts by cohort:\n")
print(cohort_group_check)

expected_group_counts <- tibble::tribble(
  ~Cohort, ~V02_Group, ~N,
  "TOTAL", "No pain", 116L,
  "TOTAL", "Low pain", 101L,
  "TOTAL", "High pain", 38L,
  "PD_DRUG_NAIVE", "No pain", 94L,
  "PD_DRUG_NAIVE", "Low pain", 82L,
  "PD_DRUG_NAIVE", "High pain", 31L,
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED", "No pain", 82L,
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED", "Low pain", 59L,
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED", "High pain", 23L
)

group_qc_compare <- cohort_group_check %>%
  left_join(
    expected_group_counts %>%
      rename(Expected_N = N),
    by = c("Cohort", "V02_Group")
  )

if (
  nrow(group_qc_compare) != nrow(expected_group_counts) ||
  any(is.na(group_qc_compare$Expected_N)) ||
  any(group_qc_compare$N != group_qc_compare$Expected_N)
) {
  stop(
    "PAIN-GROUP COHORT QC FAILED. Check medication flags/audit and V02 pain grouping."
  )
}


# ============================================================
# 8. Motor file
# ============================================================

motor_raw <- readr::read_csv(
  MOTOR_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

names(motor_raw) <- trimws(names(motor_raw))

required_motor <- c(
  "PATNO", "EVENT_ID", "NP3TOT", "NHY"
)

miss_motor <- setdiff(required_motor, names(motor_raw))

if (length(miss_motor) > 0) {
  stop("Motor file missing: ", paste(miss_motor, collapse = ", "))
}

for (cc in c(
  "PDSTATE",
  "OFFEXAM",
  "ONEXAM",
  "INFODT",
  "REC_ID"
)) {
  if (!cc %in% names(motor_raw)) {
    motor_raw[[cc]] <- NA_character_
  }
}


motor <- motor_raw %>%
  transmute(
    PATNO = norm_id(PATNO),

    Visit = toupper(
      trimws(
        as.character(EVENT_ID)
      )
    ),

    NP3TOT = suppressWarnings(
      as.numeric(NP3TOT)
    ),

    NHY = suppressWarnings(
      as.numeric(NHY)
    ),

    PDSTATE = toupper(
      trimws(
        as.character(PDSTATE)
      )
    ),

    OFFEXAM = suppressWarnings(
      as.numeric(OFFEXAM)
    ),

    ONEXAM = suppressWarnings(
      as.numeric(ONEXAM)
    ),

    INFODT = as.character(INFODT),
    REC_ID = as.character(REC_ID)
  ) %>%
  filter(
    Visit %in% c("BL", "V02"),
    !is.na(PATNO),
    nzchar(PATNO)
  ) %>%
  mutate(
    StatePriority = case_when(
      PDSTATE == "OFF" | OFFEXAM == 1 ~ 1L,
      PDSTATE == "ON" | ONEXAM == 1 ~ 2L,
      TRUE ~ 3L
    )
  )


# OFF > ON > other
motor_updrs3 <- motor %>%
  filter(
    is.finite(NP3TOT)
  ) %>%
  arrange(
    PATNO,
    Visit,
    StatePriority,
    INFODT,
    REC_ID
  ) %>%
  distinct(
    PATNO,
    Visit,
    .keep_all = TRUE
  ) %>%
  select(
    PATNO,
    Visit,
    NP3TOT
  )


motor_hy <- motor %>%
  filter(
    is.finite(NHY)
  ) %>%
  arrange(
    PATNO,
    Visit,
    StatePriority,
    INFODT,
    REC_ID
  ) %>%
  distinct(
    PATNO,
    Visit,
    .keep_all = TRUE
  ) %>%
  select(
    PATNO,
    Visit,
    NHY
  )


# ============================================================
# 9. Motor match QC for all three cohorts
# ============================================================

up_bl <- unique(
  motor_updrs3$PATNO[
    motor_updrs3$Visit == "BL"
  ]
)

up_v02 <- unique(
  motor_updrs3$PATNO[
    motor_updrs3$Visit == "V02"
  ]
)

hy_bl <- unique(
  motor_hy$PATNO[
    motor_hy$Visit == "BL"
  ]
)

hy_v02 <- unique(
  motor_hy$PATNO[
    motor_hy$Visit == "V02"
  ]
)

cat("\n================ MOTOR COMPLETE-CASE QC ================\n")

for (cohort_name in names(cohort_ids)) {

  ids_now <- cohort_ids[[cohort_name]]

  cat("\n", cohort_name, "\n", sep = "")
  cat("Base cohort N: ", length(ids_now), "\n", sep = "")
  cat(
    "NP3TOT at BOTH BL+V02: ",
    length(intersect(ids_now, intersect(up_bl, up_v02))),
    "\n",
    sep = ""
  )
  cat(
    "NHY at BOTH BL+V02: ",
    length(intersect(ids_now, intersect(hy_bl, hy_v02))),
    "\n",
    sep = ""
  )
}

# Current verified files should be approximately:
# TOTAL: 255 -> motor complete 254
# PD_DRUG_NAIVE: 207 -> motor complete 206
# PD_DRUG_NAIVE_PAINMED_EXCLUDED: 164 -> motor complete 163


# ============================================================
# 10. Build analysis data
# ============================================================

make_analysis_data <- function(
    ids,
    adjustment
) {

  x <- d0 %>%
    filter(
      Diagnosis == "PD",
      PATNO %in% ids
    ) %>%
    left_join(
      v02_group_map,
      by = "PATNO"
    ) %>%
    filter(
      V02_Group %in% c(
        "No pain",
        "Low pain",
        "High pain"
      )
    ) %>%
    mutate(
      Visit = factor(
        Visit,
        levels = c("BL", "V02")
      ),
      V02_Group = factor(
        V02_Group,
        levels = c(
          "No pain",
          "Low pain",
          "High pain"
        )
      ),
      Sex = factor(Sex)
    )

  if (adjustment == "UPDRS3") {

    x <- x %>%
      left_join(
        motor_updrs3,
        by = c("PATNO", "Visit")
      )

  } else if (adjustment == "HY") {

    x <- x %>%
      left_join(
        motor_hy,
        by = c("PATNO", "Visit")
      )

  } else if (adjustment != "BASE") {

    stop("Unknown adjustment: ", adjustment)
  }

  x
}


# ============================================================
# 11. Cross-sectional models
# ============================================================

run_cross <- function(
    x,
    adjustment
) {

  visits <- c("BL", "V02")
  markers <- c("NfL", "GFAP", "UCHL1", "total tau", "BDNF")
  om <- list()
  pw <- list()

  for (v in visits) {
    for (m in markers) {

      dd <- x %>%
        filter(
          as.character(Visit) == v,
          as.character(Marker) == m,
          is.finite(Log2TPM),
          is.finite(Age),
          !is.na(Sex),
          !is.na(V02_Group)
        )

      if (adjustment == "UPDRS3") {
        dd <- dd %>% filter(is.finite(NP3TOT))
      } else if (adjustment == "HY") {
        dd <- dd %>% filter(is.finite(NHY))
      } else if (adjustment != "BASE") {
        stop("Unknown adjustment: ", adjustment)
      }

      dd <- droplevels(dd)

      if (nrow(dd) < 12 || n_distinct(dd$V02_Group) < 2) {
        next
      }

      if (adjustment == "BASE") {
        fit0 <- lm(Log2TPM ~ Age + Sex, data = dd)
        fit1 <- lm(Log2TPM ~ V02_Group + Age + Sex, data = dd)
      } else if (adjustment == "UPDRS3") {
        fit0 <- lm(Log2TPM ~ Age + Sex + NP3TOT, data = dd)
        fit1 <- lm(Log2TPM ~ V02_Group + Age + Sex + NP3TOT, data = dd)
      } else {
        fit0 <- lm(Log2TPM ~ Age + Sex + NHY, data = dd)
        fit1 <- lm(Log2TPM ~ V02_Group + Age + Sex + NHY, data = dd)
      }

      p_group <- anova(fit0, fit1)$`Pr(>F)`[2]

      em <- emmeans::emmeans(
        fit1,
        ~ V02_Group
      )

      pwt <- as.data.frame(
        emmeans::contrast(
          em,
          method = "pairwise",
          adjust = "none"
        )
      )

      om[[length(om) + 1L]] <- tibble(
        Visit = v,
        Marker = m,
        N = n_distinct(dd$PATNO),
        P = p_group
      )

      pw[[length(pw) + 1L]] <- tibble(
        Visit = v,
        Marker = m,
        Contrast = gsub(
          " - ",
          " vs ",
          pwt$contrast,
          fixed = TRUE
        ),
        Estimate = pwt$estimate,
        SE = pwt$SE,
        df = pwt$df,
        t = pwt$t.ratio,
        P = pwt$p.value,
        N = n_distinct(dd$PATNO)
      )
    }
  }

  omnibus <- bind_rows(om)

  if (nrow(omnibus) > 0) {
    omnibus <- omnibus %>%
      group_by(Visit) %>%
      mutate(
        Q_BH_5markers = p.adjust(P, method = "BH")
      ) %>%
      ungroup()
  }

  pairwise <- bind_rows(pw)

  if (nrow(pairwise) > 0) {
    pairwise <- pairwise %>%
      group_by(Visit, Contrast) %>%
      mutate(
        Q_BH_5markers = p.adjust(P, method = "BH")
      ) %>%
      ungroup()
  }

  list(
    omnibus = omnibus,
    pairwise = pairwise
  )
}


# ============================================================
# 12. Longitudinal LMM
# ============================================================

run_long <- function(
    x,
    adjustment
) {

  markers <- c("NfL", "GFAP", "UCHL1", "total tau", "BDNF")
  within_list <- list()
  interaction_list <- list()

  for (m in markers) {

    dd <- x %>%
      filter(
        as.character(Marker) == m,
        is.finite(Log2TPM),
        is.finite(Age),
        !is.na(Sex),
        !is.na(V02_Group)
      )

    if (adjustment == "UPDRS3") {
      dd <- dd %>% filter(is.finite(NP3TOT))
    } else if (adjustment == "HY") {
      dd <- dd %>% filter(is.finite(NHY))
    } else if (adjustment != "BASE") {
      stop("Unknown adjustment: ", adjustment)
    }

    paired_ids <- dd %>%
      distinct(PATNO, Visit) %>%
      count(PATNO, name = "N_visit") %>%
      filter(N_visit == 2) %>%
      pull(PATNO)

    dd <- dd %>%
      filter(PATNO %in% paired_ids) %>%
      mutate(
        Visit = factor(
          as.character(Visit),
          levels = c("BL", "V02")
        ),
        V02_Group = droplevels(
          factor(
            as.character(V02_Group),
            levels = c("No pain", "Low pain", "High pain")
          )
        ),
        Sex = droplevels(factor(Sex))
      ) %>%
      droplevels()

    if (
      nrow(dd) < 12 ||
      n_distinct(dd$PATNO) < 6 ||
      n_distinct(dd$V02_Group) < 2
    ) {
      interaction_list[[length(interaction_list) + 1L]] <- tibble(
        Marker = m,
        N_subjects = n_distinct(dd$PATNO),
        P_interaction = NA_real_
      )
      next
    }

    if (adjustment == "BASE") {
      fit <- lmerTest::lmer(
        Log2TPM ~
          Visit * V02_Group +
          Age + Sex +
          (1 | PATNO),
        data = dd,
        REML = FALSE
      )
    } else if (adjustment == "UPDRS3") {
      fit <- lmerTest::lmer(
        Log2TPM ~
          Visit * V02_Group +
          Age + Sex + NP3TOT +
          (1 | PATNO),
        data = dd,
        REML = FALSE
      )
    } else {
      fit <- lmerTest::lmer(
        Log2TPM ~
          Visit * V02_Group +
          Age + Sex + NHY +
          (1 | PATNO),
        data = dd,
        REML = FALSE
      )
    }

    em <- emmeans::emmeans(
      fit,
      ~ Visit | V02_Group
    )

    wi <- as.data.frame(
      summary(
        emmeans::contrast(
          em,
          method = "revpairwise",
          adjust = "none"
        ),
        infer = TRUE
      )
    ) %>%
      transmute(
        Marker = m,
        V02_Group = as.character(V02_Group),
        Estimate = estimate,
        SE = SE,
        df = df,
        t = t.ratio,
        P = p.value
      )

    aov_tab <- as.data.frame(anova(fit))

    idx <- grep(
      "^Visit:V02_Group$|^V02_Group:Visit$",
      rownames(aov_tab)
    )

    p_int <- if (length(idx) > 0) {
      aov_tab[idx[1], "Pr(>F)"]
    } else {
      NA_real_
    }

    within_list[[length(within_list) + 1L]] <- wi

    interaction_list[[length(interaction_list) + 1L]] <- tibble(
      Marker = m,
      N_subjects = n_distinct(dd$PATNO),
      P_interaction = p_int
    )
  }

  interaction <- bind_rows(interaction_list) %>%
    mutate(
      Q_BH_5markers = p.adjust(
        P_interaction,
        method = "BH"
      )
    )

  list(
    within = bind_rows(within_list),
    interaction = interaction
  )
}


# ============================================================
# 13. Partial Spearman
# ============================================================

run_partial <- function(
    x,
    adjustment
) {

  visits <- c("BL", "V02")
  markers <- c("NfL", "GFAP", "UCHL1", "total tau", "BDNF")
  out <- list()

  for (v in visits) {
    for (m in markers) {

      dd <- x %>%
        filter(
          as.character(Visit) == v,
          as.character(Marker) == m,
          is.finite(Log2TPM),
          is.finite(PainRaw),
          is.finite(Age),
          !is.na(Sex)
        )

      if (adjustment == "UPDRS3") {
        dd <- dd %>% filter(is.finite(NP3TOT))
      } else if (adjustment == "HY") {
        dd <- dd %>% filter(is.finite(NHY))
      } else if (adjustment != "BASE") {
        stop("Unknown adjustment: ", adjustment)
      }

      if (
        nrow(dd) < 10 ||
        n_distinct(dd$PainRaw) < 2 ||
        n_distinct(dd$Log2TPM) < 2
      ) {
        next
      }

      dd <- dd %>%
        mutate(
          Rank_expression = rank(
            Log2TPM,
            ties.method = "average"
          ),
          Rank_pain = rank(
            PainRaw,
            ties.method = "average"
          )
        )

      if (adjustment == "BASE") {
        fy <- lm(Rank_expression ~ Age + Sex, data = dd)
        fx <- lm(Rank_pain ~ Age + Sex, data = dd)
      } else if (adjustment == "UPDRS3") {
        fy <- lm(Rank_expression ~ Age + Sex + NP3TOT, data = dd)
        fx <- lm(Rank_pain ~ Age + Sex + NP3TOT, data = dd)
      } else {
        fy <- lm(Rank_expression ~ Age + Sex + NHY, data = dd)
        fx <- lm(Rank_pain ~ Age + Sex + NHY, data = dd)
      }

      ct <- suppressWarnings(
        cor.test(
          residuals(fy),
          residuals(fx),
          method = "pearson"
        )
      )

      out[[length(out) + 1L]] <- tibble(
        Visit = v,
        Marker = m,
        N = nrow(dd),
        Partial_Rho = unname(ct$estimate),
        P = ct$p.value
      )
    }
  }

  ans <- bind_rows(out)

  if (nrow(ans) > 0) {
    ans <- ans %>%
      group_by(Visit) %>%
      mutate(
        Q_BH_5markers = p.adjust(P, method = "BH")
      ) %>%
      ungroup()
  }

  ans
}


# ============================================================
# 14. Run all 9 requested scenarios
# ============================================================

OUT <- file.path(
  "D:/Song/PPMI_RNAseq_IR3_Analysis",
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

specs <- expand.grid(
  Cohort = c(
    "TOTAL",
    "PD_DRUG_NAIVE",
    "PD_DRUG_NAIVE_PAINMED_EXCLUDED"
  ),
  Adjustment = c(
    "BASE",
    "UPDRS3",
    "HY"
  ),
  stringsAsFactors = FALSE
)

specs$Key <- paste(
  specs$Cohort,
  specs$Adjustment,
  sep = "__"
)

results_all <- list()
scenario_qc_list <- list()

for (ii in seq_len(nrow(specs))) {

  cohort_now <- specs$Cohort[ii]
  adjustment_now <- specs$Adjustment[ii]
  key_now <- specs$Key[ii]
  ids_now <- cohort_ids[[cohort_now]]

  cat(
    "\n\n============================================================\n",
    "RUNNING: ",
    key_now,
    "\n",
    "============================================================\n",
    sep = ""
  )

  x <- make_analysis_data(
    ids = ids_now,
    adjustment = adjustment_now
  )

  if (adjustment_now == "BASE") {
    x_complete <- x %>%
      filter(
        is.finite(Log2TPM),
        is.finite(Age),
        !is.na(Sex)
      )
  } else if (adjustment_now == "UPDRS3") {
    x_complete <- x %>%
      filter(
        is.finite(Log2TPM),
        is.finite(Age),
        !is.na(Sex),
        is.finite(NP3TOT)
      )
  } else {
    x_complete <- x %>%
      filter(
        is.finite(Log2TPM),
        is.finite(Age),
        !is.na(Sex),
        is.finite(NHY)
      )
  }

  paired_ids_now <- x_complete %>%
    distinct(PATNO, Visit) %>%
    count(PATNO, name = "N_visit") %>%
    filter(N_visit == 2) %>%
    pull(PATNO)

  scenario_qc_list[[length(scenario_qc_list) + 1L]] <- tibble(
    Cohort = cohort_now,
    Adjustment = adjustment_now,
    Key = key_now,
    Cohort_N = length(ids_now),
    AnalysisData_N = n_distinct(x$PATNO),
    CompleteCase_AnyVisit_N = n_distinct(x_complete$PATNO),
    CompleteCase_BothVisits_N = length(paired_ids_now)
  )

  cr <- run_cross(x, adjustment_now)
  lg <- run_long(x, adjustment_now)
  ps <- run_partial(x, adjustment_now)

  results_all[[key_now]] <- list(
    cross = cr,
    long = lg,
    partial = ps
  )

  openxlsx::write.xlsx(
    list(
      Cross_Omnibus = cr$omnibus,
      Cross_Pairwise = cr$pairwise,
      Long_Within = lg$within,
      Long_Interaction = lg$interaction,
      Partial_Spearman = ps
    ),
    file = file.path(
      OUT,
      paste0(key_now, ".xlsx")
    ),
    overwrite = TRUE
  )
}

scenario_qc <- bind_rows(scenario_qc_list)


# ============================================================
# 15. Cohort QC table
# ============================================================

cohort_group_qc <- bind_rows(
  lapply(
    names(cohort_ids),
    function(cohort_name) {

      ids_now <- cohort_ids[[cohort_name]]

      v02_group_map %>%
        filter(PATNO %in% ids_now) %>%
        count(V02_Group, name = "N") %>%
        mutate(
          Cohort = cohort_name,
          .before = 1
        )
    }
  )
)


# ============================================================
# 16. Combine all scenario results
# ============================================================

all_cross_omnibus <- bind_rows(
  lapply(
    seq_len(nrow(specs)),
    function(ii) {
      key_now <- specs$Key[ii]
      results_all[[key_now]]$cross$omnibus %>%
        mutate(
          Cohort = specs$Cohort[ii],
          Adjustment = specs$Adjustment[ii],
          .before = 1
        )
    }
  )
)

all_cross_pairwise <- bind_rows(
  lapply(
    seq_len(nrow(specs)),
    function(ii) {
      key_now <- specs$Key[ii]
      results_all[[key_now]]$cross$pairwise %>%
        mutate(
          Cohort = specs$Cohort[ii],
          Adjustment = specs$Adjustment[ii],
          .before = 1
        )
    }
  )
)

all_long_interaction <- bind_rows(
  lapply(
    seq_len(nrow(specs)),
    function(ii) {
      key_now <- specs$Key[ii]
      results_all[[key_now]]$long$interaction %>%
        mutate(
          Cohort = specs$Cohort[ii],
          Adjustment = specs$Adjustment[ii],
          .before = 1
        )
    }
  )
)

all_long_within <- bind_rows(
  lapply(
    seq_len(nrow(specs)),
    function(ii) {
      key_now <- specs$Key[ii]
      results_all[[key_now]]$long$within %>%
        mutate(
          Cohort = specs$Cohort[ii],
          Adjustment = specs$Adjustment[ii],
          .before = 1
        )
    }
  )
)

all_partial <- bind_rows(
  lapply(
    seq_len(nrow(specs)),
    function(ii) {
      key_now <- specs$Key[ii]
      results_all[[key_now]]$partial %>%
        mutate(
          Cohort = specs$Cohort[ii],
          Adjustment = specs$Adjustment[ii],
          .before = 1
        )
    }
  )
)


# ============================================================
# 17. Save master workbook
# ============================================================

master_path <- file.path(
  OUT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS_MASTER.xlsx"
)

openxlsx::write.xlsx(
  list(
    Cohort_QC = cohort_group_qc,
    Scenario_QC = scenario_qc,
    Cross_Omnibus = all_cross_omnibus,
    Cross_Pairwise = all_cross_pairwise,
    Long_Interaction = all_long_interaction,
    Long_Within = all_long_within,
    Partial_Spearman = all_partial
  ),
  file = master_path,
  overwrite = TRUE
)


# ============================================================
# 18. Final print
# ============================================================

cat(
  "\n============================================================\n",
  "DONE: ALL 9 SCENARIOS\n",
  "============================================================\n"
)

cat("\nCOHORT GROUP COUNTS\n")
print(cohort_group_qc)

cat("\nSCENARIO QC\n")
print(scenario_qc)

cat("\nV02 CROSS-SECTIONAL OMNIBUS\n")
print(
  all_cross_omnibus %>%
    filter(Visit == "V02") %>%
    arrange(Cohort, Adjustment, Q_BH_5markers, P)
)

cat("\nLONGITUDINAL VISIT x PAIN-GROUP INTERACTION\n")
print(
  all_long_interaction %>%
    arrange(Cohort, Adjustment, Q_BH_5markers, P_interaction)
)

cat("\nV02 RAW-PAIN PARTIAL SPEARMAN\n")
print(
  all_partial %>%
    filter(Visit == "V02") %>%
    arrange(Cohort, Adjustment, Q_BH_5markers, P)
)

cat(
  "\nDefinitions:\n",
  "BASE = Age + Sex\n",
  "UPDRS3 = Age + Sex + NP3TOT\n",
  "HY = Age + Sex + NHY\n",
  "PD_DRUG_NAIVE = V02 PD_drug_possible == 0\n",
  paste0(
    "PD_DRUG_NAIVE_PAINMED_EXCLUDED = PD-drug-naive plus exclusion ",
    "of active V02 analgesic records with explicit pain-related indication\n"
  ),
  "Broad analgesic_possible is NOT used for cohort 3.\n",
  "Master workbook: ",
  master_path,
  "\n",
  sep = ""
)
