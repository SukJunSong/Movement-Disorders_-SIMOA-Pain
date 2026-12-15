# ============================================================
# PPMI 5-MARKER V02 BOXPLOTS — FULLY STANDALONE
#
# OUTPUTS
#   1) Main: Age + Sex adjusted
#   2) Supplement: Age + Sex + MDS-UPDRS Part III adjusted
#
# COHORT
#   TOTAL PD only
#
# GROUPS
#   No pain / Low pain / High pain
#
# INPUTS
#   - V02 raw Salmon genes.sf
#   - metaData BL.xlsx
#   - painData V02.xlsx
#   - Participant_Status_19May2026.csv
#   - MDS-UPDRS_Part_III_21Mar2025.csv
#
# MODELS
#   BASE:
#     Log2TPM ~ V02_Group + Age + Sex
#
#   UPDRS3:
#     Log2TPM ~ V02_Group + Age + Sex + NP3TOT
#
# MULTIPLICITY
#   emmeans pairwise contrasts, adjust = "none"
#   BH-FDR across the 5 prespecified markers
#   separately within each contrast and model
#
# PLOT ANNOTATION
#   - q-value above significance bracket
#   - star placed close above q-value
#   - No-pain comparisons on lower brackets
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_pkgs <- c(
  "dplyr",
  "tidyr",
  "readr",
  "readxl",
  "purrr",
  "stringr",
  "tibble",
  "ggplot2",
  "emmeans"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing packages: ",
    paste(missing_pkgs, collapse = ", "),
    "\nInstall first with:\ninstall.packages(c(",
    paste(
      paste0('"', missing_pkgs, '"'),
      collapse = ", "
    ),
    "))"
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(purrr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(emmeans)
})

options(stringsAsFactors = FALSE)
set.seed(20261127)


# ============================================================
# 1. PATHS
# ============================================================

ROOT <- "E:/Song/PPMI_RNAseq_IR3_Analysis"
PPMI_DIR <- file.path(
  ROOT,
  "PPMI"
)

OUT_ROOT <- file.path(
  ROOT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS",
  "Fig3B_V02_Boxplots_Revision"
)

OUT_BASE <- file.path(
  OUT_ROOT,
  "01_AGESEX"
)

OUT_UPDRS3 <- file.path(
  OUT_ROOT,
  "02_AGESEX_UPDRS3"
)

dir.create(
  OUT_BASE,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  OUT_UPDRS3,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(PPMI_DIR)) {
  stop(
    "PPMI folder not found: ",
    PPMI_DIR
  )
}


# ============================================================
# 2. SETTINGS
# ============================================================

GROUPS <- c(
  "No pain",
  "Low pain",
  "High pain"
)

DISPLAY_GROUPS <- c("No pain" = "No pain", "Low pain" = "Slight pain", "High pain" = "Mild-to-severe\npain")
GENE_TITLES <- list(NfL = expression(bolditalic(NEFL)~bold("(NfL)")), GFAP = expression(bolditalic(GFAP)), UCHL1 = expression(bolditalic(UCHL1)), `total tau` = expression(bolditalic(MAPT)~bold("(total tau)")), BDNF = expression(bolditalic(BDNF)))

MARKERS <- c(
  "NfL",
  "GFAP",
  "UCHL1",
  "total tau",
  "BDNF"
)

target_genes <- tibble(
  Marker = MARKERS,

  Gene = c(
    "NEFL",
    "GFAP",
    "UCHL1",
    "MAPT",
    "BDNF"
  ),

  Ensembl = c(
    "ENSG00000277586",
    "ENSG00000131095",
    "ENSG00000154277",
    "ENSG00000186868",
    "ENSG00000176697"
  )
)

GROUP_COLORS <- c(
  "No pain" = "#648FFF",
  "Low pain" = "#E9963A",
  "High pain" = "#D95A4E"
)

GROUP_FILLS <- c(
  "No pain" = "#C8D7FF",
  "Low pain" = "#F9D1A8",
  "High pain" = "#F4B3AA"
)


# ============================================================
# 3. HELPERS
# ============================================================

find_one_file <- function(
    candidates,
    pattern,
    label
) {

  hit <- candidates[
    file.exists(
      candidates
    )
  ]

  if (length(hit) >= 1L) {
    return(
      hit[1L]
    )
  }

  stop("Missing ", label, ":\n", paste(candidates, collapse = "\n"))
}


find_visit_dir <- function(
    base_dir,
    stem,
    visit
) {

  exact <- file.path(
    base_dir,
    paste0(
      stem,
      " ",
      visit
    )
  )

  if (dir.exists(exact)) {
    return(exact)
  }

  dirs <- list.dirs(
    base_dir,
    recursive = FALSE,
    full.names = TRUE
  )

  b <- basename(
    dirs
  )

  pattern <- paste0(
    "^",
    stem,
    "[ _-]*",
    visit,
    "$"
  )

  hit <- dirs[
    grepl(
      pattern,
      b,
      ignore.case = TRUE
    )
  ]

  if (length(hit) == 1L) {
    return(
      hit[1L]
    )
  }

  if (length(hit) > 1L) {
    stop(
      "Multiple candidate directories for ",
      stem,
      " ",
      visit,
      ":\n",
      paste(
        hit,
        collapse = "\n"
      )
    )
  }

  stop(
    "Cannot find directory: ",
    stem,
    " ",
    visit,
    " under ",
    base_dir
  )
}


extract_patno <- function(path) {

  b <- basename(
    path
  )

  m <- stringr::str_match(
    b,
    "(?i)IR3[._-]([0-9]+)[A-Z]*[._-]"
  )

  if (
    !is.na(
      m[1L, 2L]
    ) &&
    nzchar(
      m[1L, 2L]
    )
  ) {
    return(
      m[1L, 2L]
    )
  }

  m2 <- stringr::str_match(
    b,
    "(?i)IR3[^0-9]*([0-9]+)"
  )

  if (
    !is.na(
      m2[1L, 2L]
    ) &&
    nzchar(
      m2[1L, 2L]
    )
  ) {
    return(
      m2[1L, 2L]
    )
  }

  NA_character_
}


format_q <- function(q) {

  if (is.na(q)) {
    return("")
  }

  if (q < 0.001) {
    return(
      formatC(
        q,
        format = "e",
        digits = 1
      )
    )
  }

  sprintf(
    "%.3f",
    q
  )
}


q_stars <- function(q) {

  dplyr::case_when(
    is.na(q) ~ "",
    q < 0.001 ~ "***",
    q < 0.01 ~ "**",
    q < 0.05 ~ "*",
    TRUE ~ ""
  )
}


# ============================================================
# 4. LOCATE INPUT FILES
# ============================================================

META_PATH <- find_one_file(
  candidates = c(
    file.path(
      PPMI_DIR,
      "metaData BL.xlsx"
    ),
    file.path(
      ROOT,
      "metaData BL.xlsx"
    )
  ),
  pattern = "^metaData BL\\.xlsx$",
  label = "metaData BL.xlsx"
)

PAIN_PATH <- find_one_file(
  candidates = c(
    file.path(
      PPMI_DIR,
      "painData V02.xlsx"
    ),
    file.path(
      ROOT,
      "painData V02.xlsx"
    )
  ),
  pattern = "^painData V02\\.xlsx$",
  label = "painData V02.xlsx"
)

AGE_PATH <- find_one_file(
  candidates = c(
    file.path(
      PPMI_DIR,
      "Participant_Status_19May2026.csv"
    ),
    file.path(
      ROOT,
      "Participant_Status_19May2026.csv"
    ),
    "E:/Song/PPMI/Participant_Status_19May2026.csv"
  ),
  pattern = "^Participant_Status_19May2026\\.csv$",
  label = "Participant_Status_19May2026.csv"
)

MOTOR_PATH <- find_one_file(
  candidates = c(
    "E:/Song/PPMI/MDS-UPDRS_Part_III_21Mar2025.csv",
    "E:/Song/PPMI/MDS-UPDRS_Part_III_21Mar2025(1).csv",
    file.path(
      PPMI_DIR,
      "MDS-UPDRS_Part_III_21Mar2025.csv"
    ),
    file.path(
      ROOT,
      "MDS-UPDRS_Part_III_21Mar2025.csv"
    )
  ),
  pattern = "^MDS-UPDRS_Part_III_21Mar2025.*\\.csv$",
  label = "MDS-UPDRS Part III CSV"
)

cat(
  "\nMetadata:\n",
  META_PATH,
  "\n\nPain:\n",
  PAIN_PATH,
  "\n\nAge:\n",
  AGE_PATH,
  "\n\nMotor:\n",
  MOTOR_PATH,
  "\n",
  sep = ""
)


# ============================================================
# 5. STATIC METADATA
# ============================================================

meta_bl <- readxl::read_excel(
  META_PATH
)

needed_meta <- c(
  "PATNO",
  "GENDER",
  "DIAGNOSIS",
  "CLINICAL_EVENT"
)

miss_meta <- setdiff(
  needed_meta,
  names(
    meta_bl
  )
)

if (length(miss_meta) > 0L) {
  stop(
    "metaData BL.xlsx missing: ",
    paste(
      miss_meta,
      collapse = ", "
    )
  )
}

static_meta <- meta_bl %>%
  transmute(
    PATNO = trimws(
      as.character(
        PATNO
      )
    ),

    GENDER = trimws(
      as.character(
        GENDER
      )
    ),

    DIAGNOSIS = toupper(
      trimws(
        as.character(
          DIAGNOSIS
        )
      )
    ),

    CLINICAL_EVENT = toupper(
      trimws(
        as.character(
          CLINICAL_EVENT
        )
      )
    )
  ) %>%
  filter(
    CLINICAL_EVENT == "BL"
  ) %>%
  mutate(
    Sex = case_when(
      tolower(GENDER) %in%
        c(
          "female",
          "f",
          "2"
        ) ~
        "Female",

      tolower(GENDER) %in%
        c(
          "male",
          "m",
          "1"
        ) ~
        "Male",

      TRUE ~
        NA_character_
    ),

    Diagnosis = case_when(
      DIAGNOSIS == "PD" ~
        "PD",

      DIAGNOSIS %in%
        c(
          "CONTROL",
          "HC",
          "HEALTHY CONTROL",
          "HEALTHY"
        ) ~
        "HC",

      TRUE ~
        NA_character_
    )
  ) %>%
  select(
    PATNO,
    Sex,
    Diagnosis
  ) %>%
  distinct()

if (
  anyDuplicated(
    static_meta$PATNO
  )
) {
  stop(
    "Duplicate PATNO in metaData BL.xlsx."
  )
}


# ============================================================
# 6. AGE
# ============================================================

age_raw <- readr::read_csv(
  AGE_PATH,
  show_col_types = FALSE
)

if (
  !all(
    c(
      "PATNO",
      "ENROLL_AGE"
    ) %in%
      names(
        age_raw
      )
  )
) {
  stop(
    "Participant_Status file must contain PATNO and ENROLL_AGE."
  )
}

age_df <- age_raw %>%
  transmute(
    PATNO = trimws(
      as.character(
        PATNO
      )
    ),

    Age = suppressWarnings(
      as.numeric(
        ENROLL_AGE
      )
    )
  ) %>%
  filter(
    !is.na(PATNO),
    nzchar(PATNO),
    is.finite(Age),
    Age >= 18,
    Age <= 110
  ) %>%
  group_by(
    PATNO
  ) %>%
  summarise(
    Age = median(
      Age
    ),
    .groups = "drop"
  )


# ============================================================
# 7. V02 PAIN GROUP
# ============================================================

pain_raw <- readxl::read_excel(
  PAIN_PATH
)

if (
  !all(
    c(
      "PATNO",
      "NP1PAIN"
    ) %in%
      names(
        pain_raw
      )
  )
) {
  stop(
    "painData V02.xlsx must contain PATNO and NP1PAIN."
  )
}

pain_v02 <- pain_raw %>%
  transmute(
    PATNO = trimws(
      as.character(
        PATNO
      )
    ),

    PainRaw = suppressWarnings(
      as.numeric(
        NP1PAIN
      )
    )
  ) %>%
  filter(
    !is.na(PATNO),
    nzchar(PATNO),
    is.finite(PainRaw)
  ) %>%
  mutate(
    V02_Group = case_when(
      PainRaw == 0 ~
        "No pain",

      PainRaw == 1 ~
        "Low pain",

      PainRaw >= 2 ~
        "High pain",

      TRUE ~
        NA_character_
    )
  ) %>%
  filter(
    !is.na(
      V02_Group
    )
  ) %>%
  distinct()

if (
  anyDuplicated(
    pain_v02$PATNO
  )
) {
  stop(
    "Duplicate PATNO in painData V02.xlsx."
  )
}


# ============================================================
# 8. MOTOR: V02 NP3TOT
#
# Duplicate rule:
#   OFF > ON > other
# ============================================================

motor_raw <- readr::read_csv(
  MOTOR_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

names(
  motor_raw
) <- trimws(
  names(
    motor_raw
  )
)

required_motor <- c(
  "PATNO",
  "EVENT_ID",
  "NP3TOT"
)

miss_motor <- setdiff(
  required_motor,
  names(
    motor_raw
  )
)

if (length(miss_motor) > 0L) {
  stop(
    "Motor file missing: ",
    paste(
      miss_motor,
      collapse = ", "
    )
  )
}

for (
  cc in c(
    "PDSTATE",
    "OFFEXAM",
    "ONEXAM",
    "INFODT",
    "REC_ID"
  )
) {

  if (
    !cc %in%
      names(
        motor_raw
      )
  ) {
    motor_raw[[cc]] <- NA_character_
  }
}

motor0 <- motor_raw %>%
  transmute(
    PATNO = trimws(
      as.character(
        PATNO
      )
    ),

    Visit = toupper(
      trimws(
        as.character(
          EVENT_ID
        )
      )
    ),

    NP3TOT = suppressWarnings(
      as.numeric(
        NP3TOT
      )
    ),

    PDSTATE = toupper(
      trimws(
        as.character(
          PDSTATE
        )
      )
    ),

    OFFEXAM = suppressWarnings(
      as.numeric(
        OFFEXAM
      )
    ),

    ONEXAM = suppressWarnings(
      as.numeric(
        ONEXAM
      )
    ),

    INFODT = as.character(
      INFODT
    ),

    REC_ID = as.character(
      REC_ID
    )
  ) %>%
  filter(
    Visit == "V02",
    !is.na(PATNO),
    nzchar(PATNO),
    is.finite(NP3TOT)
  ) %>%
  mutate(
    StatePriority = case_when(
      PDSTATE == "OFF" |
        OFFEXAM == 1 ~
        1L,

      PDSTATE == "ON" |
        ONEXAM == 1 ~
        2L,

      TRUE ~
        3L
    )
  )

motor_v02 <- motor0 %>%
  arrange(
    PATNO,
    StatePriority,
    INFODT,
    REC_ID
  ) %>%
  distinct(
    PATNO,
    .keep_all = TRUE
  ) %>%
  select(
    PATNO,
    NP3TOT
  )

if (
  anyDuplicated(
    motor_v02$PATNO
  )
) {
  stop(
    "Motor V02 still contains duplicate PATNO."
  )
}


# ============================================================
# 9. BUILD CLINICAL TABLE
# ============================================================

clinical_v02 <- static_meta %>%
  filter(
    Diagnosis == "PD"
  ) %>%
  inner_join(
    pain_v02,
    by = "PATNO"
  ) %>%
  left_join(
    age_df,
    by = "PATNO"
  ) %>%
  left_join(
    motor_v02,
    by = "PATNO"
  ) %>%
  filter(
    is.finite(Age),
    !is.na(Sex)
  ) %>%
  mutate(
    Sex = factor(
      Sex
    ),

    V02_Group = factor(
      V02_Group,
      levels = GROUPS
    )
  )

cat(
  "\nTOTAL V02 PD with pain + Age + Sex N = ",
  n_distinct(
    clinical_v02$PATNO
  ),
  "\n",
  sep = ""
)

cat(
  "\nPain groups — BASE sample:\n"
)

print(
  clinical_v02 %>%
    count(
      V02_Group
    )
)

clinical_updrs3 <- clinical_v02 %>%
  filter(
    is.finite(
      NP3TOT
    )
  )

cat(
  "\nV02 PD with complete NP3TOT N = ",
  n_distinct(
    clinical_updrs3$PATNO
  ),
  "\n",
  sep = ""
)

cat(
  "\nPain groups — UPDRS3-complete sample:\n"
)

print(
  clinical_updrs3 %>%
    count(
      V02_Group
    )
)


# ============================================================
# 10. READ V02 SALMON
# ============================================================

SF_DIR <- find_visit_dir(
  PPMI_DIR,
  "genes",
  "V02"
)

cat(
  "\nV02 Salmon directory:\n",
  SF_DIR,
  "\n",
  sep = ""
)

sf_paths <- list.files(
  SF_DIR,
  pattern = "\\.sf$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (
  length(
    sf_paths
  ) == 0L
) {
  stop(
    "No V02 Salmon .sf files found."
  )
}

sf_patnos <- vapply(
  sf_paths,
  extract_patno,
  character(1)
)

if (
  any(
    is.na(
      sf_patnos
    )
  )
) {
  stop(
    "Could not extract PATNO from:\n",
    paste(
      basename(
        sf_paths[
          is.na(
            sf_patnos
          )
        ]
      ),
      collapse = "\n"
    )
  )
}

if (
  anyDuplicated(
    sf_patnos
  )
) {

  dup_ids <- unique(
    sf_patnos[
      duplicated(
        sf_patnos
      )
    ]
  )

  stop(
    "Multiple V02 .sf files for same PATNO:\n",
    paste(
      dup_ids,
      collapse = ", "
    )
  )
}

sf_manifest <- tibble(
  PATNO = sf_patnos,
  Path = sf_paths
)

sf_use <- sf_manifest %>%
  filter(
    PATNO %in%
      clinical_v02$PATNO
  )

cat(
  "\nMatching V02 Salmon files = ",
  nrow(
    sf_use
  ),
  "\n",
  sep = ""
)


read_target_sf <- function(path) {

  patno <- extract_patno(
    path
  )

  z <- readr::read_tsv(
    path,
    col_types = readr::cols(
      .default = readr::col_guess()
    ),
    show_col_types = FALSE,
    progress = FALSE
  )

  if (
    !all(
      c(
        "Name",
        "TPM"
      ) %in%
        names(
          z
        )
    )
  ) {
    stop(
      "Bad Salmon genes.sf file:\n",
      path
    )
  }

  out <- z %>%
    transmute(
      Ensembl = sub(
        "\\..*$",
        "",
        as.character(
          Name
        )
      ),

      TPM = suppressWarnings(
        as.numeric(
          TPM
        )
      )
    ) %>%
    inner_join(
      target_genes,
      by = "Ensembl"
    ) %>%
    group_by(
      Marker,
      Gene,
      Ensembl
    ) %>%
    summarise(
      TPM = sum(
        TPM,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    mutate(
      PATNO = patno,

      Log2TPM = log2(
        TPM +
          1
      )
    ) %>%
    select(
      PATNO,
      Marker,
      Gene,
      Ensembl,
      TPM,
      Log2TPM
    )

  if (
    n_distinct(
      out$Marker
    ) !=
      length(
        MARKERS
      )
  ) {
    stop(
      "Not all 5 target markers found in:\n",
      path
    )
  }

  out
}

message(
  "Reading ",
  nrow(
    sf_use
  ),
  " V02 Salmon files..."
)

expression_v02 <- purrr::map_dfr(
  sf_use$Path,
  read_target_sf
)

dat <- expression_v02 %>%
  inner_join(
    clinical_v02,
    by = "PATNO"
  ) %>%
  filter(
    Marker %in% MARKERS,
    is.finite(Log2TPM),
    is.finite(Age),
    !is.na(Sex),
    !is.na(V02_Group)
  )


# Verify manuscript cohort before any figure is produced.
qc <- dat %>% distinct(PATNO, V02_Group) %>% count(V02_Group)
print(qc)
stopifnot(identical(as.integer(qc$n[match(GROUPS, as.character(qc$V02_Group))]), c(116L,101L,38L)))
stopifnot(!anyDuplicated(dat[c("PATNO","Marker")]))
readr::write_csv(qc, file.path(OUT_ROOT, "Cohort_QC.csv"))

# ============================================================
# 11. PAIRWISE MODEL FUNCTION
# ============================================================

run_pairwise_model <- function(
    data_in,
    adjustment_name
) {

  out_list <- list()

  for (
    marker_name in MARKERS
  ) {

    dd <- data_in %>%
      filter(
        Marker ==
          marker_name
      ) %>%
      droplevels()

    if (
      adjustment_name ==
        "BASE"
    ) {

      dd <- dd %>%
        filter(
          is.finite(Age),
          !is.na(Sex)
        )

      fit <- lm(
        Log2TPM ~
          V02_Group +
          Age +
          Sex,
        data = dd
      )

    } else if (
      adjustment_name ==
        "UPDRS3"
    ) {

      dd <- dd %>%
        filter(
          is.finite(Age),
          !is.na(Sex),
          is.finite(NP3TOT)
        )

      fit <- lm(
        Log2TPM ~
          V02_Group +
          Age +
          Sex +
          NP3TOT,
        data = dd
      )

    } else {

      stop(
        "Unknown adjustment: ",
        adjustment_name
      )
    }

    em <- emmeans::emmeans(
      fit,
      ~ V02_Group
    )

    pw <- as.data.frame(
      summary(emmeans::contrast(
        em,
        method = "pairwise",
        adjust = "none"
      ), infer = c(TRUE, TRUE), adjust = "none")
    ) %>%
      transmute(
        Adjustment =
          adjustment_name,

        Marker =
          marker_name,

        Contrast_raw =
          as.character(
            contrast
          ),

        N = nobs(fit),
        Beta = estimate,
        CI_low = lower.CL,
        CI_high = upper.CL,
        P =
          as.numeric(
            p.value
          )
      )

    out_list[[marker_name]] <-
      pw
  }

  out <- bind_rows(
    out_list
  ) %>%
    mutate(
      Contrast = gsub(
        " - ",
        " vs ",
        Contrast_raw,
        fixed = TRUE
      )
    ) %>%
    group_by(
      Contrast
    ) %>%
    mutate(
      Q_BH_5markers = p.adjust(
        P,
        method = "BH"
      )
    ) %>%
    ungroup()

  out
}


pairwise_base <- run_pairwise_model(
  data_in = dat,
  adjustment_name = "BASE"
)

pairwise_updrs3 <- run_pairwise_model(
  data_in = dat,
  adjustment_name = "UPDRS3"
)

pairwise_combined <- pairwise_base %>%
  left_join(pairwise_updrs3 %>% select(Marker, Contrast, Q_motor = Q_BH_5markers, N_motor = N, Beta_motor = Beta, CI_low_motor = CI_low, CI_high_motor = CI_high), by = c("Marker", "Contrast"))
readr::write_csv(pairwise_combined, file.path(OUT_ROOT, "Fig3B_Pairwise_Combined.csv"))

readr::write_csv(
  pairwise_base,
  file.path(
    OUT_BASE,
    "V02_AGESEX_TOTAL_PD_pairwise_stats.csv"
  ),
  na = ""
)

readr::write_csv(
  pairwise_updrs3,
  file.path(
    OUT_UPDRS3,
    "V02_AGESEX_UPDRS3_TOTAL_PD_pairwise_stats.csv"
  ),
  na = ""
)


# ============================================================
# 12. PLOT FUNCTION
# ============================================================

make_boxplot <- function(
    marker_name,
    adjustment_name,
    output_dir,
    pairwise_table
) {

  dd <- dat %>%
    filter(
      Marker ==
        marker_name
    ) %>%
    mutate(
      V02_Group = factor(
        V02_Group,
        levels = GROUPS
      )
    ) %>%
    droplevels()

  if (
    adjustment_name ==
      "UPDRS3"
  ) {
    dd <- dd %>%
      filter(
        is.finite(
          NP3TOT
        )
      ) %>%
      droplevels()
  }

  pair_now <- pairwise_table %>%
    filter(
      Marker ==
        marker_name,
      !is.na(
        Q_BH_5markers
      ),
      Q_BH_5markers <
        0.05
    )

  if (
    nrow(
      pair_now
    ) >
      0L
  ) {

    parsed <- strsplit(
      pair_now$Contrast,
      " vs ",
      fixed = TRUE
    )

    pair_now$Group1 <- vapply(
      parsed,
      function(z) {
        trimws(
          z[1L]
        )
      },
      character(1)
    )

    pair_now$Group2 <- vapply(
      parsed,
      function(z) {
        trimws(
          z[2L]
        )
      },
      character(1)
    )

    pair_now <- pair_now %>%
      filter(
        Group1 %in%
          GROUPS,
        Group2 %in%
          GROUPS
      ) %>%
      mutate(
        x1 = match(
          Group1,
          GROUPS
        ),

        x2 = match(
          Group2,
          GROUPS
        ),

        span = abs(
          x2 -
            x1
        ),

        Star = q_stars(
          Q_BH_5markers
        ),

        Q_label = if (adjustment_name == "BASE") {
          paste0("italic(q)==", sprintf("\"%s (%s)\"", vapply(Q_BH_5markers, format_q, character(1)), vapply(Q_motor, format_q, character(1))))
        } else {
          paste0("italic(q)==", sprintf("\"%s\"", vapply(Q_BH_5markers, format_q, character(1))))
        },

        NoPain_priority = ifelse(
          Group1 ==
            "No pain" |
            Group2 ==
            "No pain",
          0L,
          1L
        )
      ) %>%
      arrange(
        NoPain_priority,
        span,
        x1,
        x2
      )
  }

  y_min <- min(
    dd$Log2TPM,
    na.rm = TRUE
  )

  y_max <- max(
    dd$Log2TPM,
    na.rm = TRUE
  )

  y_range <- y_max -
    y_min

  if (
    !is.finite(
      y_range
    ) ||
    y_range <=
      0
  ) {
    y_range <- 1
  }

  bracket_start <- y_max +
    0.14 *
    y_range

  bracket_step <- 0.27 *
    y_range

  if (
    nrow(
      pair_now
    ) >
      0L
  ) {

    pair_now <- pair_now %>%
      mutate(
        y = bracket_start +
          (
            row_number() -
              1L
          ) *
          bracket_step,

        y_tip = 0.035 *
          y_range,

        q_y = y +
          0.050 *
          y_range,

        # star moved closer to q-value
        star_y = y +
          0.088 *
          y_range
      )
  }

  n_brackets <- nrow(
    pair_now
  )

  plot_top <- y_max +
    max(
      0.38,
      0.23 +
        0.28 *
        n_brackets
    ) *
    y_range

  p <- ggplot(
    dd,
    aes(
      x = V02_Group,
      y = Log2TPM
    )
  ) +

    geom_boxplot(
      aes(
        fill =
          V02_Group,
        color =
          V02_Group
      ),
      width = 0.56,
      linewidth = 0.9,
      outlier.shape = NA,
      alpha = 0.72
    ) +

    geom_jitter(
      aes(
        color =
          V02_Group
      ),
      width = 0.12,
      height = 0,
      size = 1.75,
      alpha = 0.58,
      show.legend = FALSE
    ) +

    scale_fill_manual(
      values =
        GROUP_FILLS,
      drop =
        FALSE
    ) +

    scale_color_manual(
      values =
        GROUP_COLORS,
      drop =
        FALSE
    ) +

    scale_x_discrete(
      limits =
        GROUPS,
      labels =
        DISPLAY_GROUPS,
      drop =
        FALSE
    ) +

    coord_cartesian(
      ylim = c(
        y_min -
          0.06 *
          y_range,
        plot_top
      ),
      clip = "off"
    ) +

    labs(
      title =
        GENE_TITLES[[marker_name]],
      x =
        NULL,
      y =
        "log2(TPM + 1)"
    ) +

    theme_classic(
      base_size = 13
    ) +

    theme(
      plot.title =
        element_text(
          face = "bold",
          size = 18,
          hjust = 0.5
        ),

      axis.title.y =
        element_text(
          face = "bold",
          size = 14
        ),

      axis.text.x =
        element_text(
          size = 13,
          color = "black",
          hjust = 0.5
        ),

      axis.text.y =
        element_text(
          size = 12,
          color = "black"
        ),

      axis.line =
        element_line(
          linewidth = 0.75,
          color = "black"
        ),

      axis.ticks =
        element_line(
          linewidth = 0.65,
          color = "black"
        ),

      legend.position =
        "none",

      plot.margin =
        margin(
          t = 20,
          r = 14,
          b = 10,
          l = 10
        )
    )

  if (
    nrow(
      pair_now
    ) >
      0L
  ) {

    for (
      ii in seq_len(
        nrow(
          pair_now
        )
      )
    ) {

      rr <- pair_now[ii, ]

      x_mid <- (
        rr$x1 +
          rr$x2
      ) /
        2

      p <- p +

        annotate(
          "segment",
          x = rr$x1,
          xend = rr$x2,
          y = rr$y,
          yend = rr$y,
          linewidth = 0.9,
          color = "black"
        ) +

        annotate(
          "segment",
          x = rr$x1,
          xend = rr$x1,
          y = rr$y,
          yend = rr$y -
            rr$y_tip,
          linewidth = 0.9,
          color = "black"
        ) +

        annotate(
          "segment",
          x = rr$x2,
          xend = rr$x2,
          y = rr$y,
          yend = rr$y -
            rr$y_tip,
          linewidth = 0.9,
          color = "black"
        ) +

        annotate(
          "text",
          x = x_mid,
          y = rr$q_y,
          label = rr$Q_label,
          parse = TRUE,
          size = 4.8,
          fontface = "bold",
          vjust = 0,
          color = "black"
        ) +

        annotate(
          "text",
          x = x_mid,
          y = rr$star_y,
          label = rr$Star,
          size = 8.5,
          fontface = "bold",
          vjust = 0,
          color = "black"
        )
    }
  }

  safe_marker <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    marker_name
  )

  suffix <- if (
    adjustment_name ==
      "BASE"
  ) {
    "AGESEX"
  } else {
    "AGESEX_UPDRS3"
  }

  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "Fig3B_",
        safe_marker,
        "_V02_Boxplot_",
        suffix,
        "_TOTAL_PD.png"
      )
    ),
    plot = p,
    width = 5.8,
    height = 6.2,
    dpi = 600,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "Fig3B_",
        safe_marker,
        "_V02_Boxplot_",
        suffix,
        "_TOTAL_PD.pdf"
      )
    ),
    plot = p,
    width = 5.8,
    height = 6.2,
    bg = "white"
  )

  invisible(
    p
  )
}


# ============================================================
# 13. DRAW BOTH SETS
# ============================================================

message(
  "\n==============================\n",
  "AGE + SEX PLOTS\n",
  "=============================="
)

for (
  marker_now in MARKERS
) {

  message(
    "  ",
    marker_now
  )

  make_boxplot(
    marker_name =
      marker_now,
    adjustment_name =
      "BASE",
    output_dir =
      OUT_BASE,
    pairwise_table =
      pairwise_combined
  )
}


message(
  "\n==============================\n",
  "AGE + SEX + UPDRS III PLOTS\n",
  "=============================="
)

for (
  marker_now in MARKERS
) {

  message(
    "  ",
    marker_now
  )

  make_boxplot(
    marker_name =
      marker_now,
    adjustment_name =
      "UPDRS3",
    output_dir =
      OUT_UPDRS3,
    pairwise_table =
      pairwise_updrs3
  )
}


# ============================================================
# 14. FINISH
# ============================================================

cat(
  "\n============================================================\n",
  "DONE\n",
  "============================================================\n",
  "Main: Age + Sex adjusted; parentheses show Part III-adjusted q\n",
  "Supplement: Age + Sex + MDS-UPDRS Part III adjusted\n",
  "Cohort: TOTAL PD only\n",
  "HC excluded\n",
  "Star moved closer to q-value\n",
  "\nMain output:\n",
  OUT_BASE,
  "\n\nUPDRS3 output:\n",
  OUT_UPDRS3,
  "\n",
  sep = ""
)
