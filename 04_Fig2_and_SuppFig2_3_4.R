# Supplementary Figures S2 and S3 — standalone, manuscript cohorts
# Original PPMI input and merge logic retained verbatim (except output path).
# Hallym input and grouping from Fig2_SIMOA_NoPain_Nonspecific_PDRelated_Angled.R.
# No Olink, no medication subsets, no patient-level exports.
packages <- c("dplyr","tidyr","readr","readxl","purrr","stringr","tibble","ggplot2","emmeans","patchwork")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(packages, library, character.only=TRUE)))
options(stringsAsFactors=FALSE)
MARKER_ORDER <- c("NfL","GFAP","UCHL1","total tau","BDNF")
# Locate the original inputs on either drive. Do not create input directories.
SONG_ROOTS <- c("D:/Song", "E:/Song")
SONG_ROOTS <- SONG_ROOTS[dir.exists(SONG_ROOTS)]
OUT <- file.path(path.expand("~"), "Supplementary_Forest_S2_S3")
if (!dir.exists(OUT)) dir.create(OUT, recursive=TRUE, showWarnings=TRUE)
if (!dir.exists(OUT)) stop("Cannot create output folder: ", OUT)
probe <- tempfile("write_test_", tmpdir=OUT)
if (!file.create(probe)) stop("Output folder not writable: ", OUT)
unlink(probe)
cat("Verified writable output: ", normalizePath(OUT, winslash="/"), "\n", sep="")

load_ppmi <- function(visit="V02") {
  candidates <- unique(c(file.path(SONG_ROOTS, "PPMI_RNAseq_IR3_Analysis", "PPMI"), file.path(SONG_ROOTS, "PPMI_RNAseq_IR3_Analysis")))
  valid <- function(p) {
    if (!dir.exists(p)) return(FALSE)
    dirs <- list.dirs(p, recursive=FALSE, full.names=TRUE)
    any(grepl("^genes[ _-]*V02$", basename(dirs), ignore.case=TRUE))
  }
  hits <- candidates[vapply(candidates, valid, logical(1))]
  if (!length(hits)) {
    cat("Select the existing PPMI folder containing genes V02.\n")
    if (.Platform$OS.type != "windows" || !interactive()) stop("Cannot locate PPMI input folder automatically.")
    chosen <- utils::choose.dir(caption="Select existing PPMI folder containing genes V02")
    if (is.na(chosen)) stop("PPMI folder selection cancelled.")
    options <- c(chosen, file.path(chosen,"PPMI"))
    hits <- options[vapply(options,valid,logical(1))]
    if (!length(hits)) stop("Selected folder does not contain genes V02: ",chosen)
  }
  if (length(hits)>1L) {
    cat("Multiple PPMI folders found:\n",paste(hits,collapse="\n"),"\n")
    if (!interactive()) stop("Multiple PPMI inputs; select the original folder interactively.")
    i <- utils::menu(hits,title="Select original PPMI analysis folder")
    if(i==0L) stop("Selection cancelled")
    hits <- hits[i]
  }
  PPMI_DIR <- hits[1]
  ROOT <- if(toupper(basename(PPMI_DIR))=="PPMI") dirname(PPMI_DIR) else PPMI_DIR
  cat("PPMI input: ",PPMI_DIR,"\n",sep="")

# ============================================================
# 2. SETTINGS
# ============================================================

GROUPS <- c(
  "No pain",
  "Low pain",
  "High pain"
)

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

  hit_recursive <- list.files(
    ROOT,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(hit_recursive) == 0L) {
    if (interactive()) {
      cat("Select original input: ",label,"\n",sep="")
      chosen <- file.choose()
      if (!grepl(pattern,basename(chosen),ignore.case=TRUE)) stop("Incorrect filename: ",chosen)
      return(chosen)
    }
    stop(label, " not found under: ", ROOT)
  }

  if (length(hit_recursive)>1L) {
    if (!interactive()) stop("Multiple candidates: ",label)
    i <- utils::menu(hit_recursive,title=paste("Select original",label))
    if(i==0L) stop("Selection cancelled")
    return(hit_recursive[i])
  }
  hit_recursive[1L]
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
    file.path(SONG_ROOTS, "PPMI", "Participant_Status_19May2026.csv")
  ),
  pattern = "^Participant_Status_19May2026\\.csv$",
  label = "Participant_Status_19May2026.csv"
)

MOTOR_PATH <- find_one_file(
  candidates = c(
    file.path(SONG_ROOTS, "PPMI", "MDS-UPDRS_Part_III_21Mar2025.csv"),
    file.path(SONG_ROOTS, "PPMI", "MDS-UPDRS_Part_III_21Mar2025(1).csv"),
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
  visit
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



  out <- dat %>% transmute(ID=PATNO, Marker=as.character(Marker), Group=as.character(V02_Group), Age, Sex=factor(Sex), Motor=NP3TOT, Outcome=Log2TPM)
  attr(out,"ppmi_root") <- ROOT
  return(out)
}

load_hallym <- function(broad=FALSE) {
  filename <- "SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx"
  candidates <- file.path(c("E:/Song/SIMOA","D:/Song/SIMOA"),filename)
  hits <- candidates[file.exists(candidates)]
  if(!length(hits)) {
    if(!interactive()) stop("Hallym input missing: ",paste(candidates,collapse="; "))
    cat("Select original Hallym workbook: ",filename,"\n")
    chosen <- file.choose()
    if(basename(chosen)!=filename) stop("Incorrect Hallym workbook: ",chosen)
    hits <- chosen
  }
  if(length(hits)>1L) message("Both copies exist; using original E: source: ",hits[1])
  input <- hits[1]
  cat("Hallym input: ",input,"\n")
  a <- readxl::read_excel(input,sheet="Sheet1")
  b <- readxl::read_excel(input,sheet="symptom",.name_repair="minimal")
  c <- readxl::read_excel(input,sheet="log")
  stopifnot(nrow(a)==nrow(b),nrow(a)==nrow(c))
  # Same row-alignment convention as original clinical figure code.
  norm <- function(x) tolower(gsub("\\.","",gsub("[[:space:]]+"," ",trimws(x))))
  getcol <- function(d,key,last=FALSE) {
    ix <- which(norm(names(d)) %in% norm(key))
    if(!length(ix)) stop("Missing column: ",paste(key,collapse=" / "))
    d[[if(last) tail(ix,1) else ix[1]]]
  }
  num <- function(x) suppressWarnings(as.numeric(gsub(",","",trimws(as.character(x)),fixed=TRUE)))
  md <- num(getcol(b,c("MD_1.9","MD 1.9")))
  nm <- num(getcol(b,"NMSS27",last=TRUE))
  dc <- num(getcol(a,"Disease code"))
  wide <- tibble(ID=as.character(seq_len(nrow(a))), Age=num(getcol(a,"Age")),
    Sex=factor(num(getcol(a,"Sex")),levels=c(0,1),labels=c("Female","Male")),
    Motor=num(getcol(b,c("MD_Part III score","MD Part III score"))),
    Group=case_when(dc==1 & md==0 & nm==0 ~ "No pain",dc==1 & md>=1 & nm==0 ~ "Nonspecific pain",dc==1 & md>=1 & nm>0 ~ "Probable PD-related pain",TRUE ~ NA_character_))
  if(broad) wide$Group <- case_when(dc==2 ~ "HC",dc==1 & md==0 ~ "PD without pain",dc==1 & md>=1 ~ "PD with pain",TRUE ~ NA_character_)
  cols <- c("Log NfL","Log GFAP","Log UCHL1","Log Tau","Log BDNF")
  for(i in seq_along(cols)) wide[[MARKER_ORDER[i]]] <- num(getcol(c,cols[i]))
  wide %>% filter(!is.na(Group)) %>% pivot_longer(all_of(MARKER_ORDER),names_to="Marker",values_to="Outcome")
}

# Model-specific complete cases reproduce main/sensitivity sample definitions.
# Additional SAME_SAMPLE fits isolate adjustment from changes in sample size.
fit_all <- function(d,groups,common=FALSE) {
  d <- d %>% mutate(Group=factor(Group,levels=groups),Sex=factor(Sex))
  if(anyDuplicated(d[c("ID","Marker")])) stop("Duplicate participant-marker records")
  if(common) d <- d %>% filter(is.finite(Motor))
  pairs_out <- list(); omni_out <- list(); counts <- list()
  for(m in MARKER_ORDER) for(model in c("Age + Sex","Age + Sex + UPDRS III")) {
    z <- d %>% filter(Marker==m,is.finite(Outcome),is.finite(Age),!is.na(Sex),!is.na(Group))
    covs <- c("Age","Sex")
    if(model=="Age + Sex + UPDRS III") {z <- filter(z,is.finite(Motor)); covs <- c(covs,"Motor")}
    z <- droplevels(z)
    if(nlevels(z$Group)!=length(groups) || nlevels(z$Sex)!=2L) stop("Insufficient groups or sexes: ",m," / ",model)
    f <- lm(reformulate(c("Group",covs),response="Outcome"),data=z)
    f0 <- lm(reformulate(covs,response="Outcome"),data=z)
    if(anyNA(coef(f)) || df.residual(f)<=0) stop("Non-estimable model: ",m," / ",model)
    em <- emmeans::emmeans(f,~Group)
    # Explicit contrasts: never depend on emmeans-generated labels.
    stopifnot(identical(as.character(as.data.frame(em)$Group), groups))
    ij <- combn(seq_along(groups),2,simplify=FALSE)
    contrast_names <- vapply(ij,function(i) paste(groups[i[1]],"vs",groups[i[2]]),character(1))
    contrast_vectors <- setNames(lapply(ij,function(i) {v <- numeric(length(groups)); v[i] <- c(1,-1); v}),contrast_names)
    pw <- as.data.frame(summary(emmeans::contrast(em,method=contrast_vectors,adjust="none"),infer=c(TRUE,TRUE),level=.95,adjust="none"))
    stopifnot(nrow(pw)==length(ij),setequal(as.character(pw$contrast),contrast_names))
    pairs_out[[length(pairs_out)+1L]] <- tibble(Marker=m,Model=model,N=nrow(z),Contrast=as.character(pw$contrast),Beta=pw$estimate,Lower=pw$lower.CL,Upper=pw$upper.CL,P=pw$p.value)
    omni_out[[length(omni_out)+1L]] <- tibble(Marker=m,Model=model,N=nrow(z),P=anova(f0,f)[["Pr(>F)"]][2])
    counts[[length(counts)+1L]] <- z %>% count(Group,name="N") %>% mutate(Marker=m,Model=model,.before=1)
  }
  pair <- bind_rows(pairs_out) %>% group_by(Model,Contrast) %>% mutate(Q=p.adjust(P,"BH")) %>% ungroup()
  omni <- bind_rows(omni_out) %>% group_by(Model) %>% mutate(Q=p.adjust(P,"BH")) %>% ungroup()
  list(pair=pair,omni=omni,counts=bind_rows(counts))
}

make_forest <- function(res,groups,ppmi=FALSE) {
  contrast_order <- combn(groups,2,FUN=function(x) paste(x,collapse=" vs "))
  labels <- if(ppmi) c("italic(NEFL)~plain('(NfL)')","italic(GFAP)~plain('(GFAP)')","italic(UCHL1)~plain('(UCHL1)')","italic(MAPT)~plain('(tau)')","italic(BDNF)~plain('(BDNF)')") else MARKER_ORDER
  # Check all 5 markers x 2 models x 3 comparisons before plotting.
  expected <- expand.grid(Marker=MARKER_ORDER, Model=c("Age + Sex","Age + Sex + UPDRS III"), Contrast=contrast_order, stringsAsFactors=FALSE)
  actual <- res$pair %>% select(Marker,Model,Contrast)
  missing <- dplyr::anti_join(expected,actual,by=c("Marker","Model","Contrast"))
  if(nrow(missing)>0L || nrow(actual)!=nrow(expected) || anyDuplicated(actual)) {
    print(as.data.frame(missing),row.names=FALSE)
    stop("Unexpected marker/model/contrast rows. Forest plot not saved.")
  }
  if(any(!is.finite(as.matrix(res$pair[c("Beta","Lower","Upper","Q")])))) stop("Non-finite forest statistics.")
  dd <- res$pair %>% mutate(
    Panel=factor(Marker,levels=MARKER_ORDER,labels=labels),
    Contrast=factor(Contrast,levels=rev(contrast_order)),
    Model=factor(Model,levels=c("Age + Sex","Age + Sex + UPDRS III")),
    Y=as.numeric(Contrast)+if_else(Model=="Age + Sex",.17,-.17),
    Stars=case_when(Q<.001~"***",Q<.01~"**",Q<.05~"*",TRUE~""),
    Q_label=paste0("q = ",if_else(Q<.001,formatC(Q,format="e",digits=1),formatC(Q,format="f",digits=3))," ",Stars),
    Q_face=if_else(Q<.05,"bold","plain"))
  stopifnot(!anyNA(dd$Y))
  # Per-marker x ranges; put q labels in a separate right-side space.
  dd <- dd %>% group_by(Panel) %>% mutate(Xmin=min(c(Lower,0)),Xmax=max(c(Upper,0)),Span=max(Xmax-Xmin,1e-8),Qx=Xmax+.08*Span,Right=Xmax+.75*Span) %>% ungroup()
  ggplot(dd,aes(x=Beta,y=Y,color=Model,shape=Model))+
    geom_vline(xintercept=0,linetype="dashed",color="grey55",linewidth=.45)+
    geom_segment(aes(x=Lower,xend=Upper,yend=Y),linewidth=.7)+geom_point(size=2.6)+
    geom_text(aes(x=Qx,label=Q_label,fontface=Q_face),hjust=0,size=3.5,color="black",show.legend=FALSE)+
    geom_blank(aes(x=Right))+facet_wrap(~Panel,ncol=1,scales="free_x",labeller=if(ppmi) label_parsed else label_value)+
    scale_y_continuous(breaks=seq_along(contrast_order),labels=rev(contrast_order),limits=c(.55,length(contrast_order)+.45))+
    scale_color_manual(values=c("Age + Sex"="#648FFF","Age + Sex + UPDRS III"="#D95A4E"))+
    scale_shape_manual(values=c(16,17))+
    labs(x=if(ppmi) "Adjusted difference in log2(TPM + 1) (95% CI)" else "Adjusted difference in log10 serum concentration (95% CI)",y=NULL,color=NULL,shape=NULL)+
    theme_classic(base_size=12)+theme(legend.position="top",strip.background=element_blank(),strip.text=element_text(face="bold",size=12),panel.spacing=grid::unit(1,"lines"),axis.text.y=element_text(size=10),plot.margin=margin(8,12,8,8))
}

run_cohort <- function(loader,groups,tag,expected,ppmi=FALSE) {
  d <- loader()
  raw <- d %>% distinct(ID,Group) %>% count(Group,name="N")
  write_csv(raw,file.path(OUT,paste0(tag,"_cohort_N.csv")))
  actual <- raw$N[match(groups,raw$Group)]
  if(anyNA(actual)||!all(actual==expected)) stop("Cohort differs from manuscript: ",paste(groups,actual,collapse="; "),"; expected ",paste(expected,collapse="/"),". See cohort_N.csv")
  res <- fit_all(d,groups)
  same <- fit_all(d,groups,common=TRUE)
  for(nm in names(res)) {write_csv(res[[nm]],file.path(OUT,paste0(tag,"_",nm,".csv")));write_csv(same[[nm]],file.path(OUT,paste0(tag,"_same_sample_",nm,".csv")))}
  # Keep original manuscript sample definitions in the main supplementary figure.
  g <- make_forest(res,groups,ppmi)
  cat("\n",tag," : all ",nrow(res$pair)," forest rows verified.\n",sep="")
  ggsave(file.path(OUT,paste0(tag,"_Forest.png")),g,width=11,height=13,dpi=600,bg="white")
  ggsave(file.path(OUT,paste0(tag,"_Forest.pdf")),g,width=11,height=13,bg="white")
  ggsave(file.path(OUT,paste0(tag,"_SameSample_QC.png")),make_forest(same,groups,ppmi),width=11,height=13,dpi=300,bg="white")
  list(raw=raw,res=res,same=same,data=d)
}


# Publication labels: gene italic, protein upright.
GENE_LABELS <- setNames(c("italic(NEFL)~plain('(NfL)')","italic(GFAP)~plain('(GFAP)')","italic(UCHL1)~plain('(UCHL1)')","italic(MAPT)~plain('(tau)')","italic(BDNF)~plain('(BDNF)')"),MARKER_ORDER)
GROUPS <- GROUP_ORDER <- c("No pain","Low pain","High pain")
GROUP_COLORS <- c("No pain"="#648FFF","Low pain"="#E9963A","High pain"="#D95A4E")
GROUP_FILLS <- c("No pain"="#C8D7FF","Low pain"="#F9D1A8","High pain"="#F4B3AA")
LONGITUDINAL_MARKER_ORDER <- MARKER_ORDER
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

        Q_label = paste0(
          "q=",
          vapply(
            Q_BH_5markers,
            format_q,
            character(1)
          )
        ),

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
        GROUPS,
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
        parse(text=GENE_LABELS[[marker_name]])[1],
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
          size = 5.8,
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



make_panel <- function(
    cohort_name,
    adjustment
) {

  observed_plot <- observed_all %>%
    filter(
      Cohort == cohort_name,
      Adjustment == adjustment
    ) %>%
    mutate(
      Marker = factor(
        Marker,
        levels = LONGITUDINAL_MARKER_ORDER
      ),

      V02_Group = factor(
        V02_Group,
        levels = GROUP_ORDER
      ),

      X = dplyr::case_when(
        as.character(Visit) == "BL" ~ 0,
        as.character(Visit) == "V02" ~ 1.00,
        TRUE ~ NA_real_
      )
    )


  if (nrow(observed_plot) == 0L) {
    return(
      invisible(NULL)
    )
  }


  # ----------------------------------------------------------
  # Significant within-group annotations.
  # Immediately to the right of the 6-month point.
  # ----------------------------------------------------------

  long_sig <- within_all %>%
    filter(
      Cohort == cohort_name,
      Adjustment == adjustment,
      !is.na(Q_BH_within_marker),
      Q_BH_within_marker < 0.05
    ) %>%
    mutate(
      Marker = factor(
        Marker,
        levels = LONGITUDINAL_MARKER_ORDER
      ),

      V02_Group = factor(
        V02_Group,
        levels = GROUP_ORDER
      )
    ) %>%
    left_join(
      observed_plot %>%
        filter(
          as.character(Visit) == "V02"
        ) %>%
        select(
          Marker,
          V02_Group,
          Mean,
          Upper
        ),
      by = c(
        "Marker",
        "V02_Group"
      )
    )


  marker_ranges <- observed_plot %>%
    group_by(
      Marker
    ) %>%
    summarise(
      Ymin = min(
        Lower,
        na.rm = TRUE
      ),

      Ymax = max(
        Upper,
        na.rm = TRUE
      ),

      Yrange = Ymax -
        Ymin,

      .groups = "drop"
    ) %>%
    mutate(
      Yrange = ifelse(
        !is.finite(Yrange) |
          Yrange <= 0,
        1,
        Yrange
      )
    )


  if (nrow(long_sig) > 0L) {

    long_sig <- long_sig %>%
      left_join(
        marker_ranges,
        by = "Marker"
      ) %>%
      group_by(
        Marker
      ) %>%
      arrange(
        Mean,
        .by_group = TRUE
      ) %>%
      mutate(
        LabelOrder = row_number(),

        Q_label = paste0(
          "q=",
          vapply(
            Q_BH_within_marker,
            format_q,
            character(1)
          )
        ),

        X_label = 1.00,

        # Both labels are centered above the 6-month point.
        # Star is above q; spacing is intentionally tight.
        Q_y = Mean +
          Yrange * 0.075,

        Star_y = Mean +
          Yrange * 0.125
      ) %>%
      ungroup()
  }


  # ----------------------------------------------------------
  # Plot.
  # 6 months at x = 1.25; right-side room only for sig text.
  # ----------------------------------------------------------

  p <- ggplot(
    observed_plot,
    aes(
      x = X,
      y = Mean,
      color = V02_Group,
      fill = V02_Group,
      group = V02_Group
    )
  ) +

    geom_ribbon(
      aes(
        ymin = Lower,
        ymax = Upper
      ),
      alpha = 0.16,
      color = NA,
      show.legend = FALSE
    ) +

    geom_line(
      linewidth = 1.65,
      alpha = 0.72
    ) +

    geom_point(
      size = 3.8
    ) +

    scale_color_manual(
      values = GROUP_COLORS,
      breaks = GROUP_ORDER,
      drop = FALSE
    ) +

    scale_fill_manual(
      values = GROUP_FILLS,
      breaks = GROUP_ORDER,
      drop = FALSE
    ) +

    scale_x_continuous(
      breaks = c(
        0,
        1
      ),

      labels = c(
        "Baseline",
        "6 months"
      ),

      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +

    facet_wrap(
      ~ Marker,
      nrow = 1,
      scales = "free_y",
      labeller = labeller(Marker=as_labeller(GENE_LABELS,default=label_parsed))
    ) +

    coord_cartesian(
      xlim = c(
        -0.10,
        1.10
      ),
      clip = "off"
    ) +

    labs(
      x = NULL,
      y = "log2(TPM + 1)",
      color = NULL,
      fill = NULL
    ) +

    theme_classic(
      base_size = 13
    ) +

    theme(
      strip.background = element_blank(),

      strip.text = element_text(
        face = "bold",
        size = 14,
        color = "black"
      ),

      axis.title.y = element_text(
        face = "bold",
        size = 12.5
      ),

      axis.text.x = element_text(
        size = 11.5,
        color = "black"
      ),

      axis.text.y = element_text(
        size = 10.5,
        color = "black"
      ),

      axis.line = element_line(
        linewidth = 0.65,
        color = "black"
      ),

      axis.ticks = element_line(
        linewidth = 0.55,
        color = "black"
      ),

      legend.position = "right",

      legend.direction = "vertical",

      legend.text = element_text(
        size = 10.5
      ),

      panel.spacing = grid::unit(
        1.6,
        "lines"
      ),

      plot.margin = margin(
        t = 8,
        r = 95,
        b = 8,
        l = 8
      )
    )


  # Significance text: STAR above q-value, both above 6-month point.
  if (nrow(long_sig) > 0L) {

    p <- p +

      geom_text(
        data = long_sig,
        aes(
          x = X_label,
          y = Star_y,
          label = Star
        ),
        inherit.aes = FALSE,
        color = "black",
        hjust = 0.5,
        vjust = 0.5,
        size = 5.2,
        fontface = "bold",
        show.legend = FALSE
      ) +

      geom_text(
        data = long_sig,
        aes(
          x = X_label,
          y = Q_y,
          label = Q_label
        ),
        inherit.aes = FALSE,
        color = "black",
        hjust = 0.5,
        vjust = 0.5,
        size = 4.0,
        fontface = "bold",
        show.legend = FALSE
      )
  }


  out_dir <- OUT_ROOT

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )


  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "Figure2A_GeneLabels_",
        adjustment,
        ".png"
      )
    ),
    plot = p,
    width = 32.0,
    height = 4.8,
    dpi = 600,
    bg = "white"
  )


  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "Figure2A_GeneLabels_",
        adjustment,
        ".pdf"
      )
    ),
    plot = p,
    width = 32.0,
    height = 4.8
  )


  invisible(
    p
  )
}



# Replot the original longitudinal results; no re-fitting if saved tables exist.
plot_longitudinal <- function(v02) {
  OUT_ROOT <- OUT
  roots <- unique(c(attr(v02,"ppmi_root"),file.path(SONG_ROOTS,"PPMI_RNAseq_IR3_Analysis")))
  dirs <- unique(file.path(roots,"PPMI_5Marker_3COHORTS_3ADJUSTMENTS","Longitudinal_Linear_UPDATED_MED_LAYOUT_FIXED"))
  obsname <- "Longitudinal_observed_mean_95CI.csv"
  withinname <- "Longitudinal_BL_V02_within_group_contrasts.csv"
  valid <- function(d) all(file.exists(file.path(d,c(obsname,withinname))))
  hits <- dirs[vapply(dirs,valid,logical(1))]
  if(!length(hits)) {
    candidates <- unique(unlist(lapply(roots[dir.exists(roots)],function(r) dirname(list.files(r,pattern="^Longitudinal_observed_mean_95CI\\.csv$",recursive=TRUE,full.names=TRUE)))))
    hits <- candidates[vapply(candidates,valid,logical(1))]
  }
  if(length(hits)>1L) {
    if(!interactive()) stop("Multiple existing longitudinal result folders: ",paste(hits,collapse="; "))
    i <- utils::menu(hits,title="Select the ORIGINAL Fig 2A longitudinal results folder")
    if(i==0L) stop("Selection cancelled")
    hits <- hits[i]
  }
  if(!length(hits) && interactive() && .Platform$OS.type=="windows") {
    chosen <- utils::choose.dir(caption="Select ORIGINAL Fig 2A folder containing the two Longitudinal CSVs")
    if(!is.na(chosen) && valid(chosen)) hits <- chosen
  }
  if(length(hits)) {
    cat("Using existing Fig 2A results: ",hits[1],"\n")
    observed_all <- readr::read_csv(file.path(hits[1],obsname),show_col_types=FALSE)
    within_all <- readr::read_csv(file.path(hits[1],withinname),show_col_types=FALSE)
  } else {
    stop("Original Fig 2A result CSVs not found. Select/run original longitudinal output first; no alternative data silently substituted. Required: ",obsname," and ",withinname)
  }
  needed <- c("Cohort","Adjustment","Marker","V02_Group","Visit","Mean","Lower","Upper","N")
  stopifnot(all(needed %in% names(observed_all)),all(c("Cohort","Adjustment","Marker","V02_Group","Q_BH_within_marker","Star") %in% names(within_all)))
  obs <- observed_all %>% filter(Cohort=="TOTAL",Adjustment=="BASE")
  wi <- within_all %>% filter(Cohort=="TOTAL",Adjustment=="BASE")
  stopifnot(nrow(obs)==30L,nrow(wi)==15L,!anyDuplicated(obs[c("Marker","V02_Group","Visit")]),!anyDuplicated(wi[c("Marker","V02_Group")]))
  # Original make_panel function resolves data in its enclosing environment.
  environment(make_panel) <- environment()
  make_panel("TOTAL","BASE")
  write_csv(obs,file.path(OUT,"Figure2A_Original_Observed.csv"))
  write_csv(wi,file.path(OUT,"Figure2A_Original_Within.csv"))
  print(as.data.frame(wi),row.names=FALSE)
  invisible(TRUE)
}

plot_v02 <- function(r) {
  dat <- r$data %>% transmute(Marker, V02_Group=factor(Group,levels=GROUPS), Log2TPM=Outcome,NP3TOT=Motor)
  pairwise_table <- r$res$pair %>% filter(Model=="Age + Sex") %>% transmute(Marker,Contrast,Q_BH_5markers=Q)
  output_dir <- file.path(OUT,"Figure2B_GeneLabels")
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  environment(make_boxplot) <- environment()
  plots <- lapply(MARKER_ORDER,function(m) make_boxplot(m,"BASE",output_dir,pairwise_table))
  if(requireNamespace("patchwork",quietly=TRUE)) {
    g <- patchwork::wrap_plots(plots,nrow=1)
    ggsave(file.path(OUT,"Figure2B_GeneLabels.png"),g,width=29,height=6.2,dpi=600,bg="white")
    ggsave(file.path(OUT,"Figure2B_GeneLabels.pdf"),g,width=29,height=6.2,bg="white")
  }
  invisible(TRUE)
}

results <- list()
results$S2 <- tryCatch(run_cohort(load_ppmi,GROUPS,"S2_PPMI",c(116,101,38),TRUE),error=function(e) conditionMessage(e))
results$S3 <- tryCatch(run_cohort(load_hallym,c("No pain","Nonspecific pain","Probable PD-related pain"),"S3_Hallym",c(42,24,27)),error=function(e) conditionMessage(e))
results$Conventional <- tryCatch(run_cohort(function() load_hallym(broad=TRUE),c("HC","PD without pain","PD with pain"),"Hallym_Conventional_HC_PD_Forest",c(37,63,71)),error=function(e) conditionMessage(e))
fig2b <- if(is.list(results$S2)) tryCatch({plot_v02(results$S2); "OK"},error=function(e) conditionMessage(e)) else "S2 input unavailable"
fig2a <- tryCatch({plot_longitudinal(if(is.list(results$S2)) results$S2$data else NULL); "OK"},error=function(e) conditionMessage(e))
cat("\n========== FINAL REPORT ==========\n")
for(nm in names(results)) {
  cat("\n",nm,"\n")
  r <- results[[nm]]
  if(is.character(r)) {cat("ERROR: ",r,"\n");next}
  for(x in list(r$raw,r$res$counts,r$res$omni,r$res$pair,r$same$counts)) print(as.data.frame(x),row.names=FALSE,na.print="NA")
}
cat("\nFigure 2A: ",fig2a,"\nFigure 2B: ",fig2b,"\nOUTPUT: ",OUT,"\n",sep="")
cat(paste(list.files(OUT,recursive=TRUE),collapse="\n"),"\n")
