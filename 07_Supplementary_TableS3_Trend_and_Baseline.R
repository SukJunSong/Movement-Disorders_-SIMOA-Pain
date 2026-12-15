# Supplementary Table S3 and PPMI baseline group comparisons (no figure output).
# Derived from the archived PPMI load_ppmi() loader (now Supplementary Fig. S4). V02 pain groups fixed.
# Change the drive prefix here and in the archived figure scripts if needed.
# No patient-level files are written.
required <- c("dplyr","tidyr","readr","readxl","purrr","stringr","tibble","ggplot2","emmeans")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(required,library,character.only=TRUE)))
SONG_ROOTS <- "E:/Song"
load_ppmi <- function(visit="V02") {
  ROOT <- "E:/Song/PPMI_RNAseq_IR3_Analysis"
  PPMI_DIR <- file.path(ROOT,"PPMI")
  if (!dir.exists(PPMI_DIR)) stop("Missing PPMI directory: ", PPMI_DIR)

# ============================================================
# 2. SETTINGS
# ============================================================

GROUPS <- c(
  "No pain",
  "Slight pain",
  "Mild-to-severe pain"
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
  "Slight pain" = "#E9963A",
  "Mild-to-severe pain" = "#D95A4E"
)

GROUP_FILLS <- c(
  "No pain" = "#C8D7FF",
  "Slight pain" = "#F9D1A8",
  "Mild-to-severe pain" = "#F4B3AA"
)


# ============================================================
# 3. HELPERS
# ============================================================

find_one_file <- function(candidates, pattern, label) {
  hits <- candidates[file.exists(candidates)]
  if (!length(hits)) stop(label, " missing. Checked exact paths:\n", paste(candidates,collapse="\n"))
  hits[1]
}
find_visit_dir <- function(base_dir, stem, visit) {
  exact <- file.path(base_dir,paste(stem,visit))
  if (!dir.exists(exact)) stop("Missing directory: ",exact)
  exact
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
        "Slight pain",

      PainRaw >= 2 ~
        "Mild-to-severe pain",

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
    Visit == visit,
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

load_hallym <- function(item19=FALSE) {
  filename <- "SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx"
  input <- file.path("E:/Song/SIMOA",filename)
  if(!file.exists(input)) stop("Missing Hallym workbook: ",input)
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
  if(item19) wide$Group <- case_when(dc==1 & md==0 ~ "No pain",dc==1 & md==1 ~ "Slight pain",dc==1 & md>=2 ~ "Mild-to-severe pain",TRUE ~ NA_character_)
  cols <- c("Log NfL","Log GFAP","Log UCHL1","Log Tau","Log BDNF")
  for(i in seq_along(cols)) wide[[MARKER_ORDER[i]]] <- num(getcol(c,cols[i]))
  wide %>% filter(!is.na(Group)) %>% pivot_longer(all_of(MARKER_ORDER),names_to="Marker",values_to="Outcome")
}



# Table S3: retain the manuscript's V02-defined groups for the BL and V02 analyses.
# A separate baseline-defined pain analysis is not part of the final figure set.
MARKER_ORDER <- c('NfL','GFAP','UCHL1','total tau','BDNF')
OUT <- 'E:/Song/PPMI_RNAseq_IR3_Analysis/PPMI_5Marker_3COHORTS_3ADJUSTMENTS/TableS3_Trend_Revision'
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
severity <- c('No pain','Slight pain','Mild-to-severe pain')
refined <- c('No pain','Nonspecific pain','Probable PD-related pain')
bl <- load_ppmi('BL'); v02 <- load_ppmi('V02')
stopifnot(!anyDuplicated(bl[c('ID','Marker')]),!anyDuplicated(v02[c('ID','Marker')]))
ids <- intersect(bl %>% count(ID) %>% filter(n==5L) %>% pull(ID),v02 %>% count(ID) %>% filter(n==5L) %>% pull(ID))
bl <- filter(bl,ID %in% ids); v02 <- filter(v02,ID %in% ids)
stopifnot(identical(bl %>% distinct(ID,Group) %>% arrange(ID),v02 %>% distinct(ID,Group) %>% arrange(ID)))
cohorts <- list(Hallym_Item19=load_hallym(TRUE),Hallym_Refined=load_hallym(FALSE),PPMI_BL_V02_Group=bl,PPMI_V02=v02)
expected <- list(c(63,47,24),c(42,24,27),c(116,101,38),c(116,101,38))
S <- O <- P <- C <- list()
for(k in seq_along(cohorts)){
 tag <- names(cohorts)[k]; lev <- if(tag=='Hallym_Refined') refined else severity
 dat <- cohorts[[k]] %>% mutate(Group=factor(Group,levels=lev),Score=as.integer(Group)-1L)
 q <- dat %>% distinct(ID,Group) %>% count(Group,.drop=FALSE)
 print(q); stopifnot(identical(as.integer(q$n),as.integer(expected[[k]])))
 C[[k]] <- mutate(q,Cohort=tag)
 for(model in c('AgeSex','AgeSexMotor')) for(m in MARKER_ORDER){
  d <- dat %>% filter(Marker==m,is.finite(Outcome),is.finite(Age),!is.na(Sex),!is.na(Group))
  if(model=='AgeSexMotor') d <- filter(d,is.finite(Motor))
  stopifnot(n_distinct(d$Group)==3)
  f <- lm(if(model=='AgeSex') Outcome~Score+Age+Sex else Outcome~Score+Age+Sex+Motor,data=d)
  fg <- lm(if(model=='AgeSex') Outcome~Group+Age+Sex else Outcome~Group+Age+Sex+Motor,data=d)
  cf <- summary(f)$coefficients['Score',]; ci <- confint(f,'Score')
  S[[length(S)+1L]] <- tibble(Cohort=tag,Marker=m,Model=model,N=nobs(f),Beta=unname(cf[1]),SE=unname(cf[2]),CI_low=ci[1],CI_high=ci[2],P_trend=unname(cf[4]))
  O[[length(O)+1L]] <- tibble(Cohort=tag,Marker=m,Model=model,N=nobs(fg),P=drop1(fg,test='F')['Group','Pr(>F)'])
  P[[length(P)+1L]] <- as_tibble(summary(contrast(emmeans(fg,~Group),list('1 vs 0'=c(-1,1,0),'2 vs 0'=c(-1,0,1),'2 vs 1'=c(0,-1,1)),adjust='none'),infer=c(TRUE,TRUE),adjust='none')) %>% mutate(Cohort=tag,Marker=m,Model=model,N=nobs(fg))
 }
}
st <- bind_rows(S) %>% group_by(Cohort,Model) %>% mutate(Q_trend=p.adjust(P_trend,'BH',n=5)) %>% ungroup()
om <- bind_rows(O) %>% group_by(Cohort,Model) %>% mutate(Q=p.adjust(P,'BH',n=5)) %>% ungroup()
pw <- bind_rows(P) %>% group_by(Cohort,Model,contrast) %>% mutate(Q=p.adjust(p.value,'BH',n=5)) %>% ungroup()
write_csv(bind_rows(C),file.path(OUT,'TableS3_Cohort_counts.csv'))
write_csv(st,file.path(OUT,'TableS3_Trend_statistics.csv'))
wide <- st %>% select(Cohort,Marker,Model,Q_trend) %>% pivot_wider(names_from=Model,values_from=Q_trend) %>% mutate(Q_display=sprintf('%.3f (%.3f)',AgeSex,AgeSexMotor)) %>% select(Marker,Cohort,Q_display) %>% pivot_wider(names_from=Cohort,values_from=Q_display) %>% arrange(match(Marker,MARKER_ORDER))
write_csv(wide,file.path(OUT,'TableS3_q_values.csv'))
write_csv(om,file.path(OUT,'Exploratory_Overall.csv')); write_csv(pw,file.path(OUT,'Exploratory_Pairwise.csv'))
# The following two files document the baseline results quoted in Results;
# they are local audit outputs, not additional manuscript tables or figures.
write_csv(filter(om,Cohort=='PPMI_BL_V02_Group'),file.path(OUT,'PPMI_Baseline_V02Groups_Overall.csv'))
write_csv(filter(pw,Cohort=='PPMI_BL_V02_Group'),file.path(OUT,'PPMI_Baseline_V02Groups_Pairwise.csv'))
# Optional comparison against the private archived workbook. No archived values are hard-coded into outputs.
ref <- Sys.getenv('PD_PAIN_TREND_REFERENCE',unset='')
if(nzchar(ref) && file.exists(ref)){
 old <- readxl::read_excel(ref,sheet='All_Trend') %>% filter(Sample=='Available',Cohort %in% names(cohorts)) %>% select(Cohort,Marker,Model,N,P_trend,Q_trend)
 qc <- full_join(st %>% select(Cohort,Marker,Model,N,P_trend,Q_trend),old,by=c('Cohort','Marker','Model'),suffix=c('_new','_old')) %>% mutate(Match= !is.na(N_new) & !is.na(N_old) & N_new==N_old & abs(P_trend_new-P_trend_old)<1e-6 & abs(Q_trend_new-Q_trend_old)<1e-6)
 write_csv(qc,file.path(OUT,'QC_against_original_trend.csv'))
 if(nrow(qc)!=40L || any(is.na(qc$Match) | !qc$Match)) warning('Trend results differ from archived workbook; inspect QC before publication.')
}
print(wide); message('Saved Table S3 and baseline audit results to ',OUT)
