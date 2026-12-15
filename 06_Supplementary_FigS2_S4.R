# Supplementary Figures S2-S4 — standalone, manuscript cohorts
# Original PPMI input and merge logic retained verbatim (except output path).
# Hallym input and grouping from Fig2_SIMOA_NoPain_Nonspecific_PDRelated_Angled.R.
# No Olink, no medication subsets, no patient-level exports.
packages <- c("dplyr","tidyr","readr","readxl","purrr","stringr","tibble","ggplot2","emmeans")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(packages, library, character.only=TRUE)))
options(stringsAsFactors=FALSE)
MARKER_ORDER <- c("NfL","GFAP","UCHL1","total tau","BDNF")
SONG_ROOTS <- "E:/Song"
OUT <- "E:/Song/PPMI_RNAseq_IR3_Analysis/PPMI_5Marker_3COHORTS_3ADJUSTMENTS/Supplementary_S2_S4_Revision"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(OUT)) stop("Cannot create output folder: ", OUT)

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
  labels <- if(ppmi) c("bolditalic(NEFL)~bold('(NfL)')","bolditalic(GFAP)","bolditalic(UCHL1)","bolditalic(MAPT)~bold('(total tau)')","bolditalic(BDNF)") else MARKER_ORDER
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
    Q_label=paste0(if_else(Q<.05,"bolditalic(q)","italic(q)"),
      "~'",if_else(Q<.001,"< 0.001",paste0("= ",formatC(Q,format="f",digits=3))),
      if_else(Stars=="","",paste0(" ",Stars)),"'"),
    Q_face=if_else(Q<.05,"bold","plain"))
  stopifnot(!anyNA(dd$Y))
  # Per-marker x ranges; put q labels in a separate right-side space.
  dd <- dd %>% group_by(Panel) %>% mutate(Xmin=min(c(Lower,0)),Xmax=max(c(Upper,0)),Span=max(Xmax-Xmin,1e-8),Qx=Xmax+.08*Span,Right=Xmax+.75*Span) %>% ungroup()
  ggplot(dd,aes(x=Beta,y=Y,color=Model,shape=Model))+
    geom_vline(xintercept=0,linetype="dashed",color="grey55",linewidth=.45)+
    geom_segment(aes(x=Lower,xend=Upper,yend=Y),linewidth=.7)+geom_point(size=2.6)+
    geom_text(aes(x=Qx,label=Q_label,fontface=Q_face),hjust=0,size=3.5,color="black",show.legend=FALSE,parse=TRUE)+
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



# Manuscript numbering (December revision).
results <- list()
results$S2 <- tryCatch(run_cohort(function() load_hallym(broad=TRUE),c("HC","PD without pain","PD with pain"),"S2_Hallym_Conventional",c(37,63,71)),error=function(e) conditionMessage(e))
results$S3 <- tryCatch(run_cohort(load_hallym,c("No pain","Nonspecific pain","Probable PD-related pain"),"S3_Hallym_Refined",c(42,24,27)),error=function(e) conditionMessage(e))
results$S4 <- tryCatch(run_cohort(load_ppmi,c("No pain","Slight pain","Mild-to-severe pain"),"S4_PPMI_V02",c(116,101,38),TRUE),error=function(e) conditionMessage(e))
cat("\n========== FINAL REPORT ==========\n")
for(nm in names(results)) {
  cat("\n",nm,"\n")
  r <- results[[nm]]
  if(is.character(r)) {cat("ERROR: ",r,"\n");next}
  print(as.data.frame(r$res$pair),row.names=FALSE)
  print(as.data.frame(r$res$counts),row.names=FALSE)
}
cat("\nOUTPUT: ",OUT,"\n",sep="")
if(any(vapply(results,is.character,logical(1)))) warning("One or more figures failed; see FINAL REPORT. Missing motor scores were not imputed.")
