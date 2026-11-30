# ============================================================
# PPMI 5-MARKER VIF — STANDALONE RAW SALMON VERSION
# V02 ALL PD COHORT: No pain + Low pain + High pain
#
# Reads V02 Salmon genes.sf files directly.
# No cached RDS and no pre-existing R objects are required.
# ============================================================


# ============================================================
# 0. Packages
# ============================================================

required_pkgs <- c(
  "dplyr",
  "tidyr",
  "readr",
  "readxl",
  "purrr",
  "stringr",
  "tibble",
  "ggplot2"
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
})

options(stringsAsFactors = FALSE)


# ============================================================
# 1. Paths
# ============================================================

ROOT <- "D:/Song/PPMI_RNAseq_IR3_Analysis"
PPMI_DIR <- file.path(ROOT, "PPMI")

OUT_DIR <- file.path(
  ROOT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS",
  "NfL_Focused_Addon",
  "VIF_V02_ALL_PD_RAW_SALMON"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(PPMI_DIR)) {
  stop("PPMI folder not found: ", PPMI_DIR)
}


# ============================================================
# 2. Settings
# ============================================================

MARKERS_DISPLAY <- c(
  "NfL",
  "GFAP",
  "UCHL1",
  "total tau",
  "BDNF"
)

MARKERS_MODEL <- c(
  "NfL",
  "GFAP",
  "UCHL1",
  "total_tau",
  "BDNF"
)

target_genes <- tibble(
  Marker = c(
    "NfL",
    "GFAP",
    "UCHL1",
    "total tau",
    "BDNF"
  ),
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


# ============================================================
# 3. Helpers
# ============================================================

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
    return(hit[1L])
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
    !is.na(m[1L, 2L]) &&
    nzchar(m[1L, 2L])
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
    !is.na(m2[1L, 2L]) &&
    nzchar(m2[1L, 2L])
  ) {
    return(
      m2[1L, 2L]
    )
  }

  NA_character_
}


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
    stop(
      label,
      " not found under:\n",
      ROOT
    )
  }

  hit_recursive[1L]
}


# ============================================================
# 4. Locate clinical files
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

cat(
  "\nMetadata file:\n",
  META_PATH,
  "\n\nPain file:\n",
  PAIN_PATH,
  "\n",
  sep = ""
)


# ============================================================
# 5. V02 PD clinical cohort
# ============================================================

meta_bl <- readxl::read_excel(
  META_PATH
)

required_meta <- c(
  "PATNO",
  "DIAGNOSIS",
  "CLINICAL_EVENT"
)

miss_meta <- setdiff(
  required_meta,
  names(meta_bl)
)

if (length(miss_meta) > 0L) {
  stop(
    "metaData BL.xlsx missing columns: ",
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
    Diagnosis = case_when(
      DIAGNOSIS == "PD" ~ "PD",
      DIAGNOSIS %in% c(
        "CONTROL",
        "HC",
        "HEALTHY CONTROL",
        "HEALTHY"
      ) ~ "HC",
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    PATNO,
    Diagnosis
  ) %>%
  distinct()

if (anyDuplicated(static_meta$PATNO)) {
  stop(
    "Duplicate PATNO in metaData BL.xlsx."
  )
}


pain_raw <- readxl::read_excel(
  PAIN_PATH
)

if (
  !all(
    c(
      "PATNO",
      "NP1PAIN"
    ) %in%
      names(pain_raw)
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

if (anyDuplicated(pain_v02$PATNO)) {
  stop(
    "Duplicate PATNO in painData V02.xlsx."
  )
}


pd_v02 <- static_meta %>%
  filter(
    Diagnosis == "PD"
  ) %>%
  inner_join(
    pain_v02,
    by = "PATNO"
  ) %>%
  distinct(
    PATNO,
    V02_Group
  )

cat(
  "\nV02 PD with valid pain group N = ",
  n_distinct(
    pd_v02$PATNO
  ),
  "\n",
  sep = ""
)

cat(
  "\nPain-group counts:\n"
)

print(
  pd_v02 %>%
    count(
      V02_Group
    )
)


# ============================================================
# 6. Read V02 Salmon genes.sf files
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

if (length(sf_paths) == 0L) {
  stop(
    "No .sf files found in: ",
    SF_DIR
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
    "Unable to extract PATNO from:\n",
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

if (anyDuplicated(sf_patnos)) {

  duplicated_ids <- unique(
    sf_patnos[
      duplicated(
        sf_patnos
      )
    ]
  )

  stop(
    "Multiple V02 .sf files for the same PATNO:\n",
    paste(
      duplicated_ids,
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
      pd_v02$PATNO
  )

cat(
  "\nV02 Salmon files matching PD pain cohort = ",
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

  required_sf_cols <- c(
    "Name",
    "TPM"
  )

  if (
    !all(
      required_sf_cols %in%
        names(z)
    )
  ) {
    stop(
      "Bad Salmon genes.sf file:\n",
      path,
      "\nRequired columns: ",
      paste(
        required_sf_cols,
        collapse = ", "
      )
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
        TPM + 1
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
    ) != 5L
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


# ============================================================
# 7. Wide 5-marker table
# ============================================================

vif_dat <- expression_v02 %>%
  mutate(
    Marker_model = recode(
      Marker,
      "NfL" = "NfL",
      "GFAP" = "GFAP",
      "UCHL1" = "UCHL1",
      "total tau" = "total_tau",
      "BDNF" = "BDNF"
    )
  ) %>%
  select(
    PATNO,
    Marker_model,
    Log2TPM
  ) %>%
  pivot_wider(
    names_from = Marker_model,
    values_from = Log2TPM
  ) %>%
  filter(
    if_all(
      all_of(
        MARKERS_MODEL
      ),
      is.finite
    )
  ) %>%
  inner_join(
    pd_v02,
    by = "PATNO"
  )

cat(
  "\nComplete five-marker VIF sample N = ",
  nrow(
    vif_dat
  ),
  "\n",
  sep = ""
)

cat(
  "\nFinal pain-group counts:\n"
)

print(
  vif_dat %>%
    count(
      V02_Group
    )
)


# ============================================================
# 8. VIF function
# ============================================================

vif_from_matrix <- function(X) {

  X <- as.matrix(
    X
  )

  storage.mode(
    X
  ) <- "double"

  if (
    is.null(
      colnames(
        X
      )
    ) ||
    ncol(
      X
    ) < 2L
  ) {
    stop(
      "Invalid VIF matrix."
    )
  }

  if (
    any(
      !is.finite(
        X
      )
    )
  ) {
    stop(
      "Non-finite value in VIF matrix."
    )
  }

  out <- vector(
    "list",
    ncol(
      X
    )
  )

  for (
    j in seq_len(
      ncol(
        X
      )
    )
  ) {

    y <- X[, j]

    X_other <- X[
      ,
      -j,
      drop = FALSE
    ]

    fit <- stats::lm.fit(
      x = cbind(
        Intercept = 1,
        X_other
      ),
      y = y
    )

    sse <- sum(
      fit$residuals^2
    )

    sst <- sum(
      (
        y -
          mean(
            y
          )
      )^2
    )

    if (
      !is.finite(
        sst
      ) ||
      sst <= 0
    ) {

      r2 <- 1
      vif_value <- Inf

    } else {

      r2 <- 1 -
        sse /
        sst

      r2 <- min(
        max(
          r2,
          0
        ),
        1
      )

      if (
        1 -
          r2 <=
          .Machine$double.eps
      ) {

        vif_value <- Inf

      } else {

        vif_value <- 1 /
          (
            1 -
              r2
          )
      }
    }

    out[[j]] <- tibble(
      Predictor = colnames(
        X
      )[j],
      R2_against_other_markers = r2,
      VIF = vif_value
    )
  }

  bind_rows(
    out
  )
}


# ============================================================
# 9. Calculate VIF
# ============================================================

marker_matrix <- vif_dat %>%
  select(
    all_of(
      MARKERS_MODEL
    )
  ) %>%
  as.matrix()

vif_result <- vif_from_matrix(
  marker_matrix
) %>%
  mutate(
    Predictor_display = recode(
      Predictor,
      "NfL" = "NfL",
      "GFAP" = "GFAP",
      "UCHL1" = "UCHL1",
      "total_tau" = "total tau",
      "BDNF" = "BDNF"
    ),
    VIF_category = case_when(
      !is.finite(VIF) ~ ">=10",
      VIF >= 10 ~ ">=10",
      VIF >= 5 ~ "5-<10",
      TRUE ~ "<5"
    ),
    Predictor_display = factor(
      Predictor_display,
      levels = MARKERS_DISPLAY
    )
  ) %>%
  arrange(
    Predictor_display
  )

cat(
  "\n================ VIF RESULT ================\n"
)

print(
  vif_result
)


# ============================================================
# 10. Save table
# ============================================================

readr::write_csv(
  vif_result,
  file.path(
    OUT_DIR,
    "PPMI_5Marker_VIF_V02_ALL_PD_RAW_SALMON.csv"
  ),
  na = ""
)


# ============================================================
# 11. Plot
# ============================================================

VIF_COLORS <- c(
  "<5" = "#777777",
  "5-<10" = "#F2B134",
  ">=10" = "#D73027"
)

finite_vif <- vif_result$VIF[
  is.finite(
    vif_result$VIF
  )
]

if (length(finite_vif) == 0L) {
  stop(
    "No finite VIF values."
  )
}

y_top <- max(
  12,
  max(
    finite_vif,
    na.rm = TRUE
  ) * 1.16
)

p_vif <- ggplot(
  vif_result,
  aes(
    x = Predictor_display,
    y = VIF,
    color = VIF_category
  )
) +
  geom_hline(
    yintercept = 5,
    linetype = "dashed",
    linewidth = 0.7,
    color = "#777777"
  ) +
  geom_hline(
    yintercept = 10,
    linetype = "dotted",
    linewidth = 0.7,
    color = "#777777"
  ) +
  geom_segment(
    aes(
      x = Predictor_display,
      xend = Predictor_display,
      y = 0,
      yend = VIF
    ),
    linewidth = 1.2,
    show.legend = FALSE
  ) +
  geom_point(
    size = 5
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f",
        VIF
      )
    ),
    vjust = -0.7,
    size = 5,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = VIF_COLORS,
    breaks = c(
      "<5",
      "5-<10",
      ">=10"
    )
  ) +
  coord_cartesian(
    ylim = c(
      0,
      y_top
    ),
    clip = "off"
  ) +
  labs(
    title = "PD cohort",
    x = NULL,
    y = "Variance inflation factor",
    color = NULL
  ) +
  theme_classic(
    base_size = 16
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 20
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold"
    ),
    axis.title.y = element_text(
      face = "bold"
    ),
    legend.position = "top"
  )

print(
  p_vif
)


# ============================================================
# 12. Save graph
# ============================================================

ggsave(
  filename = file.path(
    OUT_DIR,
    "PPMI_5Marker_VIF_V02_ALL_PD_RAW_SALMON.png"
  ),
  plot = p_vif,
  width = 7.5,
  height = 6.5,
  dpi = 400,
  bg = "white"
)

ggsave(
  filename = file.path(
    OUT_DIR,
    "PPMI_5Marker_VIF_V02_ALL_PD_RAW_SALMON.pdf"
  ),
  plot = p_vif,
  width = 7.5,
  height = 6.5,
  bg = "white"
)

cat(
  "\nSaved output folder:\n",
  OUT_DIR,
  "\n",
  sep = ""
)
