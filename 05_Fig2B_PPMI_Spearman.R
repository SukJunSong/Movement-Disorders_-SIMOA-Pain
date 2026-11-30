# ============================================================
# PPMI 5-MARKER SPEARMAN CORRELATION HEATMAP
# V02 ALL PD (No + Low + High pain)
# THREE COHORTS
#
# Purpose:
#   Evaluate redundancy/correlation among the five biomarkers
#   before ROC model-comparison analyses.
#
# Cohorts:
#   1) PD cohort
#   2) De novo PD
#   3) De novo PD excluding analgesic users
#
# Analysis sample:
#   - V02 only
#   - PD only
#   - No pain + Low pain + High pain ALL INCLUDED
#   - all five markers present in the same participant
#
# IMPORTANT:
#   Run the successful 3x3 analysis first
#   in the SAME R session.
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_pkgs <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "openxlsx"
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
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
})

options(stringsAsFactors = FALSE)


# ============================================================
# 1. REQUIRED OBJECTS
# ============================================================

required_objects <- c(
  "cohort_ids",
  "make_analysis_data"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0L) {
  stop(
    paste0(
      "Run the successful 3x3 analysis first in the SAME R session. ",
      "Missing objects: ",
      paste(missing_objects, collapse = ", ")
    )
  )
}


# ============================================================
# 2. SETTINGS
# ============================================================

ROOT <- "D:/Song/PPMI_RNAseq_IR3_Analysis"

OUT_DIR <- file.path(
  ROOT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS",
  "Correlation_V02_ALL_PD"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = TRUE
)

if (!dir.exists(OUT_DIR)) {
  stop(
    "Could not create output directory:\n",
    OUT_DIR
  )
}


COHORTS <- c(
  "TOTAL",
  "PD_DRUG_NAIVE",
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED"
)

COHORT_LABELS <- c(
  "TOTAL" = "PD cohort",
  "PD_DRUG_NAIVE" = "De novo PD",
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED" =
    "De novo PD excluding analgesic users"
)

EXPECTED_COHORT_COUNTS <- c(
  "TOTAL" = 255L,
  "PD_DRUG_NAIVE" = 207L,
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED" = 164L
)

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

DISPLAY_MAP <- c(
  "NfL" = "NfL",
  "GFAP" = "GFAP",
  "UCHL1" = "UCHL1",
  "total_tau" = "total tau",
  "BDNF" = "BDNF"
)


# ============================================================
# 3. HARD COHORT QC
# ============================================================

for (cohort_name in COHORTS) {

  if (!cohort_name %in% names(cohort_ids)) {
    stop(
      "Missing cohort in cohort_ids: ",
      cohort_name
    )
  }

  observed_n <- length(
    unique(
      cohort_ids[[cohort_name]]
    )
  )

  expected_n <- unname(
    EXPECTED_COHORT_COUNTS[
      cohort_name
    ]
  )

  if (
    length(expected_n) != 1L ||
    is.na(expected_n) ||
    observed_n != expected_n
  ) {
    stop(
      paste0(
        "Cohort QC failed for ",
        cohort_name,
        ": observed ",
        observed_n,
        ", expected ",
        expected_n
      )
    )
  }
}


# ============================================================
# 4. BUILD V02 ALL-PD DATASET
# ============================================================

build_all_pd_dataset <- function(
    cohort_name
) {

  ids_now <- cohort_ids[[cohort_name]]

  x <- make_analysis_data(
    ids = ids_now,
    adjustment = "UPDRS3"
  ) %>%
    filter(
      as.character(Visit) == "V02",
      as.character(V02_Group) %in%
        c(
          "No pain",
          "Low pain",
          "High pain"
        ),
      as.character(Marker) %in%
        MARKERS_DISPLAY,
      is.finite(Log2TPM)
    )


  expr_long <- x %>%
    transmute(
      PATNO,

      Marker_clean = case_when(
        as.character(Marker) == "NfL" ~ "NfL",
        as.character(Marker) == "GFAP" ~ "GFAP",
        as.character(Marker) == "UCHL1" ~ "UCHL1",
        as.character(Marker) == "total tau" ~ "total_tau",
        as.character(Marker) == "BDNF" ~ "BDNF",
        TRUE ~ NA_character_
      ),

      Log2TPM
    ) %>%
    filter(
      !is.na(Marker_clean)
    ) %>%
    distinct()


  dup <- expr_long %>%
    count(
      PATNO,
      Marker_clean,
      name = "N"
    ) %>%
    filter(
      N > 1L
    )

  if (nrow(dup) > 0L) {
    stop(
      "Duplicate marker-expression rows in cohort: ",
      cohort_name
    )
  }


  wide <- expr_long %>%
    pivot_wider(
      names_from = Marker_clean,
      values_from = Log2TPM
    )


  missing_cols <- setdiff(
    MARKERS_MODEL,
    names(wide)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "Missing marker columns in cohort ",
      cohort_name,
      ": ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }


  wide %>%
    filter(
      if_all(
        all_of(MARKERS_MODEL),
        is.finite
      )
    ) %>%
    select(
      PATNO,
      all_of(MARKERS_MODEL)
    )
}


# ============================================================
# 5. MATRIX / PAIRWISE HELPERS
# ============================================================

matrix_to_long <- function(
    mat,
    cohort_name
) {

  as.data.frame(
    as.table(mat),
    stringsAsFactors = FALSE
  ) %>%
    as_tibble() %>%
    rename(
      Marker_1 = Var1,
      Marker_2 = Var2,
      Rho = Freq
    ) %>%
    mutate(
      Cohort = cohort_name
    )
}


pairwise_cor_table <- function(
    dd,
    cohort_name
) {

  pairs <- combn(
    MARKERS_MODEL,
    2,
    simplify = FALSE
  )

  out <- lapply(
    pairs,
    function(z) {

      ct <- suppressWarnings(
        cor.test(
          dd[[z[1]]],
          dd[[z[2]]],
          method = "spearman",
          exact = FALSE
        )
      )

      tibble(
        Cohort = cohort_name,
        Marker_1 = z[1],
        Marker_2 = z[2],
        N = nrow(dd),
        Spearman_rho = unname(ct$estimate),
        P = ct$p.value
      )
    }
  ) %>%
    bind_rows() %>%
    mutate(
      Q_BH_10pairs = p.adjust(
        P,
        method = "BH"
      )
    )

  out
}


# ============================================================
# 6. RUN THREE COHORTS
# ============================================================

matrix_list <- list()
pair_list <- list()
qc_list <- list()


for (cohort_name in COHORTS) {

  message(
    "Running V02 all-PD correlation: ",
    cohort_name
  )

  dd <- build_all_pd_dataset(
    cohort_name
  )


  qc_list[[cohort_name]] <- tibble(
    Cohort = cohort_name,
    Original_cohort_N = unname(
      EXPECTED_COHORT_COUNTS[
        cohort_name
      ]
    ),
    V02_all5_complete_N = nrow(dd)
  )


  marker_df <- dd %>%
    select(
      all_of(MARKERS_MODEL)
    )


  spearman_mat <- cor(
    marker_df,
    method = "spearman",
    use = "complete.obs"
  )


  matrix_list[[cohort_name]] <-
    matrix_to_long(
      spearman_mat,
      cohort_name = cohort_name
    )


  pair_list[[cohort_name]] <-
    pairwise_cor_table(
      dd = dd,
      cohort_name = cohort_name
    )
}


spearman_long <- bind_rows(
  matrix_list
)

spearman_pairs <- bind_rows(
  pair_list
)

cohort_qc <- bind_rows(
  qc_list
)


# ============================================================
# 6B. MERGE PAIRWISE P / BH-q INTO BOTH MATRIX DIRECTIONS
# ============================================================

pair_stats_both <- bind_rows(
  spearman_pairs %>%
    transmute(
      Cohort,
      Marker_1,
      Marker_2,
      Q_BH_10pairs
    ),
  spearman_pairs %>%
    transmute(
      Cohort,
      Marker_1_original = Marker_1,
      Marker_2_original = Marker_2,
      Q_BH_10pairs
    ) %>%
    transmute(
      Cohort,
      Marker_1 = Marker_2_original,
      Marker_2 = Marker_1_original,
      Q_BH_10pairs
    )
)

spearman_long <- spearman_long %>%
  left_join(
    pair_stats_both,
    by = c(
      "Cohort",
      "Marker_1",
      "Marker_2"
    )
  )


# ============================================================
# 7. PREPARE FULL 5x5 MATRIX
#    Upper triangle: Spearman rho
#    Lower triangle: BH-FDR q + significance stars
#    Diagonal: rho = 1.00
# ============================================================

marker_index <- setNames(
  seq_along(MARKERS_MODEL),
  MARKERS_MODEL
)

fmt_q <- function(x) {

  if (is.na(x)) {
    return("")
  }

  if (x < 0.001) {
    return(
      format(
        x,
        scientific = TRUE,
        digits = 2
      )
    )
  }

  sprintf(
    "%.3f",
    x
  )
}


sig_star <- function(x) {

  if (is.na(x)) {
    return("")
  }

  if (x < 0.001) {
    return("***")
  }

  if (x < 0.01) {
    return("**")
  }

  if (x < 0.05) {
    return("*")
  }

  ""
}

heatmap_df <- spearman_long %>%
  mutate(
    Row = unname(
      marker_index[
        as.character(Marker_1)
      ]
    ),

    Col = unname(
      marker_index[
        as.character(Marker_2)
      ]
    ),

    Cohort_display = factor(
      Cohort,
      levels = COHORTS,
      labels = unname(
        COHORT_LABELS[
          COHORTS
        ]
      )
    ),

    Cell_type = case_when(
      Row < Col ~ "upper_rho",
      Row > Col ~ "lower_pq",
      TRUE ~ "diagonal"
    ),

    Rho_label = case_when(
      Cell_type %in% c(
        "upper_rho",
        "diagonal"
      ) ~ paste0(
        "ρ=",
        sprintf(
          "%.2f",
          Rho
        )
      ),
      TRUE ~ ""
    ),

    Q_label = case_when(
      Cell_type == "lower_pq" ~ paste0(
        "q=",
        vapply(
          Q_BH_10pairs,
          fmt_q,
          character(1)
        )
      ),
      TRUE ~ ""
    ),

    Star_label = case_when(
      Cell_type == "lower_pq" ~ vapply(
        Q_BH_10pairs,
        sig_star,
        character(1)
      ),
      TRUE ~ ""
    )
  )


# ============================================================
# 8. PLOT
# ============================================================

p_corr <- ggplot(
  heatmap_df,
  aes(
    x = Col,
    y = 6 - Row
  )
) +

  geom_tile(
    data = heatmap_df %>%
      filter(
        Cell_type %in%
          c(
            "upper_rho",
            "diagonal"
          )
      ),
    aes(
      fill = Rho
    ),
    color = "white",
    linewidth = 0.8
  ) +

  geom_text(
    data = heatmap_df %>%
      filter(
        Cell_type %in%
          c(
            "upper_rho",
            "diagonal"
          )
      ),
    aes(
      label = Rho_label
    ),
    size = 3.8,
    fontface = "bold",
    color = "black"
  ) +

  facet_wrap(
    ~ Cohort_display,
    nrow = 1
  ) +

  scale_x_continuous(
    breaks = 1:5,
    labels = MARKERS_DISPLAY,
    expand = c(
      0,
      0
    )
  ) +

  scale_y_continuous(
    breaks = 1:5,
    labels = rev(
      MARKERS_DISPLAY
    ),
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_gradientn(
    colours = c(
      "#FFF7F3",
      "#FDBBA5",
      "#F26B4F",
      "#B2182B",
      "#67000D"
    ),
    values = scales::rescale(
      c(
        0.00,
        0.35,
        0.55,
        0.75,
        1.00
      )
    ),
    limits = c(
      0,
      1
    ),
    breaks = c(
      0,
      0.25,
      0.50,
      0.75,
      1.00
    ),
    name = expression(
      Spearman~rho
    )
  ) +

  coord_fixed(
    xlim = c(
      0.5,
      5.5
    ),
    ylim = c(
      0.5,
      5.5
    ),
    expand = FALSE
  ) +

  labs(
    x = NULL,
    y = NULL,
    title = "Five-marker correlation matrix"
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5,
      color = "black"
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 12,
      color = "black"
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 10,
      color = "black"
    ),

    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),

    axis.ticks = element_blank(),

    axis.line = element_blank(),

    legend.title = element_text(
      size = 11
    ),

    legend.text = element_text(
      size = 10
    ),

    panel.spacing = grid::unit(
      1.2,
      "lines"
    ),

    plot.margin = margin(
      10,
      12,
      10,
      10
    )
  )


ggsave(
  filename = file.path(
    OUT_DIR,
    "Spearman_Correlation_Heatmap_V02_ALL_PD_3Cohorts_RhoOnly_HighContrast.png"
  ),
  plot = p_corr,
  width = 12.5,
  height = 4.8,
  dpi = 600,
  bg = "white"
)


ggsave(
  filename = file.path(
    OUT_DIR,
    "Spearman_Correlation_Heatmap_V02_ALL_PD_3Cohorts_RhoOnly_HighContrast.pdf"
  ),
  plot = p_corr,
  width = 12.5,
  height = 4.8
)


# ============================================================
# 9. SAVE NUMERIC RESULTS
# ============================================================

openxlsx::write.xlsx(
  list(
    Cohort_QC = cohort_qc,
    Spearman_Matrix_Long = spearman_long,
    Spearman_Pairs = spearman_pairs
  ),
  file = file.path(
    OUT_DIR,
    "PPMI_5Marker_Spearman_Correlation_V02_ALL_PD.xlsx"
  ),
  overwrite = TRUE
)


cat(
  "\n============================================================\n",
  "V02 ALL-PD CORRELATION COMPLETE\n",
  "============================================================\n",
  "Included pain groups: No + Low + High\n",
  "No AUC matching / no High-vs-No restriction\n",
  "Correlation: Spearman rho\n",
  "Pairwise P adjustment: BH across 10 marker pairs within cohort\n",
  "Saved to:\n",
  OUT_DIR,
  "\n",
  sep = ""
)

print(
  cohort_qc
)
