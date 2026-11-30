# ============================================================
# PPMI 5-MARKER ROC CURVES
# V02 HIGH PAIN vs NO PAIN / UPDRS3 ADJUSTED
# THREE SEPARATE COHORT FIGURES
#
# ROC models:
#   Covariates = Age + Sex + NP3TOT
#   NfL        = Age + Sex + NP3TOT + NfL
#   GFAP       = Age + Sex + NP3TOT + GFAP
#   UCHL1      = Age + Sex + NP3TOT + UCHL1
#   total tau  = Age + Sex + NP3TOT + total tau
#   BDNF       = Age + Sex + NP3TOT + BDNF
#
# Method:
#   repeated stratified 5-fold CV x 100
#   subject-level averaged out-of-fold predictions
#   AUC by rank/Mann-Whitney formulation
#   95% CI by stratified bootstrap (2000)
#
# No pROC package required.
#
# IMPORTANT:
#   Run 01_PPMI_5Marker_3Cohorts_3Adjustments.R first
#   in the SAME R session.
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_pkgs <- c(
  "dplyr",
  "tidyr",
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
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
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
      "Run 01_PPMI_5Marker_3Cohorts_3Adjustments.R first ",
      "in the SAME R session. Missing objects: ",
      paste(missing_objects, collapse = ", ")
    )
  )
}


# ============================================================
# 2. SETTINGS / PATHS
# ============================================================

ROOT <- "D:/Song/PPMI_RNAseq_IR3_Analysis"

ANALYSIS_DIR <- file.path(
  ROOT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS"
)

OUT_DIR <- file.path(
  ANALYSIS_DIR,
  "ROC_IndividualMarkers_UPDRS3_3Separate"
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

FILE_LABELS <- c(
  "TOTAL" = "PD_cohort",
  "PD_DRUG_NAIVE" = "De_novo_PD",
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED" =
    "De_novo_PD_analgesic_excluded"
)

MARKERS_DISPLAY <- c(
  "NfL",
  "GFAP",
  "UCHL1",
  "total tau",
  "BDNF"
)

N_REPEATS <- 100L
K_FOLDS <- 5L
BASE_SEED <- 20261127L
ROC_BOOTSTRAP_N <- 2000L

MODEL_COLORS <- c(
  "Covariates" = "#999999",
  "NfL" = "#648FFF",
  "GFAP" = "#E9963A",
  "UCHL1" = "#785EF0",
  "total tau" = "#DC267F",
  "BDNF" = "#3A923A"
)


# ============================================================
# 3. AUC / ROC HELPERS
# ============================================================

auc_rank <- function(
    y,
    score
) {

  ok <- !is.na(y) & is.finite(score)

  y <- y[ok]
  score <- score[ok]

  if (length(unique(y)) != 2L) {
    return(NA_real_)
  }

  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)

  if (n1 < 2L || n0 < 2L) {
    return(NA_real_)
  }

  r <- rank(
    score,
    ties.method = "average"
  )

  (
    sum(r[y == 1L]) -
      n1 * (n1 + 1L) / 2
  ) / (n1 * n0)
}


roc_coordinates <- function(
    y,
    score
) {

  ok <- !is.na(y) & is.finite(score)

  y <- y[ok]
  score <- score[ok]

  ord <- order(
    score,
    decreasing = TRUE
  )

  y_ord <- y[ord]

  positives <- sum(y_ord == 1L)
  negatives <- sum(y_ord == 0L)

  if (
    positives == 0L ||
    negatives == 0L
  ) {
    return(
      tibble(
        FPR = NA_real_,
        TPR = NA_real_
      )
    )
  }

  tp <- cumsum(y_ord == 1L)
  fp <- cumsum(y_ord == 0L)

  tibble(
    FPR = c(
      0,
      fp / negatives,
      1
    ),
    TPR = c(
      0,
      tp / positives,
      1
    )
  ) %>%
    distinct(
      FPR,
      TPR,
      .keep_all = TRUE
    )
}


bootstrap_auc_ci <- function(
    y,
    score,
    B = 2000L,
    seed = 20261127L
) {

  ok <- !is.na(y) & is.finite(score)

  y <- y[ok]
  score <- score[ok]

  idx0 <- which(y == 0L)
  idx1 <- which(y == 1L)

  if (
    length(idx0) < 2L ||
    length(idx1) < 2L
  ) {
    return(
      c(
        low = NA_real_,
        high = NA_real_
      )
    )
  }

  set.seed(seed)

  boot_auc <- rep(
    NA_real_,
    B
  )

  for (b in seq_len(B)) {

    sample_idx <- c(
      sample(
        idx0,
        length(idx0),
        replace = TRUE
      ),
      sample(
        idx1,
        length(idx1),
        replace = TRUE
      )
    )

    boot_auc[b] <- auc_rank(
      y[sample_idx],
      score[sample_idx]
    )
  }

  c(
    low = as.numeric(
      quantile(
        boot_auc,
        0.025,
        na.rm = TRUE,
        names = FALSE,
        type = 8
      )
    ),
    high = as.numeric(
      quantile(
        boot_auc,
        0.975,
        na.rm = TRUE,
        names = FALSE,
        type = 8
      )
    )
  )
}


make_stratified_folds <- function(
    y,
    k,
    seed
) {

  set.seed(seed)

  folds <- rep(
    NA_integer_,
    length(y)
  )

  for (cl in sort(unique(y))) {

    idx <- which(y == cl)

    idx <- sample(
      idx,
      length(idx),
      replace = FALSE
    )

    folds[idx] <- rep(
      seq_len(k),
      length.out = length(idx)
    )
  }

  if (anyNA(folds)) {
    stop(
      "Fold assignment contains NA."
    )
  }

  folds
}


# ============================================================
# 4. BUILD V02 ROC DATASET
# ============================================================

build_roc_dataset <- function(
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
          "High pain"
        ),
      is.finite(Age),
      !is.na(Sex),
      is.finite(NP3TOT),
      as.character(Marker) %in%
        MARKERS_DISPLAY,
      is.finite(Log2TPM)
    )


  md <- x %>%
    select(
      PATNO,
      V02_Group,
      Age,
      Sex,
      NP3TOT
    ) %>%
    distinct()

  if (anyDuplicated(md$PATNO)) {
    stop(
      "Duplicate subject-level covariates: ",
      cohort_name
    )
  }


  expr <- x %>%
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


  dup <- expr %>%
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
      "Duplicate marker expression: ",
      cohort_name
    )
  }


  wide <- expr %>%
    pivot_wider(
      names_from = Marker_clean,
      values_from = Log2TPM
    )


  required_cols <- c(
    "NfL",
    "GFAP",
    "UCHL1",
    "total_tau",
    "BDNF"
  )

  missing_cols <- setdiff(
    required_cols,
    names(wide)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "Missing marker columns: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }


  dd <- md %>%
    inner_join(
      wide,
      by = "PATNO"
    ) %>%
    filter(
      if_all(
        all_of(required_cols),
        is.finite
      )
    ) %>%
    mutate(
      Outcome = as.integer(
        as.character(V02_Group) ==
          "High pain"
      ),

      Sex = factor(
        Sex
      )
    )


  if (
    min(table(dd$Outcome)) <
      K_FOLDS
  ) {
    stop(
      "Not enough subjects per class for 5-fold CV: ",
      cohort_name
    )
  }

  dd
}


# ============================================================
# 5. TRAINING-ONLY MARKER STANDARDIZATION
# ============================================================

scale_markers <- function(
    train,
    test
) {

  raw_names <- c(
    "NfL",
    "GFAP",
    "UCHL1",
    "total_tau",
    "BDNF"
  )

  z_names <- c(
    "Z_NfL",
    "Z_GFAP",
    "Z_UCHL1",
    "Z_total_tau",
    "Z_BDNF"
  )

  for (i in seq_along(raw_names)) {

    raw_name <- raw_names[i]
    z_name <- z_names[i]

    mu <- mean(
      train[[raw_name]],
      na.rm = TRUE
    )

    ss <- sd(
      train[[raw_name]],
      na.rm = TRUE
    )

    if (
      !is.finite(ss) ||
      ss <= 0
    ) {
      stop(
        "Invalid training SD for marker: ",
        raw_name
      )
    }

    train[[z_name]] <-
      (train[[raw_name]] - mu) / ss

    test[[z_name]] <-
      (test[[raw_name]] - mu) / ss
  }

  list(
    train = train,
    test = test
  )
}


safe_predict <- function(
    fit,
    newdata
) {

  if (is.null(fit)) {
    return(
      rep(
        NA_real_,
        nrow(newdata)
      )
    )
  }

  tryCatch(
    as.numeric(
      predict(
        fit,
        newdata = newdata,
        type = "response"
      )
    ),
    error = function(e) {
      rep(
        NA_real_,
        nrow(newdata)
      )
    }
  )
}


# ============================================================
# 6. REPEATED OOF PREDICTIONS
# ============================================================

run_oof_predictions <- function(
    cohort_name
) {

  dd <- build_roc_dataset(
    cohort_name
  )

  model_names <- c(
    "Covariates",
    "NfL",
    "GFAP",
    "UCHL1",
    "total tau",
    "BDNF"
  )

  pred_sum <- matrix(
    0,
    nrow = nrow(dd),
    ncol = length(model_names),
    dimnames = list(
      NULL,
      model_names
    )
  )

  pred_count <- matrix(
    0L,
    nrow = nrow(dd),
    ncol = length(model_names),
    dimnames = list(
      NULL,
      model_names
    )
  )


  for (
    repeat_now in seq_len(N_REPEATS)
  ) {

    message(
      "ROC OOF | ",
      cohort_name,
      " | repeat ",
      repeat_now,
      "/",
      N_REPEATS
    )

    folds <- make_stratified_folds(
      y = dd$Outcome,
      k = K_FOLDS,
      seed = BASE_SEED +
        repeat_now
    )

    for (
      fold_now in seq_len(K_FOLDS)
    ) {

      train_idx <- which(
        folds != fold_now
      )

      test_idx <- which(
        folds == fold_now
      )

      train <- dd[
        train_idx,
        ,
        drop = FALSE
      ]

      test <- dd[
        test_idx,
        ,
        drop = FALSE
      ]

      scaled <- scale_markers(
        train,
        test
      )

      tr <- scaled$train
      te <- scaled$test


      fits <- list(

        "Covariates" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        ),

        "NfL" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT +
                Z_NfL,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        ),

        "GFAP" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT +
                Z_GFAP,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        ),

        "UCHL1" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT +
                Z_UCHL1,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        ),

        "total tau" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT +
                Z_total_tau,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        ),

        "BDNF" = tryCatch(
          suppressWarnings(
            glm(
              Outcome ~
                Age +
                Sex +
                NP3TOT +
                Z_BDNF,
              data = tr,
              family = binomial()
            )
          ),
          error = function(e) NULL
        )
      )


      for (
        model_now in model_names
      ) {

        pred_now <- safe_predict(
          fits[[model_now]],
          te
        )

        valid_now <- is.finite(
          pred_now
        )

        valid_idx <- test_idx[
          valid_now
        ]

        pred_sum[
          valid_idx,
          model_now
        ] <-
          pred_sum[
            valid_idx,
            model_now
          ] +
          pred_now[
            valid_now
          ]

        pred_count[
          valid_idx,
          model_now
        ] <-
          pred_count[
            valid_idx,
            model_now
          ] +
          1L
      }
    }
  }


  pred_avg <- pred_sum /
    pred_count

  pred_avg[
    pred_count == 0L
  ] <- NA_real_


  oof <- tibble(
    PATNO = dd$PATNO,
    Outcome = dd$Outcome
  )

  for (
    model_now in model_names
  ) {
    oof[[model_now]] <-
      pred_avg[
        ,
        model_now
      ]
  }


  list(
    data = dd,
    oof = oof
  )
}


# ============================================================
# 7. RUN THREE COHORTS
# ============================================================

roc_results <- lapply(
  COHORTS,
  run_oof_predictions
)

names(roc_results) <- COHORTS


# ============================================================
# 8. CREATE CURVES + AUC 95% CI
# ============================================================

MODEL_NAMES <- c(
  "Covariates",
  "NfL",
  "GFAP",
  "UCHL1",
  "total tau",
  "BDNF"
)

roc_curve_rows <- list()
roc_summary_rows <- list()

curve_index <- 1L
summary_index <- 1L


for (cohort_now in COHORTS) {

  oof <- roc_results[[cohort_now]]$oof

  for (model_now in MODEL_NAMES) {

    score_now <- oof[[model_now]]

    auc_now <- auc_rank(
      oof$Outcome,
      score_now
    )

    ci_now <- bootstrap_auc_ci(
      y = oof$Outcome,
      score = score_now,
      B = ROC_BOOTSTRAP_N,
      seed = BASE_SEED +
        summary_index
    )

    roc_curve_rows[[curve_index]] <-
      roc_coordinates(
        y = oof$Outcome,
        score = score_now
      ) %>%
      mutate(
        Cohort = cohort_now,
        Model = model_now
      )

    roc_summary_rows[[summary_index]] <-
      tibble(
        Cohort = cohort_now,
        Model = model_now,

        N = sum(
          !is.na(oof$Outcome) &
            is.finite(score_now)
        ),

        AUC = auc_now,

        CI95_low =
          unname(
            ci_now["low"]
          ),

        CI95_high =
          unname(
            ci_now["high"]
          )
      )

    curve_index <- curve_index + 1L
    summary_index <- summary_index + 1L
  }
}


roc_curves <- bind_rows(
  roc_curve_rows
)

roc_summary <- bind_rows(
  roc_summary_rows
)


write.csv(
  roc_summary,
  file.path(
    OUT_DIR,
    "ROC_AUC_Bootstrap95CI_Summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 9. PLOT THREE SEPARATE FIGURES
# ============================================================

make_roc_plot <- function(
    cohort_code
) {

  d_curve <- roc_curves %>%
    filter(
      Cohort == cohort_code
    ) %>%
    mutate(
      Model = factor(
        Model,
        levels = MODEL_NAMES
      )
    )


  d_sum <- roc_summary %>%
    filter(
      Cohort == cohort_code
    ) %>%
    mutate(
      Model = factor(
        Model,
        levels = MODEL_NAMES
      ),

      Label = paste0(
        Model,
        ": AUC ",
        sprintf(
          "%.2f",
          AUC
        ),
        " (",
        sprintf(
          "%.2f",
          CI95_low
        ),
        "-",
        sprintf(
          "%.2f",
          CI95_high
        ),
        ")"
      )
    ) %>%
    arrange(
      Model
    )


  label_text <- paste(
    d_sum$Label,
    collapse = "\n"
  )


  cohort_title <- unname(
    COHORT_LABELS[
      cohort_code
    ]
  )


  p <- ggplot(
    d_curve,
    aes(
      x = FPR,
      y = TPR,
      color = Model
    )
  ) +

    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = 2,
      color = "#B0B0B0",
      linewidth = 0.65
    ) +

    geom_path(
      linewidth = 1.0
    ) +

    annotate(
      "text",
      x = 0.97,
      y = 0.03,
      label = label_text,
      hjust = 1,
      vjust = 0,
      size = 3.2,
      lineheight = 1.05,
      color = "black"
    ) +

    scale_color_manual(
      values = MODEL_COLORS
    ) +

    coord_equal(
      xlim = c(
        0,
        1
      ),
      ylim = c(
        0,
        1
      ),
      expand = FALSE
    ) +

    labs(
      title = cohort_title,
      subtitle = NULL,
      x = "1 - Specificity",
      y = "Sensitivity",
      color = NULL
    ) +

    theme_classic(
      base_size = 13
    ) +

    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        hjust = 0.5,
        color = "black"
      ),

      plot.subtitle = element_blank(),

      axis.title = element_text(
        face = "bold",
        size = 13,
        color = "black"
      ),

      axis.text = element_text(
        size = 11,
        color = "black"
      ),

      legend.position = "top",

      legend.direction = "horizontal",

      legend.text = element_text(
        size = 10
      ),

      legend.key.width =
        grid::unit(
          1.3,
          "lines"
        ),

      plot.margin = margin(
        t = 10,
        r = 12,
        b = 10,
        l = 10
      )
    )


  file_stub <- unname(
    FILE_LABELS[
      cohort_code
    ]
  )


  ggsave(
    filename = file.path(
      OUT_DIR,
      paste0(
        file_stub,
        "_ROC_IndividualMarkers_UPDRS3.png"
      )
    ),
    plot = p,
    width = 7.0,
    height = 6.2,
    dpi = 600,
    bg = "white"
  )


  ggsave(
    filename = file.path(
      OUT_DIR,
      paste0(
        file_stub,
        "_ROC_IndividualMarkers_UPDRS3.pdf"
      )
    ),
    plot = p,
    width = 7.0,
    height = 6.2
  )


  invisible(
    p
  )
}


for (cohort_now in COHORTS) {

  make_roc_plot(
    cohort_code = cohort_now
  )
}


cat(
  "\n============================================================\n",
  "ROC FIGURES COMPLETE\n",
  "============================================================\n",
  "Outcome: High pain vs No pain at V02\n",
  "Adjustment: Age + Sex + MDS-UPDRS Part III\n",
  "CV: repeated stratified 5-fold x 100\n",
  "AUC CI: stratified bootstrap x 2000\n",
  "Three separate cohort figures saved to:\n",
  OUT_DIR,
  "\n",
  sep = ""
)
