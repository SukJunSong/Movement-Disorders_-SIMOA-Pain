# FIGURE 2 ONLY — revised q-value / large text / distinct colors / publication group labels / angled x-axis version

# ============================================================
# PD PAIN PHENOTYPE ANALYSIS
# Broad + Refined, Overall + Sex-stratified
#
# INPUT:
#   E:/Song/SIMOA/SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx
#
# SHEETS:
#   Sheet1 : Age, Sex(0=Female,1=Male), Disease code, Disease duration, HY
#   symptom: MD_1.9, MD_Part III score, LAST exact NMSS27
#   log    : Log BDNF, Log GFAP, Log NfL, Log Tau, Log UCHL1
#   Infla  : NLR, MLR, PLR, NHR, MHR, SII, SIRI, AISI
#
# SAME PATIENT = SAME ROW ACROSS SHEETS
#
# BROAD:
#   log   : HC / NP_PD / P_PD
#   Infla : NP_PD / P_PD only (HC excluded)
#   HC    = Disease code == 2
#   NP_PD = Disease code == 1 & MD_1.9 == 0
#   P_PD  = Disease code == 1 & MD_1.9 >= 1
#
# REFINED (PD ONLY):
#   NP_PD  = MD_1.9 == 0 & NMSS27 == 0
#   NSP_PD = MD_1.9 >= 1 & NMSS27 == 0
#   PRP_PD = MD_1.9 >= 1 & NMSS27 > 0
#   Discordant MD_1.9==0 & NMSS27>0 excluded
#
# STRATA:
#   Overall
#   Male
#   Female
#
# MODELS - Overall:
#   Raw
#   Age_Sex
#   Age_Sex_Duration
#   Age_Sex_HY
#   Age_Sex_UPDRS3
#   Age_Sex_HY_Duration
#   Age_Sex_UPDRS3_Duration
#
# MODELS - Sex-stratified:
#   Raw
#   Age
#   Age_Duration
#   Age_HY
#   Age_UPDRS3
#   Age_HY_Duration
#   Age_UPDRS3_Duration
#
# RAW TESTS:
#   3-group omnibus = Kruskal-Wallis
#   pairwise = Wilcoxon rank-sum
#
# ADJUSTED TESTS:
#   omnibus group effect = nested linear-model F test
#   pairwise = emmeans contrasts from adjusted linear model
#
# FDR:
#   Omnibus BH within Analysis x Stratum x Model x Family
#   Pairwise BH within Analysis x Stratum x Model x Family x Contrast
#
# GRAPH:
#   Boxplot + individual points
#   Broad: HC white/black, NP blue, P salmon
#   Refined: NP black, NRP blue, PRP salmon
#
# OUTPUT:
#   E:/Song/SIMOA/Pain_Phenotype_Log_Infla_SexStratified.xlsx
#   E:/Song/SIMOA/Pain_Phenotype_Plots/
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "purrr",
  "stringr",
  "tibble",
  "ggplot2",
  "emmeans",
  "openxlsx"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(tibble)
library(ggplot2)
library(emmeans)
library(openxlsx)


# ============================================================
# 1. PATHS
# ============================================================

input_file <-
  "E:/Song/SIMOA/SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx"

output_file <-
  "E:/Song/SIMOA/Pain_Phenotype_Log_Infla_SexStratified.xlsx"

plot_root <-
  "E:/Song/SIMOA/Pain_Phenotype_Plots"

dir.create(
  plot_root,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop("INPUT FILE NOT FOUND: ", input_file)
}


# ============================================================
# 2. READ SHEETS
# ============================================================

sheet1 <- read_excel(
  input_file,
  sheet = "Sheet1"
)

symptom <- read_excel(
  input_file,
  sheet = "symptom"
)

log_df <- read_excel(
  input_file,
  sheet = "log"
)

infla <- read_excel(
  input_file,
  sheet = "Infla"
)


# ============================================================
# 3. ROW ALIGNMENT CHECK
# ============================================================

row_counts <- c(
  Sheet1 = nrow(sheet1),
  symptom = nrow(symptom),
  log = nrow(log_df),
  Infla = nrow(infla)
)

print(row_counts)

if (length(unique(row_counts)) != 1) {
  stop(
    paste0(
      "ROW COUNTS DIFFER ACROSS SHEETS:\n",
      paste(
        names(row_counts),
        row_counts,
        sep = " = ",
        collapse = "\n"
      )
    )
  )
}


# ============================================================
# 4. HELPERS
# ============================================================

to_num <- function(x) {

  if (is.numeric(x)) {
    return(as.numeric(x))
  }

  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace_all(x, ",", "")

  suppressWarnings(
    as.numeric(x)
  )
}


normalize_name <- function(x) {

  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace_all(x, "\\s+", " ")
  x <- str_to_lower(x)
  x <- str_replace_all(x, "\\.", "")

  x
}


find_col <- function(df, candidates) {

  raw_names <- names(df)
  norm_names <- normalize_name(raw_names)
  norm_candidates <- normalize_name(candidates)

  hit <- which(
    norm_names %in% norm_candidates
  )

  if (length(hit) == 0) {
    return(NA_character_)
  }

  raw_names[hit[1]]
}


mean_sd_string <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_character_)
  }

  paste0(
    sprintf("%.3f", mean(x)),
    " ± ",
    sprintf("%.3f", sd(x))
  )
}


p_to_star <- function(p) {

  if (is.na(p)) {
    return("")
  }

  if (p < 0.001) {
    return("***")
  }

  if (p < 0.01) {
    return("**")
  }

  if (p < 0.05) {
    return("*")
  }

  ""
}


safe_filename <- function(x) {

  x <- str_replace_all(
    x,
    "[^A-Za-z0-9_-]+",
    "_"
  )

  x <- str_replace_all(
    x,
    "_+",
    "_"
  )

  x
}


# ============================================================
# 5. REQUIRED CLINICAL COLUMNS
# ============================================================

age_col <- find_col(
  sheet1,
  "Age"
)

sex_col <- find_col(
  sheet1,
  "Sex"
)

disease_col <- find_col(
  sheet1,
  c(
    "Disease code",
    "Disease Code"
  )
)

duration_col <- find_col(
  sheet1,
  c(
    "Disease duration",
    "Disease Duration"
  )
)

hy_col <- find_col(
  sheet1,
  c(
    "HY",
    "H&Y"
  )
)

md19_col <- find_col(
  symptom,
  c(
    "MD_1.9",
    "MD 1.9"
  )
)

updrs3_col <- find_col(
  symptom,
  c(
    "MD_Part III score",
    "MD Part III score"
  )
)


required <- tibble(
  Variable = c(
    "Age",
    "Sex",
    "Disease code",
    "Disease duration",
    "HY",
    "MD_1.9",
    "MD_Part III score"
  ),
  Column = c(
    age_col,
    sex_col,
    disease_col,
    duration_col,
    hy_col,
    md19_col,
    updrs3_col
  )
)

print(required)

if (any(is.na(required$Column))) {

  stop(
    paste0(
      "MISSING REQUIRED COLUMN(S): ",
      paste(
        required$Variable[
          is.na(required$Column)
        ],
        collapse = ", "
      )
    )
  )
}


# ============================================================
# 6. LAST EXACT NMSS27
# ============================================================

nmss27_hits <- which(
  normalize_name(
    names(symptom)
  ) ==
    normalize_name(
      "NMSS27"
    )
)

if (length(nmss27_hits) == 0) {
  stop("Exact NMSS27 column not found in symptom sheet.")
}

nmss27_col <- names(symptom)[
  max(nmss27_hits)
]

cat(
  "Using NMSS27 column: ",
  nmss27_col,
  "\n",
  sep = ""
)


# ============================================================
# 7. OUTCOMES
# ============================================================

log_markers <- c(
  "Log BDNF",
  "Log GFAP",
  "Log NfL",
  "Log Tau",
  "Log UCHL1"
)

infla_markers <- c(
  "NLR",
  "MLR",
  "PLR",
  "NHR",
  "MHR",
  "SII",
  "SIRI",
  "AISI"
)


log_map <- tibble(
  Requested = log_markers,
  Actual = map_chr(
    log_markers,
    ~ find_col(
      log_df,
      .x
    )
  )
)

infla_map <- tibble(
  Requested = infla_markers,
  Actual = map_chr(
    infla_markers,
    ~ find_col(
      infla,
      .x
    )
  )
)


cat("\nLOG markers:\n")
print(log_map)

cat("\nInfla markers:\n")
print(infla_map)


if (any(is.na(log_map$Actual))) {
  stop(
    "Missing log marker(s): ",
    paste(
      log_map$Requested[
        is.na(log_map$Actual)
      ],
      collapse = ", "
    )
  )
}

if (any(is.na(infla_map$Actual))) {
  stop(
    "Missing Infla index/indices: ",
    paste(
      infla_map$Requested[
        is.na(infla_map$Actual)
      ],
      collapse = ", "
    )
  )
}


# ============================================================
# 8. BUILD MASTER
# ============================================================

master <- tibble(

  Row_ID =
    seq_len(
      nrow(sheet1)
    ),

  Age =
    to_num(
      sheet1[[age_col]]
    ),

  Sex =
    to_num(
      sheet1[[sex_col]]
    ),

  Disease_code =
    to_num(
      sheet1[[disease_col]]
    ),

  Duration =
    to_num(
      sheet1[[duration_col]]
    ),

  HY =
    to_num(
      sheet1[[hy_col]]
    ),

  UPDRS3 =
    to_num(
      symptom[[updrs3_col]]
    ),

  MD_1.9 =
    to_num(
      symptom[[md19_col]]
    ),

  NMSS27 =
    to_num(
      symptom[[nmss27_col]]
    )
)


for (i in seq_len(nrow(log_map))) {

  nm <- log_map$Requested[i]
  actual <- log_map$Actual[i]

  master[[nm]] <-
    to_num(
      log_df[[actual]]
    )
}


for (i in seq_len(nrow(infla_map))) {

  nm <- infla_map$Requested[i]
  actual <- infla_map$Actual[i]

  master[[nm]] <-
    to_num(
      infla[[actual]]
    )
}


# ============================================================
# 9. GROUPS
# ============================================================

master <- master %>%

  mutate(

    Sex_Label = case_when(
      Sex == 1 ~ "Male",
      Sex == 0 ~ "Female",
      TRUE ~ NA_character_
    ),

    Broad_Group = case_when(

      Disease_code == 2 ~
        "HC",

      Disease_code == 1 &
        MD_1.9 == 0 ~
        "NP_PD",

      Disease_code == 1 &
        MD_1.9 >= 1 ~
        "P_PD",

      TRUE ~
        NA_character_
    ),

    Refined_Group = case_when(

      Disease_code == 1 &
        MD_1.9 == 0 &
        NMSS27 == 0 ~
        "NP_PD",

      Disease_code == 1 &
        MD_1.9 >= 1 &
        NMSS27 == 0 ~
        "NSP_PD",

      Disease_code == 1 &
        MD_1.9 >= 1 &
        NMSS27 > 0 ~
        "PRP_PD",

      TRUE ~
        NA_character_
    ),

    Refined_Discordant =
      Disease_code == 1 &
      MD_1.9 == 0 &
      NMSS27 > 0
  )


master$Broad_Group <- factor(
  master$Broad_Group,
  levels = c(
    "HC",
    "NP_PD",
    "P_PD"
  )
)

master$Refined_Group <- factor(
  master$Refined_Group,
  levels = c(
    "NP_PD",
    "NSP_PD",
    "PRP_PD"
  )
)


# ============================================================
# 10. MODEL DEFINITIONS
# ============================================================

overall_models <- list(
  Age_Sex = c("Age", "Sex"),
  Age_Sex_Duration = c("Age", "Sex", "Duration"),
  Age_Sex_HY = c("Age", "Sex", "HY"),
  Age_Sex_UPDRS3 = c("Age", "Sex", "UPDRS3"),
  Age_Sex_HY_Duration = c("Age", "Sex", "HY", "Duration"),
  Age_Sex_UPDRS3_Duration = c("Age", "Sex", "UPDRS3", "Duration")
)

sex_models <- list(
  Age = c("Age"),
  Age_Duration = c("Age", "Duration"),
  Age_HY = c("Age", "HY"),
  Age_UPDRS3 = c("Age", "UPDRS3"),
  Age_HY_Duration = c("Age", "HY", "Duration"),
  Age_UPDRS3_Duration = c("Age", "UPDRS3", "Duration")
)


# ============================================================
# 11. RAW OMNIBUS
# ============================================================

safe_kruskal <- function(data, outcome, group_var) {

  dat <- data %>%

    transmute(
      Outcome = .data[[outcome]],
      Group = .data[[group_var]]
    ) %>%

    filter(
      is.finite(Outcome),
      !is.na(Group)
    )


  if (
    nrow(dat) < 3 ||
    n_distinct(dat$Group) < 2
  ) {
    return(NA_real_)
  }


  tryCatch(
    kruskal.test(
      Outcome ~ Group,
      data = dat
    )$p.value,
    error = function(e) NA_real_
  )
}


# ============================================================
# 12. RAW PAIRWISE
# ============================================================

safe_wilcox_pair <- function(
    data,
    outcome,
    group_var,
    g1,
    g2
) {

  dat <- data %>%

    filter(
      .data[[group_var]] %in% c(
        g1,
        g2
      )
    ) %>%

    transmute(
      Outcome = .data[[outcome]],
      Group = droplevels(
        .data[[group_var]]
      )
    ) %>%

    filter(
      is.finite(Outcome),
      !is.na(Group)
    )


  if (
    n_distinct(dat$Group) < 2 ||
    nrow(dat) < 3
  ) {
    return(NA_real_)
  }


  tryCatch(
    wilcox.test(
      Outcome ~ Group,
      data = dat,
      exact = FALSE
    )$p.value,
    error = function(e) NA_real_
  )
}


# ============================================================
# 13. ADJUSTED LM OMNIBUS
# ============================================================

safe_adjusted_lm <- function(
    data,
    outcome,
    group_var,
    covariates
) {

  dat <- data %>%

    transmute(
      Outcome = .data[[outcome]],
      Group = .data[[group_var]],
      across(
        all_of(covariates)
      )
    ) %>%

    filter(
      if_all(
        everything(),
        ~ !is.na(.x)
      ),
      is.finite(Outcome)
    )


  if (
    nrow(dat) < 5 ||
    n_distinct(dat$Group) < 2
  ) {

    return(
      list(
        n = nrow(dat),
        p = NA_real_,
        model = NULL
      )
    )
  }


  reduced_formula <- reformulate(
    termlabels = covariates,
    response = "Outcome"
  )

  full_formula <- reformulate(
    termlabels = c(
      "Group",
      covariates
    ),
    response = "Outcome"
  )


  reduced_model <- tryCatch(
    lm(
      reduced_formula,
      data = dat
    ),
    error = function(e) NULL
  )

  full_model <- tryCatch(
    lm(
      full_formula,
      data = dat
    ),
    error = function(e) NULL
  )


  if (
    is.null(reduced_model) ||
    is.null(full_model)
  ) {

    return(
      list(
        n = nrow(dat),
        p = NA_real_,
        model = NULL
      )
    )
  }


  comp <- tryCatch(
    anova(
      reduced_model,
      full_model
    ),
    error = function(e) NULL
  )


  if (
    is.null(comp) ||
    nrow(comp) < 2 ||
    !"Pr(>F)" %in% names(comp)
  ) {

    p_value <- NA_real_

  } else {

    p_value <- as.numeric(
      comp[["Pr(>F)"]][2]
    )
  }


  list(
    n = nrow(dat),
    p = p_value,
    model = full_model
  )
}


# ============================================================
# 14. ADJUSTED PAIRWISE VIA EMMEANS
# ============================================================

safe_emmeans_pairs <- function(
    model,
    group_levels
) {

  if (is.null(model)) {
    return(
      tibble(
        Contrast = character(),
        Estimate = numeric(),
        SE = numeric(),
        df = numeric(),
        t_ratio = numeric(),
        P = numeric()
      )
    )
  }


  emm <- tryCatch(
    emmeans(
      model,
      specs = "Group"
    ),
    error = function(e) NULL
  )


  if (is.null(emm)) {
    return(
      tibble(
        Contrast = character(),
        Estimate = numeric(),
        SE = numeric(),
        df = numeric(),
        t_ratio = numeric(),
        P = numeric()
      )
    )
  }


  prs <- tryCatch(
    as.data.frame(
      pairs(
        emm,
        adjust = "none"
      )
    ),
    error = function(e) NULL
  )


  if (is.null(prs)) {
    return(
      tibble(
        Contrast = character(),
        Estimate = numeric(),
        SE = numeric(),
        df = numeric(),
        t_ratio = numeric(),
        P = numeric()
      )
    )
  }


  tibble(
    Contrast = gsub(
      " - ",
      " vs ",
      prs$contrast,
      fixed = TRUE
    ),
    Estimate = prs$estimate,
    SE = prs$SE,
    df = prs$df,
    t_ratio = prs$t.ratio,
    P = prs$p.value
  )
}


# ============================================================
# 15. GROUP SUMMARY
# ============================================================

make_summary <- function(
    data,
    group_var,
    outcomes,
    family_name,
    analysis_name,
    stratum_name
) {

  group_levels <- levels(
    droplevels(
      data[[group_var]]
    )
  )


  map_dfr(

    outcomes,

    function(outcome) {

      map_dfr(

        group_levels,

        function(g) {

          x <- data %>%

            filter(
              .data[[group_var]] == g
            ) %>%

            pull(
              all_of(outcome)
            )

          x <- x[
            is.finite(x)
          ]


          tibble(
            Analysis = analysis_name,
            Stratum = stratum_name,
            Family = family_name,
            Variable = outcome,
            Group = g,
            N = length(x),
            Mean = ifelse(
              length(x) > 0,
              mean(x),
              NA_real_
            ),
            SD = ifelse(
              length(x) > 1,
              sd(x),
              NA_real_
            ),
            Mean_SD = mean_sd_string(x)
          )
        }
      )
    }
  )
}


# ============================================================
# 16. RUN ONE ANALYSIS/STRATUM/FAMILY
# ============================================================

run_analysis_block <- function(
    data,
    group_var,
    outcomes,
    family_name,
    analysis_name,
    stratum_name,
    model_list
) {

  data <- data %>%

    filter(
      !is.na(
        .data[[group_var]]
      )
    )


  group_levels <- levels(
    droplevels(
      data[[group_var]]
    )
  )


  # ----------------------------------------------------------
  # SUMMARY
  # ----------------------------------------------------------

  summary_result <- make_summary(
    data = data,
    group_var = group_var,
    outcomes = outcomes,
    family_name = family_name,
    analysis_name = analysis_name,
    stratum_name = stratum_name
  )


  # ----------------------------------------------------------
  # RAW OMNIBUS
  # ----------------------------------------------------------

  raw_omnibus <- map_dfr(

    outcomes,

    function(outcome) {

      tibble(
        Analysis = analysis_name,
        Stratum = stratum_name,
        Family = family_name,
        Model = "Raw",
        Variable = outcome,
        N = sum(
          is.finite(
            data[[outcome]]
          ) &
            !is.na(
              data[[group_var]]
            )
        ),
        P = safe_kruskal(
          data,
          outcome,
          group_var
        )
      )
    }
  ) %>%

    mutate(
      FDR_BH = p.adjust(
        P,
        method = "BH"
      )
    )


  # ----------------------------------------------------------
  # RAW PAIRWISE
  # ----------------------------------------------------------

  raw_contrasts <- combn(
    group_levels,
    2,
    simplify = FALSE
  )


  raw_pairwise <- map_dfr(

    raw_contrasts,

    function(pair) {

      g1 <- pair[1]
      g2 <- pair[2]

      map_dfr(

        outcomes,

        function(outcome) {

          x1 <- data %>%
            filter(
              .data[[group_var]] == g1
            ) %>%
            pull(
              all_of(outcome)
            )

          x2 <- data %>%
            filter(
              .data[[group_var]] == g2
            ) %>%
            pull(
              all_of(outcome)
            )

          x1 <- x1[
            is.finite(x1)
          ]

          x2 <- x2[
            is.finite(x2)
          ]


          direction <- case_when(
            length(x1) == 0 |
              length(x2) == 0 ~
              NA_character_,
            mean(x1) > mean(x2) ~
              paste0(
                g1,
                " > ",
                g2
              ),
            mean(x1) < mean(x2) ~
              paste0(
                g1,
                " < ",
                g2
              ),
            TRUE ~
              "Equal"
          )


          tibble(
            Analysis = analysis_name,
            Stratum = stratum_name,
            Family = family_name,
            Model = "Raw",
            Contrast = paste0(
              g1,
              " vs ",
              g2
            ),
            Variable = outcome,
            Estimate = NA_real_,
            SE = NA_real_,
            df = NA_real_,
            Statistic = NA_real_,
            Direction = direction,
            P = safe_wilcox_pair(
              data,
              outcome,
              group_var,
              g1,
              g2
            )
          )
        }
      )
    }
  ) %>%

    group_by(
      Analysis,
      Stratum,
      Family,
      Model,
      Contrast
    ) %>%

    mutate(
      FDR_BH = p.adjust(
        P,
        method = "BH"
      )
    ) %>%

    ungroup()


  # ----------------------------------------------------------
  # ADJUSTED
  # ----------------------------------------------------------

  adjusted_omnibus_list <- list()
  adjusted_pairwise_list <- list()


  for (model_name in names(model_list)) {

    covariates <- model_list[[model_name]]


    for (outcome in outcomes) {

      fit_result <- safe_adjusted_lm(
        data = data,
        outcome = outcome,
        group_var = group_var,
        covariates = covariates
      )


      adjusted_omnibus_list[[length(adjusted_omnibus_list) + 1]
      ] <- tibble(
        Analysis = analysis_name,
        Stratum = stratum_name,
        Family = family_name,
        Model = model_name,
        Variable = outcome,
        N = fit_result$n,
        P = fit_result$p
      )


      pair_result <- safe_emmeans_pairs(
        model = fit_result$model,
        group_levels = group_levels
      )


      if (nrow(pair_result) > 0) {

        pair_result <- pair_result %>%

          mutate(
            Analysis = analysis_name,
            Stratum = stratum_name,
            Family = family_name,
            Model = model_name,
            Variable = outcome,
            Direction = case_when(
              Estimate > 0 ~
                paste0(
                  sub(
                    " vs .*",
                    "",
                    Contrast
                  ),
                  " > ",
                  sub(
                    ".* vs ",
                    "",
                    Contrast
                  )
                ),
              Estimate < 0 ~
                paste0(
                  sub(
                    " vs .*",
                    "",
                    Contrast
                  ),
                  " < ",
                  sub(
                    ".* vs ",
                    "",
                    Contrast
                  )
                ),
              TRUE ~
                "Equal"
            )
          ) %>%

          rename(
            Statistic = t_ratio
          ) %>%

          select(
            Analysis,
            Stratum,
            Family,
            Model,
            Contrast,
            Variable,
            Estimate,
            SE,
            df,
            Statistic,
            Direction,
            P
          )


        adjusted_pairwise_list[[length(adjusted_pairwise_list) + 1]
        ] <- pair_result
      }
    }
  }


  adjusted_omnibus <- bind_rows(
    adjusted_omnibus_list
  ) %>%

    group_by(
      Analysis,
      Stratum,
      Family,
      Model
    ) %>%

    mutate(
      FDR_BH = p.adjust(
        P,
        method = "BH"
      )
    ) %>%

    ungroup()


  adjusted_pairwise <- bind_rows(
    adjusted_pairwise_list
  ) %>%

    group_by(
      Analysis,
      Stratum,
      Family,
      Model,
      Contrast
    ) %>%

    mutate(
      FDR_BH = p.adjust(
        P,
        method = "BH"
      )
    ) %>%

    ungroup()


  list(
    Summary = summary_result,
    Omnibus = bind_rows(
      raw_omnibus,
      adjusted_omnibus
    ),
    Pairwise = bind_rows(
      raw_pairwise,
      adjusted_pairwise
    )
  )
}


# ============================================================
# 17. ANALYSIS DEFINITIONS
# ============================================================

analysis_specs <- list(

  list(
    Analysis = "Broad",
    GroupVar = "Broad_Group",
    BaseData = master %>%
      filter(
        !is.na(Broad_Group)
      )
  ),

  list(
    Analysis = "Refined",
    GroupVar = "Refined_Group",
    BaseData = master %>%
      filter(
        Disease_code == 1,
        !is.na(Refined_Group)
      )
  )
)


strata_specs <- list(

  Overall = list(
    Filter = function(x) x,
    Models = overall_models
  ),

  Male = list(
    Filter = function(x) {
      x %>%
        filter(
          Sex == 1
        )
    },
    Models = sex_models
  ),

  Female = list(
    Filter = function(x) {
      x %>%
        filter(
          Sex == 0
        )
    },
    Models = sex_models
  )
)


family_specs <- list(
  log = log_markers,
  Infla = infla_markers
)


# ============================================================
# 18. RUN ALL ANALYSES
# ============================================================

all_summary <- list()
all_omnibus <- list()
all_pairwise <- list()


for (analysis_spec in analysis_specs) {

  analysis_name <- analysis_spec$Analysis
  group_var <- analysis_spec$GroupVar
  base_data <- analysis_spec$BaseData


  for (stratum_name in names(strata_specs)) {

    stratum_spec <- strata_specs[[stratum_name]]

    dat <- stratum_spec$Filter(
      base_data
    )

    model_list <- stratum_spec$Models


    for (family_name in names(family_specs)) {

      outcomes <- family_specs[[family_name]]


      analysis_dat <- dat

      # Broad Infla analysis excludes HC.
      # Broad log analysis still includes HC.
      if (
        analysis_name == "Broad" &&
        family_name == "Infla"
      ) {
        analysis_dat <- analysis_dat %>%
          filter(
            Broad_Group %in% c(
              "NP_PD",
              "P_PD"
            )
          )

        analysis_dat$Broad_Group <- droplevels(
          analysis_dat$Broad_Group
        )
      }

      result <- run_analysis_block(
        data = analysis_dat,
        group_var = group_var,
        outcomes = outcomes,
        family_name = family_name,
        analysis_name = analysis_name,
        stratum_name = stratum_name,
        model_list = model_list
      )


      all_summary[[length(all_summary) + 1]
      ] <- result$Summary


      all_omnibus[[length(all_omnibus) + 1]
      ] <- result$Omnibus


      all_pairwise[[length(all_pairwise) + 1]
      ] <- result$Pairwise
    }
  }
}


summary_table <- bind_rows(
  all_summary
)

omnibus_table <- bind_rows(
  all_omnibus
)

pairwise_table <- bind_rows(
  all_pairwise
)


# ============================================================
# 19. GROUP COUNTS
# ============================================================

group_counts <- bind_rows(

  master %>%
    filter(
      !is.na(Broad_Group)
    ) %>%
    count(
      Broad_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Broad",
      Stratum = "Overall",
      Group = as.character(
        Broad_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    ),

  master %>%
    filter(
      !is.na(Broad_Group),
      Sex == 1
    ) %>%
    count(
      Broad_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Broad",
      Stratum = "Male",
      Group = as.character(
        Broad_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    ),

  master %>%
    filter(
      !is.na(Broad_Group),
      Sex == 0
    ) %>%
    count(
      Broad_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Broad",
      Stratum = "Female",
      Group = as.character(
        Broad_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    ),

  master %>%
    filter(
      Disease_code == 1,
      !is.na(Refined_Group)
    ) %>%
    count(
      Refined_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Refined",
      Stratum = "Overall",
      Group = as.character(
        Refined_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    ),

  master %>%
    filter(
      Disease_code == 1,
      !is.na(Refined_Group),
      Sex == 1
    ) %>%
    count(
      Refined_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Refined",
      Stratum = "Male",
      Group = as.character(
        Refined_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    ),

  master %>%
    filter(
      Disease_code == 1,
      !is.na(Refined_Group),
      Sex == 0
    ) %>%
    count(
      Refined_Group,
      name = "N"
    ) %>%
    mutate(
      Analysis = "Refined",
      Stratum = "Female",
      Group = as.character(
        Refined_Group
      )
    ) %>%
    select(
      Analysis,
      Stratum,
      Group,
      N
    )
)


# ============================================================
# 20. PRIMARY-MODEL PAIRWISE FOR GRAPH ANNOTATION
#
# Overall:
#   Age_Sex
#
# Male/Female:
#   Age
#
# Only FDR < .05 gets star.
# ============================================================

graph_pairwise <- pairwise_table %>%

  filter(
    (
      Stratum == "Overall" &
        Model == "Age_Sex"
    ) |
      (
        Stratum %in% c(
          "Male",
          "Female"
        ) &
          Model == "Age"
      )
  ) %>%

  mutate(
    Star = map_chr(
      FDR_BH,
      p_to_star
    ),
    Q_label = case_when(
      is.na(FDR_BH) ~ NA_character_,
      FDR_BH < 0.001 ~ "q < 0.001",
      TRUE ~ paste0("q = ", sprintf("%.3f", FDR_BH))
    )
  ) %>%

  filter(
    !is.na(FDR_BH),
    FDR_BH < 0.05
  )


# ============================================================
# 21. COLORS
# ============================================================

broad_fill <- c(
  HC = "white",
  NP_PD = "#648FFF",
  P_PD = "#FA8072"
)

broad_outline <- c(
  HC = "black",
  NP_PD = "#648FFF",
  P_PD = "#FA8072"
)


# Figure 2 colors — clearly separated phenotypes
refined_fill <- c(
  NP_PD  = "#648FFF",   # blue
  NSP_PD = "#F2B134",   # golden orange
  PRP_PD = "#D94F4F"    # darker red
)

refined_outline <- c(
  NP_PD  = "#648FFF",
  NSP_PD = "#C98A00",
  PRP_PD = "#B52E31"
)


# ============================================================
# 22. PLOT FUNCTION
# Title: outcome only for Overall; outcome + sex for Male/Female
# Significant pairwise results: hooked bracket + star
# ============================================================

make_plot <- function(
    data,
    group_var,
    outcome,
    analysis_name,
    stratum_name,
    family_name
) {

  dat <- data %>%

    transmute(
      Group = .data[[group_var]],
      Value = .data[[outcome]]
    ) %>%

    filter(
      !is.na(Group),
      is.finite(Value)
    )


  if (
    nrow(dat) == 0 ||
    n_distinct(dat$Group) < 2
  ) {
    return(NULL)
  }


  if (analysis_name == "Broad") {

    fill_values <- broad_fill
    outline_values <- broad_outline

  } else {

    fill_values <- refined_fill
    outline_values <- refined_outline
  }


  p <- ggplot(
    dat,
    aes(
      x = Group,
      y = Value,
      fill = Group,
      colour = Group
    )
  ) +

    geom_boxplot(
      width = 0.58,
      outlier.shape = NA,
      alpha = 0.30,
      linewidth = 1.05
    ) +

    geom_jitter(
      width = 0.12,
      size = 2.8,
      alpha = 0.78
    ) +

    scale_fill_manual(
      values = fill_values,
      drop = FALSE
    ) +

    scale_colour_manual(
      values = outline_values,
      drop = FALSE
    ) +

    scale_x_discrete(
      labels = c(
        "NP_PD" = "No-pain group",
        "NSP_PD" = "Nonspecific pain group",
        "PRP_PD" = "PD-related pain group"
      )
    ) +

    labs(
      title = if (
        stratum_name == "Overall"
      ) {
        outcome
      } else {
        paste(
          outcome,
          stratum_name
        )
      },
      x = NULL,
      y = outcome
    ) +

    theme_classic(
      base_size = 18
    ) +

    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 21
      ),
      axis.text.x = element_text(
        angle = 30,
        hjust = 1,
        vjust = 1,
        face = "bold",
        size = 16
      ),
      axis.text.y = element_text(
        size = 15
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 17
      ),
      axis.line = element_line(linewidth = 0.9),
      axis.ticks = element_line(linewidth = 0.8),
      plot.margin = margin(18, 14, 10, 10)
    )


  # ----------------------------------------------------------
  # Significant pairwise annotation
  # ----------------------------------------------------------

  sig <- graph_pairwise %>%

    filter(
      Analysis == analysis_name,
      Stratum == stratum_name,
      Family == family_name,
      Variable == outcome
    )


  if (nrow(sig) > 0) {

    group_levels <- levels(
      droplevels(
        dat$Group
      )
    )


    y_max <- max(
      dat$Value,
      na.rm = TRUE
    )

    y_min <- min(
      dat$Value,
      na.rm = TRUE
    )

    y_range <- y_max - y_min

    if (
      !is.finite(y_range) ||
      y_range == 0
    ) {
      y_range <- max(
        abs(y_max),
        1
      )
    }


    for (i in seq_len(nrow(sig))) {

      contrast_parts <- str_split(
        sig$Contrast[i],
        " vs ",
        simplify = TRUE
      )

      if (ncol(contrast_parts) != 2) {
        next
      }

      g1 <- contrast_parts[1, 1]
      g2 <- contrast_parts[1, 2]

      x1 <- match(
        g1,
        group_levels
      )

      x2 <- match(
        g2,
        group_levels
      )

      if (
        is.na(x1) ||
        is.na(x2)
      ) {
        next
      }


      ypos <- y_max +
        y_range * (
          0.14 +
            0.30 * (
              i - 1
            )
        )


      bracket_drop <- y_range * 0.035

      x_mid <- mean(c(x1, x2))

      p <- p +

        annotate(
          "segment",
          x = x1,
          xend = x2,
          y = ypos,
          yend = ypos,
          linewidth = 0.9
        ) +

        annotate(
          "segment",
          x = x1,
          xend = x1,
          y = ypos,
          yend = ypos - bracket_drop,
          linewidth = 0.9
        ) +

        annotate(
          "segment",
          x = x2,
          xend = x2,
          y = ypos,
          yend = ypos - bracket_drop,
          linewidth = 0.9
        ) +

        # Adjusted pairwise BH-FDR q-value
        annotate(
          "text",
          x = x_mid,
          y = ypos + y_range * 0.045,
          label = sig$Q_label[i],
          size = 5.8,
          fontface = "bold",
          vjust = 0
        ) +

        # Larger significance star
        annotate(
          "text",
          x = x_mid,
          y = ypos + y_range * 0.105,
          label = sig$Star[i],
          size = 8.5,
          fontface = "bold",
          vjust = 0
        )
    }


    p <- p +

      expand_limits(
        y = y_max +
          y_range * (
            0.32 +
              0.13 *
                nrow(sig)
          )
      )
  }


  p
}


# ============================================================
# 23. SAVE FIGURE 2 PANELS ONLY
# Refined / Overall / Log biomarkers
# NP-PD vs NSP-PD vs PRP-PD
# ============================================================

fig2_dir <- "E:/Song/SIMOA/Figure2_revised_qvalue"
dir.create(fig2_dir, recursive = TRUE, showWarnings = FALSE)

fig2_outcomes <- c(
  "Log NfL",
  "Log GFAP",
  "Log UCHL1",
  "Log Tau",
  "Log BDNF"
)

fig2_data <- strata_specs[["Overall"]]$Filter(
  analysis_specs[[2]]$BaseData
)

for (outcome in fig2_outcomes) {

  p <- make_plot(
    data = fig2_data,
    group_var = "Refined_Group",
    outcome = outcome,
    analysis_name = "Refined",
    stratum_name = "Overall",
    family_name = "log"
  )

  if (is.null(p)) next

  ggsave(
    filename = file.path(
      fig2_dir,
      paste0(safe_filename(outcome), ".png")
    ),
    plot = p,
    width = 7.2,
    height = 6.0,
    dpi = 600
  )
}

cat("\nFIGURE 2 revised panels saved to:\n", fig2_dir, "\n")

# ============================================================
# 24. SIGNAL TABLES
# ============================================================

omnibus_signals <- omnibus_table %>%

  filter(
    (!is.na(P) & P < 0.05) |
      (!is.na(FDR_BH) & FDR_BH < 0.05)
  ) %>%

  arrange(
    Analysis,
    Stratum,
    Family,
    Model,
    FDR_BH,
    P
  )


pairwise_signals <- pairwise_table %>%

  filter(
    (!is.na(P) & P < 0.05) |
      (!is.na(FDR_BH) & FDR_BH < 0.05)
  ) %>%

  arrange(
    Analysis,
    Stratum,
    Family,
    Model,
    Contrast,
    FDR_BH,
    P
  )


# ============================================================
# 25. EXPORT EXCEL
# ============================================================

wb_out <- createWorkbook()


header_style <- createStyle(
  fontColour = "#FFFFFF",
  fgFill = "#4F81BD",
  textDecoration = "bold",
  halign = "center",
  valign = "center"
)


sig_style <- createStyle(
  fgFill = "#FFF2CC",
  textDecoration = "bold"
)


# README
addWorksheet(
  wb_out,
  "README"
)

readme <- tibble(
  Item = c(
    "Broad groups",
    "Refined groups",
    "Broad strata",
    "Refined strata",
    "log outcomes",
    "Infla outcomes",
    "Overall models",
    "Sex-stratified models",
    "Raw omnibus",
    "Raw pairwise",
    "Adjusted omnibus",
    "Adjusted pairwise",
    "Omnibus FDR",
    "Pairwise FDR",
    "Graph significance",
    "Sex source",
    "NMSS27 source"
  ),
  Description = c(
    "log: HC / NP_PD / P_PD; Infla: NP_PD / P_PD (HC excluded)",
    "NP_PD / NSP_PD / PRP_PD; HC excluded",
    "Overall / Male / Female",
    "Overall / Male / Female",
    paste(
      log_markers,
      collapse = ", "
    ),
    paste(
      infla_markers,
      collapse = ", "
    ),
    paste(
      names(overall_models),
      collapse = ", "
    ),
    paste(
      names(sex_models),
      collapse = ", "
    ),
    "Kruskal-Wallis",
    "Wilcoxon rank-sum",
    "Nested linear-model F test",
    "emmeans pairwise contrasts",
    "BH within Analysis x Stratum x Model x Family",
    "BH within Analysis x Stratum x Model x Family x Contrast",
    "Primary model FDR<0.05 only: Overall=Age_Sex; Male/Female=Age",
    "Sheet1 Sex: 0=Female, 1=Male",
    paste0(
      "Last exact NMSS27 column: ",
      nmss27_col
    )
  )
)

writeData(
  wb_out,
  "README",
  readme,
  headerStyle = header_style
)


result_sheets <- list(
  Group_Counts = group_counts,
  Group_Summary = summary_table,
  Omnibus_All = omnibus_table,
  Pairwise_All = pairwise_table,
  Omnibus_Signals = omnibus_signals,
  Pairwise_Signals = pairwise_signals
)


for (sheet_name in names(result_sheets)) {

  addWorksheet(
    wb_out,
    sheet_name
  )

  df_out <- result_sheets[[sheet_name]]

  writeData(
    wb_out,
    sheet_name,
    df_out,
    headerStyle = header_style,
    withFilter = TRUE
  )

  freezePane(
    wb_out,
    sheet_name,
    firstRow = TRUE
  )

  setColWidths(
    wb_out,
    sheet_name,
    cols = seq_len(
      max(
        1,
        ncol(df_out)
      )
    ),
    widths = "auto"
  )


  fdr_cols <- grep(
    "FDR",
    names(df_out),
    ignore.case = TRUE
  )

  if (
    length(fdr_cols) > 0 &&
    nrow(df_out) > 0
  ) {

    for (col_idx in fdr_cols) {

      conditionalFormatting(
        wb_out,
        sheet = sheet_name,
        cols = col_idx,
        rows = 2:(nrow(df_out) + 1),
        rule = "<0.05",
        style = sig_style,
        type = "expression"
      )
    }
  }
}


saveWorkbook(
  wb_out,
  output_file,
  overwrite = TRUE
)


# ============================================================
# 26. FINAL PRINT
# ============================================================

cat(
  "\n========================================\n",
  "ANALYSIS COMPLETE\n",
  "========================================\n",
  "Excel:\n",
  output_file,
  "\n\nPlots:\n",
  plot_root,
  "\n\n",
  sep = ""
)


cat(
  "========== GROUP COUNTS ==========\n"
)

print(
  group_counts
)


cat(
  "\n========== FDR-SIGNIFICANT OMNIBUS ==========\n"
)

print(
  omnibus_table %>%
    filter(
      !is.na(FDR_BH),
      FDR_BH < 0.05
    )
)


cat(
  "\n========== FDR-SIGNIFICANT PAIRWISE ==========\n"
)

print(
  pairwise_table %>%
    filter(
      !is.na(FDR_BH),
      FDR_BH < 0.05
    )
)

