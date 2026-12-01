# ============================================================
# PPMI 5-MARKER LONGITUDINAL LINE PLOTS
# UPDATED MEDICATION COHORTS
# LAYOUT FIXED TO THE PREVIOUSLY REQUESTED STYLE
#
# IMPORTANT LAYOUT REQUIREMENTS
#   - 5-marker panel order:
#       NfL -> GFAP -> UCHL1 -> total tau -> BDNF
#     (No distinct p-tau transcript exists in this RNA-seq set.)
#
#   - x-axis labels:
#       Baseline -> 6 months
#
#   - 6 months is shifted to the far right.
#
#   - Significant BL->V02 q-values are printed immediately
#     to the RIGHT of the 6-month point.
#
#   - Significance text is BLACK.
#
#   - NO cohort subtitle.
#   - NO n labels.
#   - NO overall q.
#   - NO visit x group q printed on the plot.
#
#   - Plot values:
#       observed mean + 95% CI among paired BL/V02 subjects
#
#   - Statistics:
#       BASE:
#         Log2TPM ~ Visit * V02_Group + Age + Sex + (1|PATNO)
#
#       UPDRS3:
#         Log2TPM ~ Visit * V02_Group + Age + Sex + NP3TOT +
#                   (1|PATNO)
#
#   - Within-group BL->V02:
#       emmeans revpairwise, then BH across 3 pain groups
#       within each marker/cohort/adjustment.
#
# COHORTS
#   TOTAL                               N = 255
#   PD_DRUG_NAIVE                       N = 207
#   PD_DRUG_NAIVE_PAINMED_EXCLUDED      N = 164
#
# Run AFTER the successful 3-cohort analysis in the SAME R session.
# Reuses:
#   cohort_ids
#   make_analysis_data
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_pkgs <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "lme4",
  "lmerTest",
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
    "\nInstall with:\ninstall.packages(c(",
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
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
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
      "Run the successful 3-cohort analysis first in the SAME R session. ",
      "Missing objects: ",
      paste(missing_objects, collapse = ", ")
    )
  )
}


# ============================================================
# 2. COHORT QC
# ============================================================

EXPECTED_N <- c(
  TOTAL = 255L,
  PD_DRUG_NAIVE = 207L,
  PD_DRUG_NAIVE_PAINMED_EXCLUDED = 164L
)

for (cohort_name in names(EXPECTED_N)) {

  observed_n <- length(
    unique(
      cohort_ids[[cohort_name]]
    )
  )

  expected_n <- unname(
    EXPECTED_N[cohort_name]
  )

  if (observed_n != expected_n) {
    stop(
      "Cohort QC failed for ",
      cohort_name,
      ": observed ",
      observed_n,
      ", expected ",
      expected_n
    )
  }
}

cat("\nCohort QC passed: 255 / 207 / 164\n")


# ============================================================
# 3. SETTINGS
# ============================================================

ROOT <- "D:/Song/PPMI_RNAseq_IR3_Analysis"

OUT_ROOT <- file.path(
  ROOT,
  "PPMI_5Marker_3COHORTS_3ADJUSTMENTS",
  "Longitudinal_Linear_UPDATED_MED_LAYOUT_FIXED"
)

dir.create(
  OUT_ROOT,
  recursive = TRUE,
  showWarnings = FALSE
)

COHORTS <- c(
  "TOTAL",
  "PD_DRUG_NAIVE",
  "PD_DRUG_NAIVE_PAINMED_EXCLUDED"
)

ADJUSTMENTS <- c(
  "BASE",
  "UPDRS3"
)

# Previous requested longitudinal order.
LONGITUDINAL_MARKER_ORDER <- c(
  "NfL",
  "GFAP",
  "UCHL1",
  "total tau",
  "BDNF"
)

GROUP_ORDER <- c(
  "No pain",
  "Low pain",
  "High pain"
)

VISITS <- c(
  "BL",
  "V02"
)


# ============================================================
# 4. COLORS
# ============================================================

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
# 5. HELPERS
# ============================================================

format_q <- function(q) {

  if (is.na(q)) {
    return("")
  }

  if (q <= 0.001) {
    return("< 0.001")
  }

  sprintf(
    "%.3f",
    q
  )
}


sig_star <- function(q) {

  dplyr::case_when(
    is.na(q) ~ "",
    q < 0.001 ~ "***",
    q < 0.01 ~ "**",
    q < 0.05 ~ "*",
    TRUE ~ ""
  )
}


# ============================================================
# 6. FIT ONE MARKER
# ============================================================

fit_one_marker <- function(
    cohort_name,
    adjustment,
    marker_name
) {

  ids_now <- cohort_ids[[cohort_name]]

  d0 <- make_analysis_data(
    ids = ids_now,
    adjustment = adjustment
  ) %>%
    filter(
      as.character(Marker) == marker_name,
      as.character(Visit) %in% VISITS,
      as.character(V02_Group) %in% GROUP_ORDER,
      is.finite(Log2TPM),
      is.finite(Age),
      !is.na(Sex)
    )


  if (adjustment == "UPDRS3") {
    d0 <- d0 %>%
      filter(
        is.finite(NP3TOT)
      )
  }


  paired_ids <- d0 %>%
    distinct(
      PATNO,
      Visit
    ) %>%
    count(
      PATNO,
      name = "N_visit"
    ) %>%
    filter(
      N_visit == 2L
    ) %>%
    pull(
      PATNO
    )


  d <- d0 %>%
    filter(
      PATNO %in% paired_ids
    ) %>%
    mutate(
      Visit = factor(
        as.character(Visit),
        levels = VISITS
      ),

      V02_Group = factor(
        as.character(V02_Group),
        levels = GROUP_ORDER
      ),

      Sex = factor(
        Sex
      )
    ) %>%
    droplevels()


  if (
    nrow(d) < 12L ||
    n_distinct(d$PATNO) < 6L ||
    n_distinct(d$V02_Group) < 2L
  ) {
    return(NULL)
  }


  if (adjustment == "BASE") {

    fit <- lmerTest::lmer(
      Log2TPM ~
        Visit * V02_Group +
        Age +
        Sex +
        (1 | PATNO),
      data = d,
      REML = FALSE
    )

  } else if (adjustment == "UPDRS3") {

    fit <- lmerTest::lmer(
      Log2TPM ~
        Visit * V02_Group +
        Age +
        Sex +
        NP3TOT +
        (1 | PATNO),
      data = d,
      REML = FALSE
    )

  } else {

    stop(
      "Unknown adjustment: ",
      adjustment
    )
  }


  # ----------------------------------------------------------
  # Within-group BL vs V02
  # ----------------------------------------------------------

  emm_within <- emmeans::emmeans(
    fit,
    ~ Visit | V02_Group
  )


  within <- as.data.frame(
    summary(
      emmeans::contrast(
        emm_within,
        method = "revpairwise",
        adjust = "none"
      ),
      infer = TRUE
    )
  ) %>%
    transmute(
      Cohort = cohort_name,
      Adjustment = adjustment,
      Marker = marker_name,
      V02_Group = as.character(V02_Group),
      Estimate = estimate,
      SE = SE,
      df = df,
      t = t.ratio,
      P = p.value
    ) %>%
    mutate(
      Q_BH_within_marker = p.adjust(
        P,
        method = "BH"
      ),

      Star = sig_star(
        Q_BH_within_marker
      )
    )


  # ----------------------------------------------------------
  # Visit x group interaction
  # Saved only, not printed on plot.
  # ----------------------------------------------------------

  aov_tab <- as.data.frame(
    anova(
      fit
    )
  )


  idx <- grep(
    "^Visit:V02_Group$|^V02_Group:Visit$",
    rownames(
      aov_tab
    )
  )


  p_interaction <- if (
    length(idx) >= 1L
  ) {
    aov_tab[
      idx[1L],
      "Pr(>F)"
    ]
  } else {
    NA_real_
  }


  interaction <- tibble(
    Cohort = cohort_name,
    Adjustment = adjustment,
    Marker = marker_name,
    N_subjects = n_distinct(d$PATNO),
    P_interaction = p_interaction
  )


  # ----------------------------------------------------------
  # Observed mean + 95% CI for the figure.
  # Paired subjects only.
  # ----------------------------------------------------------

  observed <- d %>%
    group_by(
      Marker,
      V02_Group,
      Visit
    ) %>%
    summarise(
      N = n_distinct(PATNO),

      Mean = mean(
        Log2TPM,
        na.rm = TRUE
      ),

      SD = sd(
        Log2TPM,
        na.rm = TRUE
      ),

      SE = SD /
        sqrt(N),

      CI95 = qt(
        0.975,
        df = pmax(
          N - 1L,
          1L
        )
      ) *
        SE,

      Lower = Mean -
        CI95,

      Upper = Mean +
        CI95,

      .groups = "drop"
    ) %>%
    mutate(
      Cohort = cohort_name,
      Adjustment = adjustment,
      .before = 1
    )


  list(
    within = within,
    interaction = interaction,
    observed = observed
  )
}


# ============================================================
# 7. RUN ALL MODELS
# ============================================================

within_list <- list()
interaction_list <- list()
observed_list <- list()

k <- 1L

for (adjustment_now in ADJUSTMENTS) {

  for (cohort_now in COHORTS) {

    message(
      "\n",
      adjustment_now,
      " | ",
      cohort_now
    )


    for (marker_now in LONGITUDINAL_MARKER_ORDER) {

      message(
        "  ",
        marker_now
      )


      res <- fit_one_marker(
        cohort_name = cohort_now,
        adjustment = adjustment_now,
        marker_name = marker_now
      )


      if (is.null(res)) {
        next
      }


      within_list[[k]] <- res$within
      interaction_list[[k]] <- res$interaction
      observed_list[[k]] <- res$observed

      k <- k + 1L
    }
  }
}


within_all <- bind_rows(
  within_list
)

interaction_all <- bind_rows(
  interaction_list
) %>%
  group_by(
    Cohort,
    Adjustment
  ) %>%
  mutate(
    Q_BH_5markers = p.adjust(
      P_interaction,
      method = "BH"
    )
  ) %>%
  ungroup()


observed_all <- bind_rows(
  observed_list
)


# ============================================================
# 8. SAVE STATISTICS
# ============================================================

write.csv(
  within_all,
  file.path(
    OUT_ROOT,
    "Longitudinal_BL_V02_within_group_contrasts.csv"
  ),
  row.names = FALSE
)


write.csv(
  interaction_all,
  file.path(
    OUT_ROOT,
    "Longitudinal_Visit_by_Group_interaction.csv"
  ),
  row.names = FALSE
)


write.csv(
  observed_all,
  file.path(
    OUT_ROOT,
    "Longitudinal_observed_mean_95CI.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 9. BUILD ONE 1 x 5 PANEL
# ============================================================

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
      scales = "free_y"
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


  out_dir <- file.path(
    OUT_ROOT,
    adjustment,
    cohort_name
  )

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )


  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "NfL_GFAP_UCHL1_totalTau_BDNF_BL_V02_LAYOUT_v6_",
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
        "NfL_GFAP_UCHL1_totalTau_BDNF_BL_V02_LAYOUT_v6_",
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


# ============================================================
# 10. MAKE ALL 6 PANELS
# ============================================================

for (adjustment_now in ADJUSTMENTS) {

  for (cohort_now in COHORTS) {

    make_panel(
      cohort_name = cohort_now,
      adjustment = adjustment_now
    )
  }
}


# ============================================================
# 11. FINISH
# ============================================================

cat(
  "\n============================================================\n",
  "LONGITUDINAL PANELS COMPLETE\n",
  "============================================================\n",
  "Order: NfL -> GFAP -> UCHL1 -> total tau -> BDNF\n",
  "X-axis: Baseline -> 6 months\n",
  "6 months fixed at the far-right x-axis boundary\n",
  "Significance: black text immediately to the right of 6-month point, unclipped\n",
  "BASE = Age + Sex\n",
  "UPDRS3 = Age + Sex + NP3TOT\n",
  "Cohorts = 255 / 207 / 164\n",
  "Output:\n",
  OUT_ROOT,
  "\n",
  sep = ""
)
