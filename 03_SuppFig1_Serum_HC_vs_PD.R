# ============================================================
# Supplementary Figure 1B: HC vs PD serum biomarkers
# Large / extra-tall / pastel version
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# -----------------------------
# 1. Input file
# -----------------------------
# Change this path if needed.
file_path <- "SIMOA_aligned_filled_indices_checked.xlsx"

# log_ordered contains the log10-transformed biomarker values.
dat <- read_excel(file_path, sheet = "log_ordered")

# Disease code: 1 = PD, 2 = HC
plot_dat <- dat %>%
  filter(`Disease code` %in% c(1, 2, "1", "2")) %>%
  mutate(
    Group = case_when(
      as.character(`Disease code`) == "2" ~ "HC",
      as.character(`Disease code`) == "1" ~ "PD",
      TRUE ~ NA_character_
    ),
    Group = factor(Group, levels = c("HC", "PD"))
  )

# -----------------------------
# 2. Biomarker settings
# -----------------------------
biomarkers <- c("Log NfL", "Log GFAP", "Log UCHL1", "Log Tau", "Log BDNF")

panel_titles <- c(
  "Log NfL"   = "NfL",
  "Log GFAP"  = "GFAP",
  "Log UCHL1" = "UCHL1",
  "Log Tau"   = "total tau",
  "Log BDNF"  = "BDNF"
)

y_titles <- c(
  "Log NfL"   = "Log NfL",
  "Log GFAP"  = "Log GFAP",
  "Log UCHL1" = "Log UCHL1",
  "Log Tau"   = "Log total tau",
  "Log BDNF"  = "Log BDNF"
)

# Age- and sex-adjusted BH-FDR q-values from Supplementary Table/Figure
q_values <- c(
  "Log NfL"   = 0.017,
  "Log GFAP"  = 0.004,
  "Log UCHL1" = 0.068,
  "Log Tau"   = 0.500,
  "Log BDNF"  = 0.064
)

# Pastel palette
fill_cols <- c(
  "HC" = "#E8E8E8",
  "PD" = "#F39A8E"
)

point_cols <- c(
  "HC" = "#7F7F7F",
  "PD" = "#D96459"
)

# -----------------------------
# 3. Plot function
# -----------------------------
make_panel <- function(var) {

  d <- plot_dat %>%
    select(Group, all_of(var)) %>%
    rename(value = all_of(var)) %>%
    filter(!is.na(Group), !is.na(value))

  y_min <- min(d$value, na.rm = TRUE)
  y_max <- max(d$value, na.rm = TRUE)
  y_rng <- y_max - y_min

  # Avoid zero range edge case
  if (!is.finite(y_rng) || y_rng == 0) y_rng <- 1

  qv <- q_values[[var]]
  is_sig <- !is.na(qv) && qv < 0.05

  # Extra headroom for bracket/q/star
  top_expand <- if (is_sig) 0.36 else 0.15

  p <- ggplot(d, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(
      width = 0.56,
      outlier.shape = NA,
      linewidth = 1.35,
      alpha = 0.78
    ) +
    geom_jitter(
      aes(color = Group),
      width = 0.13,
      height = 0,
      size = 3.7,
      alpha = 0.88,
      show.legend = FALSE
    ) +
    scale_fill_manual(values = fill_cols, guide = "none") +
    scale_color_manual(values = point_cols, guide = "none") +
    scale_y_continuous(
      expand = expansion(mult = c(0.06, top_expand))
    ) +
    labs(
      title = panel_titles[[var]],
      x = NULL,
      y = y_titles[[var]]
    ) +
    theme_classic(base_size = 27) +
    theme(
      plot.title = element_text(
        size = 35,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 16)
      ),
      axis.title.y = element_text(
        size = 29,
        face = "bold",
        margin = margin(r = 13)
      ),
      axis.text.y = element_text(
        size = 25,
        color = "black"
      ),
      axis.text.x = element_text(
        size = 28,
        face = "bold",
        color = "black",
        angle = 0,
        hjust = 0.5,
        margin = margin(t = 10)
      ),
      axis.line = element_line(linewidth = 1.3, color = "black"),
      axis.ticks = element_line(linewidth = 1.15, color = "black"),
      axis.ticks.length = unit(0.22, "cm"),
      plot.margin = margin(t = 18, r = 16, b = 18, l = 16)
    )

  # Show bracket only for FDR-significant comparisons
  if (is_sig) {
    bracket_y <- y_max + 0.115 * y_rng
    tick_h    <- 0.035 * y_rng
    q_y       <- bracket_y + 0.060 * y_rng
    star_y    <- bracket_y + 0.135 * y_rng  # star slightly higher

    q_lab <- paste0("italic(q) == ", formatC(qv, format = "f", digits = 3))

    p <- p +
      annotate("segment", x = 1, xend = 2,
               y = bracket_y, yend = bracket_y,
               linewidth = 1.35) +
      annotate("segment", x = 1, xend = 1,
               y = bracket_y, yend = bracket_y - tick_h,
               linewidth = 1.35) +
      annotate("segment", x = 2, xend = 2,
               y = bracket_y, yend = bracket_y - tick_h,
               linewidth = 1.35) +
      annotate(
        "text", x = 1.5, y = q_y,
        label = q_lab,
        parse = TRUE,
        size = 10.4,
        fontface = "plain"
      ) +
      annotate(
        "text", x = 1.5, y = star_y,
        label = "*",
        size = 15.5,
        fontface = "bold"
      )
  }

  p
}

# -----------------------------
# 4. Build 5-panel figure
# -----------------------------
plot_list <- lapply(biomarkers, make_panel)

final_plot <- wrap_plots(plot_list, nrow = 1) +
  plot_layout(widths = rep(1, 5))

print(final_plot)

# -----------------------------
# 5. Export
# -----------------------------
# Extra-tall so text remains large after insertion into Word.
ggsave(
  "Supplementary_Figure1B_HC_vs_PD_Pastel_ExtraLarge.png",
  final_plot,
  width = 18.5,
  height = 7.8,
  dpi = 600,
  bg = "white"
)

ggsave(
  "Supplementary_Figure1B_HC_vs_PD_Pastel_ExtraLarge.pdf",
  final_plot,
  width = 18.5,
  height = 7.8,
  bg = "white"
)

# Optional TIFF for journal submission
ggsave(
  "Supplementary_Figure1B_HC_vs_PD_Pastel_ExtraLarge.tiff",
  final_plot,
  width = 18.5,
  height = 7.8,
  dpi = 600,
  compression = "lzw",
  bg = "white"
)
