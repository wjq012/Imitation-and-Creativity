# ----------------------------------------------------------------------
# Sensitivity analysis with emotion and delta_emo + emotion-change test
# ----------------------------------------------------------------------

library(readxl)
library(tidyverse)
library(lmerTest)
library(emmeans)
library(lme4)
library(effectsize)
library(ggplot2)
library(ggdist)
library(ggpubr)

# ========================== 1. Paths and parameters ==========================
data_dir    <- Sys.getenv("DATA_DIR", unset = "data")
output_dir  <- Sys.getenv("OUTPUT_DIR", unset = "outputs/figures")
file_path   <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))
label_order <- c("IC", "PC", "IO", "PO", "CON")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_excel(file_path) %>%
  mutate(
    sub   = factor(sub),
    pic   = factor(pic),
    label = factor(label, levels = label_order)
  )

# ========================== 2. Trial-level aggregation ==========================
df_create_raw <- df %>%
  filter(!is.na(creativity)) %>%
  group_by(sub, label, type, pic) %>%
  summarise(
    n_resp           = n(),
    max_creativity   = max(creativity, na.rm = TRUE),
    mean_creativity  = mean(creativity, na.rm = TRUE),
    first_creativity = first(creativity),
    
    # Humor and acceptability
    mean_humor       = mean(humor, na.rm = TRUE),
    mean_accept      = mean(acceptability, na.rm = TRUE),
    first_humor      = first(humor),
    first_accept     = first(acceptability),
    max_resp_humor   = humor[which.max(creativity)],
    max_resp_accept  = acceptability[which.max(creativity)],
    
    # Emotion metrics (trial-level or response-level aggregates)
    mean_emotion     = mean(emotion, na.rm = TRUE),
    first_emotion    = first(emotion),
    max_resp_emotion = emotion[which.max(creativity)],
    delta_emo        = first(delta_emo),
    .groups = "drop"
  ) %>%
  filter(type == "create") %>%
  mutate(
    label = factor(label, levels = label_order)
  )

# ========================== 3. Controlled LMM helper ==========================
run_controlled_lmm <- function(
    data_raw,
    metric_col,
    humor_col  = NULL,
    accept_col = NULL,
    extra_cols = NULL
) {
  cov_cols <- c(humor_col, accept_col, extra_cols)
  cov_cols <- cov_cols[!is.null(cov_cols)]
  
  cat("\n====================================================================\n")
  cat(sprintf(
    "Metric: %s | Covariates: n_resp%s\n",
    metric_col,
    if (length(cov_cols) > 0) paste0(" + ", paste(cov_cols, collapse = " + ")) else ""
  ))
  cat("====================================================================\n")
  
  # 1) Remove +/-3 SD outliers within each condition and missing covariate rows
  clean_df <- data_raw %>%
    group_by(label) %>%
    mutate(
      grp_mean   = mean(.data[[metric_col]], na.rm = TRUE),
      grp_sd     = sd(.data[[metric_col]], na.rm = TRUE),
      is_outlier = abs(.data[[metric_col]] - grp_mean) > (3 * grp_sd)
    ) %>%
    ungroup() %>%
    filter(!is_outlier, !is.na(n_resp))
  
  if (length(cov_cols) > 0) {
    clean_df <- clean_df %>%
      filter(if_all(all_of(cov_cols), ~ !is.na(.x)))
  }
  
  clean_df <- clean_df %>%
    mutate(
      label    = factor(label, levels = label_order),
      n_resp_c = as.numeric(scale(n_resp, center = TRUE, scale = FALSE))
    )
  
  cov_terms_c <- c("n_resp_c")
  if (length(cov_cols) > 0) {
    for (col_nm in cov_cols) {
      c_name <- paste0(col_nm, "_c")
      clean_df[[c_name]] <- as.numeric(scale(clean_df[[col_nm]], center = TRUE, scale = FALSE))
      cov_terms_c <- c(cov_terms_c, c_name)
    }
  }
  
  cat(sprintf(
    "Retained: %d trials (%d subjects) | Before filtering: %d trials\n",
    nrow(clean_df), n_distinct(clean_df$sub), nrow(data_raw)
  ))
  
  # 2) Fit linear mixed-effects model
  f_mod <- reformulate(c("label", cov_terms_c, "(1 | sub)", "(1 | pic)"), response = metric_col)
  mod   <- lmer(f_mod, data = clean_df, REML = TRUE)
  
  cat("\n--- Type III ANOVA ---\n")
  print(anova(mod))
  
  cat("\n--- Partial eta squared ---\n")
  print(eta_squared(mod, partial = TRUE))
  
  cat("\n--- Fixed-effect coefficients ---\n")
  print(summary(mod)$coefficients)
  
  cat("\n--- Estimated marginal means (EMMs) ---\n")
  emm <- emmeans(mod, "label")
  print(emm)
  
  cat("\n--- Tukey post-hoc pairwise comparisons ---\n")
  pairs_df <- as.data.frame(pairs(emm, adjust = "tukey"))
  pairs_df$cohens_d <- pairs_df$estimate / sigma(mod)
  print(pairs_df)
  
  invisible(list(clean_data = clean_df, model = mod, emm = emm, pairs = pairs_df))
}

# ========================== 4. Run models for three metrics ==========================
res_max_emo <- run_controlled_lmm(
  data_raw   = df_create_raw,
  metric_col = "max_creativity",
  humor_col  = "max_resp_humor",
  accept_col = "max_resp_accept",
  extra_cols = c("max_resp_emotion", "delta_emo")
)

res_mean_emo <- run_controlled_lmm(
  data_raw   = df_create_raw,
  metric_col = "mean_creativity",
  humor_col  = "mean_humor",
  accept_col = "mean_accept",
  extra_cols = c("mean_emotion", "delta_emo")
)

res_first_emo <- run_controlled_lmm(
  data_raw   = df_create_raw,
  metric_col = "first_creativity",
  humor_col  = "first_humor",
  accept_col = "first_accept",
  extra_cols = c("first_emotion", "delta_emo")
)

# ========================== 5. Supplementary: emotion change across conditions ==========================
cat("\n====================================================================\n")
cat("Supplementary test: LMM differences in emotion change (delta_emo)\n")
cat("====================================================================\n")

emo_change_df <- df_create_raw %>%
  filter(!is.na(delta_emo)) %>%
  mutate(label = factor(label, levels = label_order))

mod_delta <- lmer(delta_emo ~ label + (1 | sub) + (1 | pic), data = emo_change_df, REML = TRUE)
print(anova(mod_delta))
print(eta_squared(mod_delta, partial = TRUE))
print(emmeans(mod_delta, "label"))
print(pairs(emmeans(mod_delta, "label"), adjust = "tukey"))

# ========================== 6. Raincloud plots ==========================
label_desc <- c(
  "IC"  = "Imitation (Creative reappraisal)",
  "PC"  = "Presence (Creative reappraisal)",
  "IO"  = "Imitation (Ordinary reappraisal)",
  "PO"  = "Presence (Ordinary reappraisal)",
  "CON" = "Control (None reappraisal)"
)

creation_bar_colors    <- c("#c72228", "#f98f34", "#f5867f", "#ffbc80", "#6b98c4")
creation_jitter_colors <- c("#962413", "#ea7114", "#f36969", "#fe9a67", "#0c4e9b")

plot_controlled_raincloud <- function(
    clean_df,
    pairs_df,
    metric_col,
    y_axis_label,
    out_png_name,
    y_lower_limit = NULL,
    y_upper_limit = NULL,
    y_breaks      = NULL
) {
  clean_df <- clean_df %>%
    filter(is.finite(.data[[metric_col]])) %>%
    mutate(
      label     = factor(label, levels = label_order),
      label_num = as.numeric(label)
    )
  
  pairs_plot <- pairs_df %>%
    separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
    mutate(
      group1 = str_trim(str_remove_all(group1, "[()]")),
      group2 = str_trim(str_remove_all(group2, "[()]")),
      p.adj.signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ sprintf("p = %.3f", p.value),
        TRUE            ~ "ns"
      )
    ) %>%
    filter(p.value < 0.1)
  
  y_max   <- max(clean_df[[metric_col]], na.rm = TRUE)
  y_min   <- min(clean_df[[metric_col]], na.rm = TRUE)
  y_range <- max(y_max - y_min, 0.5)
  
  if (nrow(pairs_plot) > 0) {
    pairs_plot <- pairs_plot %>%
      mutate(span = abs(match(group1, label_order) - match(group2, label_order))) %>%
      arrange(span, match(group1, label_order)) %>%
      mutate(y.position = y_max + y_range * (0.08 + 0.09 * (row_number() - 1)))
    auto_upper <- max(pairs_plot$y.position) + y_range * 0.08
  } else {
    auto_upper <- y_max + y_range * 0.12
  }
  
  final_lower  <- if (is.null(y_lower_limit)) floor((y_min - y_range * 0.08) * 10) / 10 else y_lower_limit
  final_upper  <- if (is.null(y_upper_limit)) ceiling(auto_upper * 10) / 10 else max(auto_upper, y_upper_limit)
  final_breaks <- if (is.null(y_breaks)) pretty(c(final_lower, final_upper), n = 5) else y_breaks
  
  p_violin <- ggplot(
    data = clean_df,
    aes(x = label, y = .data[[metric_col]], fill = label)
  ) +
    ggdist::stat_halfeye(
      adjust = 1.8, width = 0.65, .width = 0, justification = -0.15, trim = TRUE
    ) +
    geom_boxplot(
      fill = "white", width = 0.1, color = "black",
      outlier.shape = NA, alpha = 0.9, linewidth = 0.9
    ) +
    geom_jitter(
      aes(x = label_num - 0.2, color = label),
      width = 0.1, alpha = 0.5, size = 2
    ) +
    scale_fill_manual(values = creation_bar_colors, labels = label_desc) +
    scale_color_manual(values = creation_jitter_colors, labels = label_desc) +
    scale_y_continuous(
      breaks = final_breaks,
      limits = c(final_lower, final_upper),
      oob    = scales::oob_keep,
      expand = expansion(mult = c(0.03, 0.05))
    ) +
    labs(x = "Condition", y = y_axis_label, fill = "Condition", color = "Condition") +
    coord_cartesian(ylim = c(final_lower, final_upper)) +
    theme_classic() +
    guides(fill = guide_legend(ncol = 4), color = guide_legend(ncol = 4)) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 20),
      axis.text = element_text(face = "bold", size = 14, color = "black"),
      axis.line = element_line(linewidth = 1.2, color = "black"),
      axis.ticks = element_line(linewidth = 1.2, color = "black"),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position = "top"
    )
  
  if (nrow(pairs_plot) > 0) {
    p_violin <- p_violin +
      ggpubr::stat_pvalue_manual(
        data = pairs_plot,
        label = "p.adj.signif",
        y.position = "y.position",
        tip.length = 0.015,
        bracket.size = 0.9,
        size = 3.5,
        inherit.aes = FALSE
      )
  }
  
  print(p_violin)
  ggsave(
    file.path(output_dir, out_png_name),
    plot = p_violin, width = 8, height = 6.5, dpi = 600, device = "png"
  )
  invisible(p_violin)
}

# Creativity plots (breaks at 3, 6, 9)
plot_controlled_raincloud(
  clean_df = res_max_emo$clean_data, pairs_df = res_max_emo$pairs,
  metric_col = "max_creativity", y_axis_label = "Creativity (max)",
  out_png_name = "ctrl_creativity_max.png",
  y_lower_limit = 1, y_upper_limit = 9.5, y_breaks = c(3, 6, 9)
)

plot_controlled_raincloud(
  clean_df = res_mean_emo$clean_data, pairs_df = res_mean_emo$pairs,
  metric_col = "mean_creativity", y_axis_label = "Creativity (mean)",
  out_png_name = "ctrl_creativity_mean.png",
  y_lower_limit = 1, y_upper_limit = 9.5, y_breaks = c(3, 6, 9)
)

plot_controlled_raincloud(
  clean_df = res_first_emo$clean_data, pairs_df = res_first_emo$pairs,
  metric_col = "first_creativity", y_axis_label = "Creativity (first)",
  out_png_name = "ctrl_creativity_first.png",
  y_lower_limit = 1, y_upper_limit = 9.5, y_breaks = c(3, 6, 9)
)

# Supplementary emotion-change plot
delta_pairs_df <- as.data.frame(pairs(emmeans(mod_delta, "label"), adjust = "tukey"))
plot_controlled_raincloud(
  clean_df     = emo_change_df,
  pairs_df     = delta_pairs_df,
  metric_col   = "delta_emo",
  y_axis_label = "Emotion Change",
  out_png_name = "delta_emo_conditions.png"
)

plot_max_creativity_nosig <- function(
    clean_df,
    out_png_name = "creativity_comparison_max_nosig.png"
) {
  dat <- clean_df %>%
    filter(is.finite(max_creativity)) %>%
    mutate(
      label     = factor(label, levels = label_order),
      label_num = as.numeric(label)
    )
  
  p <- ggplot(dat, aes(x = label, y = max_creativity, fill = label)) +
    ggdist::stat_halfeye(
      adjust = 1.8, width = 0.65, .width = 0, justification = -0.15, trim = TRUE
    ) +
    geom_boxplot(
      fill = "white", width = 0.1, color = "black",
      outlier.shape = NA, alpha = 0.9, linewidth = 0.9
    ) +
    geom_jitter(
      aes(x = label_num - 0.2, color = label),
      width = 0.1, alpha = 0.5, size = 2
    ) +
    scale_fill_manual(values = creation_bar_colors, labels = label_desc) +
    scale_color_manual(values = creation_jitter_colors, labels = label_desc) +
    scale_y_continuous(
      breaks = c(3, 6, 9),
      limits = c(1, 9.5),
      oob    = scales::oob_keep,
      expand = expansion(mult = c(0.03, 0.05))
    ) +
    labs(
      x = "Condition",
      y = "Creativity",
      fill = "Condition",
      color = "Condition"
    ) +
    coord_cartesian(ylim = c(1, 9.5)) +
    theme_classic() +
    guides(fill = guide_legend(ncol = 4), color = guide_legend(ncol = 4)) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 20),
      axis.text = element_text(face = "bold", size = 14, color = "black"),
      axis.line = element_line(linewidth = 1.2, color = "black"),
      axis.ticks = element_line(linewidth = 1.2, color = "black"),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position = "top"
    )
  
  print(p)
  ggsave(
    file.path(output_dir, out_png_name),
    plot = p, width = 8, height = 6.5, dpi = 600, device = "png"
  )
  invisible(p)
}

p_max_no_sig <- plot_max_creativity_nosig(res_max_emo$clean_data)