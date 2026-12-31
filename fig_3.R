library(readxl)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(lmerTest)
library(emmeans)
library(effectsize)

# ========================== 1. Parameters and input ==========================
data_dir    <- Sys.getenv("DATA_DIR", unset = "data")
output_dir  <- Sys.getenv("OUTPUT_DIR", unset = "outputs/figures")
file_path   <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))
all_ex_cols <- paste0("ex_", 1:10)
pic_order   <- c("first", "second", "third", "fourth", "fifth")
test_labels <- c("IC", "PC", "IO", "PO")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cond_ex_map <- list(
  IC = paste0("ex_", 1:5),
  PC = paste0("ex_", 1:5),
  IO = paste0("ex_", 6:10),
  PO = paste0("ex_", 6:10)
)

mat_levels_8 <- c(
  "IC\n(imitate)",  "IC\n(create)",
  "PC\n(baseline)", "PC\n(create)",
  "IO\n(imitate)",  "IO\n(create)",
  "PO\n(baseline)", "PO\n(create)"
)

x_labels_custom <- c(
  "IC\n(imitate)"  = "IC\n(Pre)",
  "IC\n(create)"   = "IC\n(Post)",
  "PC\n(baseline)" = "PC\n(Pre)",
  "PC\n(create)"   = "PC\n(Post)",
  "IO\n(imitate)"  = "IO\n(Pre)",
  "IO\n(create)"   = "IO\n(Post)",
  "PO\n(baseline)" = "PO\n(Pre)",
  "PO\n(create)"   = "PO\n(Post)"
)

cond_colors <- c(
  "IC" = "#c72228",
  "PC" = "#f98f34",
  "IO" = "#f5867f",
  "PO" = "#ffbc80"
)

df <- read_excel(file_path) %>%
  mutate(
    sub   = factor(sub),
    pic   = factor(pic, levels = pic_order),
    label = factor(label, levels = c("IC", "PC", "IO", "PO", "CON"))
  )

# Retain valid trials and aggregate by sub-label-pic-type
df_cleaned <- df %>%
  group_by(sub, label, pic) %>%
  filter(
    if (first(as.character(label)) == "CON") {
      any(type == "create")
    } else {
      (any(type %in% c("imitate", "baseline")) & any(type == "create"))
    }
  ) %>%
  ungroup()

df_agg <- df_cleaned %>%
  group_by(sub, label, pic, type) %>%
  summarise(
    across(all_of(all_ex_cols), \(x) mean(x, na.rm = TRUE)),
    .groups = "drop"
  )

# ========================== 2. Subject-level diffs and long table ==========================
con_means <- df_agg %>%
  filter(label == "CON") %>%
  group_by(pic, type) %>%
  summarise(across(all_of(all_ex_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

con_types_avail <- unique(con_means$type)
all_target_ex   <- unique(unlist(cond_ex_map[test_labels]))

subj_long_df <- df_agg %>%
  filter(label %in% test_labels) %>%
  mutate(
    cond     = factor(as.character(label), levels = test_labels),
    con_type = if_else(type %in% con_types_avail, type, "create"),
    pre_post = factor(
      if_else(type %in% c("imitate", "baseline"), "pre", "post"),
      levels = c("pre", "post")
    )
  ) %>%
  left_join(
    con_means %>% rename_with(~ paste0(.x, "_con"), all_of(all_ex_cols)),
    by = c("pic", "con_type" = "type")
  ) %>%
  pivot_longer(all_of(all_ex_cols), names_to = "ex", values_to = "val") %>%
  filter(ex %in% all_target_ex) %>%
  mutate(
    expected_cols = cond_ex_map[as.character(cond)],
    keep_ex       = map2_lgl(ex, expected_cols, ~ .x %in% .y)
  ) %>%
  filter(keep_ex) %>%
  select(-expected_cols, -keep_ex) %>%
  mutate(
    con_val   = map2_dbl(row_number(), ex, ~ pick(everything())[[paste0(.y, "_con")]][.x]),
    diff_val  = val - con_val,
    pic_idx   = match(as.character(pic), pic_order),
    ex_idx    = as.integer(str_remove(ex, "ex_")),
    col_pos   = if_else(cond %in% c("IC", "PC"), ex_idx, ex_idx - 5L),
    cell_type = if_else(pic_idx == col_pos, "diag", "off_diag"),
    mat_label = factor(paste0(cond, "\n(", type, ")"), levels = mat_levels_8)
  )

diag_all    <- subj_long_df %>% filter(cell_type == "diag", !is.na(diff_val))
offdiag_all <- subj_long_df %>% filter(cell_type == "off_diag", !is.na(diff_val))
raw_diag_df <- subj_long_df %>% filter(cell_type == "diag", !is.na(val))

# ========================== 3. Corresponding items: LMM on CON diffs ==========================
run_diag_group_lmm <- function(data, target_phase) {
  sub_dat <- data %>%
    filter(pre_post == target_phase) %>%
    mutate(cond = factor(cond, levels = test_labels), sub = factor(sub), pic = factor(pic))
  
  cat("\n====================================================================\n")
  cat(sprintf("Corresponding items (diag) | Phase: %s | Model: diff_val ~ cond + (1 | sub) + (1 | pic)\n", toupper(target_phase)))
  cat(sprintf("Sample size: %d trials (%d subjects, %d pictures)\n",
              nrow(sub_dat), n_distinct(sub_dat$sub), n_distinct(sub_dat$pic)))
  cat("====================================================================\n")
  
  mod <- lmer(diff_val ~ cond + (1 | sub) + (1 | pic), data = sub_dat, REML = TRUE)
  
  cat("\n--- 1. Type III ANOVA ---\n")
  print(anova(mod))
  
  cat("\n--- 2. Partial eta squared ---\n")
  print(eta_squared(mod, partial = TRUE))
  
  cat("\n--- 3. Estimated marginal means (EMMs) ---\n")
  emm <- emmeans(mod, "cond")
  print(emm)
  
  cat("\n--- 4. Pairwise comparisons (Bonferroni) ---\n")
  pairs_tbl <- as.data.frame(pairs(emm, adjust = "bonferroni")) %>%
    mutate(cohens_d = estimate / sigma(mod))
  print(pairs_tbl)
  
  invisible(list(model = mod, emm = emm, pairs = pairs_tbl))
}

res_diag_pre  <- run_diag_group_lmm(diag_all, "pre")
res_diag_post <- run_diag_group_lmm(diag_all, "post")

# ========================== 4. Corresponding items: raw-value LMM ==========================
cat("\n====================================================================\n")
cat("Corresponding items (diag) | Raw model: val ~ cond * pre_post + (1 | sub) + (1 | pic)\n")
cat("====================================================================\n")

mod_raw_diag <- lmer(val ~ cond * pre_post + (1 | sub) + (1 | pic), data = raw_diag_df, REML = TRUE)

cat("\n--- Type III ANOVA ---\n")
print(anova(mod_raw_diag))

cat("\n--- Partial eta squared ---\n")
print(eta_squared(mod_raw_diag, partial = TRUE))

cat("\n--- Pre vs post within condition (raw values, Bonferroni) ---\n")
emm_raw_phase <- emmeans(mod_raw_diag, ~ pre_post | cond)
print(
  as.data.frame(pairs(emm_raw_phase, adjust = "bonferroni")) %>%
    mutate(cohens_d = estimate / sigma(mod_raw_diag))
)

cat("\n--- Pairwise comparisons across conditions within phase (raw values, Bonferroni) ---\n")
emm_raw_cond <- emmeans(mod_raw_diag, ~ cond | pre_post)
print(
  as.data.frame(pairs(emm_raw_cond, adjust = "bonferroni")) %>%
    mutate(cohens_d = estimate / sigma(mod_raw_diag))
)

# ========================== 5. Eight cells vs CON (LMM + Bonferroni) and plots ==========================
fit_lmm_vs_zero_bonf <- function(df_cell, tag_name) {
  dat <- df_cell %>%
    mutate(
      mat_label = factor(mat_label, levels = mat_levels_8),
      sub       = factor(sub),
      pic       = factor(pic)
    )
  
  mod <- lmer(diff_val ~ 0 + mat_label + (1 | sub) + (1 | pic), data = dat, REML = TRUE)
  if (isSingular(mod)) {
    message(sprintf("[%s] Singular fit detected; refitting with (1 | sub) only.", tag_name))
    mod <- lmer(diff_val ~ 0 + mat_label + (1 | sub), data = dat, REML = TRUE)
  }
  
  # Residual SD and total random-effect variance
  sigma_resid <- sigma(mod)
  vc_df       <- as.data.frame(VarCorr(mod))
  var_random  <- sum(vc_df$vcov, na.rm = TRUE)
  sigma_total <- sqrt(sigma_resid^2 + var_random)
  
  emm_raw  <- as.data.frame(test(emmeans(mod, ~ mat_label), null = 0, adjust = "none"))
  stat_col <- intersect(c("t.ratio", "z.ratio", "t", "stat"), names(emm_raw))[1]
  if (!"df" %in% names(emm_raw)) emm_raw$df <- NA_real_
  
  emm_test <- emm_raw %>%
    rename(
      lmm_est = emmean,
      lmm_se  = SE,
      lmm_df  = df,
      lmm_t   = all_of(stat_col),
      lmm_p   = p.value
    ) %>%
    mutate(
      lmm_stat_type  = stat_col,
      cohens_d_resid = lmm_est / sigma_resid,
      cohens_d_total = lmm_est / sigma_total,
      p_bonf         = p.adjust(lmm_p, method = "bonferroni"),
      sig_mark       = case_when(
        p_bonf < 0.001 ~ "***",
        p_bonf < 0.01  ~ "**",
        p_bonf < 0.05  ~ "*",
        TRUE           ~ "ns"
      )
    )
  
  desc_tbl <- dat %>%
    group_by(cond, type, pre_post, mat_label) %>%
    summarise(
      n_pts = n(),
      n_sub = n_distinct(sub),
      n_pic = n_distinct(pic),
      mean  = mean(diff_val),
      sd    = sd(diff_val),
      .groups = "drop"
    )
  
  out <- left_join(desc_tbl, emm_test, by = "mat_label") %>%
    arrange(match(mat_label, mat_levels_8))
  
  cat(sprintf("\n--- %s: LMM vs 0 (stat = %s, Bonferroni m = 8) ---\n", tag_name, stat_col))
  print(out %>% select(
    cond, type, n_pts, n_sub, n_pic, mean, sd,
    lmm_est, cohens_d_resid, cohens_d_total,
    lmm_t, lmm_df, lmm_p, p_bonf, sig_mark
  ))
  
  list(model = mod, summary = out)
}

plot_diff_vs_zero_lmm <- function(df_cell, summary_tbl, y_lab, ylim_vec, jitter_alpha, out_png) {
  p <- ggplot(df_cell, aes(x = mat_label, y = diff_val, color = cond)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
    geom_jitter(width = 0.16, alpha = jitter_alpha, size = if (jitter_alpha > 0.25) 1.6 else 1.1) +
    geom_errorbar(
      data = summary_tbl,
      aes(x = mat_label, ymin = mean - sd, ymax = mean + sd),
      inherit.aes = FALSE, width = 0.22, linewidth = 0.9, color = "black"
    ) +
    geom_point(
      data = summary_tbl,
      aes(x = mat_label, y = mean, fill = cond),
      inherit.aes = FALSE, shape = 21, size = 3.5, color = "black", stroke = 0.9
    ) +
    geom_text(
      data = summary_tbl,
      aes(x = mat_label, y = mean + sd + 0.08, label = sig_mark),
      inherit.aes = FALSE, fontface = "bold", size = 4.2, color = "black"
    ) +
    scale_color_manual(values = cond_colors) +
    scale_fill_manual(values = cond_colors) +
    scale_x_discrete(limits = names(x_labels_custom), labels = x_labels_custom) +
    scale_y_continuous(breaks = c(-0.3, 0, 0.3, 0.6)) +
    coord_cartesian(ylim = ylim_vec) +
    labs(x = NULL, y = y_lab) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(face = "bold", size = 10, color = "black"),
      axis.text.y = element_text(face = "bold", color = "black"),
      axis.line = element_line(linewidth = 1.2, color = "black"),
      axis.ticks = element_line(linewidth = 1.2, color = "black"),
      axis.title = element_text(face = "bold")
    )
  
  print(p)
  ggsave(file.path(output_dir, out_png), p, width = 8, height = 4, dpi = 300)
  invisible(p)
}

diag_lmm_res    <- fit_lmm_vs_zero_bonf(diag_all, "corresponding (diag)")
offdiag_lmm_res <- fit_lmm_vs_zero_bonf(offdiag_all, "non-corresponding (off_diag)")

p_diag_vs_con <- plot_diff_vs_zero_lmm(
  df_cell      = diag_all,
  summary_tbl  = diag_lmm_res$summary,
  y_lab        = "Semantic Similarity\n(corresponding trials)",
  ylim_vec     = c(-0.35, 0.76),
  jitter_alpha = 0.30,
  out_png      = "Fig_diag_all_points_vs_CON_lmm_bonf.png"
)

p_offdiag_all <- plot_diff_vs_zero_lmm(
  df_cell      = offdiag_all,
  summary_tbl  = offdiag_lmm_res$summary,
  y_lab        = "Semantic Similarity\n(non-corresponding trials)",
  ylim_vec     = c(-0.30, 0.35),
  jitter_alpha = 0.18,
  out_png      = "Fig_offdiag_all_points_vs_zero_lmm_bonf.png"
)


# ========================== 6. Stability Analysis of the 3 Models  ===================
model_prefixes <- list(
  minilm = "",
  bert   = "bert_",
  lsa    = "lsa_"
)

make_cond_ex_map <- function(prefix = "") {
  list(
    IC = paste0(prefix, "ex_", 1:5),
    PC = paste0(prefix, "ex_", 1:5),
    IO = paste0(prefix, "ex_", 6:10),
    PO = paste0(prefix, "ex_", 6:10)
  )
}

# ========================== 7. Single-model cell extraction ==========================
extract_model_cells <- function(df_clean, prefix = "", model_name = "minilm") {
  ex_cols     <- paste0(prefix, "ex_", 1:10)
  cond_ex_map <- make_cond_ex_map(prefix)
  target_ex   <- unique(unlist(cond_ex_map[test_labels]))
  
  df_agg <- df_clean %>%
    group_by(sub, label, pic, type) %>%
    summarise(
      across(all_of(ex_cols), \(x) mean(x, na.rm = TRUE)),
      .groups = "drop"
    )
  
  con_means <- df_agg %>%
    filter(label == "CON") %>%
    group_by(pic, type) %>%
    summarise(across(all_of(ex_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
  
  con_types_avail <- unique(con_means$type)
  con_lookup <- con_means %>%
    pivot_longer(all_of(ex_cols), names_to = "ex", values_to = "con_val") %>%
    mutate(ex_base = str_remove(ex, paste0("^", prefix)))
  
  long_df <- df_agg %>%
    filter(label %in% test_labels) %>%
    mutate(
      cond     = factor(as.character(label), levels = test_labels),
      con_type = if_else(type %in% con_types_avail, type, "create"),
      pre_post = factor(
        if_else(type %in% c("imitate", "baseline"), "pre", "post"),
        levels = c("pre", "post")
      )
    ) %>%
    pivot_longer(all_of(ex_cols), names_to = "ex", values_to = "val") %>%
    mutate(ex_base = str_remove(ex, paste0("^", prefix))) %>%
    filter(ex %in% target_ex) %>%
    rowwise() %>%
    filter(ex %in% cond_ex_map[[as.character(cond)]]) %>%
    ungroup() %>%
    left_join(
      con_lookup %>% select(pic, con_type = type, ex_base, con_val),
      by = c("pic", "con_type", "ex_base")
    ) %>%
    mutate(
      model     = model_name,
      diff_val  = val - con_val,
      pic_idx   = match(as.character(pic), pic_order),
      ex_idx    = as.integer(str_remove(ex_base, "ex_")),
      col_pos   = if_else(cond %in% c("IC", "PC"), ex_idx, ex_idx - 5L),
      cell_type = if_else(pic_idx == col_pos, "diag", "off_diag"),
      mat_label = factor(paste0(cond, "\n(", type, ")"), levels = mat_levels_8)
    )
  
  list(
    diag    = long_df %>% filter(cell_type == "diag", !is.na(diff_val)),
    offdiag = long_df %>% filter(cell_type == "off_diag", !is.na(diff_val))
  )
}

model_cells <- imap(model_prefixes, ~ extract_model_cells(df_cleaned, .x, .y))

# ========================== 8. Cross-model correlations (diag & off_diag) ==========================
calc_model_cor <- function(cell_key) {
  wide_df <- map_dfr(names(model_cells), function(m) {
    model_cells[[m]][[cell_key]] %>%
      select(sub, pic, type, ex_base, diff_val) %>%
      mutate(model = m)
  }) %>%
    pivot_wider(names_from = model, values_from = diff_val)
  
  cat(sprintf("\n--- Cross-model diff_val correlation matrix (%s) ---\n", cell_key))
  cat("Pearson:\n")
  print(round(cor(wide_df %>% select(minilm, bert, lsa), use = "pairwise.complete.obs", method = "pearson"), 3))
  cat("Spearman:\n")
  print(round(cor(wide_df %>% select(minilm, bert, lsa), use = "pairwise.complete.obs", method = "spearman"), 3))
}

calc_model_cor("diag")
calc_model_cor("offdiag")

# ========================== 9. Model-wise LMM robustness comparison ==========================
run_model_robustness <- function(m_name, cells_obj) {
  diag_df    <- cells_obj$diag
  offdiag_df <- cells_obj$offdiag
  
  # (a) Between-condition LMM on CON diffs for pre and post phases
  pre_aov  <- anova(lmer(diff_val ~ cond + (1 | sub) + (1 | pic),
                         data = filter(diag_df, pre_post == "pre"), REML = TRUE))
  post_aov <- anova(lmer(diff_val ~ cond + (1 | sub) + (1 | pic),
                         data = filter(diag_df, pre_post == "post"), REML = TRUE))
  
  # (b) Eight cells vs. 0 (Bonferroni, m = 8)
  fit_8 <- function(df_cell, tag) {
    mod <- lmer(diff_val ~ 0 + mat_label + (1 | sub) + (1 | pic), data = df_cell, REML = TRUE)
    if (isSingular(mod)) {
      mod <- lmer(diff_val ~ 0 + mat_label + (1 | sub), data = df_cell, REML = TRUE)
    }
    emm_tbl  <- as.data.frame(test(emmeans(mod, ~ mat_label), null = 0, adjust = "none"))
    stat_col <- intersect(c("t.ratio", "z.ratio", "t", "stat"), names(emm_tbl))[1]
    emm_tbl %>%
      transmute(
        cell      = tag,
        model     = m_name,
        mat_label = as.character(mat_label),
        est       = emmean,
        stat      = .data[[stat_col]],
        p_raw     = p.value,
        p_bonf    = p.adjust(p.value, method = "bonferroni"),
        sig_mark  = case_when(
          p_bonf < 0.001 ~ "***",
          p_bonf < 0.01  ~ "**",
          p_bonf < 0.05  ~ "*",
          TRUE           ~ "ns"
        ),
        sign_dir  = sign(est)
      )
  }
  
  tbl_8 <- bind_rows(
    fit_8(diag_df, "diag"),
    fit_8(offdiag_df, "offdiag")
  )
  
  list(
    model  = m_name,
    pre_F  = pre_aov$`F value`[1],
    pre_p  = pre_aov$`Pr(>F)`[1],
    post_F = post_aov$`F value`[1],
    post_p = post_aov$`Pr(>F)`[1],
    tbl_8  = tbl_8
  )
}

rob_res <- imap(model_cells, ~ run_model_robustness(.y, .x))

# Summarize ANOVA consistency across models
anova_summary <- map_dfr(rob_res, ~ tibble(
  model  = .x$model,
  pre_F  = round(.x$pre_F, 2),
  pre_p  = signif(.x$pre_p, 3),
  post_F = round(.x$post_F, 2),
  post_p = signif(.x$post_p, 3)
))
cat("\n--- Summary of corresponding-item diff LMM (cond) across models ---\n")
print(anova_summary)

# Summarize 8-cell significance and direction agreement against MiniLM
all_8 <- map_dfr(rob_res, "tbl_8")
ref_8 <- all_8 %>%
  filter(model == "minilm") %>%
  select(cell, mat_label, ref_sig = sig_mark, ref_dir = sign_dir)

agree_summary <- all_8 %>%
  left_join(ref_8, by = c("cell", "mat_label")) %>%
  group_by(model, cell) %>%
  summarise(
    sig_match_rate = mean(sig_mark == ref_sig),
    dir_match_rate = mean(sign_dir == ref_dir),
    .groups = "drop"
  )
cat("\n--- 8-cell vs. CON agreement rates relative to MiniLM ---\n")
print(agree_summary)