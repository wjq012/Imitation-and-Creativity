library(readxl)
library(tidyverse)
library(ggplot2)
library(ggwordcloud)
library(lmerTest)
library(emmeans)
library(effectsize)

# ========================== 1. Parameters and input ==========================
data_dir    <- Sys.getenv("DATA_DIR", unset = "data")
output_dir  <- Sys.getenv("OUTPUT_DIR", unset = file.path("outputs", "figures"))
file_path   <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))
vocab_dir   <- Sys.getenv("VOCAB_DIR", unset = file.path(data_dir, "theme_coding"))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

pic_ids           <- 1:5
test_conds        <- c("IC", "PC", "IO", "PO")
tag_cols          <- c("tags_event_tags", "tags_perspective_tags", "tags_emotion_tags")
tag_groups_target <- c("event_tags", "perspective_tags", "emotion_tags")

# Phase mapping: imitate (IC, IO) and baseline (PC, PO) -> pre; create -> post
phase_map <- c(
  imitate  = "pre",
  baseline = "pre",
  create   = "post"
)

cond_colors <- c(
  "IC"  = "#c72228",
  "PC"  = "#f98f34",
  "IO"  = "#f5867f",
  "PO"  = "#ffbc80",
  "CON" = "#2e5073"
)

normalize_pic_key <- function(x) {
  x_chr <- as.character(x)
  recode(
    x_chr,
    "first" = "1", "second" = "2", "third" = "3", "fourth" = "4", "fifth" = "5",
    "pic1" = "1", "pic2" = "2", "pic3" = "3", "pic4" = "4", "pic5" = "5",
    .default = x_chr
  )
}

df <- read_excel(file_path) %>%
  mutate(
    sub        = factor(sub),
    pic        = factor(pic),
    pic_key    = normalize_pic_key(pic),
    label      = factor(label, levels = c(test_conds, "CON")),
    type       = as.character(type),
    phase      = factor(phase_map[type], levels = c("pre", "post")),
    cond_phase = paste0(as.character(label), "_", type)
  )

# ========================== 2. Expand multi-label columns (long format) ==========================
tags_long <- df %>%
  filter(type %in% names(phase_map)) %>%
  mutate(.row_id = row_number()) %>%
  select(.row_id, sub, pic, pic_key, label, type, phase, cond_phase, all_of(tag_cols)) %>%
  pivot_longer(all_of(tag_cols), names_to = "group_col", values_to = "tag_str") %>%
  mutate(
    group_name = str_remove(group_col, "^tags_"),
    tag_str    = if_else(is.na(tag_str), "", as.character(tag_str))
  ) %>%
  separate_rows(tag_str, sep = "\\s*\\|\\s*") %>%
  mutate(tag = str_trim(tag_str)) %>%
  filter(tag != "", group_name %in% tag_groups_target)

# ========================== 3. Build S_max lookup table by (pic_key, group_name) ==========================
vocab_tbl <- map_dfr(pic_ids, function(i) {
  vpath <- file.path(vocab_dir, sprintf("tag_vocab_pic%d.xlsx", i))
  if (!file.exists(vpath)) return(tibble())
  vdf <- read_excel(vpath, sheet = "Sheet1")
  map_dfr(names(vdf), function(col) {
    grp <- str_trim(as.character(col))
    if (!grp %in% tag_groups_target) return(tibble())
    items <- vdf[[col]] %>%
      na.omit() %>%
      as.character() %>%
      str_trim()
    items <- unique(items[items != ""])
    tibble(pic_key = as.character(i), group_name = grp, s_max_vocab = length(items))
  })
})

observed_s_tbl <- tags_long %>%
  distinct(pic_key, group_name, tag) %>%
  count(pic_key, group_name, name = "s_obs")

s_max_tbl <- full_join(vocab_tbl, observed_s_tbl, by = c("pic_key", "group_name")) %>%
  mutate(
    s_max = coalesce(s_max_vocab, s_obs),
    s_max = pmax(s_max, s_obs, na.rm = TRUE)
  )

# ========================== 4. Normalized Shannon entropy (H' / ln(S_max_{pic, group})) ==========================
calc_diversity_norm <- function(counts_vec, s_max) {
  counts_vec <- counts_vec[counts_vec > 0]
  if (length(counts_vec) == 0 || is.na(s_max) || s_max <= 1) {
    return(tibble(richness = 0, shannon = 0, shannon_norm = 0, simpson = 0))
  }
  p <- counts_vec / sum(counts_vec)
  h <- -sum(p * log(p))
  tibble(
    richness     = as.numeric(length(p)),
    shannon      = h,
    shannon_norm = h / log(s_max),
    simpson      = 1 - sum(p^2)
  )
}

all_trials_grid <- df %>%
  filter(type %in% names(phase_map)) %>%
  distinct(sub, pic, pic_key, label, type, phase) %>%
  crossing(group_name = tag_groups_target)

all_div_by_group_df <- tags_long %>%
  mutate(full_tag = paste0(group_name, "::", tag)) %>%
  count(sub, pic, pic_key, label, type, phase, group_name, full_tag, name = "n") %>%
  group_by(sub, pic, pic_key, label, type, phase, group_name) %>%
  summarise(n_vec = list(n), .groups = "drop") %>%
  left_join(s_max_tbl %>% select(pic_key, group_name, s_max), by = c("pic_key", "group_name")) %>%
  mutate(div = map2(n_vec, s_max, calc_diversity_norm)) %>%
  unnest(div) %>%
  select(-n_vec) %>%
  mutate(group_name = factor(group_name, levels = tag_groups_target)) %>%
  right_join(
    all_trials_grid %>% mutate(group_name = factor(group_name, levels = tag_groups_target)),
    by = c("sub", "pic", "pic_key", "label", "type", "phase", "group_name")
  ) %>%
  mutate(
    across(c(richness, shannon, shannon_norm, simpson), ~ replace_na(.x, 0)),
    cond = factor(as.character(label), levels = c(test_conds, "CON"))
  )

all_div_combined_df <- all_div_by_group_df %>%
  group_by(sub, pic, pic_key, label, type, phase, cond) %>%
  summarise(
    richness_sum      = sum(richness, na.rm = TRUE),
    shannon_norm_mean = mean(shannon_norm, na.rm = TRUE),
    simpson_mean      = mean(simpson, na.rm = TRUE),
    .groups = "drop"
  )

exp_div_combined_df <- all_div_combined_df %>%
  filter(cond %in% test_conds) %>%
  mutate(cond = factor(cond, levels = test_conds))

# ========================== 5. LMM: cond * phase (sub and pic random intercepts) ==========================
run_phase_diversity_lmm <- function(data, metric_col = "shannon_norm_mean", tag = "") {
  cat(sprintf("\n================ Diversity LMM [%s]: %s ~ cond * phase ================\n", tag, metric_col))
  fml <- as.formula(paste0(metric_col, " ~ cond * phase + (1 | sub) + (1 | pic)"))
  mod <- lmer(fml, data = data, REML = TRUE)
  if (isSingular(mod)) {
    message(sprintf("[%s] Singular fit detected; refitting with (1 | sub) only.", tag))
    mod <- lmer(as.formula(paste0(metric_col, " ~ cond * phase + (1 | sub)")), data = data, REML = TRUE)
  }
  
  print(anova(mod))
  print(eta_squared(mod, partial = TRUE))
  
  cat("\n--- Pre vs. post within condition (Bonferroni) ---\n")
  emm_phase <- emmeans(mod, ~ phase | cond)
  print(
    as.data.frame(pairs(emm_phase, adjust = "bonferroni")) %>%
      mutate(cohens_d = estimate / sigma(mod))
  )
  
  cat("\n--- Pairwise comparisons across 4 conditions within phase (Bonferroni) ---\n")
  emm_cond <- emmeans(mod, ~ cond | phase)
  print(
    as.data.frame(pairs(emm_cond, adjust = "bonferroni")) %>%
      mutate(cohens_d = estimate / sigma(mod))
  )
  
  invisible(list(model = mod, emm_phase = emm_phase, emm_cond = emm_cond))
}

res_div_combined <- run_phase_diversity_lmm(exp_div_combined_df, "shannon_norm_mean", "combined")

res_div_by_group <- map(set_names(tag_groups_target), function(g) {
  dat_g <- all_div_by_group_df %>%
    filter(group_name == g, cond %in% test_conds) %>%
    mutate(cond = factor(cond, levels = test_conds))
  run_phase_diversity_lmm(dat_g, "shannon_norm", g)
})

post_with_con_df <- all_div_combined_df %>%
  filter(type == "create") %>%
  mutate(cond = factor(as.character(label), levels = c("CON", test_conds)))

if (any(post_with_con_df$cond == "CON")) {
  mod_post_con <- lmer(
    shannon_norm_mean ~ cond + (1 | sub) + (1 | pic),
    data = post_with_con_df,
    REML = TRUE
  )
  if (isSingular(mod_post_con)) {
    mod_post_con <- lmer(
      shannon_norm_mean ~ cond + (1 | sub),
      data = post_with_con_df,
      REML = TRUE
    )
  }
  cat("\n--- Post (create) phase: 4 experimental conditions vs. CON (Bonferroni) ---\n")
  print(contrast(
    emmeans(mod_post_con, "cond"),
    method = "trt.vs.ctrl",
    ref = "CON",
    adjust = "bonferroni"
  ))
}

# ========================== 6. Plot (Pre vs. Post facets + CON dashed reference) ==========================
subj_div_df <- exp_div_combined_df %>%
  group_by(sub, phase, cond) %>%
  summarise(shannon_norm_sub = mean(shannon_norm_mean, na.rm = TRUE), .groups = "drop")

div_phase_sum <- subj_div_df %>%
  group_by(phase, cond) %>%
  summarise(
    n    = sum(!is.na(shannon_norm_sub)),
    mean = mean(shannon_norm_sub, na.rm = TRUE),
    sd   = sd(shannon_norm_sub, na.rm = TRUE),
    se   = sd / sqrt(n),
    .groups = "drop"
  )

# Compute CON mean in the post (create) phase across subject-picture trials
con_post_ref <- all_div_combined_df %>%
  filter(cond == "CON", type == "create") %>%
  summarise(
    n        = sum(!is.na(shannon_norm_mean)),
    phase    = factor("post", levels = c("pre", "post")),
    con_mean = mean(shannon_norm_mean, na.rm = TRUE),
    con_sd   = sd(shannon_norm_mean, na.rm = TRUE),
    con_se   = con_sd / sqrt(n)
  )

con_label_df <- con_post_ref %>%
  mutate(
    # Right-aligned anchor at x = 4.48 with a short dashed legend segment to its left
    x_text    = 4.48,
    x_seg1    = 3.8,
    x_seg2    = 4.2,
    y_pos     = 1.0,
    label_txt = "CON"
  )

p_div_phase <- ggplot(exp_div_combined_df, aes(x = cond, y = shannon_norm_mean, color = cond)) +
  geom_jitter(width = 0.16, alpha = 0.25, size = 1.4) +
  geom_hline(
    data = con_post_ref,
    aes(yintercept = con_mean),
    color = cond_colors[["CON"]],
    linetype = "dashed",
    linewidth = 0.9
  ) +
  geom_segment(
    data = con_label_df,
    aes(x = x_seg1, xend = x_seg2, y = y_pos, yend = y_pos),
    inherit.aes = FALSE,
    color = cond_colors[["CON"]],
    linetype = "dashed",
    linewidth = 0.9
  ) +
  geom_text(
    data = con_label_df,
    aes(x = x_text, y = y_pos, label = label_txt),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 0.5,
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  geom_errorbar(
    data = div_phase_sum,
    aes(x = cond, ymin = mean - sd, ymax = mean + sd),
    inherit.aes = FALSE, width = 0.20, linewidth = 0.9, color = "black"
  ) +
  geom_point(
    data = div_phase_sum,
    aes(x = cond, y = mean, fill = cond),
    inherit.aes = FALSE, shape = 21, size = 3.5, color = "black", stroke = 0.9
  ) +
  facet_wrap(
    ~ phase,
    nrow = 1,
    labeller = as_labeller(c(
      pre  = "Imitation / Presence Phase",
      post = "Creation Phase"
    ))
  ) +
  scale_color_manual(values = cond_colors[test_conds]) +
  scale_fill_manual(values = cond_colors[test_conds]) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(
    x = NULL,
    y = "Categories Diversity (Normalized Shannon)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.margin = margin(t = 24, r = 10, b = 8, l = 10),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.title.y = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black")
  )

print(p_div_phase)
ggsave(
  file.path(output_dir, "Fig_diversity_norm_cond_by_phase.png"),
  p_div_phase, width = 9.2, height = 4.6, dpi = 300
)