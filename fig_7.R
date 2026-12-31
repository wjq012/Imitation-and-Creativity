# ----------------------------------------------------------------------
# Creative imitation analysis & K-means clustering
# ----------------------------------------------------------------------

library(readxl)
library(tidyverse)
library(patchwork)
library(ggplot2)
library(ggdist)
library(nnet)
library(rcompanion)
library(writexl)
library(cluster)
library(mclust)

data_dir   <- Sys.getenv("DATA_DIR", unset = "data")
output_dir <- Sys.getenv("OUTPUT_DIR", unset = "outputs")
fig_dir    <- file.path(output_dir, "figures")
file_path  <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. Creative imitation pairing and summaries
# ==============================================================================

df <- read_excel(file_path)

df_cleaned <- df %>%
  group_by(sub, label, pic) %>%
  filter(
    if (unique(label) == "CON") {
      any(type == "create")
    } else {
      (any(type %in% c("imitate", "baseline")) & any(type == "create"))
    }
  ) %>%
  ungroup()

select_best_row <- function(group, type_val) {
  subset <- group %>% filter(type == type_val)
  if (nrow(subset) == 0) return(NULL)
  subset <- subset %>% arrange(desc(creativity), inside_similarity)
  return(subset[1, ])
}

IC_result <- df_cleaned %>%
  filter(label == "IC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    imitate_best <- select_best_row(.x, "imitate")
    create_best  <- select_best_row(.x, "create")
    bind_rows(imitate_best, create_best)
  }) %>%
  bind_rows()

IC_paired <- df_cleaned %>%
  filter(label == "IC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    group_keys_val <- .y
    imitate_best   <- select_best_row(.x, "imitate")
    create_best    <- select_best_row(.x, "create")
    
    if (!is.null(imitate_best) && !is.null(create_best)) {
      tibble(
        sub                      = group_keys_val$sub,
        pic                      = group_keys_val$pic,
        imitate_distance         = imitate_best$distance,
        imitate_creativity       = imitate_best$creativity,
        create_creativity        = create_best$creativity,
        create_inside_similarity = create_best$inside_similarity,
        create_distance          = create_best$distance
      )
    }
  }, .keep = TRUE) %>%
  bind_rows()

PC_result <- df_cleaned %>%
  filter(label == "PC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    baseline_best <- select_best_row(.x, "baseline")
    create_best   <- select_best_row(.x, "create")
    bind_rows(baseline_best, create_best)
  }) %>%
  bind_rows()

PC_paired <- df_cleaned %>%
  filter(label == "PC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    group_keys_val <- .y
    baseline_best  <- select_best_row(.x, "baseline")
    create_best    <- select_best_row(.x, "create")
    
    if (!is.null(baseline_best) && !is.null(create_best)) {
      tibble(
        sub                      = group_keys_val$sub,
        pic                      = group_keys_val$pic,
        baseline_distance        = baseline_best$distance,
        baseline_creativity      = baseline_best$creativity,
        create_creativity        = create_best$creativity,
        create_inside_similarity = create_best$inside_similarity,
        create_distance          = create_best$distance
      )
    }
  }, .keep = TRUE) %>%
  bind_rows()

result_df <- bind_rows(IC_result, PC_result)

distance_labels <- c(
  "0" = "Stimulus-driven Content",
  "1" = "Exemplar Simplification",
  "2" = "Exemplar Reproduction",
  "3" = "Near Creative Imitation",
  "4" = "Moderate Creative Imitation",
  "5" = "Far Creative Imitation",
  "6" = "New Category"
)

IC_summary <- IC_paired %>%
  mutate(distance_label = distance_labels[as.character(imitate_distance)]) %>%
  group_by(imitate_distance, distance_label) %>%
  summarise(
    count = n(),
    mean  = mean(create_creativity, na.rm = TRUE),
    sd    = sd(create_creativity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(imitate_distance)
print(IC_summary)

PC_summary <- PC_paired %>%
  mutate(distance_label = distance_labels[as.character(baseline_distance)]) %>%
  group_by(baseline_distance, distance_label) %>%
  summarise(
    count = n(),
    mean  = mean(create_creativity, na.rm = TRUE),
    sd    = sd(create_creativity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(baseline_distance)
print(PC_summary)

# ==============================================================================
# 2. Visualization (IC & PC distance-creativity-similarity plots)
# ==============================================================================

text_colors <- c(
  "0" = "#8B1A1A",
  "1" = "#8B0A50",
  "2" = "#483D8B",
  "3" = "#008B8B",
  "4" = "#2E8B57",
  "5" = "#8B864E",
  "6" = "#8B4513"
)

stats_labels_p1 <- IC_summary %>%
  mutate(
    x           = imitate_distance,
    y           = 9,
    label_text  = paste0("M = ", round(mean, 2), "\nSD = ", round(sd, 2)),
    color_group = as.character(imitate_distance)
  )

stats_labels_p2 <- PC_summary %>%
  mutate(
    x           = baseline_distance,
    y           = 9,
    label_text  = paste0("M = ", round(mean, 2), "\nSD = ", round(sd, 2)),
    color_group = as.character(baseline_distance)
  )

bg_colors <- c(
  "0" = "#FFE4E1",
  "1" = "#FFF0F5",
  "2" = "#E6E6FA",
  "3" = "#E0FFFF",
  "4" = "#F0FFF0",
  "5" = "#FFFACD",
  "6" = "#FFEFD5"
)

IC_paired <- IC_paired %>%
  mutate(
    sim_group = case_when(
      create_inside_similarity > 7  ~ "similarity > 7",
      create_inside_similarity >= 3 ~ "similarity 3~7",
      create_inside_similarity < 3  ~ "similarity < 3",
      TRUE ~ NA_character_
    )
  )

PC_paired <- PC_paired %>%
  mutate(
    sim_group = case_when(
      create_inside_similarity > 7  ~ "similarity > 7",
      create_inside_similarity >= 3 ~ "similarity 3~7",
      create_inside_similarity < 3  ~ "similarity < 3",
      TRUE ~ NA_character_
    )
  )

sim_colors <- c(
  "similarity > 7"   = "black",
  "similarity 3~7" = "#FFD700",
  "similarity < 3"   = "#228B22"
)

p1 <- ggplot() +
  geom_rect(aes(xmin = -0.5, xmax = 0.5, ymin = -Inf, ymax = Inf), fill = bg_colors["0"], alpha = 0.3) +
  geom_rect(aes(xmin = 0.5,  xmax = 1.5, ymin = -Inf, ymax = Inf), fill = bg_colors["1"], alpha = 0.3) +
  geom_rect(aes(xmin = 1.5,  xmax = 2.5, ymin = -Inf, ymax = Inf), fill = bg_colors["2"], alpha = 0.3) +
  geom_rect(aes(xmin = 2.5,  xmax = 3.5, ymin = -Inf, ymax = Inf), fill = bg_colors["3"], alpha = 0.3) +
  geom_rect(aes(xmin = 3.5,  xmax = 4.5, ymin = -Inf, ymax = Inf), fill = bg_colors["4"], alpha = 0.3) +
  geom_rect(aes(xmin = 4.5,  xmax = 5.5, ymin = -Inf, ymax = Inf), fill = bg_colors["5"], alpha = 0.3) +
  geom_rect(aes(xmin = 5.5,  xmax = 6.5, ymin = -Inf, ymax = Inf), fill = bg_colors["6"], alpha = 0.3) +
  geom_text(
    data = stats_labels_p1,
    aes(x = x, y = y, label = label_text),
    color = text_colors[stats_labels_p1$color_group],
    size = 3.2, fontface = "bold", lineheight = 0.9, vjust = 0.5
  ) +
  geom_jitter(
    data = IC_paired,
    aes(x = imitate_distance, y = create_creativity, color = sim_group),
    width = 0.15, height = 0.15, size = 2, alpha = 0.7
  ) +
  scale_color_manual(
    values = sim_colors,
    name   = "Similarity (Creation Phase)",
    breaks = c("similarity > 7", "similarity 3~7", "similarity < 3"),
    labels = c("High Similarity (> 7)", "Medium Similarity (3-7)", "Low Similarity (< 3)")
  ) +
  scale_x_continuous(breaks = 0:6, labels = str_wrap(distance_labels, width = 10)) +
  scale_y_continuous(limits = c(3, 9), breaks = seq(3, 9, 1)) +
  labs(
    title = "Imitation Phase (7 levels) -> Creation Phase (Creativity & Similarity)",
    x = "", y = "Creativity (Creation Phase)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(face = "bold", hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(face = "bold", size = 12),
    legend.text = element_text(face = "bold", size = 11),
    legend.title = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    legend.position = "right"
  ) +
  coord_cartesian(xlim = c(-0.19, 6.19))

p2 <- ggplot() +
  geom_rect(aes(xmin = -0.5, xmax = 0.5, ymin = -Inf, ymax = Inf), fill = bg_colors["0"], alpha = 0.3) +
  geom_rect(aes(xmin = 0.5,  xmax = 1.5, ymin = -Inf, ymax = Inf), fill = bg_colors["1"], alpha = 0.3) +
  geom_rect(aes(xmin = 1.5,  xmax = 2.5, ymin = -Inf, ymax = Inf), fill = bg_colors["2"], alpha = 0.3) +
  geom_rect(aes(xmin = 2.5,  xmax = 3.5, ymin = -Inf, ymax = Inf), fill = bg_colors["3"], alpha = 0.3) +
  geom_rect(aes(xmin = 3.5,  xmax = 4.5, ymin = -Inf, ymax = Inf), fill = bg_colors["4"], alpha = 0.3) +
  geom_rect(aes(xmin = 4.5,  xmax = 5.5, ymin = -Inf, ymax = Inf), fill = bg_colors["5"], alpha = 0.3) +
  geom_rect(aes(xmin = 5.5,  xmax = 6.5, ymin = -Inf, ymax = Inf), fill = bg_colors["6"], alpha = 0.3) +
  geom_text(
    data = stats_labels_p2,
    aes(x = x, y = y, label = label_text),
    color = text_colors[stats_labels_p2$color_group],
    size = 3.2, fontface = "bold", lineheight = 0.9, vjust = 0.5
  ) +
  geom_jitter(
    data = PC_paired,
    aes(x = baseline_distance, y = create_creativity, color = sim_group),
    width = 0.15, height = 0.15, size = 2, alpha = 0.7
  ) +
  scale_color_manual(
    values = sim_colors,
    name   = "Similarity (Creation Phase)",
    breaks = c("similarity > 7", "similarity 3~7", "similarity < 3"),
    labels = c("High Similarity (> 7)", "Medium Similarity (3-7)", "Low Similarity (< 3)")
  ) +
  scale_x_continuous(breaks = 0:6, labels = str_wrap(distance_labels, width = 10)) +
  scale_y_continuous(limits = c(3, 9), breaks = seq(3, 9, 1)) +
  labs(
    title = "Presence Phase (7 levels) -> Creation Phase (Creativity & Similarity)",
    x = "", y = "Creativity (Creation Phase)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(face = "bold", hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(face = "bold", size = 12),
    legend.text = element_text(face = "bold", size = 11),
    legend.title = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    legend.position = "right"
  ) +
  coord_cartesian(xlim = c(-0.19, 6.19))

p_combined <- p1 / p2 + plot_layout(guides = "collect") + theme(legend.position = "right")
print(p_combined)

ggsave(
  file.path(fig_dir, "creativity_distance_analysis_corrected.png"),
  p_combined, width = 14, height = 12, dpi = 300
)
cat("\nSaved combined distance-creativity plot.\n")

# ==============================================================================
# 3. Statistical tests and hypothesis checks
# ==============================================================================

cat("\n======================================================\n")
cat("Hypothesis 1: effect of phase (IC vs. PC) on distance distribution\n")
cat("======================================================\n")

df_cross_IC  <- IC_paired %>% select(sub, pic, distance = imitate_distance) %>% mutate(Condition = "Imitation")
df_cross_PC  <- PC_paired %>% select(sub, pic, distance = baseline_distance) %>% mutate(Condition = "Presence")
df_cross_all <- bind_rows(df_cross_IC, df_cross_PC) %>%
  mutate(distance_factor = factor(distance, levels = 0:6, labels = distance_labels))

chisq_table <- table(df_cross_all$Condition, df_cross_all$distance_factor)
cat("--- Contingency table ---\n")
print(chisq_table)

chisq_res <- chisq.test(chisq_table)
print(chisq_res)
cat("Cramer's V: ", cramerV(chisq_table), "\n")

cat("\n--- Standardized Pearson residuals ---\n")
print(chisq_res$residuals)

cat("\n======================================================\n")
cat("Hypothesis 2: effect of transformation distance on subsequent creativity\n")
cat("======================================================\n")

df_anova_IC <- IC_paired %>%
  mutate(distance_factor = factor(imitate_distance, levels = 0:6, labels = distance_labels))

anova_res <- aov(create_creativity ~ distance_factor, data = df_anova_IC)
cat("--- ANOVA (IC) ---\n")
print(summary(anova_res))

cat("--- Tukey HSD (IC) ---\n")
tukey_df <- as.data.frame(TukeyHSD(anova_res)$distance_factor)
print(head(tukey_df, 20))

cat("\n======================================================\n")
cat("Baseline check: ANOVA on PC\n")
cat("======================================================\n")

df_anova_PC <- PC_paired %>%
  mutate(distance_factor = factor(baseline_distance, levels = 0:6, labels = distance_labels))

anova_res_PC <- aov(create_creativity ~ distance_factor, data = df_anova_PC)
cat("--- ANOVA (PC) ---\n")
print(summary(anova_res_PC))

cat("--- Tukey HSD (PC) ---\n")
tukey_df_PC <- as.data.frame(TukeyHSD(anova_res_PC)$distance_factor)
print(head(tukey_df_PC, 20))

cat("\n======================================================\n")
cat("Hypothesis 3: creativity vs. similarity in Exemplar Reproduction\n")
cat("======================================================\n")

df_repro <- IC_paired %>% filter(imitate_distance == 2)

if (nrow(df_repro) > 0) {
  repro_cor <- cor.test(df_repro$create_creativity, df_repro$create_inside_similarity, method = "spearman")
  print(repro_cor)
  
  df_high_cre_repro <- df_repro %>% filter(create_creativity > 6)
  if (nrow(df_high_cre_repro) > 0) {
    prop_yellow_black <- sum(df_high_cre_repro$create_inside_similarity >= 3) / nrow(df_high_cre_repro)
    cat("Share of high-creativity items with similarity >= 3: ",
        round(prop_yellow_black * 100, 2), "%\n")
  }
} else {
  cat("Insufficient sample size for Exemplar Reproduction.\n")
}

cat("\n======================================================\n")
cat("Hypothesis 4: probability of novel, high-creativity outcomes\n")
cat("======================================================\n")

df_anova_IC <- df_anova_IC %>%
  mutate(is_novel_high = ifelse(create_creativity > 6 & create_inside_similarity < 3, 1, 0))

log_model <- glm(is_novel_high ~ distance_factor, data = df_anova_IC, family = binomial)
cat("--- Binomial logistic regression ---\n")
print(summary(log_model))

# ==============================================================================
# 4. K-means clustering
# ==============================================================================

cat("\nCleaned rows:", nrow(df_cleaned), "\n")

IC_data <- df_cleaned %>%
  filter(label == "IC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    im <- select_best_row(.x, "imitate")
    cr <- select_best_row(.x, "create")
    if (!is.null(im) && !is.null(cr)) {
      tibble(
        test                     = "IC",
        sub                      = .y$sub,
        pic                      = .y$pic,
        first_distance           = im$distance,
        first_creativity         = im$creativity,
        create_creativity        = cr$creativity,
        create_inside_similarity = cr$inside_similarity,
        create_distance          = cr$distance,
        content                  = cr$content
      )
    }
  }, .keep = TRUE) %>%
  bind_rows()

PC_data <- df_cleaned %>%
  filter(label == "PC") %>%
  group_by(sub, pic) %>%
  group_map(~ {
    bl <- select_best_row(.x, "baseline")
    cr <- select_best_row(.x, "create")
    if (!is.null(bl) && !is.null(cr)) {
      tibble(
        test                     = "PC",
        sub                      = .y$sub,
        pic                      = .y$pic,
        first_distance           = bl$distance,
        first_creativity         = bl$creativity,
        create_creativity        = cr$creativity,
        create_inside_similarity = cr$inside_similarity,
        create_distance          = cr$distance,
        content                  = cr$content
      )
    }
  }, .keep = TRUE) %>%
  bind_rows()

data_df <- bind_rows(IC_data, PC_data)
cat("Paired rows:", nrow(data_df), "\n")

features  <- c("first_distance", "create_inside_similarity", "create_creativity")
X         <- data_df %>% select(all_of(features)) %>% drop_na()
valid_idx <- which(complete.cases(data_df[, features]))
data_clean <- data_df[valid_idx, ] %>% mutate(index = row_number())

cat("\nValid samples:", nrow(X), "\n")

X_scaled <- scale(X)
k_range  <- 2:7
results  <- data.frame(k = k_range, inertia = NA, silhouette = NA)

for (i in seq_along(k_range)) {
  kk <- k_range[i]
  set.seed(42)
  km <- kmeans(X_scaled, centers = kk, nstart = 10)
  results$inertia[i] <- km$tot.withinss
  sil <- mean(silhouette(km$cluster, dist(X_scaled))[, 3])
  results$silhouette[i] <- sil
  cat(sprintf("K=%d: Inertia=%.2f, Silhouette=%.3f\n", kk, results$inertia[i], results$silhouette[i]))
}

optimal_k <- 4
set.seed(42)
kmeans_result <- kmeans(X_scaled, centers = optimal_k, nstart = 10)
data_clean$cluster <- kmeans_result$cluster

cluster_stats <- data_clean %>%
  group_by(cluster) %>%
  summarise(
    n               = n(),
    IC_n            = sum(test == "IC"),
    PC_n            = sum(test == "PC"),
    first_dist_mean = mean(first_distance),
    first_dist_sd   = sd(first_distance),
    inside_sim_mean = mean(create_inside_similarity),
    inside_sim_sd   = sd(create_inside_similarity),
    creativity_mean = mean(create_creativity),
    creativity_sd   = sd(create_creativity),
    .groups = "drop"
  ) %>%
  arrange(cluster)

cat("\nCluster summary:\n")
print(cluster_stats)

cluster_summary <- data_clean %>%
  group_by(cluster) %>%
  summarise(
    m_dist = mean(first_distance, na.rm = TRUE),
    m_cre  = mean(create_creativity, na.rm = TRUE),
    m_sim  = mean(create_inside_similarity, na.rm = TRUE),
    .groups = "drop"
  )

cluster_mapping <- cluster_summary %>%
  mutate(label = case_when(
    m_dist >= 3.5 ~ "Distant Divergers",
    m_dist <= 1.5 ~ "Superficial Imitators",
    m_cre  >= 6.5 ~ "Creative Adaptors",
    TRUE          ~ "Exemplar Reproducers"
  ))

if (length(unique(cluster_mapping$label)) < 4) {
  cluster_mapping$label <- paste0(
    "Pattern_", 1:4,
    " (D:", round(cluster_mapping$m_dist, 1),
    ", C:", round(cluster_mapping$m_cre, 1), ")"
  )
}

data_clean <- data_clean %>%
  select(-any_of("cluster_label")) %>%
  left_join(cluster_mapping %>% select(cluster, label), by = "cluster") %>%
  rename(cluster_label = label)

data_clean$cluster_label <- factor(
  data_clean$cluster,
  levels = c(1, 2, 3, 4),
  labels = c(
    "Exemplar Reproducers",
    "Distant Divergers",
    "Creative Adaptors",
    "Superficial Imitators"
  )
)

# ==============================================================================
# 5. Export clustering results
# ==============================================================================

viz_data <- data_clean %>%
  select(
    sub, test, pic,
    first_distance,
    inside_similarity = create_inside_similarity,
    creativity = create_creativity,
    cluster,
    cluster_label,
    any_of("content")
  )

write_csv(viz_data, file.path(output_dir, "cluster_results_for_viz.csv"))
cat("\nSaved cluster_results_for_viz.csv\n")

write_xlsx(
  list(ClusterResults = viz_data, ClusterStats = cluster_stats),
  path = file.path(output_dir, "cluster_analysis_results.xlsx")
)
cat("Saved cluster_analysis_results.xlsx\n")

# ==============================================================================
# 6. K-selection diagnostic plot
# ==============================================================================

png(file.path(fig_dir, "cluster_k_evaluation.png"), width = 10, height = 5, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.8, 1.5, 1.5))

idx_k4 <- which(results$k == 4)

plot(results$k, results$inertia, type = "b",
     col = "black", pch = 19, lwd = 1.8,
     xlab = "K", ylab = "Inertia", main = "")
if (length(idx_k4) > 0) {
  points(results$k[idx_k4], results$inertia[idx_k4],
         pch = 21, col = "red", bg = NA, cex = 2.4, lwd = 2.8)
}

plot(results$k, results$silhouette, type = "b",
     col = "black", pch = 19, lwd = 1.8,
     xlab = "K", ylab = "Silhouette Score", main = "")
if (length(idx_k4) > 0) {
  points(results$k[idx_k4], results$silhouette[idx_k4],
         pch = 21, col = "red", bg = NA, cex = 2.4, lwd = 2.8)
}

dev.off()

# ==============================================================================
# 7. Probability distributions across transformation levels
# ==============================================================================

cluster_profiles <- data_clean %>%
  group_by(cluster) %>%
  summarise(
    n      = n(),
    dist_m = mean(first_distance, na.rm = TRUE),
    sim_m  = mean(create_inside_similarity, na.rm = TRUE),
    cre_m  = mean(create_creativity, na.rm = TRUE),
    .groups = "drop"
  )
print(cluster_profiles)

dist_levels_chr <- c(
  "0" = "Stimulus-driven Content",
  "1" = "Exemplar Simplification",
  "2" = "Exemplar Reproduction",
  "3" = "Near Creative Imitation",
  "4" = "Moderate Creative Imitation",
  "5" = "Far Creative Imitation",
  "6" = "New Category"
)

cross_df <- data_clean %>%
  mutate(
    level_lbl = factor(
      as.character(first_distance),
      levels = names(dist_levels_chr),
      labels = unname(dist_levels_chr)
    )
  )

tab_counts   <- table(cross_df$level_lbl, cross_df$cluster)
tab_row_prob <- prop.table(tab_counts, margin = 1)
tab_col_prob <- prop.table(tab_counts, margin = 2)

cat("\n--- Counts (Level x Cluster) ---\n"); print(tab_counts)
cat("\n--- Conditional probability P(Cluster | Level, row sum = 1) ---\n"); print(round(tab_row_prob * 100, 2))
cat("\n--- Composition P(Level | Cluster, col sum = 1) ---\n"); print(round(tab_col_prob * 100, 2))

repro_tbl <- cross_df %>%
  filter(first_distance == 2) %>%
  dplyr::count(test, cluster) %>%
  group_by(test) %>%
  mutate(pct = round(n / sum(n) * 100, 2))
cat("\n--- Exemplar Reproduction (Level 2) split across IC vs. PC ---\n")
print(repro_tbl)