library(readxl)
library(tidyverse)
library(ggwordcloud)
library(cowplot)
library(patchwork)
library(RColorBrewer)

# ========================== 1. Parameters and input ==========================
data_dir    <- Sys.getenv("DATA_DIR", unset = "data")
output_dir  <- Sys.getenv("OUTPUT_DIR", unset = file.path("outputs", "figures"))
file_path   <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

group_order <- c("IC", "PC", "IO", "PO", "CON")
pic_levels  <- c("first", "second", "third", "fourth", "fifth")

# ========================== 2. Data loading and preprocessing ==========================
df <- read_excel(file_path)

df_cleaned <- df %>%
  group_by(sub, label, pic) %>%
  filter(
    if (first(as.character(label)) == "CON") {
      any(type == "create")
    } else {
      (any(type %in% c("imitate", "baseline")) & any(type == "create"))
    }
  ) %>%
  ungroup() %>%
  mutate(
    label = factor(as.character(label), levels = group_order),
    pic   = factor(as.character(pic), levels = pic_levels)
  )

expand_tag_col <- function(data, tag_col = "tags_event_tags") {
  data %>%
    mutate(.tag_raw = if_else(is.na(.data[[tag_col]]), "", as.character(.data[[tag_col]]))) %>%
    separate_rows(.tag_raw, sep = "\\s*\\|\\s*") %>%
    mutate(rater_topic_eng = str_trim(.tag_raw)) %>%
    filter(rater_topic_eng != "") %>%
    select(-.tag_raw)
}

df_specific_types <- df_cleaned %>%
  filter(
    (label %in% c("IC", "IO") & type == "imitate") |
      (label %in% c("PC", "PO") & type == "baseline") |
      (label == "CON" & type == "create")
  ) %>%
  expand_tag_col("tags_event_tags")

df_create_all <- df_cleaned %>%
  filter(type == "create") %>%
  expand_tag_col("tags_event_tags")

# ========================== 3. Pie + word-cloud grid helpers ==========================
build_shared_color_map <- function(..., other_label = "Unknown", other_color = "#D3D3D3", seed = 42) {
  dfs <- list(...)
  all_topics <- map(dfs, ~ .x %>%
                      filter(!is.na(rater_topic_eng), rater_topic_eng != "") %>%
                      pull(rater_topic_eng) %>%
                      as.character()) %>%
    unlist() %>%
    unique() %>%
    sort()
  
  topics_with_other <- c(all_topics, other_label)
  n_col <- length(topics_with_other)
  
  set.seed(seed)
  base_colors <- colorRampPalette(brewer.pal(12, "Paired"))(n_col)
  color_map <- setNames(base_colors, topics_with_other)
  color_map[other_label] <- other_color
  color_map
}

generate_pie_wordcloud <- function(data, title_prefix, use_creativity = FALSE, output_path, color_map = NULL) {
  group_order         <- c("IC", "PC", "IO", "PO", "CON")
  pic_levels          <- c("first", "second", "third", "fourth", "fifth")
  label_display_names <- c("IC", "PC", "IO", "PO", "CON")
  has_creativity      <- "creativity" %in% colnames(data)
  
  if (is.null(color_map)) {
    color_map <- build_shared_color_map(data)
  }
  
  # Deduplicate by subject, condition, picture, and tag
  df_unique_sub <- data %>%
    filter(!is.na(rater_topic_eng), rater_topic_eng != "") %>%
    {
      if (has_creativity) arrange(., sub, label, pic, rater_topic_eng, desc(creativity))
      else arrange(., sub, label, pic, rater_topic_eng)
    } %>%
    distinct(sub, label, pic, rater_topic_eng, .keep_all = TRUE)
  
  # Pie chart data (top 10; remainder grouped into Unknown)
  df_pie <- df_unique_sub %>%
    count(label, pic, rater_topic_eng, name = "count") %>%
    group_by(label, pic) %>%
    mutate(
      proportion = count / sum(count),
      rank       = rank(-count, ties.method = "first"),
      rater_topic_display = if_else(rank > 10, "Unknown", as.character(rater_topic_eng))
    ) %>%
    group_by(label, pic, rater_topic_display) %>%
    summarise(
      count      = sum(count),
      proportion = sum(proportion),
      .groups    = "drop"
    )
  
  # Word-cloud data (top 10)
  if (use_creativity && has_creativity) {
    df_cloud <- df_unique_sub %>%
      group_by(label, pic, rater_topic_eng) %>%
      summarise(
        avg_creativity = mean(creativity, na.rm = TRUE),
        count          = n(),
        .groups        = "drop"
      ) %>%
      group_by(label, pic) %>%
      slice_max(order_by = avg_creativity, n = 10, with_ties = FALSE) %>%
      ungroup()
  } else {
    df_cloud <- df_unique_sub %>%
      count(label, pic, rater_topic_eng, name = "count") %>%
      group_by(label, pic) %>%
      slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
      ungroup()
  }
  
  df_cloud <- df_cloud %>%
    mutate(
      label = factor(label, levels = group_order),
      pic   = factor(pic, levels = pic_levels)
    )
  
  top_topics <- df_pie %>%
    group_by(label, pic) %>%
    slice_max(order_by = proportion, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(percentage = round(proportion * 100, 2))
  
  cat("\n--- Top topic in each pie chart ---\n")
  print(as.data.frame(top_topics))
  
  # Overlay pie and word-cloud panels
  my_blue_gradient <- c(
    "#2e5073", "#3b5b7b", "#476684", "#54718c", "#607c94",
    "#6d879d", "#7991a5", "#869cae", "#92a7b6", "#9fb2be",
    "#abbdc7", "#b8c8cf"
  )
  
  plot_list <- list()
  for (l in group_order) {
    row_list <- list()
    for (p in pic_levels) {
      pie_data   <- df_pie %>% filter(label == l, pic == p)
      cloud_data <- df_cloud %>% filter(label == l, pic == p)
      
      if (nrow(cloud_data) > 0) {
        p_cloud <- ggplot(cloud_data, aes(label = rater_topic_eng, size = count, color = count)) +
          geom_text_wordcloud_area(shape = "circle", grid_size = 0.5, seed = 42) +
          scale_size_area(max_size = 40) +
          scale_color_gradientn(colors = rev(my_blue_gradient)) +
          theme_void()
      } else {
        p_cloud <- ggplot() + theme_void()
      }
      
      p_pie <- ggplot(pie_data, aes(x = "", y = proportion, fill = rater_topic_display)) +
        geom_bar(stat = "identity", width = 1, alpha = 0.35) +
        coord_polar("y", start = 0) +
        scale_fill_manual(values = color_map, drop = FALSE) +
        theme_void() +
        theme(legend.position = "none")
      
      row_list[[p]] <- cowplot::ggdraw() +
        cowplot::draw_plot(p_pie) +
        cowplot::draw_plot(p_cloud)
    }
    plot_list[[l]] <- row_list
  }
  
  # Assemble 5x5 grid
  row_plots <- lapply(seq_along(group_order), function(i) {
    l <- group_order[i]
    patchwork::wrap_plots(plot_list[[l]], nrow = 1, ncol = 5) +
      patchwork::plot_annotation(
        title = label_display_names[i],
        theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
      )
  })
  
  final_plot <- patchwork::wrap_plots(row_plots, ncol = 1) +
    patchwork::plot_annotation(
      title = title_prefix,
      theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
    )
  
  ggsave(output_path, final_plot, width = 30, height = 28, dpi = 300, limitsize = FALSE)
  cat("Success! File saved to:", output_path, "\n")
  invisible(final_plot)
}

# ========================== 4. Plotting ==========================
shared_event_colors <- build_shared_color_map(df_specific_types, df_create_all)

plot_a <- generate_pie_wordcloud(
  data           = df_specific_types,
  title_prefix   = "Imitation/Presence Phase (Event Tags)",
  use_creativity = FALSE,
  output_path    = file.path(output_dir, "learning_pie_wordcloud.png"),
  color_map      = shared_event_colors
)

plot_b <- generate_pie_wordcloud(
  data           = df_create_all,
  title_prefix   = "Creation Phase (Event Tags)",
  use_creativity = FALSE,
  output_path    = file.path(output_dir, "all_create_pie_wordcloud.png"),
  color_map      = shared_event_colors
)