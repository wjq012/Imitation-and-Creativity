# Load required libraries
library(readxl)
library(tidyverse)
library(ggpubr)
library(gridExtra)
library(modelr)
library(broom)
library(emmeans)
library(ggplot2)
library(patchwork)
library(dplyr)
library(bruceR)
library(pheatmap)
library(scales)
library(sjPlot)
library(lmerTest)
library(Matrix)
library(lme4)
library(car)
library(carData)
library(MuMIn)

data_dir   <- Sys.getenv("DATA_DIR", unset = "data")
output_dir <- Sys.getenv("OUTPUT_DIR", unset = file.path("outputs", "figures"))
file_path  <- Sys.getenv("DATA_FILE", unset = file.path(data_dir, "data_merged_en.xlsx"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_excel(file_path)

# ==============================================================================
# ========================== MAD robust center & scale =========================
# ==============================================================================
get_robust_center_scale <- function(x, fallback_to_sd = TRUE) {
  xv <- x[!is.na(x) & !is.infinite(x)]
  if (length(xv) == 0) {
    return(list(center = NA_real_, scale = NA_real_, used_fallback = FALSE))
  }
  
  med_val <- median(xv)
  mad_val <- mad(xv, center = med_val, constant = 1.4826, na.rm = TRUE)
  
  used_fallback <- FALSE
  if (is.na(mad_val) || mad_val == 0) {
    if (fallback_to_sd) {
      sd_val <- sd(xv)
      if (!is.na(sd_val) && sd_val > 0) {
        mad_val <- sd_val
        used_fallback <- TRUE
      } else {
        mad_val <- 0
      }
    } else {
      mad_val <- 0
    }
  }
  
  list(
    center = med_val,
    scale = mad_val,
    used_fallback = used_fallback
  )
}

# Build column filter based on Median +/- k * MAD
make_mad_filter <- function(col_name, mode = "above", k = 1.0, strict = TRUE) {
  function(df) {
    x <- df[[col_name]]
    valid_mask <- !is.na(x) & !is.infinite(x)
    dat_v <- df[valid_mask, , drop = FALSE]
    xv <- dat_v[[col_name]]
    
    if (mode == "none" || length(xv) == 0) {
      return(dat_v)
    }
    
    cs <- get_robust_center_scale(xv, fallback_to_sd = TRUE)
    low_b <- cs$center - k * cs$scale
    high_b <- cs$center + k * cs$scale
    
    if (strict) {
      switch(
        mode,
        "within" = dat_v %>% filter(.data[[col_name]] > low_b & .data[[col_name]] < high_b),
        "above"  = dat_v %>% filter(.data[[col_name]] > low_b),
        "below"  = dat_v %>% filter(.data[[col_name]] < high_b),
        dat_v
      )
    } else {
      switch(
        mode,
        "within" = dat_v %>% filter(.data[[col_name]] >= low_b & .data[[col_name]] <= high_b),
        "above"  = dat_v %>% filter(.data[[col_name]] >= low_b),
        "below"  = dat_v %>% filter(.data[[col_name]] <= high_b),
        dat_v
      )
    }
  }
}

# ==============================================================================
# ========================== Configuration =====================================
# ==============================================================================

TEST_FILTERS <- list(
  IC = list(ins_filter = make_mad_filter("imi_ins", mode = "above",  k = 1.0, strict = TRUE)),
  PC = list(ins_filter = make_mad_filter("imi_ins", mode = "within", k = 1.0, strict = TRUE)),
  IO = list(ins_filter = make_mad_filter("imi_ins", mode = "above",  k = 1.0, strict = TRUE)),
  PO = list(ins_filter = make_mad_filter("imi_ins", mode = "within", k = 1.0, strict = TRUE))
)

COND_LABELS <- c(
  IC = "IC: Imitation/creative reappraisal",
  PC = "PC: Presence/creative reappraisal",
  IO = "IO: Imitation/ordinary reappraisal",
  PO = "PO: Presence/ordinary reappraisal"
)

PRIMARY_OUTLIER_MODE <- "sd3"        # Options: "none", "sd3", "mad_k1.5"
SENSITIVITY_MODES    <- c("none", "sd3", "mad_k1.5")
BOOT_R               <- 500
BOOT_SEED            <- 20261218
QUAD_ALPHA           <- 0.05         # Plot vertex and CI only when quadratic p < QUAD_ALPHA and in range

ANALYSIS_CONFIGS <- list(
  IC_ins = list(
    test_label = "IC", data_filter = "df_high_ins_IC", raw_var = "imi_ins",
    var_label = "Similarity", var_short = "ins", output_prefix = "IC_inside",
    plot_style = list(main_color = "#96CCEA", line_color = "#c72228", line_type = "solid", rug_color = "#96CCEA")
  ),
  PC_ins = list(
    test_label = "PC", data_filter = "df_high_ins_PC", raw_var = "imi_ins",
    var_label = "Similarity", var_short = "ins", output_prefix = "PC_inside",
    plot_style = list(main_color = "#96CCEA", line_color = "#f98f34", line_type = "solid", rug_color = "#96CCEA")
  ),
  IO_ins = list(
    test_label = "IO", data_filter = "df_high_ins_IO", raw_var = "imi_ins",
    var_label = "Similarity", var_short = "ins", output_prefix = "IO_inside",
    plot_style = list(main_color = "#96CCEA", line_color = "#c72228", line_type = "dashed", rug_color = "#96CCEA")
  ),
  PO_ins = list(
    test_label = "PO", data_filter = "df_high_ins_PO", raw_var = "imi_ins",
    var_label = "Similarity", var_short = "ins", output_prefix = "PO_inside",
    plot_style = list(main_color = "#96CCEA", line_color = "#f98f34", line_type = "dashed", rug_color = "#96CCEA")
  )
)

RUN_CONFIGS <- c("IC_ins", "PC_ins", "IO_ins", "PO_ins")

# ==============================================================================
# ========================== Preprocessing & outlier helpers ===================
# ==============================================================================

apply_cre_outlier_rule <- function(dat, mode = "sd3") {
  if (mode == "none" || nrow(dat) == 0) return(dat)
  if (mode == "sd3") {
    m_val <- mean(dat$cre_cre, na.rm = TRUE)
    s_val <- sd(dat$cre_cre, na.rm = TRUE)
    if (is.na(s_val) || s_val == 0) return(dat)
    return(dat %>% filter(abs(cre_cre - m_val) <= 3 * s_val))
  }
  if (mode == "mad_k1.5") {
    cs <- get_robust_center_scale(dat$cre_cre, fallback_to_sd = TRUE)
    if (is.na(cs$scale) || cs$scale == 0) return(dat)
    return(dat %>% filter(abs(cre_cre - cs$center) <= 1.5 * cs$scale))
  }
  dat
}

aggregate_data <- function(df, test_label, filters, outlier_mode = PRIMARY_OUTLIER_MODE) {
  df_imi_max <- df %>%
    filter(label == test_label, type %in% c("imitate", "baseline")) %>%
    group_by(sub, pic) %>%
    summarise(
      imi_cre  = max(creativity, na.rm = TRUE),
      imi_surf = max(surface_similarity, na.rm = TRUE),
      imi_ins  = max(inside_similarity, na.rm = TRUE),
      imi_hum  = max(humor, na.rm = TRUE),
      imi_emo  = max(emotion, na.rm = TRUE),
      imi_dis  = max(distance, na.rm = TRUE),
      .groups = "drop"
    )
  
  df_cre_max <- df %>%
    filter(label == test_label, type == "create") %>%
    group_by(sub, pic) %>%
    summarise(
      cre_cre  = max(creativity, na.rm = TRUE),
      cre_surf = max(surface_similarity, na.rm = TRUE),
      cre_ins  = max(inside_similarity, na.rm = TRUE),
      cre_hum  = max(humor, na.rm = TRUE),
      cre_emo  = max(emotion, na.rm = TRUE),
      cre_dis  = max(distance, na.rm = TRUE),
      .groups = "drop"
    )
  
  df_matched_long <- inner_join(df_imi_max, df_cre_max, by = c("sub", "pic"))
  df_base         <- apply_cre_outlier_rule(df_matched_long, mode = outlier_mode)
  df_high_ins     <- filters$ins_filter(df_base)
  
  cat(sprintf(
    "[%s | mode=%s] Matched=%d rows (%d subs) -> Cleaned=%d rows (%d subs) | ins=%d rows (%d subs)\n",
    test_label, outlier_mode,
    nrow(df_matched_long), n_distinct(df_matched_long$sub),
    nrow(df_base), n_distinct(df_base$sub),
    nrow(df_high_ins), n_distinct(df_high_ins$sub)
  ))
  
  list(matched = df_matched_long, clean = df_base, high_ins = df_high_ins)
}

compute_turning_point_boot <- function(dat, x_col, y_col = "cre_cre", R = BOOT_R, seed = BOOT_SEED) {
  d <- dat %>% select(sub, x = all_of(x_col), y = all_of(y_col)) %>% filter(!is.na(x), !is.na(y))
  if (nrow(d) < 10) {
    return(list(
      est = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      obs_min = NA_real_, obs_max = NA_real_, in_range = NA,
      quad_b1 = NA_real_, quad_b2 = NA_real_, quad_p = NA_real_
    ))
  }
  
  obs_rng <- range(d$x, na.rm = TRUE)
  fit_ols <- lm(y ~ x + I(x^2), data = d)
  coefs   <- coef(fit_ols)
  b1      <- unname(coefs["x"])
  b2      <- unname(coefs["I(x^2)"])
  p_quad  <- summary(fit_ols)$coefficients["I(x^2)", "Pr(>|t|)"]
  
  tp_est <- if (!is.na(b2) && abs(b2) > 1e-12) -b1 / (2 * b2) else NA_real_
  
  set.seed(seed)
  subs <- unique(d$sub)
  boot_tps <- numeric(R)
  
  for (i in seq_len(R)) {
    sampled_subs <- sample(subs, size = length(subs), replace = TRUE)
    boot_d <- map_dfr(seq_along(sampled_subs), function(idx) {
      d %>% filter(sub == sampled_subs[idx])
    })
    f_b <- tryCatch(lm(y ~ x + I(x^2), data = boot_d), error = function(e) NULL)
    if (!is.null(f_b)) {
      cb <- coef(f_b)
      if (!any(is.na(cb[c("x", "I(x^2)")])) && abs(cb["I(x^2)"]) > 1e-12) {
        boot_tps[i] <- -unname(cb["x"]) / (2 * unname(cb["I(x^2)"]))
      } else {
        boot_tps[i] <- NA_real_
      }
    } else {
      boot_tps[i] <- NA_real_
    }
  }
  
  boot_tps <- boot_tps[is.finite(boot_tps)]
  ci_vals  <- if (length(boot_tps) >= 20) quantile(boot_tps, probs = c(0.025, 0.975), na.rm = TRUE) else c(NA_real_, NA_real_)
  in_rng   <- if (!is.na(tp_est)) (tp_est >= obs_rng[1] && tp_est <= obs_rng[2]) else NA
  
  list(
    est = tp_est, ci_low = unname(ci_vals[1]), ci_high = unname(ci_vals[2]),
    obs_min = obs_rng[1], obs_max = obs_rng[2], in_range = in_rng,
    quad_b1 = b1, quad_b2 = b2, quad_p = p_quad
  )
}

build_datasets_for_mode <- function(df_raw, outlier_mode) {
  out <- list()
  for (nm in names(TEST_FILTERS)) {
    agg <- aggregate_data(df_raw, nm, TEST_FILTERS[[nm]], outlier_mode = outlier_mode)
    out[[paste0("df_high_ins_", nm)]] <- agg$high_ins
    out[[paste0("agg_", nm)]]           <- agg
  }
  out
}

datasets_primary <- build_datasets_for_mode(df, PRIMARY_OUTLIER_MODE)
list2env(datasets_primary[grep("^df_high_", names(datasets_primary))], envir = .GlobalEnv)

# ==============================================================================
# ========================== Regression + marginal density plot ================
# ==============================================================================

plot_enhanced_regression <- function(data, x_var, y_var, cond_title, tp_info,
                                     x_label = NULL, y_label = NULL,
                                     main_color = "#96CCEA",
                                     line_color = "#c72228",
                                     line_type = "solid",
                                     alpha_sig = QUAD_ALPHA,
                                     seed = BOOT_SEED) {
  plot_df <- data %>%
    rename(X = !!sym(x_var), Y = !!sym(y_var)) %>%
    filter(!is.na(X), !is.na(Y))
  
  set.seed(seed)
  sampled_df <- if (nrow(plot_df) > 800) sample_n(plot_df, 800) else plot_df
  
  final_x_label <- if (is.null(x_label)) x_var else x_label
  final_y_label <- if (is.null(y_label)) y_var else y_label
  
  obs_min <- min(plot_df$X, na.rm = TRUE)
  obs_max <- max(plot_df$X, na.rm = TRUE)
  tp_est  <- tp_info$est
  ci_low  <- tp_info$ci_low
  ci_high <- tp_info$ci_high
  quad_p  <- tp_info$quad_p
  
  is_sig_peak <- !is.na(quad_p) && (quad_p < alpha_sig) &&
    is.finite(tp_est) && (tp_est >= obs_min) && (tp_est <= obs_max)
  
  # Fit LOESS grid to clamp peak/CI vertical segments to the curve
  x_grid <- seq(obs_min, obs_max, length.out = 300)
  loess_fit <- tryCatch(loess(Y ~ X, data = plot_df), error = function(e) NULL)
  y_grid <- if (!is.null(loess_fit)) {
    as.numeric(predict(loess_fit, newdata = data.frame(X = x_grid)))
  } else {
    rep(NA_real_, length(x_grid))
  }
  
  interp_curve_y <- function(x_val) {
    if (!is.finite(x_val) || all(is.na(y_grid))) return(NA_real_)
    x_clamped <- min(max(x_val, obs_min), obs_max)
    approx(x = x_grid, y = y_grid, xout = x_clamped, rule = 2)$y
  }
  
  y_min_plot <- min(plot_df$Y, na.rm = TRUE)
  y_max_plot <- max(plot_df$Y, na.rm = TRUE)
  y_pad      <- max((y_max_plot - y_min_plot) * 0.08, 0.3)
  y_bottom   <- y_min_plot - y_pad * 0.6
  
  p_main <- ggplot() +
    geom_jitter(data = sampled_df, aes(x = X, y = Y),
                alpha = 0.4, width = 0.15, height = 0.15,
                size = 2.5, shape = 21, fill = main_color, color = "black", stroke = 0.6) +
    geom_smooth(data = plot_df, aes(x = X, y = Y),
                method = "loess", se = TRUE,
                color = line_color, fill = line_color,
                alpha = 0.15, linewidth = 1.8, linetype = line_type)
  
  if (is_sig_peak) {
    y_peak <- interp_curve_y(tp_est)
    
    # Dashed CI lines clamped to the curve
    if (is.finite(ci_low) && ci_low >= obs_min && ci_low <= obs_max) {
      y_low <- interp_curve_y(ci_low)
      if (is.finite(y_low)) {
        p_main <- p_main +
          geom_segment(aes(x = ci_low, xend = ci_low, y = y_bottom, yend = y_low),
                       linetype = "dashed", color = "black", linewidth = 0.9)
      }
    }
    if (is.finite(ci_high) && ci_high >= obs_min && ci_high <= obs_max) {
      y_high <- interp_curve_y(ci_high)
      if (is.finite(y_high)) {
        p_main <- p_main +
          geom_segment(aes(x = ci_high, xend = ci_high, y = y_bottom, yend = y_high),
                       linetype = "dashed", color = "black", linewidth = 0.9)
      }
    }
    
    # Vertex vertical line and marker at intersection
    if (is.finite(y_peak)) {
      p_main <- p_main +
        geom_segment(aes(x = tp_est, xend = tp_est, y = y_bottom, yend = y_peak),
                     linetype = "solid", color = "black", linewidth = 1.1) +
        geom_point(aes(x = tp_est, y = y_peak),
                   shape = 21, fill = "white", color = line_color,
                   size = 4.5, stroke = 2.5)
    }
    
    tp_label <- if (is.finite(ci_low) && is.finite(ci_high)) {
      sprintf("Peak: %.2f (95%% CI [%.2f, %.2f])", tp_est, ci_low, ci_high)
    } else {
      sprintf("Peak: %.2f", tp_est)
    }
    
    p_main <- p_main +
      annotate("text", x = -Inf, y = -Inf, label = tp_label,
               hjust = -0.05, vjust = -0.7, size = 3.8, fontface = "bold", family = "sans")
  }
  
  p_main <- p_main +
    annotate("text", x = -Inf, y = Inf, label = cond_title,
             hjust = -0.05, vjust = 1.3, size = 4.2, fontface = "bold", family = "sans") +
    coord_cartesian(ylim = c(y_bottom, y_max_plot + y_pad * 1.4)) +
    labs(x = final_x_label, y = final_y_label) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
      axis.ticks = element_line(color = "black", linewidth = 1.2),
      axis.text = element_text(color = "black", face = "bold"),
      axis.title = element_text(face = "bold")
    )
  
  p_top <- ggplot(plot_df, aes(x = X)) +
    geom_density(fill = main_color, alpha = 0.5, linewidth = 0.5, color = "black") +
    theme_void()
  
  p_right <- ggplot(plot_df, aes(x = Y)) +
    geom_density(fill = main_color, alpha = 0.5, linewidth = 0.5, color = "black") +
    coord_flip() +
    theme_void()
  
  p_top + plot_spacer() + p_main + p_right + plot_layout(widths = c(4, 1), heights = c(1, 4))
}

# ==============================================================================
# ========================== Main analysis runner ==============================
# ==============================================================================

run_analysis <- function(config_name, df_override = NULL, make_plots = TRUE) {
  config <- ANALYSIS_CONFIGS[[config_name]]
  if (is.null(config)) {
    cat("Config not found:", config_name, "\n")
    return(NULL)
  }
  
  cat("\n========================================\n")
  cat("Running:", config_name, "\n")
  cat("Test:", config$test_label, "| Variable:", config$var_label, "\n")
  cat("========================================\n")
  
  raw_var       <- config$raw_var
  var_label     <- config$var_label
  var_short     <- config$var_short
  output_prefix <- config$output_prefix
  style         <- config$plot_style
  cond_title    <- COND_LABELS[[config$test_label]]
  
  df_analysis <- if (!is.null(df_override)) df_override else get(config$data_filter)
  agg_info    <- datasets_primary[[paste0("agg_", config$test_label)]]
  pre_n       <- nrow(agg_info$matched)
  pre_sub     <- n_distinct(agg_info$matched$sub)
  post_n      <- nrow(df_analysis)
  post_sub    <- n_distinct(df_analysis$sub)
  
  cat(sprintf("Sample counts: pre-filter %d trials (%d subs) -> post-filter %d trials (%d subs)\n",
              pre_n, pre_sub, post_n, post_sub))
  
  if (post_n == 0) {
    cat("Warning: empty dataset for", config_name, "; skipping.\n")
    return(NULL)
  }
  
  within_var  <- paste0(var_short, "_within")
  mean_var    <- paste0(var_short, "_mean")
  within2_var <- paste0(var_short, "_within2")
  mean2_var   <- paste0(var_short, "_mean2")
  c_var       <- paste0(var_short, "_c")
  c2_var      <- paste0(var_short, "_c2")
  
  df_analysis <- df_analysis %>%
    group_by(sub) %>%
    mutate(!!mean_var := mean(!!sym(raw_var), na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(!!within_var := !!sym(raw_var) - !!sym(mean_var))
  
  m1 <- lmer(cre_cre ~ (1 | sub), data = df_analysis)
  m2 <- lmer(as.formula(paste("cre_cre ~", raw_var, "+ (1 | sub)")), data = df_analysis)
  m3 <- lmer(as.formula(paste("cre_cre ~", raw_var, "+ (", raw_var, "| sub)")), data = df_analysis)
  
  cat("\n========== Base mixed-effects models ==========\n")
  HLM_summary(m1); HLM_summary(m2); HLM_summary(m3)
  
  m_decomp <- lmer(
    as.formula(paste("cre_cre ~", within_var, "+", mean_var, "+ (1 +", within_var, "| sub)")),
    data = df_analysis
  )
  cat("\n========== Within- and between-subject decomposition ==========\n")
  HLM_summary(m_decomp)
  
  df_analysis[[c_var]]  <- scale(df_analysis[[raw_var]], scale = FALSE)
  df_analysis[[c2_var]] <- df_analysis[[c_var]]^2
  
  m_quad <- lmer(as.formula(paste("cre_cre ~", c_var, "+", c2_var, "+ (1 | sub)")), data = df_analysis)
  cat("\n========== Quadratic model (inverted-U check) ==========\n")
  HLM_summary(m_quad)
  
  df_analysis <- df_analysis %>%
    group_by(sub) %>%
    mutate(
      !!within2_var := (!!sym(within_var))^2,
      !!mean2_var   := (!!sym(mean_var))^2
    ) %>%
    ungroup()
  
  m_quad_decomp <- lmer(
    as.formula(paste("cre_cre ~", within_var, "+", within2_var, "+",
                     mean_var, "+", mean2_var, "+ (1 +", within_var, "| sub)")),
    data = df_analysis
  )
  cat("\n========== Multilevel quadratic decomposition ==========\n")
  HLM_summary(m_quad_decomp)
  
  range_within <- range(df_analysis[[within_var]], na.rm = TRUE)
  range_mean   <- range(df_analysis[[mean_var]], na.rm = TRUE)
  
  fixef_vals <- fixef(m_quad_decomp)
  b1 <- fixef_vals[within_var]
  b2 <- fixef_vals[within2_var]
  b3 <- fixef_vals[mean_var]
  b4 <- fixef_vals[mean2_var]
  
  within_left_slope  <- b1 + 2 * b2 * range_within[1]
  within_right_slope <- b1 + 2 * b2 * range_within[2]
  mean_left_slope    <- b3 + 2 * b4 * range_mean[1]
  mean_right_slope   <- b3 + 2 * b4 * range_mean[2]
  
  cat("\n========== Slope tests ==========\n")
  cat("Within-subject - left:", round(within_left_slope, 3), "right:", round(within_right_slope, 3), "\n")
  cat("Between-subject - left:", round(mean_left_slope, 3), "right:", round(mean_right_slope, 3), "\n")
  
  fit_quad <- lm(as.formula(paste("cre_cre ~ poly(", raw_var, ", 2)")), data = df_analysis)
  cat("\n========== Simple quadratic regression ==========\n")
  print(summary(fit_quad))
  
  tp_info <- compute_turning_point_boot(df_analysis, x_col = raw_var, y_col = "cre_cre")
  cat(sprintf(
    "[Turning point] est=%.3f, 95%% CI=[%.3f, %.3f], obs_range=[%.3f, %.3f], in_range=%s, quad_p=%.4g\n",
    tp_info$est, tp_info$ci_low, tp_info$ci_high,
    tp_info$obs_min, tp_info$obs_max, as.character(tp_info$in_range), tp_info$quad_p
  ))
  
  p_regression <- NULL
  p_within     <- NULL
  p_between    <- NULL
  
  if (make_plots) {
    p_regression <- plot_enhanced_regression(
      data = df_analysis, x_var = raw_var, y_var = "cre_cre",
      cond_title = cond_title, tp_info = tp_info,
      x_label = var_label, y_label = "Creativity",
      main_color = style$main_color, line_color = style$line_color, line_type = style$line_type
    )
    print(p_regression)
    ggsave(
      file.path(output_dir, paste0("regression_", output_prefix, "_similarity.png")),
      p_regression, width = 6, height = 6, dpi = 600
    )
    
    is_sig_within <- !is.na(tp_info$quad_p) && (tp_info$quad_p < QUAD_ALPHA) && is.finite(b2) && (abs(b2) > 1e-12)
    peak_within   <- -b1 / (2 * b2)
    x_within      <- seq(range_within[1], range_within[2], length.out = 200)
    mean_val      <- mean(df_analysis[[mean_var]], na.rm = TRUE)
    y_within      <- fixef_vals["(Intercept)"] + b1 * x_within + b2 * x_within^2 + b3 * mean_val + b4 * mean_val^2
    df_within     <- data.frame(x = x_within, y = y_within)
    
    p_within <- ggplot(df_within, aes(x = x, y = y)) +
      geom_rug(data = df_analysis, aes(x = !!sym(within_var)), inherit.aes = FALSE, sides = "b", alpha = 0.3, color = style$rug_color) +
      geom_line(color = "#D55E00", linewidth = 2) +
      annotate("text", x = -Inf, y = Inf, label = cond_title, hjust = -0.05, vjust = 1.4, fontface = "bold", size = 5) +
      labs(title = paste0(config$test_label, " - Within-Subject Inverted U-shape"), x = paste0(var_label, " (Within-Person Centered)"), y = "Predicted Creativity") +
      theme_bw(base_size = 20) +
      theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
            axis.ticks = element_line(color = "black", linewidth = 1.2), axis.text = element_text(color = "black", face = "bold"),
            axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold"))
    if (is_sig_within && peak_within >= range_within[1] && peak_within <= range_within[2]) {
      y_pk_w <- approx(x_within, y_within, xout = peak_within)$y
      p_within <- p_within +
        geom_segment(aes(x = peak_within, xend = peak_within, y = min(y_within), yend = y_pk_w), linetype = "dashed", color = "black", linewidth = 1.2) +
        geom_point(aes(x = peak_within, y = y_pk_w), shape = 21, fill = "white", color = "#D55E00", size = 4.5, stroke = 2.5) +
        annotate("text", x = peak_within, y = min(y_within), label = paste0("Peak = ", round(peak_within, 2)), vjust = -1, hjust = -0.1, fontface = "bold", size = 6)
    }
    print(p_within)
    ggsave(
      file.path(output_dir, paste0("within_subject_effect_", output_prefix, ".png")),
      p_within, width = 8, height = 6, dpi = 600
    )
    
    peak_between <- -b3 / (2 * b4)
    x_between    <- seq(range_mean[1], range_mean[2], length.out = 200)
    y_between    <- fixef_vals["(Intercept)"] + b3 * x_between + b4 * x_between^2
    df_between   <- data.frame(x = x_between, y = y_between)
    
    p_between <- ggplot(df_between, aes(x = x, y = y)) +
      geom_rug(data = df_analysis %>% distinct(sub, .keep_all = TRUE), aes(x = !!sym(mean_var)), inherit.aes = FALSE, sides = "b", alpha = 0.4, color = "#B2A3DD") +
      geom_line(color = "#56B4E9", linewidth = 2) +
      annotate("text", x = -Inf, y = Inf, label = cond_title, hjust = -0.05, vjust = 1.4, fontface = "bold", size = 5) +
      labs(title = paste0(config$test_label, " - Between-Subject Inverted U-shape"), x = paste0("Mean ", var_label, " (Between-Person)"), y = "Predicted Creativity") +
      theme_bw(base_size = 20) +
      theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 2),
            axis.ticks = element_line(color = "black", linewidth = 1.2), axis.text = element_text(color = "black", face = "bold"),
            axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold"))
    if (is_sig_within && peak_between >= range_mean[1] && peak_between <= range_mean[2]) {
      y_pk_b <- approx(x_between, y_between, xout = peak_between)$y
      p_between <- p_between +
        geom_segment(aes(x = peak_between, xend = peak_between, y = min(y_between), yend = y_pk_b), linetype = "dashed", color = "black", linewidth = 1.2) +
        geom_point(aes(x = peak_between, y = y_pk_b), shape = 21, fill = "white", color = "#56B4E9", size = 4.5, stroke = 2.5) +
        annotate("text", x = peak_between, y = min(y_between), label = paste0("Peak = ", round(peak_between, 2)), vjust = -1, hjust = -0.1, fontface = "bold", size = 6)
    }
    print(p_between)
    ggsave(
      file.path(output_dir, paste0("between_subject_effect_", output_prefix, ".png")),
      p_between, width = 8, height = 6, dpi = 600
    )
  }
  
  list(
    config = config,
    data = df_analysis,
    sample_counts = list(pre_n = pre_n, pre_sub = pre_sub, post_n = post_n, post_sub = post_sub),
    turning_point = tp_info,
    models = list(m1 = m1, m2 = m2, m3 = m3, m_decomp = m_decomp, m_quad = m_quad, m_quad_decomp = m_quad_decomp),
    slopes = list(within_left = within_left_slope, within_right = within_right_slope, mean_left = mean_left_slope, mean_right = mean_right_slope),
    plots = list(regression = p_regression, within = p_within, between = p_between)
  )
}

# ==============================================================================
# ========================== Run analyses & sensitivity table ==================
# ==============================================================================

results <- list()
for (config_name in RUN_CONFIGS) {
  results[[config_name]] <- run_analysis(config_name, make_plots = TRUE)
}

sensitivity_rows <- list()
for (mode_cur in SENSITIVITY_MODES) {
  ds_mode <- build_datasets_for_mode(df, outlier_mode = mode_cur)
  for (config_name in RUN_CONFIGS) {
    cfg     <- ANALYSIS_CONFIGS[[config_name]]
    dat_cur <- ds_mode[[cfg$data_filter]]
    tp_cur  <- compute_turning_point_boot(dat_cur, x_col = cfg$raw_var, y_col = "cre_cre")
    sensitivity_rows[[length(sensitivity_rows) + 1]] <- tibble(
      config       = config_name,
      test_label   = cfg$test_label,
      var_short    = cfg$var_short,
      outlier_mode = mode_cur,
      n_trials     = nrow(dat_cur),
      n_subs       = n_distinct(dat_cur$sub),
      quad_b1      = round(tp_cur$quad_b1, 4),
      quad_b2      = round(tp_cur$quad_b2, 4),
      quad_p       = signif(tp_cur$quad_p, 3),
      tp_est       = round(tp_cur$est, 3),
      tp_ci_low    = round(tp_cur$ci_low, 3),
      tp_ci_high   = round(tp_cur$ci_high, 3),
      obs_min      = round(tp_cur$obs_min, 3),
      obs_max      = round(tp_cur$obs_max, 3),
      in_obs_range = tp_cur$in_range
    )
  }
}

sensitivity_table <- bind_rows(sensitivity_rows)
cat("\n========================================\n")
cat("Sensitivity table (ins conditions x outlier rules x bootstrap 95% CI x observed range)\n")
cat("========================================\n")
print(sensitivity_table, n = Inf)