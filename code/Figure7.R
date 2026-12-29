# Figure 7B and 7D | One-file R workflow
#
# 在 RStudio 打开本文件，修改下方路径后点击 Source。
# 命令行运行：Rscript Figure7_All_in_One.R
#
# 默认依次运行分析、正文绘图和补充绘图。两个绘图步骤都读取已保存的 RDS。
# 仅重画图时，将 FIGURE7_STAGES 的默认值改为 "main,supplementary"。
# 只处理其中一图时，将 FIGURE7_PANELS 的默认值改为 "7B" 或 "7D"。
#
# Full run: dplyr, tidyr, ggplot2 (>= 3.4), scales, cowplot, Seurat v5, lme4,
# and lmerTest. Use writexl for optional Excel files and Cairo for figure export.
#
# Figure 7B starts from the upstream donor-differences table or the existing
# donor_differences_7b object. Figure 7D uses scRNA_harmony in memory or an RDS.
# Outputs: analysis/, main_figures/, supplementary_figures/.

# ============================================================================
# 1. Configuration
# ============================================================================

# Change the defaults below for your machine.
figure7_root <- Sys.getenv("FIGURE7_ROOT", unset = "D:/毕业工作")

# Run both panels by default. Use "7B" or "7D" to run just one.
figure7_panels <- trimws(strsplit(
  Sys.getenv("FIGURE7_PANELS", unset = "7B,7D"), ",", fixed = TRUE
)[[1]])
stopifnot(length(figure7_panels) > 0, all(figure7_panels %in% c("7B", "7D")))

# Change to "main,supplementary" to recreate figures from saved analysis results.
figure7_stages <- trimws(strsplit(
  Sys.getenv("FIGURE7_STAGES", unset = "analysis,main,supplementary"), ",", fixed = TRUE
)[[1]])
stopifnot(
  length(figure7_stages) > 0,
  all(figure7_stages %in% c("analysis", "main", "supplementary"))
)

figure7b_input_dir <- Sys.getenv(
  "FIGURE7B_INPUT_DIR", unset = file.path(figure7_root, "Figure7B_SFMBT2_donor")
)
figure7d_seurat_rds <- Sys.getenv(
  "FIGURE7D_SEURAT_RDS", unset = file.path(figure7_root, "scRNA_harmony.rds")
)
figure7_output_dir <- Sys.getenv(
  "FIGURE7_OUTPUT_DIR", unset = file.path(figure7_root, "Figure7_reorganized")
)
figure7_font <- if (.Platform$OS.type == "windows") "Arial" else "sans"

# ============================================================================
# 2. Input, result tables and figure export
# ============================================================================

analysis_dir <- function(panel) {
  file.path(figure7_output_dir, "analysis", paste0("Figure", panel))
}

results_path <- function(panel) {
  file.path(analysis_dir(panel), paste0("Figure", panel, "_results.rds"))
}

read_figure7_results <- function(panel) {
  path <- results_path(panel)
  if (!file.exists(path)) {
    stop(
      "Run the analysis stage for panel ", panel, " first. Missing: ", path,
      call. = FALSE
    )
  }
  readRDS(path)
}

write_figure7_tables <- function(tables, panel) {
  directory <- analysis_dir(panel)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    utils::write.csv(
      tables[[name]], file.path(directory, paste0("Figure", panel, "_", name, ".csv")),
      row.names = FALSE
    )
  }
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(
      tables, file.path(directory, paste0("Supplementary_Table_Figure", panel, ".xlsx"))
    )
  } else {
    message("Figure ", panel, ": CSV tables saved; install writexl for Excel export.")
  }
}

theme_figure7 <- function(plot_margin = ggplot2::margin(5, 5, 5, 5)) {
  if (.Platform$OS.type == "windows" && figure7_font == "Arial") {
    grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
  }
  ggplot2::theme_classic(base_size = 7, base_family = figure7_font) +
    ggplot2::theme(
      text = ggplot2::element_text(family = figure7_font, size = 7, colour = "black"),
      axis.title = ggplot2::element_text(size = 7, colour = "black"),
      axis.text = ggplot2::element_text(size = 7, colour = "black"),
      axis.line = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      axis.ticks.length = grid::unit(1, "mm"),
      legend.position = "none",
      plot.margin = plot_margin
    )
}

save_figure7_plot <- function(plot, directory, filename, width, height) {
  if (!capabilities("cairo")) {
    stop("This R installation needs Cairo support to export PDF, SVG and PNG.", call. = FALSE)
  }
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  output <- file.path(directory, filename)
  ggplot2::ggsave(
    paste0(output, ".pdf"), plot, device = grDevices::cairo_pdf,
    width = width, height = height, units = "in", bg = "white"
  )
  ggplot2::ggsave(
    paste0(output, ".svg"), plot, device = grDevices::svg,
    width = width, height = height, units = "in", bg = "white"
  )
  grDevices::png(
    paste0(output, ".png"), width = width, height = height, units = "in",
    res = 600, type = "cairo", bg = "white"
  )
  tryCatch(print(plot), finally = grDevices::dev.off())
  message("Saved: ", output, ".{pdf,svg,png}")
}

# ============================================================================
# 3. Statistical analysis and plot data preparation
# ============================================================================

analyse_7b <- function() {
  input_path <- file.path(figure7b_input_dir, "Figure7B_Donor_differences.csv")
  donors <- get0("donor_differences_7b", inherits = TRUE)
  if (is.null(donors)) {
    if (!file.exists(input_path)) {
      stop("Figure 7B needs its upstream donor-level CSV: ", input_path, call. = FALSE)
    }
    donors <- read.csv(input_path, colClasses = c(individual = "character"))
  }
  stopifnot(is.data.frame(donors))
  required <- c("individual", "mean_Negative", "mean_Positive")
  if (!all(required %in% names(donors))) {
    stop("Missing 7B columns: ", paste(setdiff(required, names(donors)), collapse = ", "))
  }
  donors$individual <- as.character(donors$individual)
  stopifnot(
    nrow(donors) >= 2L,
    !anyNA(donors$individual),
    all(nzchar(trimws(donors$individual))),
    !anyDuplicated(donors$individual),
    is.numeric(donors$mean_Negative),
    is.numeric(donors$mean_Positive),
    all(is.finite(donors$mean_Negative)),
    all(is.finite(donors$mean_Positive))
  )

  differences <- donors$mean_Positive - donors$mean_Negative
  if ("difference" %in% names(donors)) {
    stopifnot(isTRUE(all.equal(differences, donors$difference, tolerance = 1e-8)))
  }
  donors$difference <- differences

  paired_test <- t.test(differences, mu = 0, alternative = "two.sided")
  primary <- tibble(
    test = "Two-sided paired t-test",
    contrast = "Positive - Negative",
    n_donors = nrow(donors),
    mean_difference = mean(differences),
    CI_lower = paired_test$conf.int[1],
    CI_upper = paired_test$conf.int[2],
    t = unname(paired_test$statistic),
    df = unname(paired_test$parameter),
    p_value = paired_test$p.value,
    n_positive = sum(differences > 0),
    n_negative = sum(differences < 0)
  )
  if (primary$n_donors != 9L) {
    warning("Figure 7B has ", primary$n_donors, " paired donors; the original expected 9.")
  }

  plot_data <- donors %>%
    select(all_of(required)) %>%
    pivot_longer(
      c(mean_Negative, mean_Positive),
      names_to = "SFMBT2_group",
      values_to = "CytoTRACE2_percentile"
    ) %>%
    mutate(SFMBT2_group = factor(
      SFMBT2_group, levels = c("mean_Negative", "mean_Positive"),
      labels = c("Negative", "Positive")
    ))

  # Match ggplot2's default Tukey whiskers and type-7 quartiles.
  box_data <- plot_data %>%
    group_by(SFMBT2_group) %>%
    group_modify(~ {
      values <- .x$CytoTRACE2_percentile
      quartiles <- unname(quantile(values, c(0.25, 0.5, 0.75), type = 7))
      whisker_distance <- 1.5 * (quartiles[3] - quartiles[1])
      inside <- values[
        values >= quartiles[1] - whisker_distance &
          values <= quartiles[3] + whisker_distance
      ]
      tibble(
        ymin = min(inside, quartiles[1]), lower = quartiles[1],
        middle = quartiles[2], upper = quartiles[3],
        ymax = max(inside, quartiles[3])
      )
    }) %>%
    ungroup()

  tables <- list(
    Donor_differences = donors,
    Primary_results = primary,
    Plot_data = plot_data
  )
  # Keep upstream supplementary results from the current session or existing CSVs.
  upstream_tables <- list(
    Sample_summary = c("Sample_summary", "sample_summary_7b"),
    Sample_differences = c("Sample_differences", "sample_differences_7b"),
    Upstream_primary_results = c("Primary_results", "results_7b"),
    LODO_results = c("LODO_results", "loo_results_7b"),
    LODO_summary = c("LODO_summary", "loo_summary_7b"),
    Common_regions = c("Common_regions", "common_results_7b")
  )
  for (name in names(upstream_tables)) {
    entry <- upstream_tables[[name]]
    table <- get0(entry[2], inherits = TRUE)
    path <- file.path(figure7b_input_dir, paste0("Figure7B_", entry[1], ".csv"))
    if (is.null(table) && file.exists(path)) {
      header <- names(read.csv(path, nrows = 0L))
      col_classes <- rep(NA_character_, length(header))
      col_classes[header %in% c("individual", "manifest", "excluded_donor")] <- "character"
      table <- read.csv(path, colClasses = col_classes)
    }
    if (is.data.frame(table) && ncol(table) > 0L) {
      tables[[name]] <- table
    }
  }

  write_figure7_tables(tables, "7B")
  saveRDS(list(primary = primary, paired_points = plot_data, boxes = box_data), results_path("7B"))
  print(primary)
}

analyse_7d <- function(seurat_object) {
  metadata <- seurat_object@meta.data
  stopifnot(all(c("celltype_global", "diagnosis") %in% names(metadata)))
  cells <- rownames(metadata)[which(
    metadata$celltype_global == "Micro" & metadata$diagnosis == "AD"
  )]
  if (!length(cells)) {
    stop("No microglia with celltype_global = 'Micro' and diagnosis = 'AD'.")
  }
  microglia <- subset(seurat_object, cells = cells)
  SeuratObject::DefaultAssay(microglia) <- "RNA"

  data <- SeuratObject::FetchData(
    microglia,
    vars = c(
      "SFMBT2", "Scoring", "individual", "manifest", "brain_region",
      "age", "sex", "PMI", "nFeature_RNA", "pc_mito"
    ),
    layer = "data"
  ) %>%
    transmute(
      SFMBT2 = as.numeric(SFMBT2),
      Scoring = as.numeric(Scoring),
      individual = factor(individual),
      manifest = factor(manifest),
      brain_region = factor(brain_region),
      age = as.numeric(as.character(age)),
      sex = factor(sex),
      PMI = as.numeric(as.character(PMI)),
      cngeneson = as.numeric(nFeature_RNA),
      pc_mito = as.numeric(pc_mito)
    ) %>%
    drop_na() %>%
    droplevels()

  stopifnot(nrow(data) > 0L, all(is.finite(data$SFMBT2)), all(is.finite(data$Scoring)))
  sample_map <- distinct(data, manifest, individual, brain_region)
  if (anyDuplicated(sample_map$manifest)) {
    stop("Each manifest must identify one donor and one brain region in Figure 7D.")
  }
  if (n_distinct(data$individual) < 3L) {
    stop("Figure 7D needs at least three donors for leave-one-donor-out t-tests.")
  }

  covariates <- c("age", "PMI", "cngeneson", "pc_mito")
  data <- data %>%
    mutate(across(all_of(covariates), ~ as.numeric(scale(.x)), .names = "{.col}_z"))
  scaled_covariates <- paste0(covariates, "_z")
  if (!all(is.finite(as.matrix(data[scaled_covariates])))) {
    stop("Figure 7D covariates must have finite values after scaling.")
  }

  grand_mean <- mean(data$SFMBT2)
  data <- data %>%
    group_by(individual) %>%
    mutate(SFMBT2_donor_mean = mean(SFMBT2)) %>%
    group_by(individual, manifest) %>%
    mutate(SFMBT2_sample_mean = mean(SFMBT2)) %>%
    ungroup() %>%
    mutate(
      SFMBT2_within = SFMBT2 - SFMBT2_sample_mean,
      SFMBT2_between_sample = SFMBT2_sample_mean - SFMBT2_donor_mean,
      SFMBT2_between_donor = SFMBT2_donor_mean - grand_mean
    )

  donor_slopes <- data %>%
    group_by(individual) %>%
    group_modify(~ {
      donor_data <- droplevels(.x)
      n_samples <- n_distinct(donor_data$manifest)
      model_formula <- Scoring ~ SFMBT2_within + cngeneson_z + pc_mito_z
      # For a single sample, the intercept already captures the sample effect.
      if (n_samples > 1L) {
        model_formula <- update(model_formula, . ~ . + factor(manifest))
      }
      fit <- lm(model_formula, data = donor_data)
      term <- "SFMBT2_within"
      coefficients <- summary(fit)$coefficients
      if (!term %in% rownames(coefficients) || df.residual(fit) <= 0L) {
        stop("Cannot estimate a slope and CI for donor ", as.character(.y$individual), ".")
      }
      ci <- confint(fit, parm = term, level = 0.95)
      tibble(
        n_cells = nrow(donor_data), n_samples = n_samples,
        beta = unname(coefficients[term, "Estimate"]),
        SE = unname(coefficients[term, "Std. Error"]),
        CI_lower = ci[1, 1], CI_upper = ci[1, 2]
      )
    }) %>%
    ungroup()

  stopifnot(all(is.finite(as.matrix(donor_slopes[c("beta", "SE", "CI_lower", "CI_upper")]))))
  donor_test <- t.test(donor_slopes$beta, mu = 0, alternative = "two.sided")
  donor_wilcox <- wilcox.test(
    donor_slopes$beta, mu = 0, alternative = "two.sided", exact = FALSE
  )

  scatter <- as.data.frame(select(data, SFMBT2, Scoring))
  primary <- tibble(
    n_donors = nrow(donor_slopes),
    n_samples = n_distinct(data$manifest),
    n_cells = nrow(data),
    Pearson_r = cor(scatter$SFMBT2, scatter$Scoring, method = "pearson"),
    mean_beta = mean(donor_slopes$beta),
    median_beta = median(donor_slopes$beta),
    SD_beta = sd(donor_slopes$beta),
    CI_lower = donor_test$conf.int[1],
    CI_upper = donor_test$conf.int[2],
    p_value = donor_test$p.value,
    p_wilcox = donor_wilcox$p.value,
    n_positive = sum(donor_slopes$beta > 0),
    n_negative = sum(donor_slopes$beta < 0)
  )

  lmm <- lmerTest::lmer(
    Scoring ~ SFMBT2_within + SFMBT2_between_sample + SFMBT2_between_donor +
      brain_region + age_z + sex + PMI_z + cngeneson_z + pc_mito_z +
      (1 | individual) + (1 | manifest),
    data = data,
    REML = TRUE,
    control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  )

  coefficient <- summary(lmm)$coefficients["SFMBT2_within", ]
  beta <- unname(coefficient["Estimate"])
  se <- unname(coefficient["Std. Error"])
  df <- unname(coefficient["df"])
  critical <- qt(0.975, df = df)
  lmm_results <- tibble(
    model = "Random-intercept LMM",
    beta = beta, SE = se, df = df,
    CI_lower = beta - critical * se,
    CI_upper = beta + critical * se,
    p_value = unname(coefficient["Pr(>|t|)"]),
    singular = lme4::isSingular(lmm, tol = 1e-4),
    convergence_ok = is.null(lmm@optinfo$conv$lme4$messages) &&
      isTRUE(lmm@optinfo$conv$opt == 0)
  )

  lodo_results <- bind_rows(lapply(seq_len(nrow(donor_slopes)), function(i) {
    betas <- donor_slopes$beta[-i]
    fit <- t.test(betas, mu = 0, alternative = "two.sided")
    tibble(
      excluded_donor = as.character(donor_slopes$individual[i]),
      n_donors = length(betas),
      mean_beta = mean(betas),
      CI_lower = fit$conf.int[1],
      CI_upper = fit$conf.int[2],
      p_value = fit$p.value
    )
  }))
  lodo_summary <- summarise(
    lodo_results,
    min_beta = min(mean_beta), max_beta = max(mean_beta),
    min_P = min(p_value), max_P = max(p_value),
    all_positive = all(mean_beta > 0),
    all_significant = all(p_value < 0.05)
  )

  # Precompute the descriptive line and the original ggplot2 histogram bins.
  pooled_fit <- lm(Scoring ~ SFMBT2, data = scatter)
  trend <- data.frame(SFMBT2 = range(scatter$SFMBT2))
  trend$Scoring <- unname(predict(pooled_fit, newdata = trend))
  histogram_bins <- function(values) {
    histogram <- ggplot2::ggplot(data.frame(value = values), ggplot2::aes(x = value)) +
      ggplot2::geom_histogram(bins = 40)
    ggplot2::layer_data(histogram)[c("xmin", "xmax", "count")]
  }

  tables <- list(
    Primary_results = primary,
    Donor_slopes = donor_slopes,
    LMM_sensitivity = lmm_results,
    LODO_results = lodo_results,
    LODO_summary = lodo_summary
  )
  write_figure7_tables(tables, "7D")
  saveRDS(lmm, file.path(analysis_dir("7D"), "Figure7D_LMM_model.rds"))
  capture.output(summary(lmm), file = file.path(analysis_dir("7D"), "Figure7D_LMM_summary.txt"))
  capture.output(sessionInfo(), file = file.path(analysis_dir("7D"), "Figure7D_sessionInfo.txt"))

  saveRDS(
    list(
      primary = primary,
      donor_slopes = donor_slopes,
      scatter = scatter,
      trend = trend,
      histogram_expression = histogram_bins(scatter$SFMBT2),
      histogram_score = histogram_bins(scatter$Scoring)
    ),
    results_path("7D")
  )

  print(primary)
  print(lmm_results)
  print(lodo_summary)
}

# ============================================================================
# 4. Main figures 7B and 7D
# ============================================================================

plot_7b <- function(results) {
  points <- results$paired_points
  primary <- results$primary
  p_label <- paste0("P = ", format.pval(primary$p_value, digits = 3, eps = 0))

  y_range <- range(points$CytoTRACE2_percentile)
  y_span <- max(diff(y_range), 0.02)
  bracket <- y_range[2] + 0.10 * y_span
  bracket_tip <- 0.035 * y_span
  colors <- c(Negative = "#80BCC8", Positive = "#D88F91")

  ggplot(points, aes(x = SFMBT2_group, y = CytoTRACE2_percentile)) +
    geom_boxplot(
      data = results$boxes,
      aes(x = SFMBT2_group, ymin = ymin, lower = lower, middle = middle,
          upper = upper, ymax = ymax, fill = SFMBT2_group),
      inherit.aes = FALSE, stat = "identity",
      width = 0.38, alpha = 0.65, linewidth = 0.30, colour = "black"
    ) +
    geom_line(aes(group = individual), colour = "grey55", linewidth = 0.35, alpha = 0.70) +
    geom_point(
      aes(fill = SFMBT2_group), shape = 21, size = 1.8,
      stroke = 0.30, colour = "black", alpha = 0.95
    ) +
    annotate("segment", x = 1, xend = 2, y = bracket, yend = bracket, linewidth = 0.30) +
    annotate("segment", x = 1, xend = 1, y = bracket, yend = bracket - bracket_tip, linewidth = 0.30) +
    annotate("segment", x = 2, xend = 2, y = bracket, yend = bracket - bracket_tip, linewidth = 0.30) +
    annotate(
      "text", x = 1.5, y = bracket + 0.065 * y_span, label = p_label,
      family = figure7_font, size = 7 / ggplot2::.pt, colour = "black"
    ) +
    scale_fill_manual(values = colors) +
    scale_x_discrete(labels = expression(italic(SFMBT2)^"-", italic(SFMBT2)^"+")) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5), expand = expansion(mult = 0)) +
    coord_cartesian(ylim = y_range + c(-0.10, 0.25) * y_span) +
    labs(
      x = paste0("AD (n = ", primary$n_donors, " donors)"),
      y = "CytoTRACE2 score percentile"
    ) +
    theme_figure7() +
    theme(
      axis.title.x = element_text(margin = margin(t = 5)),
      axis.title.y = element_text(margin = margin(r = 4))
    )
}

plot_7d <- function(results) {
  primary <- results$primary
  annotation <- sprintf(
    "Pearson r = %.2f (descriptive)\nDonor-level beta = %.3f, P = %.2e\nn = %d donors",
    primary$Pearson_r, primary$mean_beta, primary$p_value, primary$n_donors
  )

  panel_theme <- theme_figure7(margin(0, 0, 0, 0))
  x_range <- range(results$scatter$SFMBT2)
  y_range <- range(results$scatter$Scoring)

  top <- ggplot(results$histogram_expression) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count),
              fill = "#2CA25F", colour = "black", linewidth = 0.25) +
    scale_x_continuous(expand = expansion(mult = 0.03)) +
    coord_cartesian(xlim = x_range) +
    labs(x = NULL, y = "Count") +
    panel_theme +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )

  scatter <- ggplot(results$scatter, aes(x = SFMBT2, y = Scoring)) +
    geom_point(size = 0.5, alpha = 0.35, colour = "black") +
    geom_line(data = results$trend, colour = "blue", linewidth = 0.6) +
    scale_x_continuous(expand = expansion(mult = 0.03)) +
    scale_y_continuous(expand = expansion(mult = 0.03)) +
    coord_cartesian(xlim = x_range, ylim = y_range) +
    labs(x = "SFMBT2 expression", y = "TWAS activity score") +
    panel_theme

  right <- ggplot(results$histogram_score) +
    geom_rect(aes(xmin = 0, xmax = count, ymin = xmin, ymax = xmax),
              fill = "#FDAE6B", colour = "black", linewidth = 0.25) +
    scale_y_continuous(expand = expansion(mult = 0.03)) +
    coord_cartesian(ylim = y_range) +
    labs(x = "Count", y = NULL) +
    panel_theme +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )

  blank <- ggplot() + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  bottom <- cowplot::plot_grid(
    scatter, right, nrow = 1, rel_widths = c(1, 0.18), align = "h", axis = "tb"
  )
  top_row <- cowplot::plot_grid(top, blank, nrow = 1, rel_widths = c(1, 0.18))
  panels <- cowplot::plot_grid(
    top_row, bottom, ncol = 1, rel_heights = c(0.18, 1), align = "v", axis = "lr"
  )
  label <- cowplot::ggdraw() +
    cowplot::draw_label(
      annotation, x = 0.03, y = 0.5, hjust = 0, vjust = 0.5,
      fontfamily = figure7_font, size = 7, lineheight = 1.1
    )
  cowplot::plot_grid(label, panels, ncol = 1, rel_heights = c(0.20, 1))
}

# ============================================================================
# 5. Supplementary figure S7D
# ============================================================================

plot_s7d <- function(results) {
  donors <- results$donor_slopes
  donors <- donors[order(donors$beta), , drop = FALSE]
  donors$row <- seq_len(nrow(donors)) + 1L
  primary <- results$primary

  mean_slope <- data.frame(
    row = 1L, beta = primary$mean_beta,
    CI_lower = primary$CI_lower, CI_upper = primary$CI_upper
  )
  annotation <- sprintf(
    "Mean beta = %.3f, P = %.2e\n%d/%d donors with positive slopes",
    primary$mean_beta, primary$p_value, primary$n_positive, primary$n_donors
  )

  ggplot(donors, aes(y = row)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    geom_segment(
      aes(x = CI_lower, xend = CI_upper, yend = row), colour = "#D88F91", linewidth = 0.5
    ) +
    geom_point(
      aes(x = beta), shape = 21, fill = "#D88F91", colour = "black", size = 2, stroke = 0.3
    ) +
    geom_segment(
      data = mean_slope, aes(x = CI_lower, xend = CI_upper, yend = row),
      colour = "black", linewidth = 0.65
    ) +
    geom_point(data = mean_slope, aes(x = beta), shape = 18, size = 3, colour = "black") +
    scale_y_continuous(
      breaks = c(1L, donors$row),
      labels = c("Mean", as.character(donors$individual)),
      expand = expansion(add = 0.6)
    ) +
    labs(x = "Regression coefficient (beta)", y = NULL, subtitle = annotation) +
    theme_figure7() +
    theme(
      plot.subtitle = element_text(family = figure7_font, size = 7, lineheight = 1.1),
      axis.ticks.y = element_blank()
    )
}

# ============================================================================
# 6. Run the selected stages in order
# ============================================================================

if ("analysis" %in% figure7_stages) {
  library(dplyr)
  library(tidyr)

  if ("7B" %in% figure7_panels) {
    analyse_7b()
  }

  if ("7D" %in% figure7_panels) {
    library(Seurat)
    if (exists("scRNA_harmony", inherits = TRUE)) {
      analyse_7d(get("scRNA_harmony", inherits = TRUE))
    } else {
      if (!file.exists(figure7d_seurat_rds)) {
        stop(
          "Figure 7D needs scRNA_harmony in the current session or this RDS: ",
          figure7d_seurat_rds,
          call. = FALSE
        )
      }
      analyse_7d(readRDS(figure7d_seurat_rds))
    }
  }
}

if (any(c("main", "supplementary") %in% figure7_stages)) {
  library(ggplot2)
}

if ("main" %in% figure7_stages) {
  main_dir <- file.path(figure7_output_dir, "main_figures")
  if ("7B" %in% figure7_panels) {
    save_figure7_plot(
      plot_7b(read_figure7_results("7B")), main_dir, "Figure7B_donor_boxplot", 2.3, 2.4
    )
  }
  if ("7D" %in% figure7_panels) {
    save_figure7_plot(
      plot_7d(read_figure7_results("7D")), main_dir, "Figure7D_SFMBT2_Scoring", 4.2, 3.8
    )
  }
}

if ("supplementary" %in% figure7_stages) {
  if ("7D" %in% figure7_panels) {
    supplementary_dir <- file.path(figure7_output_dir, "supplementary_figures")
    save_figure7_plot(
      plot_s7d(read_figure7_results("7D")), supplementary_dir,
      "FigureS7D_donor_forest", 3.0, 2.8
    )
  } else {
    message("No supplementary plot is defined for Figure 7B.")
  }
}
