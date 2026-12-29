# Figure 6A-C and Supplementary Figure S1C: single-file analysis and plotting.
# Genes, in order: LCORL, ZFP36L2, SFMBT2.
#
# RStudio with scRNA_harmony loaded:
#   source("figure6_all_in_one.R", encoding = "UTF-8")
# Or set the input RDS before sourcing:
#   Sys.setenv(SCRNA_RDS = "D:/your_directory/scRNA_harmony.rds")
#
# Default output directory: figure6_results (override with FIGURE6_RESULTS_DIR).
# Default stage: all. Set FIGURE6_STAGE to analysis, main, supplementary, or plots.
# Command line:
#   Rscript figure6_all_in_one.R all "D:/your_directory/scRNA_harmony.rds" figure6_results
#   Rscript figure6_all_in_one.R main figure6_results
#   Rscript figure6_all_in_one.R supplementary figure6_results
#   Rscript figure6_all_in_one.R plots figure6_results
#
# 6A uses all annotated major cell types. 6B uses Control/AD microglia.
# 6C uses all cell types in Control/AD. Zero expression values are retained.
# S1C shows region-balanced donor CP10K. The primary test is the supplied
# negative-binomial mixed model. Donor-median Wilcoxon is a sensitivity analysis.
# Required metadata: celltype_global, diagnosis, individual, brain_region, age, sex.
# Optional metadata: manifest, for checking the donor-by-region grouping.
# Figure 6D-H are outside the supplied code.

prepare_directory <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Cannot create directory: ", path, call. = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

save_figure <- function(plot, directory, stem, width, height) {
  base <- file.path(directory, stem)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(base, ".pdf"), plot, device = pdf_device,
                  width = width, height = height, units = "in", bg = "white")
  ggplot2::ggsave(paste0(base, ".png"), plot, device = "png",
                  width = width, height = height, units = "in", dpi = 600, bg = "white")

  svg_device <- if (capabilities("cairo")) {
    grDevices::svg
  } else if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite
  } else {
    NULL
  }
  if (!is.null(svg_device)) {
    ggplot2::ggsave(paste0(base, ".svg"), plot, device = svg_device,
                    width = width, height = height, units = "in", bg = "white")
  }
}

genes <- c("LCORL", "ZFP36L2", "SFMBT2")
diagnosis_levels <- c("Control", "AD")
diagnosis_colors <- c(Control = "#80BCC8", AD = "#D88F91")
cell_type_colors <- c(
  Oligo = "#D9B44A", OPC = "#E57C5B", OPCs = "#E57C5B", Astro = "#B24B5A",
  Exc = "#8CC1E6", Inh = "#9CCB7A", Micro = "#7A55A3", Vasc = "#3B78C2"
)
dot_colors <- c("#39489F", "#39BBEC", "#F9ED36", "#F38466", "#B81F25")

figure6_args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
figure6_stage <- if (length(figure6_args)) {
  figure6_args[[1L]]
} else {
  Sys.getenv("FIGURE6_STAGE", unset = "all")
}
if (!figure6_stage %in% c("all", "analysis", "main", "supplementary", "plots")) {
  stop("Stage must be all, analysis, main, supplementary, or plots.", call. = FALSE)
}
run_analysis <- figure6_stage %in% c("all", "analysis")
run_main <- figure6_stage %in% c("all", "main", "plots")
run_supplementary <- figure6_stage %in% c("all", "supplementary", "plots")
results_arg <- if (run_analysis) 3L else 2L
if (length(figure6_args) > results_arg) {
  stop("Too many command-line arguments. See usage at the top of the script.", call. = FALSE)
}
results_dir <- path.expand(if (length(figure6_args) >= results_arg) {
  figure6_args[[results_arg]]
} else {
  Sys.getenv("FIGURE6_RESULTS_DIR", unset = "figure6_results")
})

load_figure6_results <- function(results_dir) {
  path <- file.path(results_dir, "analysis")
  if (dir.exists(file.path(path, ".analysis_lock")) ||
      !file.exists(file.path(path, "COMPLETE"))) {
    stop("Analysis is not complete at ", path, ". Run the analysis stage first.", call. = FALSE)
  }
  rds <- file.path(path, "Figure6_plot_results.rds")
  if (!file.exists(rds)) stop("Saved Figure 6 plot results were not found: ", rds, call. = FALSE)
  result <- readRDS(rds)
  if (!identical(result$genes, genes)) {
    stop("Saved results use a different gene set or order. Rerun analysis.", call. = FALSE)
  }
  result
}

matching_rna_layers <- function(object, prefix) {
  layers <- SeuratObject::Layers(object[["RNA"]], search = NA)
  grep(paste0("^", prefix, "($|\\.)"), layers, value = TRUE)
}

prepare_rna_figure6 <- function(object, genes) {
  if (!inherits(object, "Seurat") || !"RNA" %in% SeuratObject::Assays(object)) {
    stop("A Seurat object with an RNA assay is required.")
  }
  SeuratObject::DefaultAssay(object) <- "RNA"
  counts_layers <- matching_rna_layers(object, "counts")
  data_layers <- matching_rna_layers(object, "data")

  # Join split Seurat v5 layers once, before extracting expression or raw counts.
  if (length(counts_layers) > 1L || length(data_layers) > 1L) {
    object <- SeuratObject::JoinLayers(object, assay = "RNA")
    counts_layers <- matching_rna_layers(object, "counts")
    data_layers <- matching_rna_layers(object, "data")
  }
  if (length(counts_layers) != 1L) stop("A single raw RNA counts layer is required.")
  counts <- SeuratObject::LayerData(object, assay = "RNA", layer = counts_layers[[1L]])
  missing_genes <- setdiff(genes, rownames(counts))
  if (length(missing_genes)) {
    stop("Missing required RNA genes: ", paste(missing_genes, collapse = ", "))
  }
  if (anyDuplicated(colnames(counts)) || !setequal(colnames(counts), colnames(object))) {
    stop("RNA counts must cover the nuclei in the Seurat object.")
  }

  extract_normalized <- function(obj, layer_names) {
    if (length(layer_names) != 1L) return(NULL)
    data <- SeuratObject::LayerData(obj, assay = "RNA", layer = layer_names[[1L]])
    if (!all(genes %in% rownames(data)) || !setequal(colnames(data), colnames(counts))) {
      return(NULL)
    }
    data[genes, colnames(counts), drop = FALSE]
  }
  normalized <- extract_normalized(object, data_layers)
  if (is.null(normalized)) {
    message("No complete normalized RNA data layer. Running Seurat LogNormalize.")
    object <- Seurat::NormalizeData(object, assay = "RNA",
                                    normalization.method = "LogNormalize", verbose = FALSE)
    normalized <- extract_normalized(object, matching_rna_layers(object, "data"))
  }
  if (is.null(normalized)) stop("Could not obtain normalized RNA data for all three genes.")
  if (any(!is.finite(normalized)) || any(normalized < 0)) {
    stop("Expected finite, nonnegative values in the log-normalized RNA data layer.")
  }
  list(counts = counts, normalized = normalized)
}

wilcoxon_on_donor_medians <- function(micro_long) {
  medians <- micro_long %>%
    group_by(individual, diagnosis, gene) %>%
    summarise(expression = median(expression), .groups = "drop")

  comparisons <- medians %>%
    group_by(gene) %>%
    group_modify(~ {
      control <- .x$expression[.x$diagnosis == "Control"]
      ad <- .x$expression[.x$diagnosis == "AD"]
      if (length(control) == 0L || length(ad) == 0L) {
        stop("Both disease groups are needed for the donor-level sensitivity analysis.")
      }
      all_tied <- length(unique(c(control, ad))) < 2L
      fit <- if (all_tied) NULL else {
        wilcox.test(ad, control, alternative = "two.sided", exact = FALSE)
      }
      tibble(n_Control = length(control), n_AD = length(ad),
             median_Control = median(control), median_AD = median(ad),
             median_difference_log_normalized = median(ad) - median(control),
             p_value = if (is.null(fit)) NA_real_ else fit$p.value,
             status = if (all_tied) "All donor medians tied" else "OK")
    }) %>%
    ungroup() %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH", n = length(genes))) %>%
    arrange(gene)
  list(medians = medians, comparisons = comparisons)
}

# Calculate the descriptive Seurat DotPlot summaries before rendering.
dotplot_summary <- function(expression_long) {
  expression_long %>%
    filter(!is.na(diagnosis)) %>%
    group_by(gene, diagnosis) %>%
    summarise(n_nuclei = n(),
              percent_expressed = 100 * mean(expression > 0),
              average_expression = mean(expm1(expression)),
              .groups = "drop_last") %>%
    mutate(log_average_expression = log1p(average_expression),
           scaled_expression = if (sd(log_average_expression) > 0) {
             pmax(-2.5, pmin(2.5, as.numeric(scale(log_average_expression))))
           } else {
             rep(0, n())
           }) %>%
    ungroup()
}

# Preserve the submitted NB-GLMM formula, convergence checks, and BH family.
analyse_microglia_counts <- function(counts_6b, m6b, genes_6b_plot, outdir_6b) {
  stopifnot(!anyDuplicated(colnames(counts_6b)),
            all(colnames(counts_6b) %in% rownames(m6b)))
  m6b <- m6b[colnames(counts_6b), , drop = FALSE]
  meta_donor_6b <- data.frame(
    cell = colnames(counts_6b),
    individual = trimws(as.character(m6b$individual)),
    diagnosis = trimws(as.character(m6b$diagnosis)),
    brain_region = trimws(as.character(m6b$brain_region)),
    age = suppressWarnings(as.numeric(as.character(m6b$age))),
    sex = trimws(as.character(m6b$sex)),
    library_size = as.numeric(Matrix::colSums(counts_6b)),
    stringsAsFactors = FALSE
  )
  # Stop rather than silently exclude donors with missing covariates.
  if (anyNA(meta_donor_6b) ||
      any(!is.finite(meta_donor_6b$age)) ||
      any(!is.finite(meta_donor_6b$library_size)) ||
      any(meta_donor_6b$age <= 0) ||
      any(meta_donor_6b$individual == "") ||
      any(meta_donor_6b$brain_region == "") ||
      any(meta_donor_6b$sex == "") ||
      any(!meta_donor_6b$diagnosis %in% c("Control", "AD"))) {
    stop("Missing/invalid covariates. Check individual, diagnosis, region, age, sex.")
  }
  if (any(meta_donor_6b$library_size <= 0)) {
    message("Excluding zero-library nuclei: ", sum(meta_donor_6b$library_size <= 0))
    meta_donor_6b <- filter(meta_donor_6b, library_size > 0)
  }
  meta_donor_6b <- meta_donor_6b %>%
    mutate(
      diagnosis = factor(diagnosis, levels = c("Control", "AD")),
      individual = factor(individual),
      brain_region = factor(brain_region),
      sex = factor(sex),
      individual_brain_region = interaction(individual, brain_region, drop = TRUE)
    ) %>% droplevels()
  donor_map_6b <- meta_donor_6b %>%
    distinct(individual, diagnosis, age, sex)
  stopifnot(!anyDuplicated(donor_map_6b$individual),
            nlevels(meta_donor_6b$diagnosis) == 2,
            nlevels(meta_donor_6b$sex) == 2,
            nlevels(meta_donor_6b$brain_region) > 1,
            all(table(donor_map_6b$diagnosis) >= 3),
            sd(donor_map_6b$age) > 0)
  # Standardize age across donors, not across individual nuclei.
  meta_donor_6b$age_z <- (meta_donor_6b$age - mean(donor_map_6b$age)) /
    sd(donor_map_6b$age)

  cat("\n========== Donor-level clinical covariates ==========\n")
  print(as.data.frame(donor_map_6b), row.names = FALSE)
  print(with(donor_map_6b, table(diagnosis, sex)))
  print(donor_map_6b %>% group_by(diagnosis) %>%
          summarise(n = n(), age_mean = mean(age), age_sd = sd(age),
                    age_min = min(age), age_max = max(age), .groups = "drop"))

  region_map_6b <- meta_donor_6b %>%
    distinct(individual, individual_brain_region, diagnosis, brain_region, age, sex, age_z)
  cat("\n========== Donor count ==========\n")
  print(table(donor_map_6b$diagnosis))
  print(with(region_map_6b, table(diagnosis, brain_region)))
  cat("Donors:", nrow(donor_map_6b),
      "Donor-region units:", nrow(region_map_6b),
      "Nuclei:", nrow(meta_donor_6b), "\n")
  if (nrow(donor_map_6b) != 17L || nrow(region_map_6b) != 49L ||
      nrow(meta_donor_6b) != 15292L) {
    warning("Population differs from the previous 17 donors, 49 donor-region units, 15292 nuclei.")
  }
  stopifnot(any(table(region_map_6b$individual) > 1L))

  # Optional check of the original donor-region random-effect unit.
  # Do not silently change the random-effect structure across models.
  if ("manifest" %in% colnames(m6b)) {
    manifest_check_6b <- meta_donor_6b %>%
      mutate(manifest = as.character(m6b[cell, "manifest"])) %>%
      distinct(individual, brain_region, manifest)
    if (anyNA(manifest_check_6b$manifest) ||
        any(trimws(manifest_check_6b$manifest) == "") ||
        anyDuplicated(manifest_check_6b[c("individual", "brain_region")]) ||
        anyDuplicated(manifest_check_6b$manifest)) {
      warning("manifest and donor-region are not one-to-one or manifest is missing. Review sample nesting before inference.")
    }
  }

  # 2. First calculate expression within each donor and region -------------------
  # Use raw counts and total RNA counts from ALL RNA genes, retaining zero counts.
  # CP10K = 10000 * total gene counts / total RNA counts.
  gene_counts_6b <- as.data.frame(t(as.matrix(
    counts_6b[genes_6b_plot, meta_donor_6b$cell, drop = FALSE]
  )))
  stopifnot(identical(rownames(gene_counts_6b), meta_donor_6b$cell),
            all(is.finite(as.matrix(gene_counts_6b))),
            all(as.matrix(gene_counts_6b) >= 0),
            all(as.matrix(gene_counts_6b) == round(as.matrix(gene_counts_6b))))

  region_expression_6b <- bind_cols(meta_donor_6b, gene_counts_6b) %>%
    pivot_longer(cols = all_of(genes_6b_plot),
                 names_to = "gene", values_to = "gene_count") %>%
    group_by(individual, diagnosis, brain_region, age, sex, gene) %>%
    summarise(
      n_cells = n(),
      gene_counts = sum(gene_count),
      total_counts = sum(library_size),
      .groups = "drop"
    ) %>%
    mutate(expression = 10000 * gene_counts / total_counts)
  stopifnot(nrow(region_expression_6b) ==
              length(genes_6b_plot) * nrow(region_map_6b),
            all(is.finite(region_expression_6b$expression)))

  # 3. Calculate donor expression: equal-weight mean of AVAILABLE regions --------
  donor_expression_6b <- region_expression_6b %>%
    group_by(individual, diagnosis, age, sex, gene) %>%
    summarise(
      n_regions = n_distinct(brain_region),
      regions = paste(sort(unique(as.character(brain_region))), collapse = ";"),
      n_cells = sum(n_cells),
      expression = mean(expression),
      .groups = "drop"
    ) %>%
    mutate(gene = factor(gene, levels = genes_6b_plot))
  stopifnot(nrow(donor_expression_6b) ==
              length(genes_6b_plot) * nrow(donor_map_6b))
  cat("\n========== Donor expression (region-balanced CP10K) ==========\n")
  print(as.data.frame(donor_expression_6b), row.names = FALSE)
  write.csv(region_expression_6b, file.path(outdir_6b, "Figure6B_region_expression.csv"), row.names = FALSE)
  write.csv(donor_expression_6b, file.path(outdir_6b, "Figure6B_donor_expression.csv"), row.names = FALSE)
  write.csv(donor_map_6b, file.path(outdir_6b, "Figure6B_donor_metadata.csv"), row.names = FALSE)

  # 4. Model 2: age, sex and brain-region adjusted NB-GLMM ----------------------
  # Nucleus-level raw counts are used for inference, not donor CP10K values.
  # No PMI or Braak adjustment. Control is the reference group.
  formula_6b <- count ~ diagnosis + brain_region + age_z + sex +
    offset(log(library_size)) +
    (1 | individual) + (1 | individual_brain_region)

  X_6b <- model.matrix(~ diagnosis + brain_region + age_z + sex,
                       data = region_map_6b)
  design_6b <- data.frame(model = "M2", n_fixed = ncol(X_6b),
                          rank = qr(X_6b)$rank,
                          full_rank = qr(X_6b)$rank == ncol(X_6b),
                          condition_number = kappa(X_6b, exact = TRUE))
  print(formula_6b)
  print(design_6b)
  write.csv(design_6b, file.path(outdir_6b, "Figure6B_M2_model_design.csv"),
            row.names = FALSE)
  stopifnot(isTRUE(design_6b$full_rank))

  # 5. Fit three genes using Model 2 only ----------------------------------------
  fit_gene_6b <- function(g) {
    message("Fitting ", g, " | Model 2: age, sex, brain region")
    dat <- meta_donor_6b
    dat$count <- as.numeric(counts_6b[g, dat$cell])
    stopifnot(all(is.finite(dat$count)), all(dat$count >= 0),
              all(dat$count <= dat$library_size))

    des <- design_6b
    res <- data.frame(
      gene = g, model = "M2", model_label = "Model 2: age, sex, brain region",
      n_Control_individuals = sum(donor_map_6b$diagnosis == "Control"),
      n_AD_individuals = sum(donor_map_6b$diagnosis == "AD"),
      n_Control_cells = sum(dat$diagnosis == "Control"),
      n_AD_cells = sum(dat$diagnosis == "AD"),
      n_donors = n_distinct(dat$individual),
      n_regions = n_distinct(dat$individual_brain_region),
      n_cells = nrow(dat), nobs_fit = NA_integer_,
      n_fixed = des$n_fixed, design_rank = des$rank,
      condition_number = des$condition_number,
      estimate = NA_real_, SE = NA_real_,
      log2_rate_ratio = NA_real_, log2_CI_lower = NA_real_, log2_CI_upper = NA_real_,
      rate_ratio = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
      p_value = NA_real_, logLik = NA_real_, AIC = NA_real_,
      donor_SD = NA_real_, donor_region_SD = NA_real_,
      near_zero_RE = NA, convergence = FALSE, pdHess = FALSE,
      status = "Review", model_warning = "", stringsAsFactors = FALSE
    )
    if (!isTRUE(des$full_rank)) {
      res$status <- "Rank-deficient fixed effects"
      return(list(result = res, model = NULL))
    }
    if (any(tapply(dat$count, dat$diagnosis, sum) == 0)) {
      res$status <- "Zero counts in a diagnosis group"
      return(list(result = res, model = NULL))
    }

    w <- character()
    fit <- tryCatch(withCallingHandlers(
      glmmTMB(formula_6b, data = dat,
              family = nbinom2(link = "log"),
              na.action = na.fail,
              control = glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))),
      warning = function(z) {
        w <<- c(w, conditionMessage(z))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
    res$model_warning <- paste(unique(w), collapse = "; ")
    if (inherits(fit, "error")) {
      res$status <- paste("Model error:", conditionMessage(fit))
      return(list(result = res, model = NULL))
    }
    res$nobs_fit <- as.integer(nobs(fit))
    res$convergence <- isTRUE(fit$fit$convergence == 0)
    res$pdHess <- isTRUE(fit$sdr$pdHess)
    if (!res$convergence || !res$pdHess || res$nobs_fit != nrow(dat)) {
      res$status <- "Convergence, Hessian or observation-count problem"
      return(list(result = res, model = fit))
    }

    info <- tryCatch(withCallingHandlers({
      list(mat = summary(fit)$coefficients$cond,
           vc = VarCorr(fit)$cond,
           ll = as.numeric(logLik(fit)), aic = as.numeric(AIC(fit)))
    }, warning = function(z) {
      w <<- c(w, conditionMessage(z))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
    res$model_warning <- paste(unique(w), collapse = "; ")
    if (inherits(info, "error")) {
      res$status <- paste("Summary error:", conditionMessage(info))
      return(list(result = res, model = fit))
    }
    mat <- info$mat
    if (is.null(mat) || !"diagnosisAD" %in% rownames(mat)) {
      res$status <- "AD coefficient unavailable"
      return(list(result = res, model = fit))
    }
    b <- unname(mat["diagnosisAD", "Estimate"])
    se <- unname(mat["diagnosisAD", "Std. Error"])
    p <- unname(mat["diagnosisAD", "Pr(>|z|)"])
    if (!all(is.finite(c(b, se, p))) || se <= 0 || p < 0 || p > 1) {
      res$status <- "Invalid model estimates"
      return(list(result = res, model = fit))
    }
    lo <- b - qnorm(0.975) * se
    hi <- b + qnorm(0.975) * se
    res$estimate <- b
    res$SE <- se
    res$log2_rate_ratio <- b / log(2)
    res$log2_CI_lower <- lo / log(2)
    res$log2_CI_upper <- hi / log(2)
    res$rate_ratio <- exp(b)
    res$CI_lower <- exp(lo)
    res$CI_upper <- exp(hi)
    res$p_value <- p
    res$logLik <- info$ll
    res$AIC <- info$aic
    res$donor_SD <- as.numeric(attr(info$vc$individual, "stddev"))[1]
    res$donor_region_SD <- as.numeric(attr(info$vc$individual_brain_region, "stddev"))[1]
    sd_re <- c(res$donor_SD, res$donor_region_SD)
    res$near_zero_RE <- if (all(is.finite(sd_re))) any(sd_re < 1e-4) else NA
    res$status <- if (!all(is.finite(c(sd_re, info$ll, info$aic)))) {
      "Invalid random-effect variance or likelihood"
    } else if (length(w) > 0) {
      "Model warning: review"
    } else if (isTRUE(res$near_zero_RE)) {
      "Near-zero random-effect variance: review"
    } else {
      "OK"
    }
    list(result = res, model = fit)
  }

  # BH adjustment across the three genes, not across multiple models.
  fits_6b_M2 <- setNames(lapply(genes_6b_plot, fit_gene_6b), genes_6b_plot)
  results_6b_M2 <- bind_rows(lapply(fits_6b_M2, function(z) z$result)) %>%
    mutate(p_valid = ifelse(status == "OK", p_value, NA_real_),
           p_adj_BH = p.adjust(p_valid, method = "BH", n = length(genes_6b_plot)),
           CI_width_log2 = log2_CI_upper - log2_CI_lower) %>%
    arrange(match(gene, genes_6b_plot))

  cat("\n========== Model 2 results ==========\n")
  print(as.data.frame(results_6b_M2), row.names = FALSE)
  write.csv(results_6b_M2, file.path(outdir_6b, "Figure6B_M2_results.csv"),
            row.names = FALSE)
  saveRDS(fits_6b_M2, file.path(outdir_6b, "Figure6B_M2_models.rds"))

  capture.output({
    print(formula_6b)
    print(design_6b)
    for (g in genes_6b_plot) {
      cat("\nModel 2 | ", g, "\n", sep = "")
      print(fits_6b_M2[[g]]$result)
      fit <- fits_6b_M2[[g]]$model
      if (!is.null(fit)) {
        try(print(summary(fit)), silent = TRUE)
        try(print(VarCorr(fit)), silent = TRUE)
      }
    }
    print(sessionInfo())
  }, file = file.path(outdir_6b, "Figure6B_M2_model_diagnostics.txt"))
  list(donor_expression = donor_expression_6b, models = results_6b_M2,
       donor_map = donor_map_6b)
}

analyse_figure6 <- function(object, results_dir) {
  analysis_dir <- prepare_directory(file.path(results_dir, "analysis"))
  lock <- file.path(analysis_dir, ".analysis_lock")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("The analysis directory is locked: ", lock, call. = FALSE)
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  complete <- file.path(analysis_dir, "COMPLETE")
  if (file.exists(complete) && !file.remove(complete)) {
    stop("Could not invalidate the previous completion marker.")
  }

  meta <- object[[]]
  required <- c("celltype_global", "diagnosis", "individual", "brain_region", "age", "sex")
  missing <- setdiff(required, names(meta))
  if (length(missing)) stop("Missing metadata columns: ", paste(missing, collapse = ", "))
  rna <- prepare_rna_figure6(object, genes)
  cells <- colnames(rna$normalized)
  meta <- meta[cells, , drop = FALSE]
  stopifnot(identical(rownames(meta), cells))

  raw_cell_type <- trimws(as.character(meta$celltype_global))
  type_order <- if (is.factor(meta$celltype_global)) {
    unique(trimws(levels(meta$celltype_global)))
  } else {
    sort(unique(raw_cell_type[!is.na(raw_cell_type)]))
  }
  type_order <- type_order[nzchar(type_order)]
  cell_type <- factor(raw_cell_type, levels = type_order)
  diagnosis <- factor(trimws(as.character(meta$diagnosis)), levels = diagnosis_levels)
  individual <- trimws(as.character(meta$individual))
  is_micro <- !is.na(cell_type) & cell_type == "Micro" & !is.na(diagnosis)
  micro_cells <- cells[is_micro]
  if (!all(diagnosis_levels %in% diagnosis[is_micro])) {
    stop("Figure 6B requires Control and AD microglia.")
  }

  # All normalized RNA observations, including zeroes, are saved for the violins.
  plot_data <- bind_cols(
    tibble(cell = cells, cell_type = cell_type, diagnosis = diagnosis,
           individual = individual),
    as.data.frame(t(as.matrix(rna$normalized)))
  ) %>%
    pivot_longer(all_of(genes), names_to = "gene", values_to = "expression") %>%
    mutate(gene = factor(gene, levels = genes))
  all_cells_violin <- plot_data %>% filter(!is.na(cell_type)) %>%
    select(cell_type, gene, expression)
  micro_long <- plot_data %>% filter(cell_type == "Micro", !is.na(diagnosis)) %>%
    select(individual, diagnosis, gene, expression)
  if (anyNA(micro_long$individual) || any(!nzchar(micro_long$individual))) {
    stop("Each Control/AD microglial nucleus must have a donor ID in individual.")
  }
  visual_donors <- micro_long %>% distinct(individual, diagnosis)
  if (anyDuplicated(visual_donors$individual)) stop("A donor has conflicting diagnosis labels.")
  dot_summary <- dotplot_summary(plot_data)

  # Keep the supplied nested donor/donor-region NB-GLMM as primary inference.
  model <- analyse_microglia_counts(rna$counts[, micro_cells, drop = FALSE],
                                   meta[micro_cells, , drop = FALSE], genes, analysis_dir)
  sensitivity <- wilcoxon_on_donor_medians(micro_long)
  donor_counts <- count(visual_donors, diagnosis, name = "n_donors_violin") %>%
    left_join(count(model$donor_map, diagnosis, name = "n_donors_NB_GLMM"), by = "diagnosis")

  write.csv(donor_counts, file.path(analysis_dir, "Figure6B_donor_counts.csv"), row.names = FALSE)
  write.csv(sensitivity$medians, file.path(analysis_dir, "Figure6B_donor_medians.csv"),
            row.names = FALSE)
  write.csv(sensitivity$comparisons,
            file.path(analysis_dir, "Figure6B_donor_Wilcoxon_sensitivity.csv"), row.names = FALSE)
  write.csv(dot_summary, file.path(analysis_dir, "Figure6C_dotplot_summary.csv"), row.names = FALSE)
  saveRDS(list(genes = genes, all_cells = all_cells_violin,
               microglia = select(micro_long, diagnosis, gene, expression),
               dot_summary = dot_summary, donor_expression = model$donor_expression,
               model = model$models, donor_counts = donor_counts),
          file.path(analysis_dir, "Figure6_plot_results.rds"))
  writeLines(format(Sys.time(), tz = "UTC", usetz = TRUE), complete)
  message("Figure 6 analysis complete: ", analysis_dir)
}

violin_theme <- function() {
  theme_classic(base_size = 9) +
    theme(axis.text = element_text(color = "black"),
          legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "italic", size = 10))
}

draw_figure6_main <- function(result, results_dir) {
  outdir <- prepare_directory(file.path(results_dir, "main_figures"))
  display_types <- levels(droplevels(result$all_cells$cell_type))
  extra_types <- setdiff(display_types, names(cell_type_colors))
  extra_colors <- setNames(rep("#9E9E9E", length(extra_types)), extra_types)
  label_expression <- "Log-normalized expression"

  p6a <- ggplot(result$all_cells, aes(cell_type, expression, fill = cell_type)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(cell_type_colors, extra_colors)) +
    labs(x = NULL, y = label_expression) +
    violin_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  p6b <- ggplot(result$microglia, aes(diagnosis, expression, fill = diagnosis)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = diagnosis_colors) +
    labs(x = NULL, y = label_expression) +
    violin_theme()

  p6c <- ggplot(result$dot_summary,
                aes(gene, diagnosis, size = percent_expressed, color = scaled_expression)) +
    geom_point() +
    scale_y_discrete(limits = rev(diagnosis_levels)) +
    scale_color_gradientn(colors = dot_colors, name = "Scaled average expression") +
    scale_size_continuous(range = c(0, 6), limits = c(0, NA), name = "Percent expressed") +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "italic"),
          axis.text.y = element_text(color = "black"),
          axis.ticks = element_blank())

  save_figure(p6a, outdir, "Figure6A", 8, 3)
  save_figure(p6b, outdir, "Figure6B", 8, 2.8)
  save_figure(p6c, outdir, "Figure6C", 5.4, 2.8)
  p6c_centered <- cowplot::plot_grid(NULL, p6c, NULL, nrow = 1, rel_widths = c(1, 4, 1))
  figure6_abc <- cowplot::plot_grid(p6a, p6b, p6c_centered, labels = c("A", "B", "C"),
                                  ncol = 1, rel_heights = c(1.15, 1, 1))
  save_figure(figure6_abc, outdir, "Figure6_ABC", 8, 8.4)
  message("Figure 6A-C saved to ", outdir)
}

draw_figure6_supplement <- function(result, results_dir) {
  outdir <- prepare_directory(file.path(results_dir, "supplementary_figures"))
  tab <- result$model
  p_labels <- ifelse(is.finite(tab$p_adj_BH),
                     format.pval(tab$p_adj_BH, digits = 3, eps = 0), "NA")
  facet_labels <- setNames(
    paste0("atop(italic(", tab$gene, "), plain('adj.')~italic(P)~'='~'", p_labels, "')"),
    tab$gene
  )
  boxplot <- ggplot(result$donor_expression, aes(diagnosis, expression, fill = diagnosis)) +
    geom_boxplot(width = 0.48, alpha = 0.45, linewidth = 0.3, outlier.shape = NA) +
    geom_jitter(aes(color = diagnosis), size = 1.4, alpha = 0.9,
                position = position_jitter(width = 0.1, height = 0, seed = 123)) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y",
               labeller = as_labeller(facet_labels, default = label_parsed)) +
    scale_fill_manual(values = diagnosis_colors) +
    scale_color_manual(values = diagnosis_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(x = NULL, y = "Mean regional expression (CP10K)") +
    theme_classic(base_size = 8) +
    theme(legend.position = "none", strip.background = element_blank(),
          axis.text = element_text(color = "black"))
  save_figure(boxplot, outdir, "FigureS1C", 4.5, 2.4)
  message("Supplementary Figure S1C saved to ", outdir)
}

if (run_analysis) {
  suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(glmmTMB)
  })
  input_rds <- if (length(figure6_args) >= 2L) figure6_args[[2L]] else Sys.getenv("SCRNA_RDS")
  local({
    input <- if (nzchar(input_rds)) {
      readRDS(path.expand(input_rds))
    } else if (exists("scRNA_harmony", inherits = TRUE)) {
      scRNA_harmony
    } else {
      stop("Supply SCRNA_RDS or load scRNA_harmony before sourcing this script.")
    }
    if (!inherits(input, "Seurat")) stop("Input must be a Seurat object.")
    analyse_figure6(input, results_dir)
  })
}

if (run_main || run_supplementary) {
  suppressPackageStartupMessages(library(ggplot2))
  local({
    result <- load_figure6_results(results_dir)
    if (run_main) draw_figure6_main(result, results_dir)
    if (run_supplementary) draw_figure6_supplement(result, results_dir)
  })
}
