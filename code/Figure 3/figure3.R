# Figure 3, Figure 7D, and Figure S1: complete analysis and plotting.
#
# RStudio with scRNA_harmony already loaded:
#   source("figure_revision_all_in_one.R", encoding = "UTF-8")
#
# RStudio with a Seurat RDS on disk:
#   Sys.setenv(SCRNA_RDS = "D:/your_folder/scRNA_harmony.rds")
#   source("figure_revision_all_in_one.R", encoding = "UTF-8")
#
# The default stage "all" runs analysis, then draws the main and supplementary figures.
# Set FIGURE_STAGE to "analysis", "main", "supplementary", or "plots" to run that stage.
# Set FIGURE_RESULTS_DIR to override the default results directory ("figure_results").
#
# Command line:
#   Rscript figure_revision_all_in_one.R all "D:/your_folder/scRNA_harmony.rds" figure_results
#   Rscript figure_revision_all_in_one.R analysis "D:/your_folder/scRNA_harmony.rds" figure_results
#   Rscript figure_revision_all_in_one.R main figure_results
#   Rscript figure_revision_all_in_one.R supplementary figure_results
#   Rscript figure_revision_all_in_one.R plots figure_results
#
# Outputs under figure_results:
#   analysis/               CSV results, fitted-model data, and plot inputs
#   main_figures/           Figure 3A-G, complete Figure 3, and Figure 7D
#   supplementary_figures/  Figure S1A-D and complete Figure S1
#   diagnostics/            Sensitivity analyses and model checks
#
# Main and supplementary figure stages read RDS results saved by the analysis.

# Shared paths, saved results, and figure export.

prepare_directory <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Cannot create directory: ", path, call. = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

# The command-line argument takes precedence over the RStudio environment variable.
result_directory <- function(argument = NULL) {
  if (!is.null(argument)) return(path.expand(argument))
  path.expand(Sys.getenv("FIGURE_RESULTS_DIR", unset = "figure_results"))
}

save_plot_inputs <- function(analysis_dir, panel, ...) {
  saveRDS(list(...), file.path(analysis_dir, "plot_inputs", paste0(panel, ".rds")))
}

read_plot_inputs <- function(results_dir, panel) {
  analysis_dir <- file.path(results_dir, "analysis")
  completion_file <- file.path(analysis_dir, "COMPLETE")
  if (dir.exists(file.path(analysis_dir, ".analysis_lock"))) {
    stop("Analysis is still writing results at ", analysis_dir, ".", call. = FALSE)
  }
  if (!file.exists(completion_file)) {
    stop("Analysis is incomplete at ", analysis_dir,
         ". Run 01_analysis.R successfully before drawing figures.", call. = FALSE)
  }
  path <- file.path(analysis_dir, "plot_inputs", paste0(panel, ".rds"))
  if (!file.exists(path)) stop("Saved plot inputs are missing: ", path, call. = FALSE)
  readRDS(path)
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

format_plot_p <- function(value, scientific = FALSE) {
  if (!is.finite(value)) return("P = NA")
  if (!scientific || value >= 0.001 || value == 0) {
    if (value < 0.001) return("P < 0.001")
    return(paste("P =", format.pval(value, digits = 3)))
  }

  parts <- strsplit(sprintf("%.2e", value), "e", fixed = TRUE)[[1]]
  exponent <- chartr("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079",
                     as.character(as.integer(parts[2])))
  paste0("P = ", parts[1], " \u00d7 10", exponent)
}

state_colors <- c(HTS = "#D88F91", MTS = "#BDBDBD", LTS = "#80BCC8")
diagnosis_colors <- c(Control = "#80BCC8", AD = "#D88F91")

# Use the same threshold as the saved analysis when drawing the two Milo displays.
milo_beeswarm <- function(result, alpha) {
  valid <- result[result$model_ok, , drop = FALSE]
  if (nrow(valid) == 0L) {
    return(ggplot2::ggplot() + ggplot2::theme_void() +
             ggplot2::labs(subtitle = "No neighborhoods passed model checks"))
  }
  miloR::plotDAbeeswarm(valid, group.by = "IC_class", alpha = alpha)
}

milo_da_graph <- function(graph, result, alpha) {
  # Keep unavailable neighborhoods neutral only for display.
  display <- result
  display$SpatialFDR[!display$model_ok] <- 1
  display$logFC[!display$model_ok] <- 0
  miloR::plotNhoodGraphDA(graph, display, layout = "UMAP", alpha = alpha) +
    ggplot2::labs(subtitle = paste0("Spatial FDR < ", alpha))
}


# Select the requested stage and optional paths.
pipeline_arguments <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
pipeline_stage <- if (length(pipeline_arguments)) {
  pipeline_arguments[[1L]]
} else {
  Sys.getenv("FIGURE_STAGE", unset = "all")
}
valid_stages <- c("all", "analysis", "main", "supplementary", "plots")
if (!pipeline_stage %in% valid_stages) {
  stop("Stage must be one of: ", paste(valid_stages, collapse = ", "), call. = FALSE)
}
pipeline_has_analysis <- pipeline_stage %in% c("all", "analysis")
output_arg_index <- if (pipeline_has_analysis) 3L else 2L
if (length(pipeline_arguments) > output_arg_index) {
  stop("Too many command-line arguments. See the examples at the top of this script.",
       call. = FALSE)
}
pipeline_results_dir <- result_directory(if (length(pipeline_arguments) >= output_arg_index) {
  pipeline_arguments[[output_arg_index]]
})

# 01 | Analysis and saved results
if (pipeline_has_analysis) {
  suppressPackageStartupMessages({
    library(Seurat)
    library(SingleCellExperiment)
    library(scater)
    library(miloR)
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(Matrix)
    library(BiocParallel)
    library(glmmTMB)
    library(lme4)
    library(lmerTest)
  })

  input_rds <- if (length(pipeline_arguments) >= 2L) {
    pipeline_arguments[[2L]]
  } else {
    Sys.getenv("SCRNA_RDS")
  }
  results_dir <- prepare_directory(pipeline_results_dir)
  analysis_dir <- prepare_directory(file.path(results_dir, "analysis"))
  analysis_lock <- file.path(analysis_dir, ".analysis_lock")
  if (!dir.create(analysis_lock, showWarnings = FALSE)) {
    stop("The analysis directory is locked: ", analysis_lock,
         ". Use a separate results directory for concurrent runs.", call. = FALSE)
  }

  tryCatch({
    if (nzchar(input_rds)) {
      scRNA_pipeline <- readRDS(path.expand(input_rds))
    } else if (exists("scRNA_harmony", inherits = TRUE)) {
      scRNA_pipeline <- scRNA_harmony
    } else {
      stop("Supply the Seurat RDS path or load scRNA_harmony before sourcing this script.")
    }
    if (!inherits(scRNA_pipeline, "Seurat")) stop("Input must be a Seurat object.")

    # Lock readers out of a partial analysis and record successful completion below.
    completion_file <- file.path(analysis_dir, "COMPLETE")
    if (file.exists(completion_file) && !file.remove(completion_file)) {
      stop("Could not invalidate the previous completion marker: ", completion_file)
    }
    prepare_directory(file.path(analysis_dir, "plot_inputs"))

    # Figure 3A-D: UMAP, activity states, and descriptive Ro/e
    local({
      outdir <- prepare_directory(file.path(analysis_dir, "Figure3_ABCD"))
      micro <- subset(scRNA_pipeline, subset = celltype_global == "Micro")
      stopifnot(ncol(micro) > 0L)
      umap <- Embeddings(micro, reduction = "umap")[, 1:2, drop = FALSE]
      micro_meta <- micro[[]][rownames(umap), , drop = FALSE]
      stopifnot(identical(rownames(micro_meta), rownames(umap)))
      stopifnot(all(is.finite(umap)))

      scores <- as.numeric(as.character(micro_meta$Scoring))
      finite <- is.finite(scores)
      if (sum(finite) < 2L || sd(scores[finite]) == 0) stop("Microglial Scoring is missing or constant.")
      if (any(!finite)) warning(sum(!finite), " microglia lack finite Scoring and have no state assignment.")

      # Figure 3A: the same weighted KDE as Nebulosa's default Seurat density plot.
      density_values <- Nebulosa::calculate_density(scores[finite], umap[finite, , drop = FALSE],
                                                     method = "ks")
      stopifnot(length(density_values) == sum(finite))
      density_df <- data.frame(UMAP1 = umap[finite, 1], UMAP2 = umap[finite, 2],
                               Density = density_values)
      save_plot_inputs(analysis_dir, "Figure3A", density = density_df)

      # Figure 3B: use the original strict quartile boundaries, including ties in MTS.
      thresholds <- unname(quantile(scores[finite], c(0.25, 0.75)))
      state <- case_when(
        !finite ~ NA_character_,
        scores < thresholds[1] ~ "LTS",
        scores > thresholds[2] ~ "HTS",
        TRUE ~ "MTS"
      )
      state <- factor(state, levels = c("HTS", "MTS", "LTS"))
      group_counts <- table(state)
      if (any(group_counts == 0L)) stop("At least one microglial state is empty after quartile classification.")

      if ("IC_class" %in% names(micro_meta)) {
        previous <- as.character(micro_meta$IC_class)
        different <- (is.na(previous) != is.na(state)) |
          (!is.na(previous) & !is.na(state) & previous != as.character(state))
        audit <- data.frame(cell = rownames(umap)[different],
                            previous = previous[different], recalculated = state[different])
        write.csv(audit, file.path(outdir, "Figure3B_IC_class_disagreements.csv"), row.names = FALSE)
        if (nrow(audit) > 0L) warning(nrow(audit), " state assignments differ from input IC_class. See the audit CSV.")
      }

      # Update only the pipeline's copy. All analyses use the same cell-to-state mapping.
      state_map <- setNames(as.character(state), rownames(umap))
      scRNA_pipeline$IC_class <<- factor(unname(state_map[colnames(scRNA_pipeline)]),
                                          levels = levels(state))

      write.csv(data.frame(threshold = c("LTS_MTS", "MTS_HTS"), value = thresholds),
                file.path(outdir, "Figure3B_HTS_MTS_LTS_thresholds.csv"), row.names = FALSE)
      write.csv(data.frame(cell = rownames(umap), Score = scores, IC_class = state),
                file.path(outdir, "Figure3B_state_assignments.csv"), row.names = FALSE)
      save_plot_inputs(analysis_dir, "Figure3B", scores = data.frame(Score = scores[finite]),
                       thresholds = thresholds, group_counts = group_counts,
                       x_range = quantile(scores[finite], c(0.005, 0.995)))

      # Figure 3C: preserve the existing reduction and the original display order.
      umap_df <- data.frame(UMAP1 = umap[, 1], UMAP2 = umap[, 2], IC_class = state)
      save_plot_inputs(analysis_dir, "Figure3C", umap = umap_df)

      # Figure 3D: descriptive ratio of observed to expected nuclei.
      roe_input <- data.frame(IC_class = state,
                              diagnosis = factor(micro_meta$diagnosis, levels = c("Control", "AD")),
                              individual = micro_meta$individual)
      roe_input <- filter(roe_input, !is.na(IC_class), !is.na(diagnosis))
      stopifnot(nrow(roe_input) > 0L, !anyNA(roe_input$individual))
      donor_map <- distinct(roe_input, individual, diagnosis)
      stopifnot(!anyDuplicated(donor_map$individual))
      donor_counts <- count(donor_map, diagnosis, name = "n_donors")
      observed <- with(roe_input, table(IC_class, diagnosis))
      expected <- outer(rowSums(observed), colSums(observed)) / sum(observed)
      stopifnot(all(expected > 0))
      roe_matrix <- observed / expected
      roe <- as.data.frame(as.table(roe_matrix), responseName = "Ro_e") %>%
        setNames(c("IC_class", "diagnosis", "Ro_e")) %>%
        mutate(IC_class = factor(IC_class, levels = c("LTS", "MTS", "HTS")),
               score_label = case_when(
                 Ro_e > 1 ~ "+++",
                 Ro_e > 0.8 ~ "++",
                 Ro_e >= 0.2 ~ "+",
                 Ro_e > 0 ~ "+/-",
                 TRUE ~ "-"
               ))
      write.csv(roe, file.path(outdir, "Figure3D_RoE.csv"), row.names = FALSE)
      write.csv(donor_counts, file.path(outdir, "Figure3D_donor_counts.csv"), row.names = FALSE)
      save_plot_inputs(analysis_dir, "Figure3D", roe = roe, donor_counts = donor_counts)
    })

    # Figure 3E: donor-level Milo and sensitivity analyses
    local({
      outdir_4e <- prepare_directory(file.path(analysis_dir, "Figure3E"))
      alpha_4e <- 0.05
      run_glmm_4e <- TRUE
      common_regions_4e <- c("EC", "SSC")
      set.seed(1234)
      write_csv_4e <- function(x, filename) {
        write.csv(x, file.path(outdir_4e, filename), row.names = FALSE, na = "NA")
      }
      scale_4e <- function(x) {
        if (any(!is.finite(x)) || !is.finite(sd(x)) || sd(x) == 0) stop("Invalid or constant numeric covariate.")
        as.numeric(scale(x))
      }
      check_design_4e <- function(f, d) {
        X <- model.matrix(f, d)
        stopifnot(nrow(X) == nrow(d), qr(X)$rank == ncol(X),
                  tail(colnames(X), 1) == "diagnosisAD", nrow(X) > ncol(X))
        X
      }

      # E.1 Original PCA / graph / neighborhoods ----------------------------------
      required_4e <- c("celltype_global", "IC_class", "orig.ident", "individual",
                       "diagnosis", "brain_region", "age", "sex", "PMI")
      stopifnot(all(required_4e %in% colnames(scRNA_pipeline[[]])))
      micro_4e <- subset(scRNA_pipeline, subset = celltype_global == "Micro" &
                           diagnosis %in% c("Control", "AD"))
      # Keep the original default assay (as in the supplied script).
      message("Default assay: ", DefaultAssay(micro_4e))
      micro_sce_4e <- as.SingleCellExperiment(micro_4e)
      colData(micro_sce_4e)$diagnosis <- factor(colData(micro_sce_4e)$diagnosis,
                                                levels = c("Control", "AD"))
      colData(micro_sce_4e)$IC_class <- factor(colData(micro_sce_4e)$IC_class,
                                               levels = c("HTS", "MTS", "LTS"))
      stopifnot(!anyNA(colData(micro_sce_4e)$IC_class))
      micro_sce_4e <- runPCA(micro_sce_4e, ncomponents = 30)
      # Preserve existing UMAP coordinates, including lowercase reduction names.
      if (!"UMAP" %in% reducedDimNames(micro_sce_4e)) {
        u <- reducedDimNames(micro_sce_4e)[toupper(reducedDimNames(micro_sce_4e)) == "UMAP"]
        if (length(u) != 1) stop("Original UMAP reduction not found.")
        reducedDim(micro_sce_4e, "UMAP") <- reducedDim(micro_sce_4e, u)
      }
      milo_4e <- Milo(micro_sce_4e)
      reducedDim(milo_4e, "UMAP") <- reducedDim(micro_sce_4e, "UMAP")
      milo_4e <- buildGraph(milo_4e, k = 30, d = 15, reduced.dim = "PCA")
      milo_4e <- makeNhoods(milo_4e, prop = 0.20, k = 30, d = 15,
                            refined = TRUE, reduced_dims = "PCA")
      milo_4e <- countCells(milo_4e, meta.data = as.data.frame(colData(milo_4e)),
                            samples = "orig.ident")
      milo_4e <- calcNhoodDistance(milo_4e, d = 15, reduced.dim = "PCA")
      milo_4e <- buildNhoodGraph(milo_4e)

      # E.2 Sample and donor mapping ---------------------------------------------
      meta_4e <- as.data.frame(colData(milo_4e))
      milo_design_4e <- meta_4e %>%
        transmute(orig.ident = as.character(orig.ident),
                  individual = factor(individual), diagnosis = factor(diagnosis, levels = c("Control", "AD")),
                  brain_region = factor(brain_region), age = as.numeric(as.character(age)),
                  sex = factor(sex), PMI = as.numeric(as.character(PMI))) %>%
        distinct() %>% as.data.frame()
      stopifnot(!anyNA(milo_design_4e), !anyDuplicated(milo_design_4e$orig.ident),
                all(is.finite(milo_design_4e$age)), all(is.finite(milo_design_4e$PMI)))
      rownames(milo_design_4e) <- milo_design_4e$orig.ident
      stopifnot(setequal(rownames(milo_design_4e), colnames(nhoodCounts(milo_4e))))
      milo_design_4e <- milo_design_4e[colnames(nhoodCounts(milo_4e)), , drop = FALSE]
      milo_design_4e$age_z <- scale_4e(milo_design_4e$age)
      milo_design_4e$PMI_z <- scale_4e(milo_design_4e$PMI)
      # Diagnosis, age, sex should be consistent within each donor.
      donor_identity_4e <- distinct(milo_design_4e, individual, diagnosis, age, sex)
      stopifnot(!anyDuplicated(donor_identity_4e$individual))
      print(table(donor_identity_4e$diagnosis))
      print(table(milo_design_4e$diagnosis, milo_design_4e$brain_region))
      cat("Donors:", nrow(donor_identity_4e), "Samples:", nrow(milo_design_4e),
          "Nuclei:", ncol(milo_4e), "Neighborhoods:", nrow(nhoodCounts(milo_4e)), "\n")
      write_csv_4e(milo_design_4e, "Figure3E_sample_design.csv")
      write_csv_4e(donor_identity_4e, "Figure3E_donor_identity.csv")
      X_original_4e <- check_design_4e(~ diagnosis, milo_design_4e)
      X_full_4e <- check_design_4e(~ brain_region + age_z + sex + PMI_z + diagnosis, milo_design_4e)
      cat("Full fixed-effects design rank:", qr(X_full_4e)$rank, "/", ncol(X_full_4e),
          " kappa:", kappa(X_full_4e), "\n")

      # E.3 Helpers for results and Spatial FDR -----------------------------------
      # No subsetting of graph neighborhoods: keep IDs identical in every model.
      # For unavailable or failed fits, use P=1 only for the correction, then show NA.
      # This retains the full testing family and avoids misalignment with spatial weights.
      finish_da_4e <- function(res, x, model, mixed = FALSE) {
        n <- nrow(nhoodCounts(x))
        stopifnot(all(c("Nhood", "logFC", "PValue", "SpatialFDR") %in% names(res)),
                  nrow(res) == n, !anyDuplicated(res$Nhood),
                  setequal(res$Nhood, seq_len(n)))
        res <- as.data.frame(res[match(seq_len(n), res$Nhood), , drop = FALSE])
        res$SpatialFDR_native <- res$SpatialFDR
        res$Model <- model
        res$has_counts <- Matrix::rowSums(nhoodCounts(x)) > 0
        res$model_ok <- res$has_counts & is.finite(res$logFC) & is.finite(res$PValue) &
          res$PValue >= 0 & res$PValue <= 1
        if (mixed) {
          stopifnot(all(c("Converged", "SE") %in% names(res)))
          res$model_ok <- res$model_ok & res$Converged %in% TRUE & is.finite(res$SE) & res$SE > 0
          if ("Logliklihood" %in% names(res)) res$model_ok <- res$model_ok & is.finite(res$Logliklihood)
        }
        res$p_for_spatial <- ifelse(res$model_ok, res$PValue, 1)
        res$SpatialFDR <- miloR::graphSpatialFDR(
          x.nhoods = nhoods(x), graph = graph(x), k = 30,
          pvalues = res$p_for_spatial, weighting = "k-distance",
          reduced.dimensions = reducedDim(x, "PCA"), distances = nhoodDistances(x),
          indices = nhoodIndex(x))
        stopifnot(length(res$SpatialFDR) == n)
        res$model_ok <- res$model_ok & is.finite(res$SpatialFDR)
        res$SpatialFDR[!res$model_ok] <- NA_real_
        res$PValue_valid <- ifelse(res$model_ok, res$PValue, NA_real_)
        res <- annotateNhoods(x, res, coldata_col = "IC_class")
        res$IC_class <- factor(res$IC_class, levels = c("HTS", "MTS", "LTS"))
        res$DA_status <- case_when(
          !res$model_ok ~ "Not tested / unreliable",
          res$SpatialFDR < alpha_4e & res$logFC > 0 ~ "AD enriched",
          res$SpatialFDR < alpha_4e & res$logFC < 0 ~ "AD depleted",
          TRUE ~ "Not significant")
        res
      }
      summary_da_4e <- function(res) {
        res %>% group_by(Model, IC_class) %>% summarise(
          n_nhoods = n(), n_valid = sum(model_ok), n_unreliable = sum(!model_ok),
          n_AD_enriched = sum(DA_status == "AD enriched"),
          n_AD_depleted = sum(DA_status == "AD depleted"),
          n_not_significant = sum(DA_status == "Not significant"),
          median_logFC = if (any(model_ok)) median(logFC[model_ok]) else NA_real_,
          .groups = "drop")
      }
      run_glm_4e <- function(x, d, f, model) {
        stopifnot(identical(rownames(d), colnames(nhoodCounts(x))))
        check_design_4e(f, d)
        raw <- testNhoods(x, design = f, design.df = d, norm.method = "TMM",
                          robust = TRUE, fdr.weighting = "k-distance", min.mean = 0,
                          reduced.dim = "PCA")
        finish_da_4e(raw, x, model)
      }

      # E.4 Primary: aggregate EC + SSC counts within each donor -------------------
      # Counts are summed (not averaged or rounded); shared brain regions only.
      # Same graph as original, same neighborhood IDs and majority-class annotation.
      # This restricts region coverage but is not a fixed-effect region adjustment.
      make_donor_4e <- function(d, x, regions = NULL) {
        if (!is.null(regions)) {
          d <- droplevels(d[d$brain_region %in% regions, , drop = FALSE])
          stopifnot(setequal(as.character(d$individual), as.character(donor_identity_4e$individual)),
                    setequal(as.character(d$brain_region), regions),
                    all(table(d$individual, d$brain_region) == 1))
        }
        C <- nhoodCounts(x)[, d$orig.ident, drop = FALSE]
        donor_factor <- factor(d$individual)
        Z <- model.matrix(~ 0 + donor_factor)
        colnames(Z) <- levels(donor_factor)
        donor_counts <- C %*% Z
        stopifnot(sum(donor_counts) == sum(C), all(colSums(donor_counts) > 0))
        donor_x <- x
        nhoodCounts(donor_x) <- Matrix::Matrix(donor_counts, sparse = TRUE)
        donor_d <- d %>% group_by(individual, diagnosis, age, sex) %>%
          summarise(PMI = mean(PMI), n_samples = n(), .groups = "drop") %>% as.data.frame()
        stopifnot(!anyDuplicated(donor_d$individual))
        rownames(donor_d) <- as.character(donor_d$individual)
        donor_d <- donor_d[colnames(nhoodCounts(donor_x)), , drop = FALSE]
        donor_d$age_z <- scale_4e(donor_d$age)
        donor_d$PMI_z <- scale_4e(donor_d$PMI)
        stopifnot(identical(rownames(donor_d), colnames(nhoodCounts(donor_x))))
        list(x = donor_x, design = donor_d)
      }
      primary_4e <- make_donor_4e(milo_design_4e, milo_4e, common_regions_4e)
      milo_donor_4e <- primary_4e$x
      donor_design_4e <- primary_4e$design
      print(donor_design_4e)
      write_csv_4e(donor_design_4e, "Figure3E_primary_donor_design.csv")
      da_results_donor_4e <- run_glm_4e(milo_donor_4e, donor_design_4e,
                                        ~ age_z + sex + PMI_z + diagnosis, "Donor GLM EC+SSC")
      write_csv_4e(da_results_donor_4e, "Figure3E_primary_donor_Milo_results.csv")

      # Export actual donor counts by region and group for the figure legend.
      write_csv_4e(
        milo_design_4e %>% filter(brain_region %in% common_regions_4e) %>%
          distinct(brain_region, diagnosis, individual) %>%
          count(brain_region, diagnosis, name = "n_donors"),
        "Figure3E_primary_donors_by_region.csv"
      )
      write_csv_4e(da_results_donor_4e, "Figure3E_Milo_differential_abundance_results.csv")
      # E.6 Sensitivity: original model and all-region donor model ----------------
      da_results_original_4e <- run_glm_4e(milo_4e, milo_design_4e, ~ diagnosis,
                                           "Original sample GLM")
      write_csv_4e(da_results_original_4e, "Figure3E_original_Milo_results.csv")
      all_donor_4e <- make_donor_4e(milo_design_4e, milo_4e)
      write_csv_4e(all_donor_4e$design, "Figure3E_all_regions_donor_design.csv")
      da_results_all_donor_4e <- run_glm_4e(all_donor_4e$x, all_donor_4e$design,
                                            ~ age_z + sex + PMI_z + diagnosis, "Donor GLM all regions")
      write_csv_4e(da_results_all_donor_4e, "Figure3E_all_regions_donor_results.csv")
      # E.7 Original vs primary donor logFC concordance ---------------------------
      comparison_4e <- da_results_original_4e %>%
        transmute(Nhood, IC_class, original_logFC = logFC, original_FDR = SpatialFDR,
                  original_ok = model_ok) %>%
        inner_join(da_results_donor_4e %>%
                     transmute(Nhood, donor_logFC = logFC, donor_FDR = SpatialFDR, donor_ok = model_ok),
                   by = "Nhood") %>%
        mutate(comparable = original_ok & donor_ok,
               same_direction = ifelse(comparable, sign(original_logFC) == sign(donor_logFC), NA))
      write_csv_4e(comparison_4e, "Figure3E_original_vs_donor_logFC.csv")
      comp_valid_4e <- filter(comparison_4e, comparable)
      if (nrow(comp_valid_4e) >= 2) {
        r_4e <- cor(comp_valid_4e$original_logFC, comp_valid_4e$donor_logFC)
        agree_4e <- mean(comp_valid_4e$same_direction)
        concordance_4e <- data.frame(n_nhoods = nrow(comp_valid_4e), Pearson_r = r_4e,
                                     sign_agreement = agree_4e)
        write_csv_4e(concordance_4e, "Figure3E_logFC_concordance_summary.csv")
      }
      # Neighborhoods overlap; do not calculate a Pearson significance P value.

      # E.8 Sensitivity: NB-GLMM with full covariates and donor random intercept ----
      # Milo 2.2.0 strongly discourages N < 60. Here N = 49 tissue samples.
      # This model is supplementary, even if it has more significant neighborhoods.
      da_results_glmm_4e <- NULL
      glmm_warnings_4e <- character()
      glmm_error_4e <- NULL
      if (run_glmm_4e) {
        if (!all(c("force", "glmm.solver", "fail.on.error") %in% names(formals(miloR::testNhoods)))) {
          glmm_error_4e <- "Installed miloR does not expose the required GLMM arguments."
        } else {
          da_results_glmm_4e <- tryCatch(withCallingHandlers({
            raw_glmm <- testNhoods(milo_4e,
                                   design = ~ brain_region + age_z + sex + PMI_z + diagnosis + (1 | individual),
                                   design.df = milo_design_4e, norm.method = "TMM", fdr.weighting = "k-distance",
                                   min.mean = 0, reduced.dim = "PCA", robust = TRUE, REML = TRUE,
                                   glmm.solver = "Fisher", max.iters = 200, intercept.type = "fixed",
                                   fail.on.error = FALSE, force = TRUE, BPPARAM = SerialParam())
            write_csv_4e(raw_glmm, "Figure3E_GLMM_raw_results.csv")
            finish_da_4e(raw_glmm, milo_4e, "Full NB-GLMM", mixed = TRUE)
          }, warning = function(w) {
            glmm_warnings_4e <<- c(glmm_warnings_4e, conditionMessage(w))
            # Do not suppress warnings from console.
          }), error = function(e) {
            glmm_error_4e <<- conditionMessage(e)
            message("GLMM did not complete: ", glmm_error_4e)
            NULL
          })
        }
      }
      writeLines(c(paste("miloR version:", packageVersion("miloR")),
                   paste("GLMM requested:", run_glmm_4e),
                   "GLMM is supplementary due to small sample size (N < 60).",
                   "Warnings:", unique(glmm_warnings_4e), "Error:", glmm_error_4e),
                 file.path(outdir_4e, "Figure3E_GLMM_diagnostics.txt"))
      if (!is.null(da_results_glmm_4e)) {
        write_csv_4e(da_results_glmm_4e, "Figure3E_GLMM_results.csv")
        print(table(da_results_glmm_4e$Converged, useNA = "always"))
        print(table(da_results_glmm_4e$model_ok, useNA = "always"))
      }
      # E.9 Summary, checkpoint and diagnostics -----------------------------------
      results_list_4e <- list(Original = da_results_original_4e, Primary = da_results_donor_4e,
                              All_regions_donor = da_results_all_donor_4e, GLMM = da_results_glmm_4e)
      results_list_4e <- Filter(Negate(is.null), results_list_4e)
      da_summary_4e <- bind_rows(lapply(results_list_4e, summary_da_4e))
      write_csv_4e(da_summary_4e, "Figure3E_model_summary.csv")
      print(as.data.frame(da_summary_4e), row.names = FALSE)
      saveRDS(list(sample_design = milo_design_4e, donor_design = donor_design_4e,
                   results = results_list_4e, summary = da_summary_4e, comparison = comparison_4e,
                   alpha = alpha_4e, glmm_warnings = glmm_warnings_4e, glmm_error = glmm_error_4e),
              file.path(outdir_4e, "Figure3E_results.rds"))
      # Save the shared graph with its original sample counts for future refits.
      saveRDS(milo_4e, file.path(outdir_4e, "Figure3E_Milo_object.rds"))
      capture.output(sessionInfo(), file = file.path(outdir_4e, "Figure3E_sessionInfo.txt"))

      save_plot_inputs(analysis_dir, "Figure3E", primary = da_results_donor_4e,
                       all_regions = da_results_all_donor_4e, glmm = da_results_glmm_4e,
                       comparison = comp_valid_4e, alpha = alpha_4e, donor_design = donor_design_4e)
    })

    # Figure 3F: paired donor tests by activity state
    local({
      outdir_4f <- prepare_directory(file.path(analysis_dir, "Figure3F"))
      classes_4f <- c("HTS", "MTS", "LTS")
      ic_colors_4f <- c(HTS = "#D88F91", MTS = "#BDBDBD", LTS = "#80BCC8")
      comparisons_4f <- list(c("HTS", "MTS"), c("HTS", "LTS"), c("MTS", "LTS"))
      comparison_names_4f <- vapply(comparisons_4f, paste, character(1), collapse = " vs ")


      # Recreate the pooled percentiles from this run's Seurat input and state mapping.
      required_cols_4f <- c("individual", "manifest", "diagnosis", "brain_region",
                            "IC_class", "CytoTRACE2_percentile")
      meta_4f <- scRNA_pipeline[[]]
      stopifnot(all(c(setdiff(required_cols_4f, "CytoTRACE2_percentile"),
                      "celltype_global", "CytoTRACE2_Score") %in% names(meta_4f)))
      dat_4f <- meta_4f %>%
        filter(celltype_global == "Micro", diagnosis %in% c("Control", "AD"),
               IC_class %in% classes_4f, is.finite(CytoTRACE2_Score)) %>%
        mutate(CytoTRACE2_percentile = percent_rank(CytoTRACE2_Score))
      cytotrace_df_4f <- dat_4f %>% select(all_of(required_cols_4f)) %>%
        mutate(across(c(individual, manifest, brain_region), as.character),
               diagnosis = factor(diagnosis, levels = c("Control", "AD")),
               IC_class = factor(IC_class, levels = classes_4f))
      stopifnot(nrow(cytotrace_df_4f) > 0, !anyNA(cytotrace_df_4f),
                all(is.finite(cytotrace_df_4f$CytoTRACE2_percentile)),
                all(between(cytotrace_df_4f$CytoTRACE2_percentile, 0, 1)),
                all(classes_4f %in% as.character(cytotrace_df_4f$IC_class)),
                all(c("Control", "AD") %in% as.character(cytotrace_df_4f$diagnosis)))
      sample_map_4f <- distinct(cytotrace_df_4f, manifest, individual, diagnosis, brain_region)
      donor_map_4f <- distinct(cytotrace_df_4f, individual, diagnosis)
      stopifnot(!anyDuplicated(sample_map_4f$manifest), !anyDuplicated(donor_map_4f$individual))
      print(table(donor_map_4f$diagnosis))
      cat("Nuclei:", nrow(cytotrace_df_4f), "Samples:", nrow(sample_map_4f),
          "Donors:", nrow(donor_map_4f), "\n")
      if (nrow(cytotrace_df_4f) != 15292 || nrow(sample_map_4f) != 49 ||
          nrow(donor_map_4f) != 17 || sum(donor_map_4f$diagnosis == "AD") != 9)
        warning("Data coverage differs from the original 15292 nuclei / 49 samples / 17 donors (9 AD). Check input.")

      # 3. Sample means and paired donor differences (equal sample weight)
      sample_summary_4f <- cytotrace_df_4f %>%
        group_by(individual, manifest, diagnosis, brain_region, IC_class) %>%
        summarise(n_cells = n(), mean_percentile = mean(CytoTRACE2_percentile),
                  median_percentile = median(CytoTRACE2_percentile),
                  SD_percentile = sd(CytoTRACE2_percentile), .groups = "drop")
      sample_wide_4f <- sample_summary_4f %>%
        select(individual, manifest, diagnosis, brain_region, IC_class, mean_percentile) %>%
        pivot_wider(names_from = IC_class, values_from = mean_percentile, names_expand = TRUE)
      print(colSums(is.na(sample_wide_4f[, classes_4f])))

      get_donor_difference_4f <- function(pair, data) {
        data %>% mutate(score1 = .data[[pair[1]]], score2 = .data[[pair[2]]],
                        difference = score1 - score2) %>%
          filter(is.finite(score1), is.finite(score2)) %>%
          group_by(individual, diagnosis) %>%
          summarise(n_paired_samples = n(), mean_group1 = mean(score1),
                    mean_group2 = mean(score2), difference = mean(difference),
                    .groups = "drop") %>%
          mutate(group1 = pair[1], group2 = pair[2], comparison = paste(pair, collapse = " vs "))
      }
      donor_differences_4f <- bind_rows(lapply(comparisons_4f, get_donor_difference_4f, data = sample_wide_4f))
      stopifnot(!anyDuplicated(donor_differences_4f[, c("individual", "comparison")]))

      # 4. Primary two-sided paired t-tests and Wilcoxon sensitivity; BH across 3 tests
      safe_test_4f <- function(expr) tryCatch(expr, error = function(e) {
        warning(conditionMessage(e)); NULL
      })
      stat_4f <- function(fit, name, index = 1L) {
        if (is.null(fit) || is.null(fit[[name]])) NA_real_ else unname(fit[[name]][index])
      }
      run_tests_4f <- function(data) {
        bind_rows(lapply(comparisons_4f, function(pair) {
          z <- filter(data, group1 == pair[1], group2 == pair[2])
          d <- z$difference; n_d <- length(d)
          tt <- if (n_d >= 2) safe_test_4f(t.test(d, mu = 0, alternative = "two.sided")) else NULL
          wt <- if (n_d >= 2 && any(d != 0)) safe_test_4f(wilcox.test(d, mu = 0, alternative = "two.sided", exact = FALSE)) else NULL
          tibble(group1 = pair[1], group2 = pair[2], comparison = paste(pair, collapse = " vs "),
                 n_donors = n_d, n_control = sum(z$diagnosis == "Control"), n_AD = sum(z$diagnosis == "AD"),
                 n_paired_samples = sum(z$n_paired_samples), mean_difference = if(n_d) mean(d) else NA_real_,
                 median_difference = if(n_d) median(d) else NA_real_, SD_difference = sd(d),
                 SE_difference = if(n_d >= 2) sd(d)/sqrt(n_d) else NA_real_,
                 CI_lower = stat_4f(tt, "conf.int", 1), CI_upper = stat_4f(tt, "conf.int", 2),
                 t_statistic = stat_4f(tt, "statistic"), df = stat_4f(tt, "parameter"),
                 n_positive = sum(d > 0), n_negative = sum(d < 0), n_zero = sum(d == 0),
                 p_value = stat_4f(tt, "p.value"), p_wilcox = stat_4f(wt, "p.value"),
                 shapiro_p = if(n_d >= 3 && n_d <= 5000 && sd(d) > 0) stat_4f(safe_test_4f(shapiro.test(d)), "p.value") else NA_real_)
        })) %>% mutate(p_value = ifelse(is.finite(p_value), p_value, NA_real_),
                       p_wilcox = ifelse(is.finite(p_wilcox), p_wilcox, NA_real_),
                       p_adj = p.adjust(p_value, method = "BH", n = 3),
                       p_wilcox_adj = p.adjust(p_wilcox, method = "BH", n = 3),
                       mean_difference_percentage_points = 100 * mean_difference,
                       significance = case_when(is.na(p_adj) ~ "NA", p_adj < 1e-4 ~ "****",
                         p_adj < 1e-3 ~ "***", p_adj < .01 ~ "**", p_adj < .05 ~ "*", TRUE ~ "ns"))
      }
      donor_results_4f <- run_tests_4f(donor_differences_4f)
      print(as.data.frame(donor_results_4f), row.names = FALSE)
      if (any(donor_results_4f$n_donors < 2) || anyNA(donor_results_4f$p_adj))
        stop("At least one comparison is not estimable. Check the donor-level data before plotting.")

      # 5. Preserve the exact donor means used by the statistical tests
      n_available_4f <- rowSums(is.finite(as.matrix(sample_wide_4f[, classes_4f])))
      print(table(n_available_4f))
      same_samples_4f <- !any(n_available_4f == 2)
      if (same_samples_4f) {
        donor_plot_wide_4f <- sample_wide_4f %>% filter(if_all(all_of(classes_4f), is.finite)) %>%
          group_by(individual, diagnosis) %>%
          summarise(n_paired_samples = n(), across(all_of(classes_4f), mean), .groups = "drop")
        for (pair in comparisons_4f) {
          check_4f <- donor_differences_4f %>% filter(group1 == pair[1], group2 == pair[2]) %>%
            left_join(donor_plot_wide_4f %>% transmute(individual,
              plot_mean1 = .data[[pair[1]]], plot_mean2 = .data[[pair[2]]], plot_n = n_paired_samples), by = "individual")
          stopifnot(nrow(check_4f) == nrow(donor_plot_wide_4f),
                    all(check_4f$n_paired_samples == check_4f$plot_n),
                    isTRUE(all.equal(check_4f$mean_group1, check_4f$plot_mean1, tolerance = 1e-8)),
                    isTRUE(all.equal(check_4f$mean_group2, check_4f$plot_mean2, tolerance = 1e-8)),
                    isTRUE(all.equal(check_4f$difference, check_4f$plot_mean1-check_4f$plot_mean2, tolerance = 1e-8)))
        }
        donor_plot_df_4f <- donor_plot_wide_4f %>%
          pivot_longer(all_of(classes_4f), names_to = "IC_class", values_to = "mean_percentile")
      } else {
        # Different paired tissue samples: plot each original comparison separately.
        donor_plot_df_4f <- bind_rows(
          transmute(donor_differences_4f, individual, diagnosis, comparison, n_paired_samples,
                    IC_class = group1, mean_percentile = mean_group1),
          transmute(donor_differences_4f, individual, diagnosis, comparison, n_paired_samples,
                    IC_class = group2, mean_percentile = mean_group2)) %>%
          mutate(comparison = factor(comparison, levels = comparison_names_4f))
        message("Different paired sample sets: using three pairwise panels.")
      }
      donor_plot_df_4f <- donor_plot_df_4f %>% mutate(IC_class = factor(IC_class, levels = classes_4f))
      n_donors_plot_4f <- n_distinct(donor_plot_df_4f$individual)
      tables_4f <- list(Sample_summary=sample_summary_4f, Sample_wide=sample_wide_4f,
                        Donor_differences=donor_differences_4f, Primary_results=donor_results_4f,
                        Donor_plot_data=donor_plot_df_4f)
      for (nm in names(tables_4f)) write.csv(tables_4f[[nm]], file.path(outdir_4f, paste0("Figure3F_complete_",nm,".csv")), row.names=FALSE)
      if (requireNamespace("writexl", quietly=TRUE)) writexl::write_xlsx(tables_4f, file.path(outdir_4f,"Supplementary_Table_Figure3F_donor_violin.xlsx"))

      save_plot_inputs(analysis_dir, "Figure3F", donor_means = donor_plot_df_4f,
                       paired_tests = donor_results_4f, same_samples = same_samples_4f,
                       classes = classes_4f, comparison_names = comparison_names_4f,
                       n_donors = n_donors_plot_4f)
    })

    # Figure 3G / S1B: mixed models and within-donor regressions
    local({
      outdir_4g <- prepare_directory(file.path(analysis_dir, "Figure3G"))
      # ------------------------------
      # G.1 Prepare microglia metadata
      # ------------------------------
      required_vars_4g <- c("celltype_global", "diagnosis", "individual", "manifest",
                            "brain_region", "age", "sex", "PMI",
                            "Scoring", "CytoTRACE2_Score")
      missing_vars_4g <- setdiff(required_vars_4g, colnames(scRNA_pipeline@meta.data))
      if (length(missing_vars_4g)) stop("Missing metadata: ", paste(missing_vars_4g, collapse = ", "))
      micro_4g <- subset(scRNA_pipeline, subset = celltype_global == "Micro" & diagnosis %in% c("Control", "AD"))
      num_4g <- function(x) as.numeric(as.character(x))
      cor_df_4g <- micro_4g@meta.data %>%
        transmute(cell_id = rownames(micro_4g@meta.data),
                  individual = factor(individual), manifest = factor(manifest),
                  diagnosis = factor(diagnosis, levels = c("Control", "AD")),
                  brain_region = factor(brain_region), age = num_4g(age),
                  sex = factor(sex), PMI = num_4g(PMI),
                  Scoring = num_4g(Scoring), CytoTRACE2_Score = num_4g(CytoTRACE2_Score)) %>% droplevels()
      if (anyNA(cor_df_4g) || any(!vapply(cor_df_4g[vapply(cor_df_4g, is.numeric, logical(1))],
                                            function(x) all(is.finite(x)), logical(1)))) {
        stop("Missing or invalid metadata. No nuclei have been silently excluded.")
      }
      stopifnot(!anyDuplicated(cor_df_4g$cell_id), nrow(cor_df_4g) > 1)

      # ------------------------------
      # G.2 Check donor/sample structure
      # ------------------------------
      donor_map_4g <- cor_df_4g %>% distinct(individual, diagnosis, age, sex)
      sample_map_4g <- cor_df_4g %>% distinct(manifest, individual, diagnosis, brain_region, age, sex, PMI)
      stopifnot(!anyDuplicated(donor_map_4g$individual), !anyDuplicated(sample_map_4g$manifest))
      n_donors_4g <- nrow(donor_map_4g)
      n_samples_4g <- nrow(sample_map_4g)
      n_cells_4g <- nrow(cor_df_4g)
      n_control_donors_4g <- sum(donor_map_4g$diagnosis == "Control")
      n_ad_donors_4g <- sum(donor_map_4g$diagnosis == "AD")
      cat("\n========== Sample information ==========\n")
      print(table(donor_map_4g$diagnosis))
      print(table(sample_map_4g$diagnosis))
      print(table(cor_df_4g$diagnosis))
      print(table(sample_map_4g$individual, sample_map_4g$brain_region))
      cat("Donors:", n_donors_4g, "Samples:", n_samples_4g, "Nuclei:", n_cells_4g, "\n")
      # Strict check for reproducing the previously reported analysis population.
      if (n_donors_4g != 17 || n_samples_4g != 49 || n_cells_4g != 15292 ||
          n_control_donors_4g != 8 || n_ad_donors_4g != 9) {
        stop("Analysis population differs from the original 3G. Check metadata and scoring.")
      }

      # ------------------------------
      # G.3 Percentile, scaling and descriptive r
      # ------------------------------
      scale_safe_4g <- function(x) {
        stopifnot(all(is.finite(x)), sd(x) > 0)
        as.numeric(scale(x))
      }
      cor_df_4g <- cor_df_4g %>%
        mutate(CytoTRACE2_percentile = percent_rank(CytoTRACE2_Score),
               age_z = scale_safe_4g(age), PMI_z = scale_safe_4g(PMI))
      stopifnot(sd(cor_df_4g$Scoring) > 0, sd(cor_df_4g$CytoTRACE2_percentile) > 0)
      pearson_r_4g <- cor(cor_df_4g$Scoring, cor_df_4g$CytoTRACE2_percentile)
      # No naive cell-level Pearson P value or confidence interval is calculated.

      # ------------------------------
      # G.4 Decompose Scoring (original cell-weighted means)
      # ------------------------------
      cor_df_4g <- cor_df_4g %>%
        group_by(individual) %>% mutate(Scoring_donor = mean(Scoring)) %>% ungroup() %>%
        group_by(manifest) %>% mutate(Scoring_sample = mean(Scoring)) %>% ungroup() %>%
        mutate(Scoring_within = Scoring - Scoring_sample,
               Scoring_between_sample = Scoring_sample - Scoring_donor,
               Scoring_between_donor = Scoring_donor - mean(Scoring))
      within_check_4g <- cor_df_4g %>% group_by(manifest) %>%
        summarise(n_cells = n(), SD_Scoring = sd(Scoring),
                  mean_within = mean(Scoring_within), .groups = "drop")
      stopifnot(all(is.finite(within_check_4g$SD_Scoring)), all(within_check_4g$SD_Scoring > 0),
                all(abs(within_check_4g$mean_within) < 1e-8),
                max(abs(with(cor_df_4g, Scoring - mean(Scoring) - Scoring_within -
                               Scoring_between_sample - Scoring_between_donor))) < 1e-8)

      # ------------------------------
      # G.5 Define models and check design
      # ------------------------------
      formula_4g <- CytoTRACE2_percentile ~ Scoring_within + Scoring_between_sample +
        Scoring_between_donor + brain_region + age_z + sex + PMI_z + diagnosis +
        (1 + Scoring_within || individual) + (1 | manifest)
      formula_RI_4g <- CytoTRACE2_percentile ~ Scoring_within + Scoring_between_sample +
        Scoring_between_donor + brain_region + age_z + sex + PMI_z + diagnosis + (1 | individual) + (1 | manifest)
      design_4g <- model.matrix(lme4::nobars(formula_4g), data = cor_df_4g)
      stopifnot(qr(design_4g)$rank == ncol(design_4g))
      design_kappa_4g <- kappa(design_4g)
      cat("\nFixed-effect design rank:", qr(design_4g)$rank, "/", ncol(design_4g),
          " Condition number:", design_kappa_4g, "\n")

      # ------------------------------
      # G.6 Fit LMM and check convergence
      # ------------------------------
      fit_lmm_4g <- function(model_formula, model_name) {
        ww <- character()
        ee <- ""
        fit <- tryCatch(withCallingHandlers(
          lmerTest::lmer(model_formula, data = cor_df_4g, REML = TRUE,
                        control = lme4::lmerControl(optimizer = "bobyqa",
                                                    optCtrl = list(maxfun = 200000))),
          warning = function(w) { ww <<- c(ww, conditionMessage(w)); invokeRestart("muffleWarning") }),
          error = function(e) { ee <<- conditionMessage(e); NULL })
        if (is.null(fit)) {
          return(list(fit = NULL, result = data.frame(Model = model_name, term = "Scoring_within",
            beta = NA_real_, SE = NA_real_, df = NA_real_, t_value = NA_real_,
            CI_lower = NA_real_, CI_upper = NA_real_, p_value = NA_real_, singular = NA,
            converged = FALSE, model_ok = FALSE, warnings = paste(unique(ww), collapse = "; "), error = ee),
            coefficients = NULL))
        }
        singular <- lme4::isSingular(fit, tol = 1e-4)
        optcode <- fit@optinfo$conv$opt
        msgs <- fit@optinfo$conv$lme4$messages
        converged <- (length(optcode) == 0L || all(optcode == 0)) && length(msgs) == 0L
        cm <- summary(fit, ddf = "Satterthwaite")$coefficients
        co <- data.frame(term = rownames(cm), beta = cm[, "Estimate"], SE = cm[, "Std. Error"],
                         df = cm[, "df"], t_value = cm[, "t value"], p_value = cm[, "Pr(>|t|)"],
                         row.names = NULL) %>%
          mutate(CI_lower = beta - qt(.975, df) * SE, CI_upper = beta + qt(.975, df) * SE)
        rr <- co %>% filter(term == "Scoring_within")
        stopifnot(nrow(rr) == 1)
        rr <- rr %>% mutate(Model = model_name, singular = singular, converged = converged,
          model_ok = converged && !singular && length(ww) == 0 &&
            all(is.finite(c(beta, SE, df, CI_lower, CI_upper, p_value))) && SE > 0 && df > 0 &&
            p_value >= 0 && p_value <= 1,
          warnings = paste(unique(c(ww, msgs)), collapse = "; "), error = ee)
        list(fit = fit, result = rr, coefficients = co %>% mutate(Model = model_name))
      }
      primary_4g <- fit_lmm_4g(formula_4g, "Random-intercept and slope LMM")
      RI_4g <- fit_lmm_4g(formula_RI_4g, "Random-intercept LMM")
      lmm_fit_4g <- primary_4g$fit
      lmm_RI_4g <- RI_4g$fit
      add_counts_4g <- function(x) x %>% mutate(n_control_donors = n_control_donors_4g,
        n_ad_donors = n_ad_donors_4g, n_donors = n_donors_4g, n_samples = n_samples_4g, n_cells = n_cells_4g,
        Pearson_r_descriptive = pearson_r_4g, design_kappa = design_kappa_4g)
      lmm_results_4g <- add_counts_4g(primary_4g$result)
      RI_results_4g <- add_counts_4g(RI_4g$result)
      print(as.data.frame(lmm_results_4g), row.names = FALSE)
      print(as.data.frame(RI_results_4g), row.names = FALSE)
      write.csv(lmm_results_4g, file.path(outdir_4g, "Figure3G_LMM_results.csv"), row.names = FALSE)
      write.csv(RI_results_4g, file.path(outdir_4g, "Figure3G_RI_results.csv"), row.names = FALSE)
      saveRDS(list(primary = primary_4g, RI = RI_4g), file.path(outdir_4g, "Figure3G_fitted_models.rds"))
      if (!isTRUE(lmm_results_4g$model_ok)) warning("Primary LMM requires diagnostic review; its P value will not be annotated.")

      # ------------------------------
      # G.7 Donor-level slope sensitivity
      # ------------------------------
      # Within each donor, sample fixed effects absorb sample/donor-constant covariates.
      # No nucleus-level QC covariates, consistent with this version of the primary analysis.
      donor_slopes_4g <- cor_df_4g %>% group_by(individual) %>% group_modify(~ {
        dat <- droplevels(.x)
        terms_i <- c("Scoring_within")
        if (n_distinct(dat$manifest) > 1) terms_i <- c(terms_i, "factor(manifest)")
        fit_i <- lm(reformulate(terms_i, response = "CytoTRACE2_percentile"), data = dat)
        cm <- summary(fit_i)$coefficients
        b <- unname(coef(fit_i)["Scoring_within"])
        se <- if ("Scoring_within" %in% rownames(cm)) cm["Scoring_within", "Std. Error"] else NA_real_
        dfi <- df.residual(fit_i)
        rank_deficient <- fit_i$rank < ncol(model.matrix(fit_i))
        data.frame(diagnosis = as.character(first(dat$diagnosis)), n_cells = nrow(dat),
                   n_samples = n_distinct(dat$manifest), Pearson_r = cor(dat$Scoring, dat$CytoTRACE2_percentile),
                   beta = b, SE = se, df = dfi,
                   CI_lower = b - qt(.975, dfi) * se, CI_upper = b + qt(.975, dfi) * se,
                   rank_deficient = rank_deficient,
                   model_ok = !rank_deficient && all(is.finite(c(b, se))) && se > 0 && dfi > 0)
      }) %>% ungroup()
      write.csv(donor_slopes_4g, file.path(outdir_4g, "Figure3G_donor_slopes.csv"), row.names = FALSE)
      stopifnot(nrow(donor_slopes_4g) == n_donors_4g, all(donor_slopes_4g$model_ok))
      # Equal donor weights; no inverse-variance pooling of cell-level estimates.
      betas_4g <- donor_slopes_4g$beta
      donor_test_4g <- t.test(betas_4g, mu = 0, alternative = "two.sided")
      nonzero_4g <- betas_4g[betas_4g != 0]
      donor_results_4g <- data.frame(Model = "Donor-level slope sensitivity", beta = mean(betas_4g),
        SE = sd(betas_4g) / sqrt(length(betas_4g)), df = length(betas_4g) - 1,
        CI_lower = donor_test_4g$conf.int[1], CI_upper = donor_test_4g$conf.int[2], p_value = donor_test_4g$p.value,
        median_beta = median(betas_4g), SD_beta = sd(betas_4g), n_donors = length(betas_4g),
        n_samples = n_samples_4g, n_cells = n_cells_4g,
        n_positive = sum(betas_4g > 0), n_negative = sum(betas_4g < 0), n_zero = sum(betas_4g == 0),
        sign_test_p = if (length(nonzero_4g)) binom.test(sum(nonzero_4g > 0), length(nonzero_4g), p = .5)$p.value else NA_real_,
        p_wilcox = wilcox.test(betas_4g, mu = 0, exact = FALSE)$p.value)
      print(as.data.frame(donor_results_4g), row.names = FALSE)

      # ------------------------------
      # G.8 Leave-one-donor-out slope sensitivity (not refitting the LMM)
      # ------------------------------
      loo_results_4g <- bind_rows(lapply(seq_along(betas_4g), function(i) {
        tt <- t.test(betas_4g[-i], mu = 0, alternative = "two.sided")
        data.frame(excluded_donor = as.character(donor_slopes_4g$individual[i]),
                   n_donors = length(betas_4g) - 1, mean_beta = unname(tt$estimate),
                   CI_lower = tt$conf.int[1], CI_upper = tt$conf.int[2], p_value = tt$p.value)
      }))
      loo_summary_4g <- loo_results_4g %>% summarise(min_beta = min(mean_beta), max_beta = max(mean_beta),
        min_P = min(p_value), max_P = max(p_value), all_positive = all(mean_beta > 0), all_significant = all(p_value < .05))
      model_comparison_4g <- bind_rows(
        lmm_results_4g %>% mutate(beta = ifelse(model_ok, beta, NA_real_),
          CI_lower = ifelse(model_ok, CI_lower, NA_real_), CI_upper = ifelse(model_ok, CI_upper, NA_real_),
          p_value = ifelse(model_ok, p_value, NA_real_)),
        RI_results_4g %>% mutate(beta = ifelse(model_ok, beta, NA_real_),
          CI_lower = ifelse(model_ok, CI_lower, NA_real_), CI_upper = ifelse(model_ok, CI_upper, NA_real_),
          p_value = ifelse(model_ok, p_value, NA_real_)),
        donor_results_4g %>% mutate(model_ok = TRUE)) %>%
        select(Model, beta, CI_lower, CI_upper, p_value, n_donors, n_samples, n_cells, singular, converged, model_ok)
      # No BH across the primary hypothesis and its sensitivity analyses.
      print(as.data.frame(model_comparison_4g), row.names = FALSE)
      print(as.data.frame(loo_summary_4g), row.names = FALSE)

      # ------------------------------
      # G.9 Export tables and diagnostics
      # ------------------------------
      tables_4g <- list(LMM_results = lmm_results_4g, RI_results = RI_results_4g,
        donor_slopes = donor_slopes_4g, donor_sensitivity = donor_results_4g,
        model_comparison = model_comparison_4g, LODO_results = loo_results_4g,
        LODO_summary = loo_summary_4g, donor_map = donor_map_4g, sample_map = sample_map_4g,
        fixed_effects = bind_rows(primary_4g$coefficients, RI_4g$coefficients))
      for (nm in names(tables_4g)) write.csv(tables_4g[[nm]],
        file.path(outdir_4g, paste0("Figure3G_", nm, ".csv")), row.names = FALSE)
      if (requireNamespace("writexl", quietly = TRUE)) {
        writexl::write_xlsx(tables_4g, file.path(outdir_4g, "Supplementary_Table_Figure3G.xlsx"))
      }
      capture.output({
        print(formula_4g); print(formula_RI_4g)
        for (obj in list(primary_4g, RI_4g)) {
          print(obj$result)
          if (!is.null(obj$fit)) { print(summary(obj$fit)); print(VarCorr(obj$fit)) }
        }
        print(donor_results_4g); print(loo_summary_4g); print(sessionInfo())
      }, file = file.path(outdir_4g, "Figure3G_model_summary.txt"))

      # Save the unadjusted line for display and retain inferential output separately.
      fit_line_4g <- lm(CytoTRACE2_percentile ~ Scoring, data = cor_df_4g)
      line_4g <- data.frame(Scoring = range(cor_df_4g$Scoring))
      line_4g$CytoTRACE2_percentile <- unname(predict(fit_line_4g, newdata = line_4g))
      diagnostics_4g <- if (is.null(lmm_fit_4g)) NULL else {
        data.frame(fitted = fitted(lmm_fit_4g), residual = residuals(lmm_fit_4g))
      }
      save_plot_inputs(analysis_dir, "Figure3G",
                       points = select(cor_df_4g, Scoring, CytoTRACE2_percentile), line = line_4g,
                       lmm = lmm_results_4g, donor_slopes = donor_slopes_4g,
                       donor_test = donor_results_4g, diagnostics = diagnostics_4g,
                       descriptive_r = pearson_r_4g, n_donors = n_donors_4g,
                       n_samples = n_samples_4g, n_nuclei = n_cells_4g)
    })

    # Figure S1A: beta-binomial donor-aware abundance analysis
    local({
      outdir_4d <- prepare_directory(file.path(analysis_dir, "FigureS1A"))
      classes_4d <- c("HTS", "MTS", "LTS")
      # ------------------------------
      # D.1 Prepare microglia metadata
      # ------------------------------
      micro_4d <- subset(
        scRNA_pipeline,
        subset = celltype_global == "Micro" &
          diagnosis %in% c("Control", "AD")
      )
      required_vars_4d <- c(
        "IC_class",
        "diagnosis",
        "individual",
        "manifest",
        "brain_region",
        "age",
        "sex",
        "PMI"
      )
      missing_vars_4d <- setdiff(
        required_vars_4d,
        colnames(micro_4d@meta.data)
      )
      if (length(missing_vars_4d) > 0) {
        stop(
          "Missing metadata: ",
          paste(missing_vars_4d, collapse = ", ")
        )
      }
      roe_meta_4d <- micro_4d@meta.data %>%
        transmute(
          IC_class = factor(
            IC_class,
            levels = classes_4d
          ),
          diagnosis = factor(
            diagnosis,
            levels = c("Control", "AD")
          ),
          individual = factor(individual),
          manifest = factor(manifest),
          brain_region = factor(brain_region),
          age = as.numeric(as.character(age)),
          sex = factor(sex),
          PMI = as.numeric(as.character(PMI))
        )
      # Avoid silently changing the analysis population
      if (
        anyNA(roe_meta_4d) ||
        any(!is.finite(roe_meta_4d$age)) ||
        any(!is.finite(roe_meta_4d$PMI))
      ) {
        stop("Missing or invalid metadata. Please check.")
      }
      roe_meta_4d <- droplevels(roe_meta_4d)
      # ------------------------------
      # D.2 Check donor/sample structure
      # ------------------------------
      donor_map_4d <- roe_meta_4d %>%
        distinct(
          individual,
          diagnosis,
          age,
          sex
        )
      sample_map_4d <- roe_meta_4d %>%
        distinct(
          manifest,
          individual,
          diagnosis,
          brain_region,
          age,
          sex,
          PMI
        )
      stopifnot(
        !anyDuplicated(donor_map_4d$individual),
        !anyDuplicated(sample_map_4d$manifest)
      )
      n_donors_4d <- n_distinct(
        roe_meta_4d$individual
      )
      n_samples_4d <- n_distinct(
        roe_meta_4d$manifest
      )
      n_cells_4d <- nrow(roe_meta_4d)
      n_control_4d <- sum(
        donor_map_4d$diagnosis == "Control"
      )
      n_ad_4d <- sum(
        donor_map_4d$diagnosis == "AD"
      )
      cat("\n========== Sample information ==========\n")
      cat("Control donors:", n_control_4d, "\n")
      cat("AD donors:", n_ad_4d, "\n")
      cat("Total donors:", n_donors_4d, "\n")
      cat("Total samples:", n_samples_4d, "\n")
      cat("Total nuclei:", n_cells_4d, "\n")
      print(table(donor_map_4d$diagnosis))
      print(table(sample_map_4d$diagnosis))
      print(table(roe_meta_4d$diagnosis))
      if (
        n_donors_4d != 17 ||
        n_samples_4d != 49 ||
        n_cells_4d != 15292
      ) {
        warning(
          "Analysis population differs from expected ",
          "17 donors, 49 samples and 15292 nuclei."
        )
      }
      # ------------------------------
      # D.4 Aggregate counts by tissue sample
      # ------------------------------
      # Each manifest is one tissue sample.
      # The three cell-class counts sum to n_total.
      sample_df_4d <- roe_meta_4d %>%
        group_by(
          manifest,
          individual,
          diagnosis,
          brain_region,
          age,
          sex,
          PMI
        ) %>%
        summarise(
          n_total = n(),
          HTS = sum(IC_class == "HTS"),
          MTS = sum(IC_class == "MTS"),
          LTS = sum(IC_class == "LTS"),
          .groups = "drop"
        )
      stopifnot(
        nrow(sample_df_4d) == n_samples_4d,
        sum(sample_df_4d$n_total) == n_cells_4d,
        all(sample_df_4d$n_total > 0),
        all(
          sample_df_4d$HTS +
            sample_df_4d$MTS +
            sample_df_4d$LTS ==
            sample_df_4d$n_total
        ),
        sd(sample_df_4d$age) > 0,
        sd(sample_df_4d$PMI) > 0
      )
      sample_df_4d <- sample_df_4d %>%
        mutate(
          age_z = as.numeric(scale(age)),
          PMI_z = as.numeric(scale(PMI))
        )
      sample_long_4d <- sample_df_4d %>%
        pivot_longer(
          cols = all_of(classes_4d),
          names_to = "IC_class",
          values_to = "n_class"
        ) %>%
        mutate(
          IC_class = factor(
            IC_class,
            levels = classes_4d
          ),
          n_other = n_total - n_class,
          proportion = n_class / n_total
        )
      cat("\n========== Tissue sample counts ==========\n")
      print(
        as.data.frame(sample_df_4d),
        row.names = FALSE
      )
      # ------------------------------
      # D.5 Define statistical models
      # ------------------------------
      # Primary model:
      # Adjust clinical covariates and brain region.
      # Random intercept for repeated donor samples.
      formula_full_4d <- cbind(n_class, n_other) ~
        diagnosis +
        brain_region +
        age_z +
        sex +
        PMI_z +
        (1 | individual)
      # Reduced sensitivity model:
      # Adjust brain region and donor dependency.
      formula_reduced_4d <- cbind(n_class, n_other) ~
        diagnosis +
        brain_region +
        (1 | individual)
      # Check fixed-effect rank
      design_full_4d <- model.matrix(
        ~ diagnosis +
          brain_region +
          age_z +
          sex +
          PMI_z,
        data = sample_df_4d
      )
      stopifnot(
        qr(design_full_4d)$rank ==
          ncol(design_full_4d)
      )
      cat("\nDesign condition number:",
          kappa(design_full_4d), "\n")
      print(formula_full_4d)
      print(formula_reduced_4d)
      # ------------------------------
      # D.6 Beta-binomial GLMM function
      # ------------------------------
      fit_bb_4d <- function(
          cell_class,
          model_formula,
          model_name
      ) {
        dat <- sample_long_4d %>%
          filter(IC_class == cell_class) %>%
          droplevels()
        model_warnings <- character()
        model_error <- NULL
        fit <- tryCatch(
          withCallingHandlers(
            glmmTMB(
              formula = model_formula,
              data = dat,
              family = betabinomial(
                link = "logit"
              ),
              control = glmmTMBControl(
                optCtrl = list(
                  iter.max = 10000,
                  eval.max = 10000
                )
              )
            ),
            warning = function(w) {
              model_warnings <<- c(
                model_warnings,
                conditionMessage(w)
              )
              invokeRestart("muffleWarning")
            }
          ),
          error = function(e) {
            model_error <<- conditionMessage(e)
            NULL
          }
        )
        # Return a result even if model fitting fails
        result <- data.frame(
          IC_class = cell_class,
          Model = model_name,
          beta = NA_real_,
          SE = NA_real_,
          OR = NA_real_,
          CI_lower = NA_real_,
          CI_upper = NA_real_,
          p_value = NA_real_,
          n_control_donors = n_control_4d,
          n_ad_donors = n_ad_4d,
          n_donors = n_distinct(dat$individual),
          n_samples = nrow(dat),
          n_cells = sum(dat$n_total),
          donor_SD = NA_real_,
          near_zero_RE = NA,
          convergence = FALSE,
          pdHess = FALSE,
          model_ok = FALSE,
          warnings = paste(
            unique(model_warnings),
            collapse = "; "
          ),
          error = if (is.null(model_error)) {
            ""
          } else {
            model_error
          }
        )
        if (is.null(fit)) {
          return(
            list(
              fit = NULL,
              result = result
            )
          )
        }
        converged <- isTRUE(
          fit$fit$convergence == 0
        )
        pdHess <- isTRUE(
          fit$sdr$pdHess
        )
        donor_SD <- as.numeric(
          attr(
            VarCorr(fit)$cond$individual,
            "stddev"
          )
        )[1]
        near_zero_RE <- is.finite(donor_SD) &&
          donor_SD < 1e-4
        coef_mat <- tryCatch(
          withCallingHandlers(
            summary(fit)$coefficients$cond,
            warning = function(w) {
              model_warnings <<- c(
                model_warnings,
                conditionMessage(w)
              )
              invokeRestart("muffleWarning")
            }
          ),
          error = function(e) {
            model_error <<- conditionMessage(e)
            NULL
          }
        )
        result$donor_SD <- donor_SD
        result$near_zero_RE <- near_zero_RE
        result$convergence <- converged
        result$pdHess <- pdHess
        if (
          !is.null(coef_mat) &&
          "diagnosisAD" %in% rownames(coef_mat)
        ) {
          beta <- unname(
            coef_mat["diagnosisAD", "Estimate"]
          )
          SE <- unname(
            coef_mat["diagnosisAD", "Std. Error"]
          )
          p_val <- unname(
            coef_mat["diagnosisAD", "Pr(>|z|)"]
          )
          result$beta <- beta
          result$SE <- SE
          result$OR <- exp(beta)
          result$CI_lower <- exp(
            beta - qnorm(0.975) * SE
          )
          result$CI_upper <- exp(
            beta + qnorm(0.975) * SE
          )
          result$p_value <- p_val
          result$model_ok <-
            converged &&
            pdHess &&
            is.finite(donor_SD) &&
            !near_zero_RE &&
            length(model_warnings) == 0 &&
            all(is.finite(c(beta, SE, p_val))) &&
            SE > 0
        }
        result$warnings <- paste(
          unique(model_warnings),
          collapse = "; "
        )
        result$error <- if (
          is.null(model_error)
        ) "" else model_error
        return(
          list(
            fit = fit,
            result = result
          )
        )
      }
      # ------------------------------
      # D.7 Fit primary models
      # ------------------------------
      bb_full_4d <- setNames(
        lapply(
          classes_4d,
          function(cl) {
            fit_bb_4d(
              cell_class = cl,
              model_formula = formula_full_4d,
              model_name = "Full GLMM"
            )
          }
        ),
        classes_4d
      )
      glmm_results_4d <- bind_rows(
        lapply(
          bb_full_4d,
          function(x) x$result
        )
      ) %>%
        mutate(
          # Do not use unreliable models for inference
          p_valid = ifelse(
            model_ok,
            p_value,
            NA_real_
          ),
          p_adj_BH = p.adjust(
            p_valid,
            method = "BH",
            n = length(classes_4d)
          ),
          significance = case_when(
            !model_ok          ~ "Review",
            p_adj_BH < 0.001   ~ "***",
            p_adj_BH < 0.01    ~ "**",
            p_adj_BH < 0.05    ~ "*",
            TRUE               ~ "ns"
          ),
          direction = case_when(
            !model_ok ~ "Review",
            OR > 1 ~ "Higher odds in AD",
            OR < 1 ~ "Lower odds in AD",
            TRUE   ~ "No difference"
          )
        )
      cat("\n========== Primary GLMM results ==========\n")
      print(
        as.data.frame(glmm_results_4d),
        row.names = FALSE
      )
      # ------------------------------
      # D.8 Reduced-model sensitivity
      # ------------------------------
      bb_reduced_4d <- setNames(
        lapply(
          classes_4d,
          function(cl) {
            fit_bb_4d(
              cell_class = cl,
              model_formula = formula_reduced_4d,
              model_name = "Reduced GLMM"
            )
          }
        ),
        classes_4d
      )
      reduced_results_4d <- bind_rows(
        lapply(
          bb_reduced_4d,
          function(x) x$result
        )
      ) %>%
        mutate(
          p_valid = ifelse(
            model_ok,
            p_value,
            NA_real_
          ),
          p_adj_BH = p.adjust(
            p_valid,
            method = "BH",
            n = length(classes_4d)
          )
        )
      cat("\n========== Reduced GLMM results ==========\n")
      print(
        as.data.frame(reduced_results_4d),
        row.names = FALSE
      )
      model_comparison_4d <- bind_rows(
        glmm_results_4d,
        reduced_results_4d
      )
      # ------------------------------
      # D.9 Donor-level sensitivity
      # ------------------------------
      # Pool tissue counts within each donor.
      # Each donor contributes one proportion per class.
      donor_prop_4d <- sample_long_4d %>%
        group_by(
          individual,
          diagnosis,
          IC_class
        ) %>%
        summarise(
          n_class = sum(n_class),
          n_total = sum(n_total),
          n_samples = n_distinct(manifest),
          proportion = n_class / n_total,
          .groups = "drop"
        )
      # Welch t-test of donor-level proportions.
      # This is an unadjusted sensitivity analysis.
      donor_results_4d <- bind_rows(
        lapply(classes_4d, function(cl) {
          dat <- donor_prop_4d %>%
            filter(IC_class == cl)
          ad <- dat$proportion[
            dat$diagnosis == "AD"
          ]
          control <- dat$proportion[
            dat$diagnosis == "Control"
          ]
          tt <- tryCatch(
            t.test(
              ad,
              control,
              var.equal = FALSE
            ),
            error = function(e) NULL
          )
          data.frame(
            IC_class = cl,
            n_AD = length(ad),
            n_Control = length(control),
            mean_AD = mean(ad),
            mean_Control = mean(control),
            median_AD = median(ad),
            median_Control = median(control),
            difference = mean(ad) - mean(control),
            CI_lower = if (is.null(tt)) {
              NA_real_
            } else {
              tt$conf.int[1]
            },
            CI_upper = if (is.null(tt)) {
              NA_real_
            } else {
              tt$conf.int[2]
            },
            p_value = if (is.null(tt)) {
              NA_real_
            } else {
              tt$p.value
            }
          )
        })
      ) %>%
        mutate(
          p_adj_BH = p.adjust(
            p_value,
            method = "BH",
            n = length(classes_4d)
          ),
          difference_percentage_points =
            difference * 100
        )
      cat("\n========== Donor-level sensitivity ==========\n")
      print(
        as.data.frame(donor_results_4d),
        row.names = FALSE
      )

      # D.10 Export statistical tables and fitted models
      # Full GLMM results retain raw estimates even for flagged fits (model_ok = FALSE).
      # The supplementary table masks invalid inferential estimates.
      table_glmm_4d <- glmm_results_4d %>%
        transmute(IC_class, n_control_donors, n_ad_donors, n_samples, n_cells,
                  OR = ifelse(model_ok, OR, NA_real_),
                  CI_lower = ifelse(model_ok, CI_lower, NA_real_),
                  CI_upper = ifelse(model_ok, CI_upper, NA_real_),
                  p_value = p_valid, FDR = p_adj_BH,
                  status = ifelse(model_ok, "OK", "Review"))

      table_donor_4d <- donor_results_4d %>%
        transmute(IC_class, n_AD, n_Control,
                  mean_AD_percent = mean_AD * 100,
                  mean_Control_percent = mean_Control * 100,
                  difference_percentage_points,
                  CI_lower_pp = CI_lower * 100,
                  CI_upper_pp = CI_upper * 100,
                  p_value, FDR = p_adj_BH)

      tables_4d <- list(
        GLMM_results = glmm_results_4d,
        GLMM_supplement = table_glmm_4d,
        donor_sensitivity = donor_results_4d,
        donor_sensitivity_supplement = table_donor_4d,
        donor_proportions = donor_prop_4d,
        sample_proportions = sample_long_4d,
        reduced_GLMM_results = reduced_results_4d,
        model_comparison = model_comparison_4d
      )
      for (nm in names(tables_4d)) {
        write.csv(tables_4d[[nm]],
                  file.path(outdir_4d, paste0("Figure3D_", nm, ".csv")),
                  row.names = FALSE)
      }
      saveRDS(bb_full_4d, file.path(outdir_4d, "Figure3D_primary_GLMM_models.rds"))
      saveRDS(bb_reduced_4d, file.path(outdir_4d, "Figure3D_reduced_GLMM_models.rds"))
      capture.output({
        print(formula_full_4d)
        for (cl in classes_4d) {
          cat("\nClass:", cl, "\n")
          print(bb_full_4d[[cl]]$result)
          if (!is.null(bb_full_4d[[cl]]$fit)) {
            print(summary(bb_full_4d[[cl]]$fit))
            print(VarCorr(bb_full_4d[[cl]]$fit))
          }
        }
        print(sessionInfo())
      }, file = file.path(outdir_4d, "Figure3D_GLMM_model_summary.txt"))

      save_plot_inputs(analysis_dir, "FigureS1A", donor_proportions = donor_prop_4d,
                       glmm = glmm_results_4d)
    })

    # Figure S1C: negative-binomial models and regional CP10K summaries
    local({
      outdir_6b <- prepare_directory(file.path(analysis_dir, "FigureS1C"))
      genes_6b_plot <- c("LCORL", "SFMBT2", "ZFP36L2")
      required_6b <- c("celltype_global", "individual", "diagnosis",
                       "brain_region", "age", "sex")
      missing_6b <- setdiff(required_6b, colnames(scRNA_pipeline@meta.data))
      if (length(missing_6b)) stop("Missing metadata: ", paste(missing_6b, collapse = ", "))

      micro_6b <- subset(scRNA_pipeline,
                         subset = celltype_global == "Micro" &
                           diagnosis %in% c("Control", "AD"))
      DefaultAssay(micro_6b) <- "RNA"
      count_layers_6b <- grep("^counts($|\\.)",
                             SeuratObject::Layers(micro_6b[["RNA"]], search = NA),
                             value = TRUE)
      if (!length(count_layers_6b)) stop("No raw RNA count layer.")
      if (length(count_layers_6b) > 1L || !identical(count_layers_6b, "counts")) {
        micro_6b <- SeuratObject::JoinLayers(micro_6b, assay = "RNA")
      }
      counts_6b <- SeuratObject::LayerData(micro_6b, assay = "RNA", layer = "counts")
      stopifnot(all(genes_6b_plot %in% rownames(counts_6b)),
                !anyDuplicated(colnames(counts_6b)),
                all(colnames(counts_6b) %in% rownames(micro_6b@meta.data)))

      m6b <- micro_6b@meta.data[colnames(counts_6b), , drop = FALSE]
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
        message("Fitting ", g, " | Model 2: Age + sex")
        dat <- meta_donor_6b
        dat$count <- as.numeric(counts_6b[g, dat$cell])
        stopifnot(all(is.finite(dat$count)), all(dat$count >= 0),
                  all(dat$count <= dat$library_size))

        des <- design_6b
        res <- data.frame(
          gene = g, model = "M2", model_label = "Model 2: Age + sex",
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

      save_plot_inputs(analysis_dir, "FigureS1C", expression = donor_expression_6b,
                       negative_binomial = results_6b_M2)
    })

    # Figure 7D / S1D: SFMBT2 donor-level slopes and sensitivity models
    local({
      outdir_7d <- prepare_directory(file.path(analysis_dir, "Figure7D"))
      # ============================================================
      # 7D.1 Prepare AD microglia
      # ============================================================

      meta_7d <- scRNA_pipeline@meta.data

      cells_7d <- rownames(meta_7d)[
        which(
          meta_7d$celltype_global == "Micro" &
            meta_7d$diagnosis == "AD"
        )
      ]

      micro_7d <- subset(
        scRNA_pipeline,
        cells = cells_7d
      )

      DefaultAssay(micro_7d) <- "RNA"

      cor_df_7d <- FetchData(
        micro_7d,
        vars = c(
          "SFMBT2",
          "Scoring",
          "individual",
          "manifest",
          "brain_region",
          "age",
          "sex",
          "PMI",
          "nFeature_RNA",
          "pc_mito"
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

      stopifnot(
        nrow(cor_df_7d) > 0,
        all(is.finite(cor_df_7d$SFMBT2)),
        all(is.finite(cor_df_7d$Scoring))
      )

      sample_map_7d <- cor_df_7d %>%
        distinct(
          manifest,
          individual,
          brain_region
        )

      stopifnot(
        !anyDuplicated(sample_map_7d$manifest)
      )

      cat("\nNumber of nuclei:",
          nrow(cor_df_7d), "\n")

      cat("Number of donors:",
          n_distinct(cor_df_7d$individual), "\n")

      cat("Number of samples:",
          n_distinct(cor_df_7d$manifest), "\n")

      # ============================================================
      # 7D.2 Covariate scaling
      # ============================================================

      cor_df_7d <- cor_df_7d %>%
        mutate(
          age_z = as.numeric(scale(age)),
          PMI_z = as.numeric(scale(PMI)),

          cngeneson_z = as.numeric(
            scale(cngeneson)
          ),

          pc_mito_z = as.numeric(
            scale(pc_mito)
          )
        )

      stopifnot(
        all(is.finite(cor_df_7d$age_z)),
        all(is.finite(cor_df_7d$PMI_z)),
        all(is.finite(cor_df_7d$cngeneson_z)),
        all(is.finite(cor_df_7d$pc_mito_z))
      )

      # ============================================================
      # 7D.3 Within-between decomposition
      # ============================================================

      grand_mean_7d <- mean(
        cor_df_7d$SFMBT2
      )

      cor_df_7d <- cor_df_7d %>%
        group_by(individual) %>%
        mutate(
          SFMBT2_donor_mean = mean(SFMBT2)
        ) %>%
        ungroup() %>%
        group_by(individual, manifest) %>%
        mutate(
          SFMBT2_sample_mean = mean(SFMBT2)
        ) %>%
        ungroup() %>%
        mutate(

          SFMBT2_within =
            SFMBT2 - SFMBT2_sample_mean,

          SFMBT2_between_sample =
            SFMBT2_sample_mean -
            SFMBT2_donor_mean,

          SFMBT2_between_donor =
            SFMBT2_donor_mean -
            grand_mean_7d
        )

      # ============================================================
      # 7D.4 Descriptive Pearson correlation
      # ============================================================

      pearson_r_7d <- cor(
        cor_df_7d$SFMBT2,
        cor_df_7d$Scoring,
        method = "pearson"
      )

      # Pearson r is descriptive only.
      # Do not report cell-level Pearson P value or CI.

      # ============================================================
      # 7D.5 Primary analysis: donor-level slopes
      # ============================================================

      donor_slopes_7d <- cor_df_7d %>%
        group_by(individual) %>%
        group_modify(~ {

          dat <- droplevels(.x)

          fit <- lm(
            Scoring ~
              SFMBT2_within +
              cngeneson_z +
              pc_mito_z +
              factor(manifest),
            data = dat
          )

          coef_table <- summary(fit)$coefficients

          term <- "SFMBT2_within"

          if (!term %in% rownames(coef_table)) {
            stop("SFMBT2 slope cannot be estimated.")
          }

          ci <- confint(
            fit,
            parm = term,
            level = 0.95
          )

          tibble(
            n_cells = nrow(dat),

            n_samples = n_distinct(
              dat$manifest
            ),

            beta = unname(
              coef_table[term, "Estimate"]
            ),

            SE = unname(
              coef_table[term, "Std. Error"]
            ),

            CI_lower = ci[1, 1],
            CI_upper = ci[1, 2]
          )

        }) %>%
        ungroup()

      stopifnot(
        all(is.finite(donor_slopes_7d$beta)),
        nrow(donor_slopes_7d) ==
          n_distinct(cor_df_7d$individual)
      )

      # Equal weight for each donor

      donor_test_7d <- t.test(
        donor_slopes_7d$beta,
        mu = 0,
        alternative = "two.sided"
      )

      donor_wilcox_7d <- wilcox.test(
        donor_slopes_7d$beta,
        mu = 0,
        alternative = "two.sided",
        exact = FALSE
      )

      donor_results_7d <- tibble(

        n_donors = nrow(donor_slopes_7d),

        n_samples = n_distinct(
          cor_df_7d$manifest
        ),

        n_cells = nrow(cor_df_7d),

        Pearson_r = pearson_r_7d,

        mean_beta = mean(
          donor_slopes_7d$beta
        ),

        median_beta = median(
          donor_slopes_7d$beta
        ),

        SD_beta = sd(
          donor_slopes_7d$beta
        ),

        CI_lower = donor_test_7d$conf.int[1],

        CI_upper = donor_test_7d$conf.int[2],

        p_value = donor_test_7d$p.value,

        p_wilcox = donor_wilcox_7d$p.value,

        n_positive = sum(
          donor_slopes_7d$beta > 0
        ),

        n_negative = sum(
          donor_slopes_7d$beta < 0
        )
      )

      print(donor_slopes_7d)

      print(
        as.data.frame(donor_results_7d)
      )

      # ============================================================
      # 7D.6 LMM sensitivity analysis
      # ============================================================

      # Random-intercept model
      # Adjust clinical and cellular covariates

      lmm_7d <- lmerTest::lmer(
        Scoring ~
          SFMBT2_within +
          SFMBT2_between_sample +
          SFMBT2_between_donor +
          brain_region +
          age_z +
          sex +
          PMI_z +
          cngeneson_z +
          pc_mito_z +
          (1 | individual) +
          (1 | manifest),

        data = cor_df_7d,

        REML = TRUE,

        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 200000)
        )
      )

      lmm_coef_7d <- summary(
        lmm_7d
      )$coefficients

      lmm_term_7d <- "SFMBT2_within"

      lmm_beta_7d <- lmm_coef_7d[
        lmm_term_7d, "Estimate"
      ]

      lmm_se_7d <- lmm_coef_7d[
        lmm_term_7d, "Std. Error"
      ]

      lmm_df_7d <- lmm_coef_7d[
        lmm_term_7d, "df"
      ]

      lmm_critical_7d <- qt(
        0.975,
        df = lmm_df_7d
      )

      lmm_singular_7d <- lme4::isSingular(
        lmm_7d,
        tol = 1e-4
      )

      lmm_messages_7d <-
        lmm_7d@optinfo$conv$lme4$messages

      lmm_results_7d <- tibble(

        model = "Random-intercept LMM",

        beta = lmm_beta_7d,

        SE = lmm_se_7d,

        df = lmm_df_7d,

        CI_lower =
          lmm_beta_7d -
          lmm_critical_7d * lmm_se_7d,

        CI_upper =
          lmm_beta_7d +
          lmm_critical_7d * lmm_se_7d,

        p_value = lmm_coef_7d[
          lmm_term_7d, "Pr(>|t|)"
        ],

        singular = lmm_singular_7d,

        convergence_ok =
          is.null(lmm_messages_7d) &&
          isTRUE(lmm_7d@optinfo$conv$opt == 0)
      )

      print(lmm_results_7d)

      print(VarCorr(lmm_7d))

      # ============================================================
      # 7D.7 Leave-one-donor-out sensitivity analysis
      # ============================================================

      loo_results_7d <- bind_rows(

        lapply(
          as.character(
            donor_slopes_7d$individual
          ),

          function(id) {

            dat <- donor_slopes_7d %>%
              filter(
                as.character(individual) != id
              )

            fit <- t.test(
              dat$beta,
              mu = 0
            )

            tibble(
              excluded_donor = id,

              n_donors = nrow(dat),

              mean_beta = mean(dat$beta),

              CI_lower = fit$conf.int[1],

              CI_upper = fit$conf.int[2],

              p_value = fit$p.value
            )
          }
        )
      )

      loo_summary_7d <- loo_results_7d %>%
        summarise(

          min_beta = min(mean_beta),

          max_beta = max(mean_beta),

          min_P = min(p_value),

          max_P = max(p_value),

          all_positive = all(mean_beta > 0),

          all_significant = all(p_value < 0.05)
        )

      print(loo_summary_7d)
      # ============================================================
      # 7D.16 Export statistical tables
      # ============================================================

      tables_7d <- list(

        Primary_results = donor_results_7d,

        Donor_slopes = donor_slopes_7d,

        LMM_sensitivity = lmm_results_7d,

        LODO_results = loo_results_7d,

        LODO_summary = loo_summary_7d
      )

      for (nm in names(tables_7d)) {

        write.csv(

          tables_7d[[nm]],

          file.path(
            outdir_7d,
            paste0(
              "Figure7D_",
              nm,
              ".csv"
            )
          ),

          row.names = FALSE
        )
      }

      if (
        requireNamespace(
          "writexl",
          quietly = TRUE
        )
      ) {

        writexl::write_xlsx(

          tables_7d,

          file.path(
            outdir_7d,
            "Supplementary_Table_Figure7D.xlsx"
          )
        )
      }

      saveRDS(

        list(

          tables = tables_7d,

          donor_test = donor_test_7d,

          lmm = lmm_7d
        ),

        file.path(
          outdir_7d,
          "Figure7D_results.rds"
        )
      )

      capture.output(

        summary(lmm_7d),

        file = file.path(
          outdir_7d,
          "Figure7D_LMM_summary.txt"
        )
      )


      fit_line_7d <- lm(Scoring ~ SFMBT2, data = cor_df_7d)
      line_7d <- data.frame(SFMBT2 = range(cor_df_7d$SFMBT2))
      line_7d$Scoring <- unname(predict(fit_line_7d, newdata = line_7d))
      save_plot_inputs(analysis_dir, "Figure7D", points = select(cor_df_7d, SFMBT2, Scoring),
                       line = line_7d, donor_slopes = donor_slopes_7d, donor_test = donor_results_7d,
                       descriptive_r = pearson_r_7d)
    })

    capture.output(sessionInfo(), file = file.path(analysis_dir, "sessionInfo.txt"))
    writeLines(format(Sys.time(), tz = "UTC", usetz = TRUE), completion_file)
    message("Analysis complete: ", analysis_dir)
  }, finally = unlink(analysis_lock, recursive = TRUE))
}

# 02 | Main figures
if (pipeline_stage %in% c("all", "main", "plots")) {
  local({
    suppressPackageStartupMessages({
      library(ggplot2)
      library(cowplot)
      library(patchwork)
      library(dplyr)
      library(tidyr)
      library(grid)
      library(miloR)
      library(scater)
    })

    results_dir <- pipeline_results_dir
    figure_a <- read_plot_inputs(results_dir, "Figure3A")
    figure_b <- read_plot_inputs(results_dir, "Figure3B")
    figure_c <- read_plot_inputs(results_dir, "Figure3C")
    figure_d <- read_plot_inputs(results_dir, "Figure3D")
    figure_e <- read_plot_inputs(results_dir, "Figure3E")
    figure_f <- read_plot_inputs(results_dir, "Figure3F")
    figure_g <- read_plot_inputs(results_dir, "Figure3G")
    sfmbt2 <- read_plot_inputs(results_dir, "Figure7D")
    outdir <- prepare_directory(file.path(results_dir, "main_figures"))


    # Figure 3A: the density values were computed during analysis.
    p3a <- ggplot(arrange(figure_a$density, Density), aes(UMAP1, UMAP2, color = Density)) +
      geom_point(size = 0.7) +
      scale_color_viridis_c(name = "Density") +
      labs(title = "Composite score", x = "UMAP1", y = "UMAP2") +
      theme_classic(base_size = 10)


    # Figure 3B: use the saved quartile cutoffs and state counts.
    score_df_4b <- figure_b$scores
    low_thr_4b <- figure_b$thresholds[1]
    high_thr_4b <- figure_b$thresholds[2]
    x_range_4b <- figure_b$x_range
    group_counts_4b <- setNames(
      format(as.integer(figure_b$group_counts), big.mark = ",", trim = TRUE),
      names(figure_b$group_counts)
    )
    p3b <- ggplot(
      score_df_4b,
      aes(x = Score)
    ) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = 90,
        fill = "#D3D3D3",
        color = "white",
        alpha = 0.8
      ) +
      geom_density(
        color = "#FF00FF",
        linetype = "dashed",
        linewidth = 1.0,
        adjust = 1.5
      ) +
      geom_vline(
        xintercept = c(low_thr_4b, high_thr_4b),
        color = "#8B0000",
        linetype = "dashed",
        linewidth = 0.8
      ) +
      annotate(
        "text",
        x = (x_range_4b[1] + low_thr_4b) / 2,
        y = Inf,
        label = paste0("LTS\nn = ", group_counts_4b["LTS"]),
        vjust = 2,
        size = 4,
        fontface = "bold"
      ) +
      annotate(
        "text",
        x = (low_thr_4b + high_thr_4b) / 2,
        y = Inf,
        label = paste0("MTS\nn = ", group_counts_4b["MTS"]),
        vjust = 2,
        size = 4,
        fontface = "bold"
      ) +
      annotate(
        "text",
        x = (high_thr_4b + x_range_4b[2]) / 2,
        y = Inf,
        label = paste0("HTS\nn = ", group_counts_4b["HTS"]),
        vjust = 2,
        size = 4,
        fontface = "bold"
      ) +
      coord_cartesian(
        xlim = x_range_4b
      ) +
      scale_y_continuous(
        expand = expansion(mult = c(0, 0.25))
      ) +
      labs(
        title = "TWAS activity distribution in microglia",
        x = "Composite score",
        y = "Density"
      ) +
      theme_classic(base_size = 11) +
      theme(
        plot.title = element_text(
          face = "bold",
          size = 13,
          hjust = 0
        ),
        axis.line = element_line(linewidth = 0.6),
        axis.text = element_text(color = "black")
      )


    # Figure 3C: retain the original coordinates, point order, and axis arrows.
    umap_df_4c <- figure_c$umap
    umap_df_4c <- umap_df_4c[order(match(umap_df_4c$IC_class, c("LTS", "MTS", "HTS"))), ]
    p3c <- ggplot(umap_df_4c, aes(UMAP1, UMAP2, color = IC_class)) +
      geom_point(size = 0.6) +
      scale_color_manual(values = state_colors, na.value = "grey80", na.translate = FALSE) +
      theme_void() +
      labs(title = "Microglia", color = NULL) +
      theme(legend.position = "right",
            plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
            plot.margin = margin(12, 8, 12, 15))

    umap_coordinates_4c <- as.matrix(umap_df_4c[, c("UMAP1", "UMAP2")])
    xmin_4c <- min(umap_coordinates_4c[, 1])
    xmax_4c <- max(umap_coordinates_4c[, 1])
    ymin_4c <- min(umap_coordinates_4c[, 2])
    ymax_4c <- max(umap_coordinates_4c[, 2])

    x_axis_length_4c <- 0.10 * (xmax_4c - xmin_4c)
    y_axis_length_4c <- 0.10 * (ymax_4c - ymin_4c)

    p3c <- p3c +
      annotate(
        "segment",
        x = xmin_4c,
        xend = xmin_4c + x_axis_length_4c,
        y = ymin_4c,
        yend = ymin_4c,
        arrow = arrow(length = unit(0.18, "cm")),
        linewidth = 0.7
      ) +
      annotate(
        "segment",
        x = xmin_4c,
        xend = xmin_4c,
        y = ymin_4c,
        yend = ymin_4c + y_axis_length_4c,
        arrow = arrow(length = unit(0.18, "cm")),
        linewidth = 0.7
      ) +
      annotate(
        "text",
        x = xmin_4c + x_axis_length_4c / 2,
        y = ymin_4c - 0.04 * (ymax_4c - ymin_4c),
        label = "UMAP_1",
        size = 3
      ) +
      annotate(
        "text",
        x = xmin_4c - 0.04 * (xmax_4c - xmin_4c),
        y = ymin_4c + y_axis_length_4c / 2,
        label = "UMAP_2",
        size = 3,
        angle = 90
      )


    # Figure 3D: descriptive observed-to-expected ratios.
    roe_df_4d <- figure_d$roe
    diagnosis_colors_4d <- c(
      Control = "#4DBBD5",
      AD = "#E64B35"
    )

    p3d_line <- ggplot(
      roe_df_4d,
      aes(
        x = factor(IC_class, levels = c("HTS", "MTS", "LTS")),
        y = Ro_e,
        color = diagnosis,
        group = diagnosis
      )
    ) +
      geom_hline(
        yintercept = 1,
        linewidth = 0.5,
        linetype = "dotted",
        color = "grey40"
      ) +
      geom_line(
        linetype = "dashed",
        linewidth = 0.8
      ) +
      geom_point(size = 4) +
      scale_color_manual(values = diagnosis_colors_4d) +
      labs(
        x = NULL,
        y = "Ro/e index",
        color = "Diagnosis"
      ) +
      theme_classic(base_size = 11) +
      theme(
        axis.text = element_text(color = "black")
      )


    # ------------------------------
    # D.4 Plot Ro/e heatmap
    # ------------------------------

    p3d_heatmap <- ggplot(
      roe_df_4d,
      aes(
        x = diagnosis,
        y = IC_class,
        fill = Ro_e
      )
    ) +
      geom_tile(
        color = "white",
        linewidth = 0.5
      ) +
      geom_text(
        aes(label = score_label),
        size = 4
      ) +
      scale_fill_gradient(
        low = "#FFE5CC",
        high = "#F08A4B"
      ) +
      scale_y_discrete(position = "right") +
      labs(
        x = NULL,
        y = NULL,
        fill = "Ro/e"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5
        ),
        panel.grid = element_blank()
      )


    # ------------------------------
    # D.5 Combine and save Figure 3D
    # ------------------------------

    p3d <- p3d_line + p3d_heatmap +
      plot_layout(widths = c(2.2, 1)) +
      plot_annotation(
        title = "IC-class enrichment in control and AD microglia"
      )


    # Figure 3E in the manuscript is the beeswarm.
    # The underlying graph and both sensitivity plots are exported separately.
    milo_graph <- readRDS(file.path(results_dir, "analysis", "Figure3E", "Figure3E_Milo_object.rds"))
    milo_subtitle <- sprintf("EC + SSC, n = %d donors", nrow(figure_e$donor_design))
    p3e <- milo_beeswarm(figure_e$primary, alpha = figure_e$alpha) +
      labs(subtitle = milo_subtitle)
    p3e_graph <- milo_da_graph(milo_graph, figure_e$primary, alpha = figure_e$alpha)
    p3e_umap <- plotReducedDim(milo_graph, dimred = "UMAP", colour_by = "diagnosis",
                              text_by = "IC_class", text_size = 3, point_size = 0.5)
    p3e_umap_pair <- p3e_umap + p3e_graph + plot_layout(guides = "collect")


    # Figure 3F: use the saved observations and BH-adjusted test labels.
    donor_plot_df_4f <- figure_f$donor_means
    donor_results_4f <- figure_f$paired_tests
    same_samples_4f <- figure_f$same_samples
    classes_4f <- figure_f$classes
    comparison_names_4f <- figure_f$comparison_names
    n_donors_plot_4f <- figure_f$n_donors
    ic_colors_4f <- state_colors
    font_4f <- "sans"
    y_min_4f <- min(donor_plot_df_4f$mean_percentile)
    y_max_4f <- max(donor_plot_df_4f$mean_percentile)
    y_span_4f <- max(y_max_4f-y_min_4f, .02)
    tip_4f <- .025*y_span_4f
    sig_positions_4f <- donor_results_4f %>% mutate(label = significance)
    if (same_samples_4f) {
      sig_positions_4f <- sig_positions_4f %>% mutate(x1 = match(group1, classes_4f),
        x2 = match(group2, classes_4f), y = y_max_4f + y_span_4f * case_when(
          comparison == "HTS vs MTS" ~ .08, comparison == "MTS vs LTS" ~ .20, TRUE ~ .34))
    } else {
      sig_positions_4f <- sig_positions_4f %>% mutate(comparison = factor(comparison, levels = comparison_names_4f),
        x1 = 1, x2 = 2, y = y_max_4f + .12*y_span_4f)
    }
    sig_positions_4f$xm <- (sig_positions_4f$x1 + sig_positions_4f$x2)/2
    p3f <- ggplot(donor_plot_df_4f, aes(IC_class, mean_percentile)) +
      geom_boxplot(
        aes(fill = IC_class),
        width = .38,
        alpha = .65,
        linewidth = .30,
        outlier.shape = NA,
        color = "black"
      ) +
      geom_line(aes(group = individual), color = "grey55", linewidth = .35, alpha = .60) +
      geom_point(aes(fill = IC_class), shape = 21, size = 1.65, stroke = .30, color = "black") +
      geom_segment(data = sig_positions_4f, aes(x=x1, xend=x2, y=y, yend=y), inherit.aes=FALSE, linewidth=.30) +
      geom_segment(data = sig_positions_4f, aes(x=x1, xend=x1, y=y, yend=y-tip_4f), inherit.aes=FALSE, linewidth=.30) +
      geom_segment(data = sig_positions_4f, aes(x=x2, xend=x2, y=y, yend=y-tip_4f), inherit.aes=FALSE, linewidth=.30) +
      geom_text(data = sig_positions_4f, aes(x=xm, y=y+.055*y_span_4f, label=label),
                inherit.aes=FALSE, family=font_4f, size=7/ggplot2::.pt) +
      scale_fill_manual(values = ic_colors_4f) + scale_x_discrete(drop=TRUE) +
      scale_y_continuous(breaks=scales::breaks_pretty(n=5), expand=expansion(mult=0)) +
      coord_cartesian(ylim=c(max(0,y_min_4f-.08*y_span_4f), max(sig_positions_4f$y)+.16*y_span_4f)) +
      labs(x=paste0("n = ", n_donors_plot_4f, " donors"), y="CytoTRACE2 score percentile") +
      theme_classic(base_size=7, base_family=font_4f) +
      theme(text=element_text(size=7, color="black"), axis.text=element_text(size=7, color="black"),
            axis.title=element_text(size=7, color="black"), axis.line=element_line(linewidth=.30),
            axis.ticks=element_line(linewidth=.30), axis.ticks.length=grid::unit(1,"mm"),
            axis.title.x=element_text(margin=margin(t=5)), axis.title.y=element_text(margin=margin(r=4)),
            strip.text=element_text(size=7), strip.background=element_blank(), legend.position="none",
            plot.margin=margin(5,5,5,5))
    plot_width_4f <- if (same_samples_4f) 3.3 else 5.4
    if (!same_samples_4f) {
      panel_labels_4f <- setNames(paste0(sig_positions_4f$comparison, "\n(n = ", sig_positions_4f$n_donors, ")"),
                                 as.character(sig_positions_4f$comparison))
      p3f <- p3f + facet_wrap(~comparison, nrow=1, scales="free_x", labeller=as_labeller(panel_labels_4f)) + labs(x=NULL)
    }


    # Figure 3G: the line and the mixed-model inference were both saved by analysis.
    cor_df_4g <- figure_g$points
    lmm_results_4g <- figure_g$lmm
    cor_annotation_4g <- if (isTRUE(lmm_results_4g$model_ok)) {
      sprintf("LMM: \u03b2 = %.3f (95%% CI %.3f\u2013%.3f)\n%s",
              lmm_results_4g$beta, lmm_results_4g$CI_lower, lmm_results_4g$CI_upper,
              format_plot_p(lmm_results_4g$p_value))
    } else {
      "LMM requires diagnostic review"
    }
    zero_margin_4g <- theme(plot.margin = margin(0, 0, 0, 0))
    p3g_top <- ggplot(cor_df_4g, aes(Scoring)) +
      geom_histogram(bins = 40, fill = "#2CA25F", color = "black", linewidth = .25) +
      labs(x = NULL, y = "Count") + theme_classic(base_size = 9) + zero_margin_4g +
      theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            axis.line.x = element_blank(), axis.title.y = element_text(size = 8), axis.text.y = element_text(size = 7))
    p3g_scatter <- ggplot(cor_df_4g, aes(Scoring, CytoTRACE2_percentile)) +
      geom_point(size = .5, alpha = .35, color = "black") +
      geom_line(data = figure_g$line, color = "blue", linewidth = .8) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2), expand = expansion(mult = c(.02, .02))) +
      labs(x = "Composite score", y = "CytoTRACE2 score percentile") + theme_classic(base_size = 10) + zero_margin_4g
    p3g_right <- ggplot(cor_df_4g, aes(CytoTRACE2_percentile)) +
      geom_histogram(breaks = seq(0, 1, length.out = 41), fill = "#FDAE6B", color = "black", linewidth = .25) +
      coord_flip() + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2), expand = expansion(mult = c(.02, .02))) +
      labs(x = NULL, y = "Count") + theme_classic(base_size = 9) + zero_margin_4g +
      theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            axis.line.y = element_blank(), axis.title.x = element_text(size = 8), axis.text.x = element_text(size = 7))
    p3g_blank <- ggplot() + theme_void() + zero_margin_4g
    p3g_bottom <- plot_grid(p3g_scatter, p3g_right, nrow = 1, rel_widths = c(1, .18), align = "h", axis = "tb")
    p3g_toprow <- plot_grid(p3g_top, p3g_blank, nrow = 1, rel_widths = c(1, .18), align = "h")
    p3g_main <- plot_grid(p3g_toprow, p3g_bottom, ncol = 1, rel_heights = c(.18, 1), align = "v")
    p3g_annotation <- ggdraw() + draw_label(cor_annotation_4g, x = .02, y = .95, hjust = 0, vjust = 1, size = 8)
    p3g <- plot_grid(p3g_annotation, p3g_main, ncol = 1, rel_heights = c(.20, 1))


    # Figure 7D: the displayed P value comes from the two-sided test of donor slopes.
    cor_df_7d <- sfmbt2$points
    donor_results_7d <- sfmbt2$donor_test
    cor_annotation_7d <- sprintf(
      "\u03b2 = %.3f (95%% CI %.3f\u2013%.3f)\n%s",
      donor_results_7d$mean_beta, donor_results_7d$CI_lower, donor_results_7d$CI_upper,
      format_plot_p(donor_results_7d$p_value)
    )
    font_7d <- "sans"
    theme_7d <- theme_classic(
      base_size = 7,
      base_family = font_7d
    ) +
      theme(

        text = element_text(
          family = font_7d,
          size = 7,
          color = "black"
        ),

        axis.title = element_text(
          size = 7,
          color = "black"
        ),

        axis.text = element_text(
          size = 7,
          color = "black"
        ),

        axis.line = element_line(
          linewidth = 0.3
        ),

        axis.ticks = element_line(
          linewidth = 0.3
        ),

        axis.ticks.length = grid::unit(
          1, "mm"
        ),

        legend.position = "none",

        plot.margin = margin(
          0, 0, 0, 0
        )
      )

    # Use identical axis limits for marginal histograms

    xlim_7d <- range(
      cor_df_7d$SFMBT2
    )

    ylim_7d <- range(
      cor_df_7d$Scoring
    )

    # ============================================================
    # 7D.10 Top histogram
    # ============================================================

    p_cor_top_7d <- ggplot(
      cor_df_7d,
      aes(x = SFMBT2)
    ) +

      geom_histogram(
        bins = 40,
        fill = "#2CA25F",
        color = "black",
        linewidth = 0.25
      ) +

      scale_x_continuous(
        expand = expansion(mult = 0.03)
      ) +

      coord_cartesian(
        xlim = xlim_7d
      ) +

      labs(
        x = NULL,
        y = "Count"
      ) +

      theme_7d +

      theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank()
      )

    # ============================================================
    # 7D.11 Main scatter plot
    # ============================================================

    p_cor_scatter_7d <- ggplot(
      cor_df_7d,
      aes(
        x = SFMBT2,
        y = Scoring
      )
    ) +

      geom_point(
        size = 0.5,
        alpha = 0.35,
        color = "black"
      ) +

      # Descriptive line computed and saved by the analysis script.
      geom_line(data = sfmbt2$line, color = "blue", linewidth = 0.6) +
      scale_x_continuous(
        expand = expansion(mult = 0.03)
      ) +

      scale_y_continuous(
        expand = expansion(mult = 0.03)
      ) +

      coord_cartesian(
        xlim = xlim_7d,
        ylim = ylim_7d
      ) +

      labs(
        x = "SFMBT2 expression",
        y = "Composite score"
      ) +

      theme_7d

    # ============================================================
    # 7D.12 Right histogram
    # ============================================================

    p_cor_right_7d <- ggplot(
      cor_df_7d,
      aes(x = Scoring)
    ) +

      geom_histogram(
        bins = 40,
        fill = "#FDAE6B",
        color = "black",
        linewidth = 0.25
      ) +

      scale_x_continuous(
        expand = expansion(mult = 0.03)
      ) +

      coord_flip(
        xlim = ylim_7d
      ) +

      labs(
        x = NULL,
        y = "Count"
      ) +

      theme_7d +

      theme(
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank()
      )

    # ============================================================
    # 7D.13 Combine main panels
    # ============================================================

    p_cor_blank_7d <- ggplot() +
      theme_void() +
      theme(
        plot.margin = margin(0, 0, 0, 0)
      )

    p_cor_bottom_7d <- cowplot::plot_grid(

      p_cor_scatter_7d,

      p_cor_right_7d,

      nrow = 1,

      rel_widths = c(1, 0.18),

      align = "h",

      axis = "tb"
    )

    p_cor_toprow_7d <- cowplot::plot_grid(

      p_cor_top_7d,

      p_cor_blank_7d,

      nrow = 1,

      rel_widths = c(1, 0.18)
    )

    p_cor_main_7d <- cowplot::plot_grid(

      p_cor_toprow_7d,

      p_cor_bottom_7d,

      ncol = 1,

      rel_heights = c(0.18, 1),

      align = "v",

      axis = "lr"
    )

    # Separate annotation area to avoid histogram overlap

    p_cor_annotation_7d <- cowplot::ggdraw() +

      cowplot::draw_label(
        cor_annotation_7d,

        x = 0.03,
        y = 0.5,

        hjust = 0,
        vjust = 0.5,

        fontfamily = font_7d,

        size = 7,

        lineheight = 1.1
      )

    p_correlation <- cowplot::plot_grid(

      p_cor_annotation_7d,

      p_cor_main_7d,

      ncol = 1,

      rel_heights = c(0.20, 1)
    )


    # Standalone panels for the manuscript, plus the complete Figure 3.
    save_figure(p3a, outdir, "Figure3A", 6, 5)
    save_figure(p3b, outdir, "Figure3B", 8, 5)
    save_figure(p3c, outdir, "Figure3C", 6, 5)
    save_figure(p3d, outdir, "Figure3D", 7, 4.5)
    save_figure(p3e, outdir, "Figure3E", 4, 3.4)
    save_figure(p3f, outdir, "Figure3F", plot_width_4f, 2.4)
    save_figure(p3g, outdir, "Figure3G", 4.6, 4.2)
    save_figure(p_correlation, outdir, "Figure7D", 4.2, 3.8)

    diagnostics_dir <- prepare_directory(file.path(results_dir, "diagnostics"))
    save_figure(p3e_umap_pair, diagnostics_dir, "Figure3E_Milo_DA_UMAP", 10, 5)
    row_1 <- plot_grid(p3a, p3b, nrow = 1, labels = c("A", "B"), rel_widths = c(1, 1.15))
    row_2 <- plot_grid(p3c, p3d, nrow = 1, labels = c("C", "D"), rel_widths = c(1, 1.15))
    row_3 <- plot_grid(p3e, p3f, p3g, nrow = 1, labels = c("E", "F", "G"),
                       rel_widths = c(1, if (same_samples_4f) 1 else 1.5, 1.2))
    figure_3 <- plot_grid(row_1, row_2, row_3, ncol = 1, rel_heights = c(1, 1, 1.15))
    save_figure(figure_3, outdir, "Figure3", 9, 10)
    message("Main figures saved to ", outdir)
  })
}

# 03 | Supplementary figures
if (pipeline_stage %in% c("all", "supplementary", "plots")) {
  local({
    suppressPackageStartupMessages({
      library(ggplot2)
      library(cowplot)
      library(dplyr)
      library(tibble)
      library(miloR)
    })

    results_dir <- pipeline_results_dir
    supp_a <- read_plot_inputs(results_dir, "FigureS1A")
    supp_b <- read_plot_inputs(results_dir, "Figure3G")
    supp_c <- read_plot_inputs(results_dir, "FigureS1C")
    supp_d <- read_plot_inputs(results_dir, "Figure7D")
    milo_results <- read_plot_inputs(results_dir, "Figure3E")
    outdir <- prepare_directory(file.path(results_dir, "supplementary_figures"))


    # Figure S1A: raw donor proportions and adjusted beta-binomial P values.
    glmm_results_4d <- supp_a$glmm
    donor_prop_4d <- supp_a$donor_proportions
    ic_colors_4c <- state_colors
    facet_labels_4d <- setNames(
      paste0(glmm_results_4d$IC_class, "\n",
             ifelse(glmm_results_4d$model_ok & is.finite(glmm_results_4d$p_adj_BH),
                    paste0("adj. P = ", format.pval(glmm_results_4d$p_adj_BH, digits = 3, eps = 0)),
                    "adj. P = NA")),
      glmm_results_4d$IC_class
    )
    p3d_donor <- ggplot(donor_prop_4d,
                        aes(diagnosis, proportion * 100, fill = IC_class)) +
      geom_boxplot(width = 0.48, alpha = 0.45, linewidth = 0.3,
                   outlier.shape = NA, color = "black") +
      geom_jitter(aes(color = IC_class),
                  position = position_jitter(width = 0.10, height = 0, seed = 123),
                  size = 1.4, alpha = 0.9) +
      facet_wrap(~ IC_class, nrow = 1, labeller = as_labeller(facet_labels_4d)) +
      scale_fill_manual(values = ic_colors_4c) +
      scale_color_manual(values = ic_colors_4c) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
      labs(x = NULL, y = "Proportion (%)") +
      theme_classic(base_size = 7) +
      theme(text = element_text(size = 7, color = "black"),
            axis.text = element_text(size = 7, color = "black"),
            axis.title = element_text(size = 7),
            axis.line = element_line(linewidth = 0.3),
            axis.ticks = element_line(linewidth = 0.3),
            axis.ticks.length = grid::unit(1, "mm"),
            strip.background = element_blank(),
            strip.text = element_text(size = 7, face = "bold", margin = margin(2,0,3,0)),
            panel.spacing = grid::unit(2, "mm"),
            legend.position = "none", plot.margin = margin(3,3,3,3))


    # Figure S1B: Figure 3G donor-specific slopes and their equally weighted mean.
    donor_slopes_4g <- supp_b$donor_slopes
    donor_results_4g <- supp_b$donor_test
    n_donors_4g <- supp_b$n_donors
    diag_colors_4g <- diagnosis_colors
    forest_df_4g <- donor_slopes_4g %>% arrange(beta) %>%
      mutate(individual = as.character(individual), diagnosis = factor(diagnosis, levels = c("Control", "AD")))
    # Discrete axis runs bottom to top, so the smallest slope is at the top.
    forest_levels_4g <- c("Mean", rev(forest_df_4g$individual))
    forest_df_4g$individual <- factor(forest_df_4g$individual, levels = forest_levels_4g)
    mean_row_4g <- donor_results_4g %>% mutate(individual = factor("Mean", levels = forest_levels_4g))
    # Individual CIs are conditional OLS intervals, not independent-donor inference.
    # Only the pooled equal-donor mean CI/P is used for sensitivity inference.
    p3g_donor <- ggplot(forest_df_4g, aes(x = beta, y = individual)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = .3) +
      geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper, color = diagnosis),
                    orientation = "y", width = .18, linewidth = .35, show.legend = FALSE) +
      geom_point(aes(color = diagnosis), size = 1.7) +
      geom_errorbar(data = mean_row_4g, aes(x = beta, y = individual, xmin = CI_lower, xmax = CI_upper),
                    inherit.aes = FALSE, orientation = "y", width = .25, color = "black", linewidth = .55) +
      geom_point(data = mean_row_4g, aes(x = beta, y = individual), inherit.aes = FALSE,
                 shape = 18, size = 2.5, color = "black") +
      scale_color_manual(values = diag_colors_4g, breaks = c("Control", "AD")) +
      scale_y_discrete(drop = FALSE) +
      scale_x_continuous(expand = expansion(mult = c(.06, .08))) +
      labs(x = "Regression coefficient (\u03b2)", y = NULL, color = NULL,
           subtitle = sprintf("Mean \u03b2 = %.3f\n%s\nPositive slopes: %d/%d",
                              donor_results_4g$beta, format_plot_p(donor_results_4g$p_value, scientific = TRUE),
                              donor_results_4g$n_positive, n_donors_4g)) +
      theme_classic(base_size = 7) +
      theme(text = element_text(size = 7, color = "black"), axis.text = element_text(size = 7, color = "black"),
            axis.title = element_text(size = 7), axis.line = element_line(linewidth = .3),
            axis.ticks = element_line(linewidth = .3), axis.ticks.length = grid::unit(1, "mm"),
            legend.position = "top", legend.key.width = grid::unit(3, "mm"), legend.key.height = grid::unit(3, "mm"),
            plot.subtitle = element_text(size = 7), plot.margin = margin(3, 3, 3, 3))


    # Figure S1C: region-balanced donor CP10K and adjusted negative-binomial P values.
    results_6b_M2 <- supp_c$negative_binomial
    donor_expression_6b <- supp_c$expression
    diagnosis_colors_6b <- diagnosis_colors
    font_6b <- "sans"
    plot_box_6b <- function() {
      tab <- results_6b_M2
      p_labels <- ifelse(is.finite(tab$p_adj_BH),
                         format.pval(tab$p_adj_BH, digits = 3, eps = 0), "NA")
      facet_labels <- setNames(
        paste0("atop(italic(", tab$gene,
               "), plain('adj.')~italic(P)~'='~'", p_labels, "')"), tab$gene)
      ggplot(donor_expression_6b, aes(diagnosis, expression, fill = diagnosis)) +
        geom_boxplot(width = 0.48, alpha = 0.45, linewidth = 0.3,
                     outlier.shape = NA, color = "black") +
        geom_jitter(aes(color = diagnosis),
                    position = position_jitter(width = 0.10, height = 0, seed = 123),
                    size = 1.4, alpha = 0.9) +
        facet_wrap(~ gene, nrow = 1, scales = "free_y",
                   labeller = as_labeller(facet_labels, default = label_parsed)) +
        scale_fill_manual(values = diagnosis_colors_6b) +
        scale_color_manual(values = diagnosis_colors_6b) +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
        labs(x = NULL,
             y = "Mean regional expression (CP10K)") +
        theme_classic(base_size = 7, base_family = font_6b) +
        theme(text = element_text(size = 7, color = "black"),
              axis.text = element_text(size = 7, color = "black"),
              axis.title = element_text(size = 7),
              axis.line = element_line(linewidth = 0.3),
              axis.ticks = element_line(linewidth = 0.3),
              axis.ticks.length = grid::unit(1, "mm"),
              strip.background = element_blank(),
              strip.text = element_text(size = 7, margin = margin(2, 0, 3, 0)),
              panel.spacing = grid::unit(2, "mm"),
              legend.position = "none", plot.margin = margin(3, 3, 3, 3))
    }

    p6b_donor <- plot_box_6b()


    # Figure S1D: AD-only donor slopes from the Figure 7D analysis.
    donor_slopes_7d <- supp_d$donor_slopes
    donor_results_7d <- supp_d$donor_test
    font_7d <- "sans"
    theme_7d <- theme_classic(
      base_size = 7,
      base_family = font_7d
    ) +
      theme(

        text = element_text(
          family = font_7d,
          size = 7,
          color = "black"
        ),

        axis.title = element_text(
          size = 7,
          color = "black"
        ),

        axis.text = element_text(
          size = 7,
          color = "black"
        ),

        axis.line = element_line(
          linewidth = 0.3
        ),

        axis.ticks = element_line(
          linewidth = 0.3
        ),

        axis.ticks.length = grid::unit(
          1, "mm"
        ),

        legend.position = "none",

        plot.margin = margin(
          0, 0, 0, 0
        )
      )

    forest_df_7d <- donor_slopes_7d %>%
      arrange(beta) %>%
      mutate(
        donor = as.character(individual)
      )

    forest_mean_7d <- tibble(

      donor = "Mean",

      beta = donor_results_7d$mean_beta,

      CI_lower = donor_results_7d$CI_lower,

      CI_upper = donor_results_7d$CI_upper
    )

    forest_levels_7d <- c(
      "Mean",
      forest_df_7d$donor
    )

    forest_df_7d <- forest_df_7d %>%
      mutate(
        donor = factor(
          donor,
          levels = forest_levels_7d
        )
      )

    forest_mean_7d <- forest_mean_7d %>%
      mutate(
        donor = factor(
          donor,
          levels = forest_levels_7d
        )
      )

    forest_annotation_7d <- sprintf(
      "Mean \u03b2 = %.3f\n%s\nPositive slopes: %d/%d",
      donor_results_7d$mean_beta, format_plot_p(donor_results_7d$p_value, scientific = TRUE),
      donor_results_7d$n_positive, donor_results_7d$n_donors
    )
    p7d_donor <- ggplot() +

      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey50",
        linewidth = 0.35
      ) +

      # Individual donor confidence intervals

      geom_segment(
        data = forest_df_7d,

        aes(
          x = CI_lower,
          xend = CI_upper,
          y = donor,
          yend = donor
        ),

        color = "#D88F91",
        linewidth = 0.5
      ) +

      geom_point(
        data = forest_df_7d,

        aes(
          x = beta,
          y = donor
        ),

        shape = 21,

        fill = "#D88F91",

        color = "black",

        size = 2,

        stroke = 0.3
      ) +

      # Mean slope and donor-level 95% CI

      geom_segment(
        data = forest_mean_7d,

        aes(
          x = CI_lower,
          xend = CI_upper,
          y = donor,
          yend = donor
        ),

        color = "black",

        linewidth = 0.65
      ) +

      geom_point(
        data = forest_mean_7d,

        aes(
          x = beta,
          y = donor
        ),

        shape = 18,

        size = 3,

        color = "black"
      ) +

      scale_y_discrete(
        limits = forest_levels_7d
      ) +

      labs(
        x = "Regression coefficient (\u03b2)",
        y = NULL,
        subtitle = forest_annotation_7d
      ) +

      theme_7d +

      theme(

        plot.subtitle = element_text(
          family = font_7d,
          size = 7,
          lineheight = 1.1
        ),

        axis.ticks.y = element_blank(),

        plot.margin = margin(
          5, 5, 5, 5
        )
      )


    # Match the existing left A/B and right C/D manuscript layout.
    save_figure(p3d_donor, outdir, "FigureS1A", 3.5, 1.9)
    save_figure(p3g_donor, outdir, "FigureS1B", 3.5, 3.8)
    save_figure(p6b_donor, outdir, "FigureS1C", 3.5, 1.9)
    save_figure(p7d_donor, outdir, "FigureS1D", 3.5, 3.8)
    figure_s1 <- plot_grid(p3d_donor, p6b_donor, p3g_donor, p7d_donor, ncol = 2,
                           labels = c("A", "C", "B", "D"), rel_heights = c(1.9, 3.8),
                           label_size = 12)
    save_figure(figure_s1, outdir, "FigureS1", 7.2, 5.9)

    # Analysis checks are separate from the submission panels.
    diagnostics_dir <- prepare_directory(file.path(results_dir, "diagnostics"))
    all_regions <- milo_beeswarm(milo_results$all_regions, alpha = milo_results$alpha) +
      labs(title = "Donor GLM (all regions)")
    save_figure(all_regions, diagnostics_dir, "Milo_all_regions_beeswarm", 5, 4)

    if (nrow(milo_results$comparison) >= 2L) {
      comparable <- milo_results$comparison
      concordance <- ggplot(comparable, aes(original_logFC, donor_logFC, color = IC_class)) +
        geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.3) +
        geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.3) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey50") +
        geom_point(size = 1.1, alpha = 0.75) +
        scale_color_manual(values = state_colors) +
        coord_equal() +
        labs(x = "Original Milo log2FC", y = "Donor-level Milo log2FC", color = NULL) +
        theme_classic(base_size = 8) +
        theme(legend.position = "top")
      save_figure(concordance, diagnostics_dir, "Milo_original_vs_donor_logFC", 4.2, 3.7)
    }

    if (!is.null(milo_results$glmm)) {
      milo_graph <- readRDS(file.path(results_dir, "analysis", "Figure3E", "Figure3E_Milo_object.rds"))
      graph_plot <- milo_da_graph(milo_graph, milo_results$glmm, alpha = milo_results$alpha) +
        labs(title = "NB-GLMM sensitivity analysis")
      glmm_beeswarm <- milo_beeswarm(milo_results$glmm, alpha = milo_results$alpha) +
        labs(title = "NB-GLMM sensitivity analysis")
      save_figure(graph_plot, diagnostics_dir, "Milo_GLMM_UMAP", 5, 5)
      save_figure(glmm_beeswarm, diagnostics_dir, "Milo_GLMM_beeswarm", 5, 4)
    }

    if (!is.null(supp_b$diagnostics)) {
      residual_plot <- ggplot(supp_b$diagnostics, aes(fitted, residual)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_point(size = 0.6, alpha = 0.25) +
        labs(x = "Fitted values", y = "Residuals") +
        theme_classic()
      qq_plot <- ggplot(supp_b$diagnostics, aes(sample = residual)) +
        stat_qq(size = 0.6, alpha = 0.25) +
        stat_qq_line(color = "grey40") +
        labs(x = "Theoretical quantiles", y = "Residual quantiles") +
        theme_classic()
      save_figure(plot_grid(residual_plot, qq_plot), diagnostics_dir, "Figure3G_LMM_diagnostics", 7, 3.5)
    }
    message("Supplementary figures saved to ", outdir)
  })
}
