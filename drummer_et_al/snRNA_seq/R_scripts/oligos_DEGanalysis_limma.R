#############################################################################
# DEG analysis on Oligo pseudobulk (from adata), limma + voom
#
# Reads the CSVs written on the 09_Oligo_overciew.ipynb notebook:
#   pseudobulk/pb_donor_counts.csv,   pseudobulk/pb_donor_meta.csv
#   pseudobulk/pb_cluster_counts.csv, pseudobulk/pb_cluster_meta.csv
#
# Analyses:
#   A. Ctrl vs AD, across all Oligos (donor-level pseudobulk)
#   B. Leiden cluster marker analysis, one-vs-all (donor x cluster pseudobulk,
#      donor as repeated-measures block)
#   C. Within each Leiden cluster:
#        C1. AD vs Ctrl
#        C2. Region specific
#############################################################################

# Install packages

# limma and edgeR are Bioconductor packages -> installed via BiocManager.
# dplyr / tibble are CRAN packages -> installed via install.packages().

install.packages("rlang")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c("limma", "edgeR")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

cran_pkgs <- c("dplyr", "tibble")
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(dplyr)
  library(tibble)
})

set.seed(1)

## ------------------------------------------------------------------------
## 0. Load pseudobulk data
## ------------------------------------------------------------------------
pb_donor_counts  <- read.csv("/dss/dssfs04/lwp-dss-0002/pn67pa/pn67pa-dss-0000/data/drummer_2026/Oligo_pseudobulk/pb_donor_counts.csv", row.names = 1, check.names = FALSE)
pb_donor_meta    <- read.csv("/dss/dssfs04/lwp-dss-0002/pn67pa/pn67pa-dss-0000/data/drummer_2026/Oligo_pseudobulk/pb_donor_meta.csv", row.names = 1)

pb_cluster_counts <- read.csv("/dss/dssfs04/lwp-dss-0002/pn67pa/pn67pa-dss-0000/data/drummer_2026/Oligo_pseudobulk/pb_cluster_counts.csv", row.names = 1, check.names = FALSE)
pb_cluster_meta   <- read.csv("/dss/dssfs04/lwp-dss-0002/pn67pa/pn67pa-dss-0000/data/drummer_2026/Oligo_pseudobulk/pb_cluster_meta.csv", row.names = 1)

pb_donor_counts   <- as.matrix(pb_donor_counts)
pb_cluster_counts <- as.matrix(pb_cluster_counts)

# leiden gets read as int/numeric by read.csv -- force to character/factor
pb_cluster_meta$leiden <- as.character(pb_cluster_meta$leiden)

## Design sanity check 
check_design <- function(meta, id_cols = c("donor_v2", "condition", "area")) {
  donor_tab <- meta %>%
    distinct(across(all_of(id_cols))) %>%
    count(condition, area, name = "n_donors")
  print(donor_tab)
  invisible(donor_tab)
}
check_design(pb_donor_meta)

## ------------------------------------------------------------------------
## 1. Generic limma-voom runner
## ------------------------------------------------------------------------
run_limma_voom <- function(counts, meta, design_formula, coef = NULL,
                           contrast = NULL, block_var = NULL, min_count = 10) {
  
  stopifnot(ncol(counts) == nrow(meta))
  
  dge <- DGEList(counts = counts)
  design <- model.matrix(design_formula, data = meta)
  
  keep <- filterByExpr(dge, design = design, min.count = min_count)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  
  if (!is.null(block_var)) {
    v0 <- voom(dge, design)
    corfit <- duplicateCorrelation(v0, design, block = meta[[block_var]])
    v <- voom(dge, design, block = meta[[block_var]],
              correlation = corfit$consensus.correlation)
    fit <- lmFit(v, design, block = meta[[block_var]],
                 correlation = corfit$consensus.correlation)
  } else {
    v <- voom(dge, design)
    fit <- lmFit(v, design)
  }
  
  if (!is.null(contrast)) {
    fit <- contrasts.fit(fit, contrast)
  }
  fit <- eBayes(fit)
  
  if (is.null(contrast)) {
    tt <- topTable(fit, coef = coef, number = Inf, sort.by = "P")
  } else {
    tt <- topTable(fit, number = Inf, sort.by = "P")
  }
  list(fit = fit, voom = v, table = tt %>% rownames_to_column("gene"))
}

## ==========================================================================
## A. Ctrl vs AD, overall (all Oligos pooled per donor)
## ==========================================================================

meta_A <- pb_donor_meta
meta_A$condition <- factor(meta_A$condition, levels = c("Ctrl", "AD"))
meta_A$area      <- factor(meta_A$area)
stopifnot(identical(rownames(meta_A), colnames(pb_donor_counts)))

res_A <- run_limma_voom(
  counts = pb_donor_counts,
  meta   = meta_A,
  design_formula = ~ condition + area,   # drop "+ area" if it confounds condition
  coef = "conditionAD"
)
sum(res_A$table$adj.P.Val < 0.05) #total significant genes

## ==========================================================================
## B. Leiden cluster specific, one-vs-all
## ==========================================================================

meta_B <- pb_cluster_meta
stopifnot(identical(rownames(meta_B), colnames(pb_cluster_counts)))
clusters <- sort(unique(meta_B$leiden))

cluster_markers <- list()
for (cl in clusters) {
  meta_B$is_target <- factor(ifelse(meta_B$leiden == cl, "target", "rest"),
                             levels = c("rest", "target"))
  
  res <- run_limma_voom(
    counts = pb_cluster_counts,
    meta   = meta_B,
    design_formula = ~ is_target,
    coef = "is_targettarget",
    block_var = "donor_v2"   # each donor contributes samples to multiple clusters
  )
  cluster_markers[[cl]] <- res$table
}
for (cl in clusters){
  print(cl)
  print(sum(cluster_markers[[cl]]$table$adj.P.Val < 0.05))
}
## ==========================================================================
## C. Within each Leiden cluster
## ==========================================================================

within_cluster_AD_vs_Ctrl <- list()
within_cluster_region     <- list()

for (cl in clusters) {
  
  keep_idx <- meta_B$leiden == cl
  meta_cl <- meta_B[keep_idx, ]
  counts_cl <- pb_cluster_counts[, rownames(meta_cl), drop = FALSE]
  
  ## C1. AD vs Ctrl within this cluster ------------------------------------
  meta_cl$condition <- factor(meta_cl$condition, levels = c("Ctrl", "AD"))
  n_per_group <- table(meta_cl$condition)
  
  if (all(n_per_group >= 3)) {
    res_c1 <- run_limma_voom(
      counts = counts_cl,
      meta   = meta_cl,
      design_formula = ~ condition,   # add "+ area" if balanced within cluster
      coef = "conditionAD"
    )
    within_cluster_AD_vs_Ctrl[[cl]] <- res_c1$table
  } else {
    message(sprintf("Cluster %s: skipping AD vs Ctrl (n=%s) - too few donors/group",
                    cl, paste(n_per_group, collapse = "/")))
  }
  
  ## C2. Area specific within this cluster ---------------------------------
  meta_cl$area <- factor(meta_cl$area)
  area_levels <- levels(meta_cl$area)
  
  if (length(area_levels) == 2 && all(table(meta_cl$area) >= 3)) {
    res_c2 <- run_limma_voom(
      counts = counts_cl,
      meta   = meta_cl,
      design_formula = ~ area,
      coef = paste0("area", area_levels[2])
    )
    within_cluster_region[[cl]] <- res_c2$table
    
  } else if (length(area_levels) > 2 && all(table(meta_cl$area) >= 3)) {
    design <- model.matrix(~ area, data = meta_cl)
    dge <- DGEList(counts_cl)
    dge <- dge[filterByExpr(dge, design = design), , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge)
    v <- voom(dge, design)
    fit <- eBayes(lmFit(v, design))
    area_coefs <- grep("^area", colnames(design), value = TRUE)
    tt_omnibus <- topTable(fit, coef = area_coefs, number = Inf, sort.by = "F")
    within_cluster_region[[cl]] <- tt_omnibus %>% rownames_to_column("gene")
    
    # Pairwise contrast example:
    # cm <- makeContrasts(areaMTG - areaEC, levels = design)
    # contrasts.fit(fit, cm) %>% eBayes() %>% topTable()
    
  } else {
    message(sprintf("Cluster %s: skipping area analysis - insufficient donors/area",
                    cl))
  }
}

## ==========================================================================
## Save everything
## ==========================================================================

dir.create("results_DEG_Oligo", showWarnings = FALSE)
saveRDS(res_A, "results_DEG_Oligo/A_Ctrl_vs_AD_overall.rds")
saveRDS(cluster_markers, "results_DEG_Oligo/B_cluster_markers_one_vs_all.rds")
saveRDS(within_cluster_AD_vs_Ctrl, "results_DEG_Oligo/C1_within_cluster_AD_vs_Ctrl.rds")
saveRDS(within_cluster_region, "results_DEG_Oligo/C2_within_cluster_region.rds")

write.csv(res_A$table, "results_DEG_Oligo/A_Ctrl_vs_AD_overall.csv", row.names = FALSE)
for (nm in names(cluster_markers)) {
  write.csv(cluster_markers[[nm]], sprintf("results_DEG_Oligo/cluster_%s_markers.csv", nm), row.names = FALSE)
}
for (nm in names(within_cluster_AD_vs_Ctrl)) {
  write.csv(within_cluster_AD_vs_Ctrl[[nm]], sprintf("results_DEG_Oligo/cluster_%s_AD_vs_Ctrl.csv", nm), row.names = FALSE)
}
for (nm in names(within_cluster_region)) {
  write.csv(within_cluster_region[[nm]], sprintf("results_DEG_Oligo/cluster_%s_region.csv", nm), row.names = FALSE)
}

message("Done. Results written to ./results_DEG_Oligo/")