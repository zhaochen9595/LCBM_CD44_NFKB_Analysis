#!/usr/bin/env Rscript
# ==============================================================================
# Archival code: alternative pySCENIC gene-regulatory-network analysis
# Project: Single-cell transcriptomic context and interface-resolved SPP1-CD44
# enrichment associated with nuclear p65 in human lung cancer bone metastasis
# Source: user-supplied historical workbook, worksheet "pySCENIC（代码）".
# The 10,000-cell scoring background contains ALL 8,195 strict pre-osteoclasts
# plus 1,805 other cells. pySCENIC is an alternative method on the same data,
# not an independent external cohort. Absence of an inferred NFATc1 regulon is
# not evidence for post-translational activation or absent NFATc1 biology.
# Only the broken opening quote in base_path was repaired; analytical parameters
# were not changed. This file was NOT executed during final manuscript revision.
# ==============================================================================
# ONE-TIME ENVIRONMENT SETUP (before first run):
# ==============================================================================
#
#   conda create -n pyscenic python=3.10 -c conda-forge -y
#   conda activate pyscenic
#   pip install pyscenic "numpy<2" "setuptools<70"
#   pip uninstall dask-expr -y          # <-- CRITICAL: fixes arboreto crash
#
#   # Download cisTarget databases:
#   mkdir -p "/home/y7000/R analysis/databases"
#   cd "/home/y7000/R analysis/databases"
#   aria2c -x 16 -s 16 "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc9nr/gene_based/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather"
#   aria2c -x 4 "https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
#
#   # Verify:
#   pyscenic --help
#
# ==============================================================================
# NOTE ON dask-expr COMPATIBILITY:
# ==============================================================================
#   pySCENIC depends on arboreto, which calls dask.dataframe.from_delayed().
#   dask_expr >= 1.0 changes from_delayed() to reject empty delayed lists,
#   causing arboreto/core.py:450 to raise:
#     TypeError: Must supply at least one delayed object
#   Solution: pip uninstall dask-expr -y  (falls back to legacy dask backend)
#   A FutureWarning about dask-expr is expected and harmless.
#
#   Step 1 (GRN) uses Python arboreto directly instead of pyscenic CLI,
#   writing a temporary .py script to avoid shell quoting issues.
#
# ==============================================================================
# REQUIREMENTS:
#   R >= 4.2 | Seurat >= 5.0 | pySCENIC (conda env) | 8-12 GB RAM
#   Runtime: 4-8 hours (pySCENIC steps) + ~2 min (R analysis steps)
#   Tested on Ubuntu 22.04 / R 4.3+ / Seurat 5.4.0
# ==============================================================================
cat("
================================================================================
pySCENIC SUBSAMPLE VALIDATION (10,000 cells)
================================================================================
)

# ==============================================================================
# 0. Configuration
# ==============================================================================
set.seed(2024)
options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

# ---- USER-CONFIGURABLE PATHS (modify if your directory structure differs) ----
base_path    <- "/home/y7000/R analysis"     # Root of your project
conda_base   <- "/home/y7000/miniconda3"      # Miniconda/Anaconda root
conda_env    <- "pyscenic"                     # Conda environment name
seurat_rds   <- file.path(base_path, "05_CellAnnotation_Optimized",
                          "seurat_annotated_optimized.rds")
feather_db   <- file.path(base_path, "databases",
                          "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather")
motifs_tbl   <- file.path(base_path, "databases",
                          "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
# ------------------------------------------------------------------------------
output_dir   <- file.path(base_path, "results", "pySCENIC_Validation")
fig_dir      <- file.path(output_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load R packages ----
required_pkgs <- c("Seurat", "dplyr", "ggplot2", "AUCell", "Matrix")
for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    if (pkg == "AUCell") {
      if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    } else {
      install.packages(pkg, quiet = TRUE)
    }
    library(pkg, character.only = TRUE)
  }
}
cat("  R packages loaded:", paste(required_pkgs, collapse = ", "), "\n")

# ---- Seurat v4/v5 compatibility ----
seurat_v5 <- packageVersion("Seurat") >= "5.0.0"
cat("  Seurat", as.character(packageVersion("Seurat")),
    ifelse(seurat_v5, "(v5 — using layer API)", "(v4 — using slot API)"), "\n")
get_matrix <- function(obj, slot_name = "counts", assay_name = "RNA") {
  if (seurat_v5) {
    GetAssayData(obj, layer = slot_name, assay = assay_name)
  } else {
    GetAssayData(obj, slot = slot_name, assay = assay_name)
  }
}

# ---- pySCENIC binary ----
pyscenic_bin <- file.path(conda_base, "envs", conda_env, "bin", "pyscenic")
if (!file.exists(pyscenic_bin)) {
  stop("pySCENIC not found at: ", pyscenic_bin,
       "\n  Install:\n    conda create -n pyscenic python=3.10 -c conda-forge -y",
       "\n    conda activate pyscenic",
       "\n    pip install pyscenic 'numpy<2' 'setuptools<70'")
}
cat("  pySCENIC binary found.\n")

# ---- Helper: run pyscenic CLI with conda activation ----
run_pyscenic <- function(args, step_name) {
  conda_sh <- file.path(conda_base, "etc", "profile.d", "conda.sh")
  cmd <- sprintf('source "%s" && conda activate %s && pyscenic %s',
                 conda_sh, conda_env, args)
  cat("\n---", step_name, "---\n")
  cat("  CMD:", gsub(pyscenic_bin, "pyscenic", cmd), "\n")
  t <- system.time({ rc <- system(cmd) })
  if (rc != 0) stop(step_name, " FAILED (exit code ", rc, ")")
  cat("  ", step_name, "completed in", round(t["elapsed"] / 60, 1), "min\n")
  return(t)
}

# ---- Helper: run Python arboreto for GRN (avoids dask-expr crash) ----
run_grn_python <- function(expr_csv, tf_list, out_file) {
  conda_sh  <- file.path(conda_base, "etc", "profile.d", "conda.sh")
  py_script <- file.path(output_dir, "_grn_step1.py")
  
  # Write Python script to file (avoids shell quoting issues with spaces/special chars)
  writeLines(c(
    'import warnings',
    'warnings.filterwarnings("ignore")',
    'import pandas as pd',
    'from arboreto.algo import grnboost2',
    '',
    sprintf('expr_csv = "%s"', expr_csv),
    sprintf('tf_file  = "%s"', tf_list),
    sprintf('out_file = "%s"', out_file),
    '',
    'print("Loading expression matrix...")',
    'expr = pd.read_csv(expr_csv, index_col=0)',
    'print(f"  {expr.shape[0]} cells x {expr.shape[1]} genes")',
    '',
    'with open(tf_file) as f:',
    '    tfs = [l.strip() for l in f if l.strip()]',
    'tf_in = [t for t in tfs if t in expr.columns]',
    'print(f"  {len(tf_in)}/{len(tfs)} TFs found in expression matrix")',
    '',
    'print("Running GRNBoost2 via arboreto (bypassing pyscenic CLI)...")',
    'net = grnboost2(expression_data=expr, tf_names=tf_in, verbose=False)',
    'net.sort_values("importance", ascending=False).to_csv(out_file, sep="\\t", index=False)',
    'print(f"Done: {len(net)} regulatory edges saved")'
  ), py_script)
  
  cmd <- sprintf('source "%s" && conda activate %s && python3 "%s"',
                 conda_sh, conda_env, py_script)
  cat("\n--- Step 1: GRN inference (Python arboreto) ---\n")
  t <- system.time({ rc <- system(cmd) })
  file.remove(py_script)  # Clean up temp script
  if (rc != 0) stop("GRN inference FAILED (exit code ", rc, ")")
  cat("  GRN completed in", round(t["elapsed"] / 60, 1), "min\n")
  return(t)
}

# ---- Graphics ----
theme_sci <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5, color = "gray30"),
      axis.title    = element_text(size = 11, face = "bold"),
      axis.text     = element_text(size = 9, color = "black"),
      panel.border  = element_rect(fill = NA, color = "black", linewidth = 0.5)
    )
}
COL <- c(BM = "#E64B35", NB = "#4DBBD5", NFKB = "#00A087", NFATc1 = "#3B9AB2",
         CD44 = "#2C3E50", ITGB5 = "#4DBBD5")
save_fig <- function(p, fn, w = 8.5, h = 6.5) {
  ggsave(file.path(fig_dir, paste0(fn, ".pdf")), p,
         width = w, height = h, dpi = 600, device = cairo_pdf, bg = "white")
  ggsave(file.path(fig_dir, paste0(fn, ".tiff")), p,
         width = w, height = h, dpi = 300, device = "tiff",
         bg = "white", compression = "lzw")
}

# ==============================================================================
# 1. Load Seurat Object & Subsample 10,000 cells
# ==============================================================================
cat("\n[1] Loading Seurat object...\n")

# Try alternative path if primary not found
if (!file.exists(seurat_rds)) {
  seurat_rds <- file.path(base_path, "07_Clustering_Publication",
                          "seurat_clustered_publication.rds")
}
if (!file.exists(seurat_rds)) {
  stop("Seurat .rds not found. Edit 'seurat_rds' path in Section 0.\n",
       "  Checked:\n    ", file.path(base_path, "05_CellAnnotation_Optimized",
                                     "seurat_annotated_optimized.rds"),
       "\n    ", file.path(base_path, "07_Clustering_Publication",
                           "seurat_clustered_publication.rds"))
}
seurat_obj <- readRDS(seurat_rds)
cat("  Full object:", ncol(seurat_obj), "cells x", nrow(seurat_obj), "genes\n")

# Find pre-osteoclast cells
ct_col <- "cell_type_final"
if (!ct_col %in% colnames(seurat_obj@meta.data)) {
  cat("  Available metadata columns:",
      paste(head(colnames(seurat_obj@meta.data), 20), collapse = ", "), "\n")
  stop("Column '", ct_col, "' not found in metadata")
}
oc_pattern <- "Pre.?Osteoclast"
oc_cells <- colnames(seurat_obj)[grep(oc_pattern,
                                      as.character(seurat_obj@meta.data[[ct_col]]), ignore.case = TRUE)]
cat("  Pre-osteoclast cells:", length(oc_cells), "\n")
if (length(oc_cells) == 0) {
  cat("  Cell types in dataset:\n")
  print(table(seurat_obj@meta.data[[ct_col]]))
  stop("No pre-osteoclast cells found. Check cell_type_final values above.")
}

# Subsample: include ALL pre-osteoclasts, fill to 10K with random other cells
n_target <- 10000
n_oc <- length(oc_cells)
if (n_oc >= n_target) {
  sub_cells <- oc_cells[1:n_target]  # Safety cap
  cat("  Using", n_target, "pre-osteoclasts\n")
} else {
  other_cells <- setdiff(colnames(seurat_obj), oc_cells)
  fill_cells <- if (length(other_cells) < (n_target - n_oc)) {
    other_cells
  } else {
    sample(other_cells, n_target - n_oc)
  }
  sub_cells <- c(oc_cells, fill_cells)
  cat("  Subsample:", n_oc, "pre-osteoclasts +", length(fill_cells),
      "random cells =", length(sub_cells), "total\n")
}

seurat_sub <- subset(seurat_obj, cells = sub_cells)
cat("  Subset:", ncol(seurat_sub), "cells x", nrow(seurat_sub), "genes\n")
rm(seurat_obj); gc()

# ==============================================================================
# 2. Export Expression Matrix as CSV for pySCENIC
# ==============================================================================
cat("\n[2] Writing expression CSV...\n")
expr_mat <- get_matrix(seurat_sub, "counts")
expr_csv <- file.path(output_dir, "expr_subsample_10k.csv")

if (!file.exists(expr_csv)) {
  expr_t <- as.data.frame(t(as.matrix(expr_mat)))
  write.csv(expr_t, expr_csv, row.names = TRUE)
  cat("  Saved:", expr_csv, "\n")
  cat("  Size:", round(file.size(expr_csv) / 1e6, 1), "MB\n")
  rm(expr_t)
} else {
  cat("  [SKIP] CSV already exists:", expr_csv, "\n")
}
gc()

# ==============================================================================
# 3. pySCENIC Pipeline (Skips completed steps)
# ==============================================================================
cat("\n[3] pySCENIC pipeline...\n")

# ---- Validate database files ----
if (!file.exists(feather_db)) {
  stop("cisTarget feather DB not found: ", feather_db,
       "\n  Download:\n    aria2c -x 16 -s 16 ",
       "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc9nr/gene_based/",
       "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather")
}
if (!file.exists(motifs_tbl)) {
  stop("Motifs annotation not found: ", motifs_tbl,
       "\n  Download:\n    aria2c -x 4 ",
       "https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
}
cat("  Database files verified.\n")

# ---- TF list (human) ----
tf_list <- file.path(output_dir, "hs_hgnc_tfs.txt")
if (!file.exists(tf_list)) {
  cat("  Downloading TF list...\n")
  urls <- c(
    "https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/hs_hgnc_tfs.txt",
    "https://cdn.jsdelivr.net/gh/aertslab/pySCENIC@master/resources/hs_hgnc_tfs.txt"
  )
  ok <- FALSE
  for (u in urls) {
    rc <- tryCatch({ download.file(u, tf_list, quiet = TRUE); 0 },
                   error = function(e) 1)
    if (rc == 0 && file.exists(tf_list) && file.size(tf_list) > 100) {
      ok <- TRUE; cat("  Downloaded from:", u, "\n"); break
    }
  }
  if (!ok) stop("TF list download failed. Download manually:\n",
                "  https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/hs_hgnc_tfs.txt\n",
                "  Save to: ", tf_list)
}
cat("  TF list:", length(readLines(tf_list)), "TFs\n")

# ---- Step 1: GRN inference via Python arboreto (avoids dask-expr crash) ----
grn_out <- file.path(output_dir, "adjacencies.tsv")
if (!file.exists(grn_out) || file.size(grn_out) < 1000) {
  t_grn <- run_grn_python(expr_csv, tf_list, grn_out)
} else {
  cat("  [SKIP] GRN output exists:", grn_out,
      "(", round(file.size(grn_out) / 1e6, 1), "MB)\n")
  t_grn <- c(elapsed = 0)
}

# ---- Step 2: cisTarget motif enrichment ----
ctx_out <- file.path(output_dir, "regulons.csv")
if (!file.exists(ctx_out) || file.size(ctx_out) < 100) {
  t_ctx <- run_pyscenic(
    sprintf(paste0(
      'ctx --num_workers 4 --output "%s"',
      ' --annotations_fname "%s"',
      ' --expression_mtx_fname "%s"',
      ' "%s" "%s"'),
      ctx_out, motifs_tbl, expr_csv, grn_out, feather_db),
    "Step 2: cisTarget motif enrichment"
  )
} else {
  cat("  [SKIP] cisTarget output exists:", ctx_out,
      "(", round(file.size(ctx_out) / 1e6, 1), "MB)\n")
  t_ctx <- c(elapsed = 0)
}

# ---- Step 3: AUCell scoring ----
auc_out <- file.path(output_dir, "auc_mtx.csv")
if (!file.exists(auc_out) || file.size(auc_out) < 100) {
  t_auc <- run_pyscenic(
    sprintf('aucell --num_workers 4 --output "%s" "%s" "%s"',
            auc_out, expr_csv, ctx_out),
    "Step 3: AUCell scoring"
  )
} else {
  cat("  [SKIP] AUCell output exists:", auc_out,
      "(", round(file.size(auc_out) / 1e6, 1), "MB)\n")
  t_auc <- c(elapsed = 0)
}

total_min <- round((t_grn["elapsed"] + t_ctx["elapsed"] + t_auc["elapsed"]) / 60, 1)
cat("\n  pySCENIC pipeline complete.", if (total_min > 0) paste0(" Total: ", total_min, " min"), "\n")

# ==============================================================================
# 4. Load pySCENIC Results & Regulon Diagnostics
# ==============================================================================
cat("\n[4] Loading pySCENIC AUCell results...\n")
if (!file.exists(auc_out)) stop("pySCENIC AUCell output not found: ", auc_out)
scenic_auc <- read.csv(auc_out, row.names = 1)
cat("  pySCENIC matrix:", nrow(scenic_auc), "cells x", ncol(scenic_auc), "regulons\n")

# Identify NFATc1 and NFKB regulon columns (flexible naming)
nfatc1_cols <- grep("NFATc1|NFATC1|NFAT2", colnames(scenic_auc),
                    value = TRUE, ignore.case = TRUE)
nfkb_cols   <- grep("NFKB|NF-kB|RELA|NFKB1", colnames(scenic_auc),
                    value = TRUE, ignore.case = TRUE)
cat("  NFATc1 regulon columns:",
    if (length(nfatc1_cols) > 0) paste(nfatc1_cols, collapse = ", ") else "NONE", "\n")
cat("  NFKB  regulon columns:",
    if (length(nfkb_cols) > 0) paste(nfkb_cols, collapse = ", ") else "NONE", "\n")

# ---- Regulon diagnostics for manuscript reporting ----
all_regulons <- colnames(scenic_auc)
cat("\n  --- pySCENIC regulon diagnostics (for manuscript) ---\n")
cat("  Total regulons inferred:", length(all_regulons), "\n")

# Check for osteoclast-related TFs that SHOULD have been detected
oc_tfs_of_interest <- c("NFATc1", "NFATC1", "NFAT2", "MITF", "MAFB", "FOS", "JUN",
                        "SPI1", "NFKB1", "RELA", "RELB", "NFKB2", "STAT3", "CEBPB")
detected_oc <- oc_tfs_of_interest[
  sapply(oc_tfs_of_interest, function(tf) any(grepl(tf, all_regulons, ignore.case = TRUE)))]
undetected_oc <- setdiff(oc_tfs_of_interest, detected_oc)
cat("  Osteoclast-related TFs detected:",
    if (length(detected_oc) > 0) paste(detected_oc, collapse = ", ") else "NONE", "\n")
cat("  Osteoclast-related TFs NOT detected:",
    paste(undetected_oc, collapse = ", "), "\n")

# ==============================================================================
# 5. AUCell with Our Curated Regulons (for direct comparison)
# ==============================================================================
cat("\n[5] Computing AUCell with curated regulons...\n")
tf_regulons <- list(
  NFATc1 = c("CTSK", "ACP5", "DCSTAMP", "OCSTAMP", "ATP6V0D2", "CALCR",
             "TCIRG1", "CLCN7", "LAPTM5", "SIGLEC15",
             "TNFRSF11A", "FOS", "JUN", "JUNB",
             "SPI1", "MITF", "MAFB", "FOSL2",
             "PDPN", "ITGB3", "ITGAV", "CSF1R", "CTSD", "CTSB"),
  NFKB   = c("TNFAIP3", "NFKBIA", "IL6", "IL1B", "CXCL8", "CCL2",
             "RELB", "NFKB2", "TRAF1", "CIITA", "IRF1", "IFNG",
             "CCL5", "CXCL10", "BCL2L1", "BIRC3")
)
expr_counts <- get_matrix(seurat_sub, "counts")
ranks   <- AUCell_buildRankings(expr_counts, plotStats = FALSE, verbose = FALSE)
auc_our <- AUCell_calcAUC(tf_regulons, ranks,
                          aucMaxRank = ceiling(nrow(expr_counts) * 0.05))
rm(ranks, expr_counts); gc()
our_auc_t <- as.data.frame(t(getAUC(auc_our)))
cat("  Curated AUCell:", nrow(our_auc_t), "cells x", ncol(our_auc_t), "regulons\n")

# ==============================================================================
# 6. Receptor Expression
# ==============================================================================
cat("\n[6] Extracting receptor expression...\n")
gene_vecs <- list()
for (g in c("CD44", "ITGB5", "ITGAV")) {
  if (g %in% rownames(seurat_sub)) {
    gene_vecs[[g]] <- as.numeric(get_matrix(seurat_sub, "data")[g, ])
    names(gene_vecs[[g]]) <- colnames(seurat_sub)
    n_pos <- sum(gene_vecs[[g]] > 0)
    cat("  ", g, ": mean =", round(mean(gene_vecs[[g]]), 3),
        " nonzero =", n_pos, "/", length(gene_vecs[[g]]),
        " (", round(100 * n_pos / length(gene_vecs[[g]]), 1), "%)\n")
  } else {
    cat("  [WARNING]", g, "not found in expression matrix\n")
  }
}

# ==============================================================================
# 7. Core Comparison: pySCENIC vs AUCell
# ==============================================================================
cat("\n[7] Running Spearman correlations...\n")
oc_sub <- intersect(oc_cells, colnames(seurat_sub))
cat("  Pre-osteoclasts in subsample:", length(oc_sub), "\n")
if (length(oc_sub) < 30) {
  stop("Too few pre-osteoclasts (", length(oc_sub), "). Need >= 30.")
}

results <- data.frame()

# --- pySCENIC regulons ---
for (entry in list(
  list(cols = nfatc1_cols, label = "NFATc1"),
  list(cols = nfkb_cols,   label = "NFKB")
)) {
  for (tf_col in entry$cols) {
    if (!tf_col %in% colnames(scenic_auc)) next
    for (rec in c("CD44", "ITGB5")) {
      if (!rec %in% names(gene_vecs)) next
      common <- intersect(oc_sub, rownames(scenic_auc))
      if (length(common) < 30) next
      
      # All pre-osteoclasts
      sp <- cor.test(gene_vecs[[rec]][common], scenic_auc[common, tf_col],
                     method = "spearman", exact = FALSE)
      results <- rbind(results, data.frame(
        Method = "pySCENIC", Receptor = rec, TF = entry$label,
        Regulon = tf_col, N = length(common),
        Rho = round(sp$estimate, 4), P = sp$p.value,
        stringsAsFactors = FALSE))
      
      # Positive-only for sparsely expressed genes (< 50% detection)
      if (rec %in% names(gene_vecs) && mean(gene_vecs[[rec]] > 0) < 0.50) {
        pos_cells <- common[gene_vecs[[rec]][common] > 0]
        if (length(pos_cells) >= 30) {
          sp2 <- cor.test(gene_vecs[[rec]][pos_cells],
                          scenic_auc[pos_cells, tf_col],
                          method = "spearman", exact = FALSE)
          results <- rbind(results, data.frame(
            Method = "pySCENIC (pos-only)", Receptor = paste0(rec, "+"),
            TF = entry$label, Regulon = tf_col, N = length(pos_cells),
            Rho = round(sp2$estimate, 4), P = sp2$p.value,
            stringsAsFactors = FALSE))
        }
      }
      cat(sprintf("  pySCENIC: %s x %s  rho = %+.4f  P = %.2e  (n = %d)\n",
                  rec, tf_col, sp$estimate, sp$p.value, length(common)))
    }
  }
}

# --- Our curated AUCell regulons ---
for (rec in c("CD44", "ITGB5")) {
  if (!rec %in% names(gene_vecs)) next
  for (tf in c("NFATc1", "NFKB")) {
    if (!tf %in% colnames(our_auc_t)) next
    common <- intersect(oc_sub, rownames(our_auc_t))
    if (length(common) < 30) next
    sp <- cor.test(gene_vecs[[rec]][common], our_auc_t[common, tf],
                   method = "spearman", exact = FALSE)
    results <- rbind(results, data.frame(
      Method = "AUCell (curated)", Receptor = rec, TF = tf,
      Regulon = paste0(tf, "_curated"), N = length(common),
      Rho = round(sp$estimate, 4), P = sp$p.value,
      stringsAsFactors = FALSE))
    cat(sprintf("  AUCell:   %s x %s  rho = %+.4f  P = %.2e\n",
                rec, tf, sp$estimate, sp$p.value))
  }
}

# ==============================================================================
# 8. Comparison Figure
# ==============================================================================
cat("\n[8] Generating comparison figure...\n")
if (nrow(results) > 0) {
  results$Label <- paste0(results$Receptor, " x ", results$TF)
  results$Sig   <- ifelse(results$P < 0.001, "***",
                          ifelse(results$P < 0.01,  "**",
                                 ifelse(results$P < 0.05,  "*", "ns")))
  
  # Effect size interpretation (Cohen's convention for rho)
  results$EffectSize <- ifelse(abs(results$Rho) >= 0.3, "Large",
                               ifelse(abs(results$Rho) >= 0.1, "Medium", "Small"))
  
  p <- ggplot(results, aes(x = Rho, y = reorder(Label, Rho))) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dotted", color = "gray80") +
    geom_point(aes(color = Method, shape = Method), size = 4) +
    geom_text(aes(label = paste0("rho=", round(Rho, 3), " ", Sig)),
              vjust = -0.8, size = 3) +
    scale_color_manual(values = c(
      "pySCENIC"            = COL["NFKB"],
      "pySCENIC (pos-only)" = "#F39C12",
      "AUCell (curated)"    = COL["NFATc1"])) +
    scale_shape_manual(values = c(16, 17, 15)) +
    labs(
      title    = "pySCENIC vs AUCell: Receptor-TF Correlations in Pre-Osteoclasts",
      subtitle = paste0("Subsample 10,000 cells (", length(oc_sub),
                        " pre-osteoclasts) | Dotted lines: rho = +/-0.1 threshold"),
      x = "Spearman rho", y = ""
    ) +
    theme_sci()
  save_fig(p, "pySCENIC_vs_AUCell_Comparison", w = 10, h = 6)
  cat("  Figure saved.\n")
} else {
  cat("  [WARNING] No results to plot.\n")
}

# ==============================================================================
# 9. Bonferroni Correction & Interpretation
# ==============================================================================
cat("\n[9] Statistical summary with Bonferroni correction...\n")
n_tests <- nrow(results)
if (n_tests > 0) {
  results$P_adj <- pmin(results$P * n_tests, 1.0)  # Bonferroni
  results$Sig_adj <- ifelse(results$P_adj < 0.001, "***",
                            ifelse(results$P_adj < 0.01,  "**",
                                   ifelse(results$P_adj < 0.05,  "*", "ns")))
}

# ==============================================================================
# 10. Save Results & Print Summary
# ==============================================================================
cat("\n[10] Saving results...\n")
write.csv(results, file.path(output_dir, "pySCENIC_comparison_results.csv"),
          row.names = FALSE)

# ---- Also save a manuscript-ready supplementary table ----
if (nrow(results) > 0) {
  supp_table <- data.frame(
    "Method"           = results$Method,
    "Receptor"         = results$Receptor,
    "Transcription_Factor" = results$TF,
    "Regulon"          = results$Regulon,
    "N_cells"          = results$N,
    "Spearman_rho"     = results$Rho,
    "P_value"          = format(results$P, scientific = TRUE, digits = 3),
    "P_Bonferroni"     = format(results$P_adj, scientific = TRUE, digits = 3),
    "Significance"     = results$Sig_adj,
    "Effect_size"      = results$EffectSize,
    stringsAsFactors   = FALSE
  )
  write.csv(supp_table, file.path(output_dir, "Supplementary_Table_pySCENIC.csv"),
            row.names = FALSE)
  cat("  Supplementary table saved.\n")
}

# ---- Print final summary ----
cat("\n==========================================================================\n")
cat("  pySCENIC SUBSAMPLE VALIDATION — FINAL RESULTS\n")
cat("==========================================================================\n")
cat("  Subsample:", ncol(seurat_sub), "cells (", length(oc_sub), "pre-osteoclasts)\n")
cat("  pySCENIC regulons detected: NFATc1 =", length(nfatc1_cols),
    "  NFKB =", length(nfkb_cols), "\n")
cat("  Total regulons from pySCENIC:", ncol(scenic_auc), "\n")
cat("  Total comparisons:", nrow(results),
    "(Bonferroni alpha =", sprintf("%.4f", 0.05 / max(n_tests, 1)), ")\n\n")

if (nrow(results) > 0) {
  results$Rho     <- as.numeric(results$Rho)
  results$P       <- as.numeric(results$P)
  results$P_adj   <- as.numeric(results$P_adj)
  results$N       <- as.numeric(results$N)
  
  # Header: all %s (strings only)
  cat(sprintf(" %-25s | %-6s | %-15s : %-5s     %-10s  %-12s  %-6s\n",
              "Method", "Rec.", "Regulon", "Rho", "P", "P_adj", "N"))
  cat(paste(rep("-", 95), collapse = ""), "\n")
  for (i in 1:nrow(results)) {
    cat(sprintf(" %-25s | %-6s | %-15s : %+.4f   %.2e    %.2e    %d %s\n",
                as.character(results$Method[i]),
                as.character(results$Receptor[i]),
                as.character(results$TF[i]),
                as.numeric(results$Rho[i]),
                as.numeric(results$P[i]),
                as.numeric(results$P_adj[i]),
                as.integer(results$N[i]),
                as.character(results$Sig_adj[i])))
  }
}


cat("\n  Output files:\n")
cat("    CSV (results):         ", file.path(output_dir, "pySCENIC_comparison_results.csv"), "\n")
cat("    CSV (supp. table):     ", file.path(output_dir, "Supplementary_Table_pySCENIC.csv"), "\n")
cat("    PDF:                   ", file.path(fig_dir, "pySCENIC_vs_AUCell_Comparison.pdf"), "\n")
cat("    TIFF:                  ", file.path(fig_dir, "pySCENIC_vs_AUCell_Comparison.tiff"), "\n")

# ---- Session info for reproducibility ----
cat("\n  --- Session Info (for reproducibility) ---\n")
cat("  R version:", R.version.string, "\n")
cat("  Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("  AUCell:", as.character(packageVersion("AUCell")), "\n")
cat("  ggplot2:", as.character(packageVersion("ggplot2")), "\n")
cat("  dplyr:", as.character(packageVersion("dplyr")), "\n")
cat("  pySCENIC binary:", pyscenic_bin, "\n")
cat("  conda env:", conda_env, "\n")
cat("  Seed:", 2024, "\n")
cat("  Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("  ---------------------------------------------------\n")

cat("\n==========================================================================\n")
cat("DONE\n")

cat("\n--- Full R session info ---\n")
print(sessionInfo())
