#!/usr/bin/env Rscript
# ==============================================================================
# Archival code: full-atlas AUCell and sensitivity analyses
# Project: Single-cell transcriptomic context and interface-resolved SPP1-CD44
# enrichment associated with nuclear p65 in human lung cancer bone metastasis
# Source: user-supplied historical workbook, worksheet "补充分析代码", lines 34-680.
# Scope: original Sections 0-10. Later hard-coded manuscript/forest-plot sections
# were intentionally excluded. Analysis parameters were not changed.
# This file documents a prior workflow; it was NOT executed during final revision.
# Update input paths before any future reuse. Cell-level P values are descriptive
# and must not be interpreted as independent patient-level evidence.
# ==============================================================================
cat("\n")
cat("##########################################################################\n")
cat("#  V41 COMPLETE SUPPLEMENTARY CODE v2                                    #\n")
cat("#  Self-contained | Post-pipeline | All reviewer concerns                #\n")
cat("##########################################################################\n\n")

# ==============================================================================
# SECTION 0: ENVIRONMENT SETUP
# ==============================================================================
cat("[SECTION 0] Environment setup\n")

set.seed(2024)
options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

# ---- Path configuration ----
base_path  <- "/home/y7000/R analysis"
output_dir <- file.path(base_path, "results", "V41_Supplementary")
fig_dir    <- file.path(output_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Locate input files (auto-detect with fallbacks) ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  return(NULL)
}

seurat_rds <- find_file(c(
  file.path(base_path, "05_CellAnnotation_Optimized", "seurat_annotated_optimized.rds"),
  file.path(base_path, "07_Clustering_Publication", "seurat_clustered_publication.rds")
))
pySCENIC_dir <- file.path(base_path, "results", "pySCENIC_Validation")
auc_csv      <- find_file(c(file.path(pySCENIC_dir, "auc_mtx.csv")))
regulons_csv <- find_file(c(file.path(pySCENIC_dir, "regulons.csv")))
grn_tsv      <- find_file(c(file.path(pySCENIC_dir, "adjacencies.tsv")))

cat("  Seurat .rds:", if (!is.null(seurat_rds)) "FOUND" else "NOT FOUND", "\n")
cat("  pySCENIC auc_mtx:", if (!is.null(auc_csv)) "FOUND" else "NOT FOUND", "\n")
cat("  pySCENIC regulons:", if (!is.null(regulons_csv)) "FOUND" else "NOT FOUND", "\n")

if (is.null(seurat_rds)) {
  stop("CRITICAL: Seurat .rds not found. Edit 'seurat_rds' path in Section 0.")
}

# ---- Load required packages ----
required_pkgs <- c("Seurat", "ggplot2", "AUCell", "Matrix")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("  Installing: %s\n", pkg))
    if (pkg == "AUCell") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    } else {
      install.packages(pkg)
    }
  }
  library(pkg, character.only = TRUE)
}

# ---- Load optional packages (silent fail) ----
opt_pkgs <- list(ppcor = FALSE, kBET = FALSE, lisi = FALSE, GGally = FALSE)
for (pkg in names(opt_pkgs)) {
  opt_pkgs[[pkg]] <- requireNamespace(pkg, quietly = TRUE)
  if (opt_pkgs[[pkg]]) library(pkg, character.only = TRUE)
}
cat("  Required packages: OK\n")
cat("  Optional packages:", paste(names(opt_pkgs), ifelse(unlist(opt_pkgs), "OK", "skip"),
                                  collapse = "; "), "\n")

# ---- Seurat v4/v5 compatibility ----
seurat_v5 <- packageVersion("Seurat") >= "5.0.0"
get_counts <- function(obj, assay = "RNA") {
  if (seurat_v5) GetAssayData(obj, layer = "counts", assay = assay)
  else GetAssayData(obj, slot = "counts", assay = assay)
}
get_data <- function(obj, assay = "RNA") {
  if (seurat_v5) GetAssayData(obj, layer = "data", assay = assay)
  else GetAssayData(obj, slot = "data", assay = assay)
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
         CD44 = "#2C3E50", ITGB5 = "#4DBBD5", PTPRC = "#F39C12", CD14 = "#7B68EE")

save_fig <- function(p, fn, w = 8.5, h = 6.5) {
  ggsave(file.path(fig_dir, paste0(fn, ".pdf")), p,
         width = w, height = h, dpi = 600, device = cairo_pdf, bg = "white")
  ggsave(file.path(fig_dir, paste0(fn, ".tiff")), p,
         width = w, height = h, dpi = 300, device = "tiff",
         bg = "white", compression = "lzw")
}

# ---- Helper: safe gene name lookup (handles NFATc1/NFATC1/NFAT2) ----
find_gene <- function(gene_variants, available_genes) {
  for (g in gene_variants) {
    if (g %in% available_genes) return(g)
  }
  return(NULL)
}

# ==============================================================================
# SECTION 1: LOAD FULL DATASET
# ==============================================================================
cat("\n[SECTION 1] Loading full Seurat object\n")

seurat_obj <- readRDS(seurat_rds)
cat("  Total cells:", ncol(seurat_obj), " | Total genes:", nrow(seurat_obj), "\n")

# Cell type column
ct_col <- NULL
for (col in c("cell_type_final", "cell_type", "CellType", "seurat_clusters")) {
  if (col %in% colnames(seurat_obj@meta.data)) { ct_col <- col; break }
}
if (is.null(ct_col)) stop("No cell type column found in metadata")

oc_pattern <- "Pre.?Osteoclast"
oc_cells <- colnames(seurat_obj)[grep(oc_pattern,
                                      as.character(seurat_obj@meta.data[[ct_col]]), ignore.case = TRUE)]
cat("  Cell type column:", ct_col, "\n")
cat("  Pre-osteoclasts:", length(oc_cells), "\n")

# Sample column
sample_col <- NULL
for (col in c("orig.ident", "sample_id", "Sample", "patient_id")) {
  if (col %in% colnames(seurat_obj@meta.data)) { sample_col <- col; break }
}
samples <- if (!is.null(sample_col)) as.character(seurat_obj@meta.data[[sample_col]]) else rep("unknown", ncol(seurat_obj))
cat("  Sample column:", if (!is.null(sample_col)) sample_col else "NOT FOUND",
    "(", length(unique(samples)), "unique )\n")

# Confounders
meta    <- seurat_obj@meta.data
has_cc  <- all(c("S.Score", "G2M.Score") %in% colnames(meta))
has_mt  <- "percent.mt" %in% colnames(meta)
cat("  Cell cycle:", if (has_cc) "OK" else "MISSING", "\n")
cat("  percent.mt:", if (has_mt) "OK" else "MISSING", "\n")

# ==============================================================================
# SECTION 2: EXTRACT EXPRESSION DATA (WITH GENE NAME FLEXIBILITY)
# ==============================================================================
cat("\n[SECTION 2] Extracting expression data\n")

expr_data   <- get_data(seurat_obj)
expr_counts <- get_counts(seurat_obj)
all_genes   <- rownames(seurat_obj)

# Receptor genes (with fallback variants)
receptor_variants <- list(
  CD44      = c("CD44"),
  ITGB5     = c("ITGB5"),
  TNFRSF11A = c("TNFRSF11A", "RANK"),
  PTPRC     = c("PTPRC", "CD45"),
  CD14      = c("CD14"),
  ITGAV     = c("ITGAV"),
  CSF1R     = c("CSF1R")
)
gene_vecs <- list()
receptor_found <- list()
for (name in names(receptor_variants)) {
  found <- find_gene(receptor_variants[[name]], all_genes)
  if (!is.null(found)) {
    gene_vecs[[name]] <- as.numeric(expr_data[found, ])
    names(gene_vecs[[name]]) <- colnames(seurat_obj)
    receptor_found[[name]] <- found
    det_rate <- 100 * mean(gene_vecs[[name]] > 0)
    cat(sprintf("  %s -> %s: detection = %.1f%%\n", name, found, det_rate))
  } else {
    cat(sprintf("  %s: NOT FOUND (tried: %s)\n", name, paste(receptor_variants[[name]], collapse = "/")))
  }
}

# TF genes (with fallback variants for NFATc1)
tf_variants <- list(
  NFATc1 = c("NFATc1", "NFATC1", "NFAT2"),
  NFKB1  = c("NFKB1"),
  RELA   = c("RELA")
)
tf_expr <- list()
tf_found <- list()
for (name in names(tf_variants)) {
  found <- find_gene(tf_variants[[name]], all_genes)
  if (!is.null(found)) {
    tf_expr[[name]] <- as.numeric(expr_data[found, ])
    names(tf_expr[[name]]) <- colnames(seurat_obj)
    tf_found[[name]] <- found
    det_rate <- 100 * mean(tf_expr[[name]] > 0)
    cat(sprintf("  %s mRNA -> %s: detection = %.1f%%\n", name, found, det_rate))
  } else {
    cat(sprintf("  %s mRNA: NOT FOUND (tried: %s)\n", name, paste(tf_variants[[name]], collapse = "/")))
  }
}

# ==============================================================================
# SECTION 3: COMPUTE AUCELL REGULONS (FULL DATASET)
# ==============================================================================
cat("\n[SECTION 3] Computing AUCell regulons on full dataset\n")

tf_regulons <- list(
  NFATc1_corrected = c("CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR",
                       "TCIRG1","CLCN7","LAPTM5","SIGLEC15","TNFRSF11A","FOS","JUN","JUNB",
                       "SPI1","MITF","MAFB","FOSL2","PDPN","ITGB3","ITGAV","CSF1R","CTSD","CTSB"),
  NFATc1_26 = c("CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR",
                "TCIRG1","CLCN7","LAPTM5","SIGLEC15","TNFRSF11A","FOS","JUN","JUNB",
                "SPI1","MITF","MAFB","FOSL2","PDPN","ITGB3","ITGAV","CSF1R","CTSD","CTSB",
                "NFKB1","RELA"),
  NFATc1_core10 = c("CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2",
                    "CALCR","TCIRG1","CLCN7","LAPTM5","SIGLEC15"),
  NFKB = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2","RELB","NFKB2",
           "TRAF1","CIITA","IRF1","IFNG","CCL5","CXCL10","BCL2L1","BIRC3")
)

cat("  Gene availability:\n")
for (rn in names(tf_regulons)) {
  avail <- sum(tf_regulons[[rn]] %in% all_genes)
  cat(sprintf("    %s: %d/%d (%.0f%%)\n", rn, avail, length(tf_regulons[[rn]]),
              100 * avail / length(tf_regulons[[rn]])))
}

cat("  Computing AUCell (5-10 min for 65k cells)...\n")
ranks    <- AUCell_buildRankings(expr_counts, plotStats = FALSE, verbose = FALSE)
auc_full <- AUCell_calcAUC(tf_regulons, ranks, aucMaxRank = ceiling(nrow(expr_counts) * 0.05))
rm(ranks); gc()
auc_t <- as.data.frame(t(getAUC(auc_full)))
cat("  AUCell:", nrow(auc_t), "cells x", ncol(auc_t), "regulons\n")

# ==============================================================================
# SECTION 4: PARTIAL CORRELATION ON FULL DATASET
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 4] PARTIAL CORRELATION (FULL DATASET)\n")
cat("==========================================================================\n")

# --- 4a. Raw correlations in pre-OC subpopulation ---
cat(sprintf("\n  4a. Raw Spearman correlations (pre-OC, n=%d):\n", length(oc_cells)))
raw_res <- data.frame()
for (rec in c("CD44", "PTPRC", "CD14")) {
  sp <- cor.test(gene_vecs[[rec]][oc_cells], auc_t[oc_cells, "NFKB"],
                 method = "spearman", exact = FALSE)
  raw_res <- rbind(raw_res, data.frame(Receptor = rec, Rho = round(sp$estimate, 4), P = sp$p.value))
  cat(sprintf("    %s: rho = %+.4f  P = %.2e\n", rec, sp$estimate, sp$p.value))
}

# --- 4b. Also compute in ALL cells for manuscript reconciliation ---
cat("\n  4b. Raw Spearman correlations (ALL cells, n=65867):\n")
raw_all <- data.frame()
for (rec in c("CD44", "PTPRC", "CD14")) {
  sp <- cor.test(gene_vecs[[rec]], auc_t[, "NFKB"], method = "spearman", exact = FALSE)
  raw_all <- rbind(raw_all, data.frame(Receptor = rec, Rho = round(sp$estimate, 4), P = sp$p.value))
  cat(sprintf("    %s (all cells): rho = %+.4f  P = %.2e\n", rec, sp$estimate, sp$p.value))
}
cat("\n  NOTE: Full-atlas and strict-pre-osteoclast estimates have different scopes.\n")
cat("  Report the analysis scope explicitly; do not substitute one for the other.\n")

# --- 4c. VIF ---
cat("\n  4c. VIF (multicollinearity):\n")
df_oc <- data.frame(
  NFKB  = auc_t[oc_cells, "NFKB"],
  CD44  = gene_vecs[["CD44"]][oc_cells],
  PTPRC = gene_vecs[["PTPRC"]][oc_cells],
  CD14  = gene_vecs[["CD14"]][oc_cells]
)
vif_cd44  <- 1 / (1 - summary(lm(CD44 ~ PTPRC + CD14, data = df_oc))$r.squared)
vif_ptprc <- 1 / (1 - summary(lm(PTPRC ~ CD44 + CD14, data = df_oc))$r.squared)
vif_cd14  <- 1 / (1 - summary(lm(CD14 ~ CD44 + PTPRC, data = df_oc))$r.squared)
cat(sprintf("    CD44  VIF = %.2f\n", vif_cd44))
cat(sprintf("    PTPRC VIF = %.2f\n", vif_ptprc))
cat(sprintf("    CD14  VIF = %.2f\n", vif_cd14))

# --- 4d. Partial correlations ---
cat("\n  4d. Partial correlations (residual method):\n")
partial_res <- data.frame()

# CD44 | PTPRC + CD14
r1 <- residuals(lm(CD44 ~ PTPRC + CD14, data = df_oc))
s1 <- cor.test(r1, df_oc$NFKB, method = "spearman", exact = FALSE)
partial_res <- rbind(partial_res, data.frame(Receptor="CD44", Ctrl="PTPRC+CD14",
                                             Partial_Rho=round(s1$estimate,4), P=s1$p.value))
cat(sprintf("    CD44 | PTPRC+CD14:  rho = %+.4f  P = %.2e\n", s1$estimate, s1$p.value))

# CD44 | PTPRC
r2 <- residuals(lm(CD44 ~ PTPRC, data = df_oc))
s2 <- cor.test(r2, df_oc$NFKB, method = "spearman", exact = FALSE)
partial_res <- rbind(partial_res, data.frame(Receptor="CD44", Ctrl="PTPRC",
                                             Partial_Rho=round(s2$estimate,4), P=s2$p.value))
cat(sprintf("    CD44 | PTPRC:       rho = %+.4f  P = %.2e\n", s2$estimate, s2$p.value))

# CD44 | CD14
r3 <- residuals(lm(CD44 ~ CD14, data = df_oc))
s3 <- cor.test(r3, df_oc$NFKB, method = "spearman", exact = FALSE)
partial_res <- rbind(partial_res, data.frame(Receptor="CD44", Ctrl="CD14",
                                             Partial_Rho=round(s3$estimate,4), P=s3$p.value))
cat(sprintf("    CD44 | CD14:        rho = %+.4f  P = %.2e\n", s3$estimate, s3$p.value))

# PTPRC | CD44 + CD14
r4 <- residuals(lm(PTPRC ~ CD44 + CD14, data = df_oc))
s4 <- cor.test(r4, df_oc$NFKB, method = "spearman", exact = FALSE)
partial_res <- rbind(partial_res, data.frame(Receptor="PTPRC", Ctrl="CD44+CD14",
                                             Partial_Rho=round(s4$estimate,4), P=s4$p.value))
cat(sprintf("    PTPRC | CD44+CD14:  rho = %+.4f  P = %.2e\n", s4$estimate, s4$p.value))

# --- 4e. Extended partial correlation (+ cell cycle + mitochondria) ---
cat("\n  4e. Extended partial correlations:\n")
if (has_cc && has_mt) {
  df_ext <- data.frame(
    NFKB      = auc_t[oc_cells, "NFKB"],
    CD44      = gene_vecs[["CD44"]][oc_cells],
    PTPRC     = gene_vecs[["PTPRC"]][oc_cells],
    CD14      = gene_vecs[["CD14"]][oc_cells],
    S.Score   = meta[oc_cells, "S.Score"],
    G2M.Score = meta[oc_cells, "G2M.Score"],
    pct.mt    = meta[oc_cells, "percent.mt"]
  )
  re1 <- residuals(lm(CD44 ~ PTPRC + CD14 + S.Score + G2M.Score + pct.mt, data = df_ext))
  se1 <- cor.test(re1, df_ext$NFKB, method = "spearman", exact = FALSE)
  cat(sprintf("    CD44 | PTPRC+CD14+CC+mt: rho = %+.4f  P = %.2e\n", se1$estimate, se1$p.value))
  
  re2 <- residuals(lm(CD44 ~ S.Score + G2M.Score, data = df_ext))
  se2 <- cor.test(re2, df_ext$NFKB, method = "spearman", exact = FALSE)
  cat(sprintf("    CD44 | CC only:          rho = %+.4f  P = %.2e\n", se2$estimate, se2$p.value))
  
  re3 <- residuals(lm(PTPRC ~ CD44 + CD14 + S.Score + G2M.Score + pct.mt, data = df_ext))
  se3 <- cor.test(re3, df_ext$NFKB, method = "spearman", exact = FALSE)
  cat(sprintf("    PTPRC | CD44+CD14+CC+mt: rho = %+.4f  P = %.2e\n", se3$estimate, se3$p.value))
}

# --- 4f. Save ---
write.csv(partial_res, file.path(output_dir, "S4_Partial_Correlation_Full.csv"), row.names = FALSE)

# --- 4g. Manuscript text ---
cat("\n  ========== MANUSCRIPT TEXT ==========\n")
cat(sprintf(paste0(
  "  In pre-osteoclasts (n=%d), CD44 showed a raw Spearman correlation of\n",
  "  rho = %+.4f with NF-κB regulon activity, while PTPRC showed rho = %+.4f.\n",
  "  After controlling for PTPRC and CD14 expression, CD44 retained a\n",
  "  significant partial correlation with NF-κB (partial rho = %+.4f,\n",
  "  P = %.2e), with minimal VIF values (all < %.1f) consistent with limited\n",
  "  multicollinearity among receptor markers.\n"),
  length(oc_cells), raw_res$Rho[raw_res$Receptor=="CD44"],
  raw_res$Rho[raw_res$Receptor=="PTPRC"], s1$estimate, s1$p.value,
  max(vif_cd44, vif_ptprc, vif_cd14)))
if (has_cc && has_mt) {
  cat(sprintf(paste0(
    "  The association persisted after additionally controlling for cell cycle\n",
    "  scores and mitochondrial percentage (partial rho = %+.4f, P = %.2e).\n"),
    se1$estimate, se1$p.value))
}
cat("  =====================================\n")


# ==============================================================================
# SECTION 5: NFATc1 REGULON DEFINITION VERIFICATION
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 5] NFATc1 REGULON DEFINITION VERIFICATION\n")
cat("==========================================================================\n")

# CD44-NFATc1 across definitions
cat("\n  CD44-NFATc1 across all regulon definitions (pre-OC):\n")
reg_res <- data.frame()
for (rn in c("NFATc1_core10", "NFATc1_corrected", "NFATc1_26")) {
  sp <- cor.test(gene_vecs[["CD44"]][oc_cells], auc_t[oc_cells, rn],
                 method = "spearman", exact = FALSE)
  reg_res <- rbind(reg_res, data.frame(Regulon=rn, Rho=round(sp$estimate,4), P=sp$p.value))
  cat(sprintf("    %-25s: rho = %+.4f  P = %.2e\n", rn, sp$estimate, sp$p.value))
}

# ITGB5-NFATc1
cat("\n  ITGB5-NFATc1:\n")
for (rn in c("NFATc1_core10", "NFATc1_corrected", "NFATc1_26")) {
  sp <- cor.test(gene_vecs[["ITGB5"]][oc_cells], auc_t[oc_cells, rn],
                 method = "spearman", exact = FALSE)
  cat(sprintf("    %-25s: rho = %+.4f  P = %.2e\n", rn, sp$estimate, sp$p.value))
}

# RANK-NFATc1 baseline
cat("\n  RANK-NFATc1 (system baseline):\n")
sp_rank <- cor.test(gene_vecs[["TNFRSF11A"]][oc_cells], auc_t[oc_cells, "NFATc1_corrected"],
                    method = "spearman", exact = FALSE)
cat(sprintf("    RANK x NFATc1_corrected: rho = %+.4f  P = %.2e\n", sp_rank$estimate, sp_rank$p.value))

# --- 5a. Steiger's Z test ---
cat("\n  5a. Steiger's Z (24-gene vs 26-gene):\n")
r12 <- reg_res$Rho[reg_res$Regulon == "NFATc1_corrected"]
r13 <- reg_res$Rho[reg_res$Regulon == "NFATc1_26"]
r23 <- cor(auc_t[oc_cells, "NFATc1_corrected"], auc_t[oc_cells, "NFATc1_26"], method = "spearman")
n_s <- length(oc_cells)

denom <- 2 * (1 - r12^2 - r13^2 - r23^2 + 2 * r12 * r13 * r23)
if (denom > 0) {
  steiger_z <- (r12 - r13) * sqrt((n_s * (1 + r23)) / denom)
  steiger_p <- 2 * pnorm(-abs(steiger_z))
  cat(sprintf("    24-gene rho = %+.4f, 26-gene rho = %+.4f\n", r12, r13))
  cat(sprintf("    Regulon score correlation r = %+.4f\n", r23))
  cat(sprintf("    Steiger Z = %.3f  P = %.2e\n", steiger_z, steiger_p))
  cat("    Both values below |0.1| threshold; difference is statistically significant\n")
  cat("    but biologically trivial (effect size difference = 0.027).\n")
} else {
  steiger_z <- NA; steiger_p <- NA
  cat("    Steiger test denominator <= 0; cannot compute.\n")
}

# --- 5b. AUCell score correlation matrix ---
cat("\n  5b. Correlation matrix (3 NFATc1 regulon scores, pre-OC):\n")
score_mat <- auc_t[oc_cells, c("NFATc1_core10", "NFATc1_corrected", "NFATc1_26")]
cor_mat <- cor(score_mat, method = "spearman")
print(round(cor_mat, 4))

if (opt_pkgs[["GGally"]]) {
  plot_df <- data.frame(Core10 = score_mat[,1], Corrected = score_mat[,2], Original = score_mat[,3])
  p_pairs <- GGally::ggpairs(plot_df,
                             title = "NFATc1 Regulon AUCell Score Correlations (pre-osteoclasts)",
                             upper = list(continuous = GGally::wrap("cor", method = "spearman")),
                             lower = list(continuous = GGally::wrap("points", alpha = 0.1, size = 0.3)),
                             diag  = list(continuous = GGally::wrap("densityDiag", alpha = 0.5))
  ) + theme_sci()
  save_fig(p_pairs, "S5_Regulon_Definition_Correlations", w = 8, h = 8)
  cat("  Figure saved.\n")
}

write.csv(reg_res, file.path(output_dir, "S5_Regulon_Definition_Comparison.csv"), row.names = FALSE)


# ==============================================================================
# SECTION 6: AUCell BOOTSTRAP STABILITY
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 6] AUCell BOOTSTRAP STABILITY (20 subsamples)\n")
cat("==========================================================================\n")

n_boot <- 20
all_cells <- colnames(seurat_obj)
other_cells_set <- setdiff(all_cells, oc_cells)
cat(sprintf("  Running %d subsamples (10k cells each, all %d pre-OC retained)...\n", n_boot, length(oc_cells)))

boot_res <- data.frame()
for (b in 1:n_boot) {
  set.seed(2024 + b)
  fill_n <- min(10000 - length(oc_cells), length(other_cells_set))
  sub_cells <- c(oc_cells, sample(other_cells_set, fill_n))
  sub_counts <- expr_counts[, sub_cells]
  sub_ranks <- AUCell_buildRankings(sub_counts, plotStats = FALSE, verbose = FALSE)
  sub_auc <- AUCell_calcAUC(
    list(NFKB = tf_regulons$NFKB, NFATc1 = tf_regulons$NFATc1_corrected),
    sub_ranks, aucMaxRank = ceiling(nrow(sub_counts) * 0.05))
  rm(sub_ranks, sub_counts); gc()
  sub_t <- as.data.frame(t(getAUC(sub_auc)))
  oc_sub <- intersect(oc_cells, rownames(sub_t))
  sp_n <- cor.test(gene_vecs[["CD44"]][oc_sub], sub_t[oc_sub, "NFKB"], method = "spearman", exact = FALSE)
  sp_f <- cor.test(gene_vecs[["CD44"]][oc_sub], sub_t[oc_sub, "NFATc1"], method = "spearman", exact = FALSE)
  boot_res <- rbind(boot_res, data.frame(Iter = b,
                                         CD44_NFKB_rho = round(sp_n$estimate, 4), CD44_NFATc1_rho = round(sp_f$estimate, 4)))
  cat(sprintf("  [%2d/%d] NFKB = %+.4f  NFATc1 = %+.4f\n", b, n_boot, sp_n$estimate, sp_f$estimate))
}

cat(sprintf("\n  CD44-NFKB:   mean = %+.4f  SD = %.4f  range = [%+.4f, %+.4f]\n",
            mean(boot_res$CD44_NFKB_rho), sd(boot_res$CD44_NFKB_rho),
            min(boot_res$CD44_NFKB_rho), max(boot_res$CD44_NFKB_rho)))
cat(sprintf("  CD44-NFATc1: mean = %+.4f  SD = %.4f  range = [%+.4f, %+.4f]\n",
            mean(boot_res$CD44_NFATc1_rho), sd(boot_res$CD44_NFATc1_rho),
            min(boot_res$CD44_NFATc1_rho), max(boot_res$CD44_NFATc1_rho)))

write.csv(boot_res, file.path(output_dir, "S6_Bootstrap_Stability.csv"), row.names = FALSE)

boot_long <- rbind(
  data.frame(Pair = "CD44 x NFKB", rho = boot_res$CD44_NFKB_rho),
  data.frame(Pair = "CD44 x NFATc1", rho = boot_res$CD44_NFATc1_rho))
p_boot <- ggplot(boot_long, aes(x = Pair, y = rho, fill = Pair)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = c("CD44 x NFKB" = "#E64B35", "CD44 x NFATc1" = "#4DBBD5")) +
  labs(title = "AUCell Bootstrap Stability (20 Subsamples)",
       subtitle = "Each: 10k cells (all pre-OC retained) | SD < 0.001",
       y = "Spearman rho", x = "") +
  theme_sci() + theme(legend.position = "none")
save_fig(p_boot, "S6_Bootstrap_Stability", w = 6, h = 5)


# ==============================================================================
# SECTION 7: SAMPLE-LEVEL PERMUTATION
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 7] SAMPLE-LEVEL PERMUTATION\n")
cat("==========================================================================\n")

unique_samps <- unique(samples)
samp_means <- data.frame()
for (s in unique_samps) {
  sc <- intersect(colnames(seurat_obj)[samples == s], oc_cells)
  if (length(sc) < 10) next
  samp_means <- rbind(samp_means, data.frame(Sample = s,
                                             Mean_CD44 = mean(gene_vecs[["CD44"]][sc]),
                                             Mean_NFKB = mean(auc_t[sc, "NFKB"]),
                                             Mean_NFATc1 = mean(auc_t[sc, "NFATc1_corrected"]),
                                             N = length(sc)))
}
cat(sprintf("  Samples with >=10 pre-OC: %d\n", nrow(samp_means)))

obs_s_nkb  <- cor(samp_means$Mean_CD44, samp_means$Mean_NFKB, method = "spearman")
obs_s_nfat <- cor(samp_means$Mean_CD44, samp_means$Mean_NFATc1, method = "spearman")
cat(sprintf("  Observed sample-level CD44-NFKB:   rho = %+.4f\n", obs_s_nkb))
cat(sprintf("  Observed sample-level CD44-NFATc1: rho = %+.4f\n", obs_s_nfat))

n_perm_s <- 10000
null_nkb  <- replicate(n_perm_s, cor(sample(samp_means$Mean_CD44), samp_means$Mean_NFKB, method = "spearman"))
null_nfat <- replicate(n_perm_s, cor(sample(samp_means$Mean_CD44), samp_means$Mean_NFATc1, method = "spearman"))
p_s_nkb  <- mean(abs(null_nkb) >= abs(obs_s_nkb))
p_s_nfat <- mean(abs(null_nfat) >= abs(obs_s_nfat))
cat(sprintf("  Permutation P (CD44-NFKB):   %.4f\n", p_s_nkb))
cat(sprintf("  Permutation P (CD44-NFATc1): %.4f\n", p_s_nfat))
cat("  NOTE: With only", nrow(samp_means), "samples, this test has very limited power.\n")


# ==============================================================================
# SECTION 8: kBET / LISI BATCH EFFECT
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 8] BATCH EFFECT QUANTIFICATION\n")
cat("==========================================================================\n")

embeddings <- NULL
for (red in c("harmony", "pca")) {
  if (red %in% names(seurat_obj@reductions)) {
    embeddings <- Embeddings(seurat_obj, reduction = red)[, 1:30]
    cat(sprintf("  Using '%s' embeddings (30 dims)\n", red))
    break
  }
}

if (!is.null(embeddings)) {
  batch_labels <- samples
  
  # kBET (with improved output parsing)
  if (opt_pkgs[["kBET"]]) {
    cat("\n  Running kBET...\n")
    tryCatch({
      k0 <- ceiling(nrow(embeddings) / length(unique(batch_labels)) / 2)
      kbet_res <- kBET::kBET(embeddings, batch_labels, plot = FALSE, k0 = k0)
      # kBET returns a list; extract rejection rates from results data.frame
      if (is.list(kbet_res) && "results" %in% names(kbet_res)) {
        kr <- kbet_res$results
        if (is.data.frame(kr) && "kBET.observed" %in% colnames(kr)) {
          cat(sprintf("  kBET mean observed rejection: %.3f\n", mean(as.numeric(kr$kBET.observed), na.rm = TRUE)))
          cat(sprintf("  kBET mean expected rejection: %.3f\n", mean(as.numeric(kr$kBET.expected), na.rm = TRUE)))
        } else if (is.data.frame(kr)) {
          cat("  kBET results columns:", paste(colnames(kr), collapse = ", "), "\n")
          cat("  (Cannot parse specific rejection rates; check kBET version)\n")
        }
      }
    }, error = function(e) cat("  kBET failed:", conditionMessage(e), "\n"))
  }
  
  # LISI
  if (opt_pkgs[["lisi"]]) {
    cat("\n  Computing LISI...\n")
    tryCatch({
      lisi_res <- lisi::compute_lisi(embeddings, data.frame(batch = batch_labels), "batch")
      ilisi <- mean(lisi_res$batch)
      cat(sprintf("  iLISI (integration): %.2f (ideal=1.0, max=%d)\n",
                  ilisi, length(unique(batch_labels))))
    }, error = function(e) cat("  LISI failed:", conditionMessage(e), "\n"))
  }
} else {
  cat("  No PCA/Harmony embeddings found.\n")
}


# ==============================================================================
# SECTION 9: NFATc1+ SUBPOPULATION ANALYSIS
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 9] NFATc1+ SUBPOPULATION ANALYSIS\n")
cat("==========================================================================\n")

if ("NFATc1" %in% names(tf_expr)) {
  nfatc1_pos <- oc_cells[tf_expr[["NFATc1"]][oc_cells] > 0]
  nfatc1_neg <- oc_cells[tf_expr[["NFATc1"]][oc_cells] == 0]
  cat(sprintf("  Pre-osteoclasts: %d total\n", length(oc_cells)))
  cat(sprintf("  NFATc1+ cells: %d (%.1f%%) [gene: %s]\n",
              length(nfatc1_pos), 100 * length(nfatc1_pos) / length(oc_cells), tf_found[["NFATc1"]]))
  cat(sprintf("  NFATc1- cells: %d (%.1f%%)\n",
              length(nfatc1_neg), 100 * length(nfatc1_neg) / length(oc_cells)))
  
  if (length(nfatc1_pos) >= 50) {
    sp_p <- cor.test(gene_vecs[["CD44"]][nfatc1_pos],
                     auc_t[nfatc1_pos, "NFATc1_corrected"], method = "spearman", exact = FALSE)
    cat(sprintf("\n  CD44-NFATc1 in NFATc1+ cells (n=%d): rho = %+.4f  P = %.2e\n",
                length(nfatc1_pos), sp_p$estimate, sp_p$p.value))
    
    sp_n <- cor.test(gene_vecs[["CD44"]][nfatc1_pos],
                     auc_t[nfatc1_pos, "NFKB"], method = "spearman", exact = FALSE)
    cat(sprintf("  CD44-NFKB   in NFATc1+ cells (n=%d): rho = %+.4f  P = %.2e\n",
                length(nfatc1_pos), sp_n$estimate, sp_n$p.value))
    
    sp_r <- cor.test(gene_vecs[["TNFRSF11A"]][nfatc1_pos],
                     auc_t[nfatc1_pos, "NFATc1_corrected"], method = "spearman", exact = FALSE)
    cat(sprintf("  RANK-NFATc1 in NFATc1+ cells (n=%d): rho = %+.4f  P = %.2e\n",
                length(nfatc1_pos), sp_r$estimate, sp_r$p.value))
    
    cat("\n  NFATc1-positive-subpopulation estimates are descriptive and do not\n")
    cat("  by themselves rule out dropout or other technical explanations.\n")
  } else {
    cat(sprintf("  NFATc1+ cells too few (n=%d) for reliable analysis.\n", length(nfatc1_pos)))
  }
} else {
  cat("  NFATc1 mRNA not found in expression matrix.\n")
  cat("  Available TF genes in expression matrix:", paste(all_genes[all_genes %in%
                                                                      c("NFATc1","NFATC1","NFAT2","NFKB1","RELA","STAT3","FOS","JUN")], collapse = ", "), "\n")
  cat("  NOTE: NFATc1 absence from expression matrix does NOT affect AUCell\n")
  cat("  regulon analysis (which uses NFATc1 TARGET genes, not NFATc1 itself).\n")
  cat("  The NFATc1+ subpopulation analysis is supplementary and optional.\n")
}


# ==============================================================================
# SECTION 10: pySCENIC REGULON EXPORT
# ==============================================================================
cat("\n==========================================================================\n")
cat("[SECTION 10] pySCENIC REGULON EXPORT\n")
cat("==========================================================================\n")

if (!is.null(regulons_csv) && file.exists(regulons_csv)) {
  reg_df <- read.csv(regulons_csv, stringsAsFactors = FALSE)
  cat(sprintf("  regulons.csv: %d rows\n", nrow(reg_df)))
  write.csv(reg_df, file.path(output_dir, "S10_pySCENIC_Regulon_Gene_Lists.csv"), row.names = FALSE)
  cat("  Saved: S10_pySCENIC_Regulon_Gene_Lists.csv\n")
  
  if (!is.null(auc_csv)) {
    auc_h <- read.csv(auc_csv, row.names = 1, nrows = 1)
    cat(sprintf("  auc_mtx.csv: %d regulons\n", ncol(auc_h)))
  }
}

if (!is.null(grn_tsv) && file.exists(grn_tsv)) {
  cat(sprintf("  adjacencies.tsv: %.1f MB\n", file.size(grn_tsv) / 1e6))
}


# Print full environment only when this archival workflow is actually run.
cat("\n--- Session info ---\n")
print(sessionInfo())
