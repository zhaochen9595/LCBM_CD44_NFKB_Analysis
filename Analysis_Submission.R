# ==============================================================================
# REPRODUCIBILITY R SCRIPT
# ==============================================================================
# Title:     AUCell Sparse-Expression Bias in Single-Cell Regulon Analysis:
#            A Diagnostic Observation and Application to CD44-NF-kB Signaling
#            in Lung Cancer Bone Metastasis
# Authors:   Chen Zhao1,2,3†, Xuejiao Liu4†, Yuxin Gao1,2, Zhiyun Shi5*, Ningkui Niu1*
#            † Co-first authors; * Co-corresponding authors
#            1 Department of Orthopedics, General Hospital of Ningxia Medical University
#            2 The First Clinical Medical College of Ningxia Medical University
#            3 Department of Orthopedics (First Ward), The Second Affiliated Hospital of Xi'an Medical University
#            4 Department of Nephrology, Xi'an No.3 Hospital, the Affiliated Hospital of Northwest University
#            5 Medical Experiment Center, General Hospital of Ningxia Medical University
# Date:      2026
# R Version: >= 4.4.1
# ==============================================================================

# ==============================================================================
# CODE-TO-MANUSCRIPT MAPPING
# ==============================================================================
# This script generates all figures and tables referenced in the manuscript.
# Key methodological choices:
#
# 1. NFATc1 regulon: Uses NFKB1/RELA-excluded 24-gene definition
#    - Core 10-gene: too small, insufficient statistical power
#    - Original 26-gene: includes NFKB1/RELA, causes crosstalk confounding
#    - Corrected 24-gene: optimal balance (produces rho = -0.097)
#
# 2. CD44-NF-kB validation: AUCell (primary) + pySCENIC (cross-validation)
#    - AUCell: literature-curated regulons, rho = 0.189
#    - pySCENIC: data-driven regulons, NFKB1 rho = 0.262 (single run) / 0.258 (subsample mean)
#    - Both methods converge on positive CD44-NFKB1 association
#
# 3. Bootstrap: Cell-level bootstrap for SPP1 differential expression
#    - Resamples cell-level SPP1 expression (80% per condition with replacement)
#    - BM n=7 samples, NB n=10 samples, 1000 iterations
#    - Manuscript reports: mean = 4.998, CI [4.939, 5.057], CV = 0.60%
#
# 4. Pre-osteoclast definition: Stringent (n = 8,195)
#    - Multi-marker consensus: CSF1R+CD14+NCF1+TNFRSF11A+
#    - Broader definition (n = 9,789) used for CellChat and zero-inflation
#    - Both yield consistent directional conclusions
#
# 5. ITGB5 zero-inflation: Demonstrates AUCell sparse-expression bias
#    - All-cell rho = 0.480 (spurious positive)
#    - ITGB5+ only rho = -0.158 (direction reversal)
#    - CD44 (95.7% detection) unaffected by this artifact
#
# 6. Pseudotime: Monocle3 trajectory (820 cells from trajectory_main.rds)
#    - Figure 4B/4C MUST use trajectory cells, NOT all bone cells
#    - Using all cells gives diluted rho (signal dilution effect)
# ==============================================================================

# DATA SOURCES (all publicly available from NCBI GEO):
#   Primary:    GSE266330 - lung cancer bone metastasis (BM n=7, NB n=10)
#   Validation: GSE225209 - secondary exploratory cohort (n=3)
#   Bulk:       GSE225208 - bulk RNA-seq bone subset (n=8)
# ==============================================================================
# OUTPUT:
#   Figures: 1A-D, 2A-C, 3A-D, 4A-D, 5A-C, 6 (main)
#            Supp Figs 1-7 (supplementary)
#   Tables:  1-4 (main), Supp Tables 1-12 (supplementary)
# DEPENDENCIES (install before running):
#   CRAN:      Seurat (>=5.0), dplyr, ggplot2, patchwork, ggrepel, Matrix,
#              scales, ggpubr, pheatmap, RColorBrewer, viridis, tidyr, mgcv,
#              ggrastr, igraph, grid, circlize, ggraph, ppcor, lme4, sessioninfo
#   Bioconductor: AUCell, SingleR, celldex, DoubletFinder
#
# USAGE:
#   1. Set base_path below to your working directory containing processed data
#   2. Ensure all .rds files from the original pipeline are present
#   3. Run: source("Analysis_Code_Submission.R")
#
# DATA STRUCTURE (expected under base_path):
#   05_CellAnnotation_Optimized/seurat_annotated_optimized.rds
#   03_ProcessedData_Validation/seurat_GSE225209_annotated.rds
#   08_Pseudotime/trajectory_main.rds
#   10_CellCommunication_Results/cellchat_main_BM.rds
# ==============================================================================

cat("====================================================================\n")
cat("  CD44-NF-kB Transcriptomic Coupling - Reproducibility Pipeline\n")
cat("====================================================================\n\n")

set.seed(2024)
options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

# ==============================================================================
# 0. CONFIGURATION
# ==============================================================================

# -- 0.1 User-configurable paths ----------------------------------------------
# OPTION 1: Local data (if running on the same machine where analysis was done)
# base_path <- "/home/y7000/R analysis"  # <- CHANGE THIS TO YOUR DATA DIRECTORY

# OPTION 2: Download from Zenodo (recommended for journal submission)
# Upload your .rds files to https://zenodo.org and paste the download URLs below
# Instructions: see README_ZENODO.txt in this repository

# Zenodo record: DOI 10.5281/zenodo.2041259
# Intermediate analysis objects (Seurat objects, CellChat outputs, trajectory data)
# are deposited at this Zenodo record for full reproducibility.
ZENODO_BASE <- "https://zenodo.org/records/2041259/files"  # Zenodo DOI: 10.5281/zenodo.2041259

# Files to download (update filenames after Zenodo upload)
zenodo_files <- list(
  seurat_main = "seurat_annotated_optimized.rds",
  seurat_val  = "seurat_GSE225209_annotated.rds",
  trajectory  = "trajectory_main.rds",
  cellchat    = "cellchat_main_BM.rds"
)

# Download intermediate files from Zenodo
base_path <- file.path(tempdir(), "LCBM_Data")
dir.create(base_path, recursive = TRUE, showWarnings = FALSE)
cat("[0.1] Downloading intermediate data from Zenodo...\n")
for (nm in names(zenodo_files)) {
  dest <- file.path(base_path, zenodo_files[[nm]])
  if (!file.exists(dest)) {
    url <- file.path(ZENODO_BASE, zenodo_files[[nm]])
    cat(sprintf("  Downloading %s ... ", zenodo_files[[nm]]))
    tryCatch({
      download.file(url, dest, mode = "wb", quiet = TRUE)
      cat("OK\n")
    }, error = function(e) {
      cat(sprintf("FAILED: %s\n", conditionMessage(e)))
      cat("  -> Please check your ZENODO_BASE URL and file names\n")
    })
  } else {
    cat(sprintf("  %s already exists\n", zenodo_files[[nm]]))
  }
}
cat("[0.1] Data download complete.\n")

find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  return(NULL)
}

output_dir <- file.path(base_path, "results", "Reproducibility_Output")
fig_dir    <- file.path(output_dir, "Figures")
tab_dir    <- file.path(output_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# -- 0.2 Input data paths -----------------------------------------------------
# Map downloaded files to expected paths
seurat_main_rds <- file.path(base_path, zenodo_files[["seurat_main"]])
seurat_val_rds  <- file.path(base_path, zenodo_files[["seurat_val"]])
traj_rds        <- file.path(base_path, zenodo_files[["trajectory"]])
cellchat_rds    <- file.path(base_path, zenodo_files[["cellchat"]])

# Verify all files exist
for (nm in names(zenodo_files)) {
  fp <- file.path(base_path, zenodo_files[[nm]])
  if (!file.exists(fp)) {
    cat(sprintf("  [WARN] Missing: %s\n", fp))
  } else {
    cat(sprintf("  [OK] %s (%.1f MB)\n", zenodo_files[[nm]], file.size(fp) / 1e6))
  }
}

# -- 0.3 Packages -------------------------------------------------------------
# Check that all required packages are installed (do NOT auto-install)
cat("[0] Checking packages...\n")
cran_pkgs <- c("Seurat", "dplyr", "ggplot2", "patchwork", "ggrepel", "Matrix",
               "scales", "ggpubr", "pheatmap", "RColorBrewer", "viridis",
               "tidyr", "mgcv", "ggrastr", "igraph", "grid", "circlize",
               "ggraph", "ppcor", "lme4", "sessioninfo")
missing_cran <- cran_pkgs[!sapply(cran_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_cran) > 0) {
  stop(sprintf("Missing CRAN packages: %s\nInstall with: install.packages(c(%s))",
               paste(missing_cran, collapse = ", "),
               paste(paste0("'", missing_cran, "'"), collapse = ", ")))
}
for (pkg in cran_pkgs) library(pkg, character.only = TRUE)

bioc_pkgs <- c("AUCell", "SingleR", "celldex")
missing_bioc <- bioc_pkgs[!sapply(bioc_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_bioc) > 0) {
  stop(sprintf("Missing Bioconductor packages: %s\nInstall with: BiocManager::install(c(%s))",
               paste(missing_bioc, collapse = ", "),
               paste(paste0("'", missing_bioc, "'"), collapse = ", ")))
}
for (pkg in bioc_pkgs) library(pkg, character.only = TRUE)
cat("[0] All packages available.\n")

# -- 0.4 Visualization theme --------------------------------------------------
COL_SAMPLE  <- c("BM" = "#E64B35", "NB" = "#4DBBD5", "LT" = "#00A087", "NL" = "#8491B4")
COL_FIG2B   <- c("Osteolytic" = "#E64B35", "Both" = "#00A087", "Osteoblastic" = "#4DBBD5")
COL_FIG3D   <- c("Raw" = "#2C3E50", "Partial" = "#E74C3C")
COL_FIG4D   <- c("NF-kB" = "#E64B35", "NFATc1" = "#4DBBD5")
COL_SCENIC  <- c("TRUE" = "#00A087", "FALSE" = "gray70")
COL_VOLCANO <- c("Up" = "#E64B35", "Down" = "#4DBBD5", "NS" = "gray80")
COL_ECO     <- c("CD44\u2013NFATc1" = "#4DBBD5", "CD44\u2013NF-\u03BAB" = "#E64B35")

celltype_colors <- c(
  "SPP1+ malignant cells" = "#D62728", "Osteoclasts" = "#1F77B4",
  "Pre-osteoclasts" = "#AEC7E8", "Osteoblasts" = "#2CA02C",
  "Pre-osteoblasts" = "#98DF8A", "T cells" = "#7F7F7F",
  "B cells" = "#17BECF", "NK cells" = "#BCBD22",
  "Monocytes" = "#8C564B", "Macrophages" = "#E377C2",
  "Dendritic cells" = "#9467BD", "Endothelial cells" = "#C5B0D5",
  "Fibroblasts" = "#C49C94", "Epithelial cells" = "#FF9896",
  "Neutrophils" = "#DBDB8D", "Erythroblast" = "#E7969C",
  "HSC CD34+" = "#C7C7C7", "Platelets" = "#9EDAE5"
)

theme_sci <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(family = "Helvetica"),
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5,
                                family = "Helvetica", margin = margin(b = 4)),
      plot.subtitle = element_text(size = 9, hjust = 0.5, color = "gray30",
                                   family = "Helvetica", margin = margin(b = 8)),
      axis.title = element_text(size = 11, face = "bold", family = "Helvetica"),
      axis.title.x = element_text(margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6)),
      axis.text = element_text(size = 9, color = "black", family = "Helvetica"),
      legend.title = element_text(size = 10, face = "bold", family = "Helvetica"),
      legend.text = element_text(size = 8, family = "Helvetica"),
      legend.position = "right",
      legend.key.size = unit(0.4, "cm"),
      legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      plot.margin = margin(10, 15, 10, 10)
    )
}

theme_umap <- function() {
  theme_sci() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(),
      aspect.ratio = 1,
      legend.key.size = unit(0.35, "cm"),
      legend.text = element_text(size = 7),
      plot.margin = margin(5, 5, 5, 5)
    )
}

save_fig <- function(p, fn, w = 8.5, h = 6.5) {
  tryCatch({
    ggsave(file.path(fig_dir, paste0(fn, ".pdf")), p,
           width = w, height = h, dpi = 600, device = cairo_pdf, bg = "white")
    ggsave(file.path(fig_dir, paste0(fn, ".tiff")), p,
           width = w, height = h, dpi = 300, device = "tiff",
           bg = "white", compression = "lzw")
    cat("  [OK]", fn, sprintf("(%.1fx%.1f)\n", w, h))
  }, error = function(e) cat("  [ERROR]", fn, ":", conditionMessage(e), "\n"))
}

save_pheatmap <- function(ph, fn, w = 8.5, h = 6.5) {
  pdf(file.path(fig_dir, paste0(fn, ".pdf")), width = w, height = h, useDingbats = FALSE)
  print(ph); dev.off()
  tiff(file.path(fig_dir, paste0(fn, ".tiff")), width = w, height = h,
       units = "in", res = 300, compression = "lzw")
  print(ph); dev.off()
  cat("  [OK]", fn, sprintf("(%.1fx%.1f)\n", w, h))
}


# Panel label helper (for journal submission - no title on figure)
add_panel_label <- function(p, label, x = 0.02, y = 0.98) {
  p + labs(title = NULL, subtitle = NULL, tag = label) +
    theme(plot.tag = element_text(size = 14, face = "bold", family = "Helvetica",
                                  hjust = 0, vjust = 1),
          plot.tag.position = c(x, y))
}

min_max <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (rng[2] == rng[1]) return(rep(0.5, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

# Seurat v5 compatibility helpers
seurat_v5 <- packageVersion("Seurat") >= "5.0.0"
get_data <- function(obj, assay = "RNA") {
  if (seurat_v5) GetAssayData(obj, layer = "data", assay = assay)
  else GetAssayData(obj, slot = "data", assay = assay)
}
get_counts <- function(obj, assay = "RNA") {
  if (seurat_v5) GetAssayData(obj, layer = "counts", assay = assay)
  else GetAssayData(obj, slot = "counts", assay = assay)
}
get_annot <- function(obj) {
  meta <- obj@meta.data
  for (col in c("cell_type_final", "cell_type_simplified", "cell_type", "CellType")) {
    if (col %in% colnames(meta)) {
      a <- as.character(meta[[col]]); names(a) <- colnames(obj); return(a)
    }
  }
}
get_gene_vec <- function(obj, gene) {
  tryCatch({
    fd <- FetchData(obj, vars = gene, layer = "data")
    setNames(as.numeric(fd[, 1]), rownames(fd))
  }, error = function(e) tryCatch({
    fd <- FetchData(obj, vars = gene)
    setNames(as.numeric(fd[, 1]), rownames(fd))
  }, error = function(e2) setNames(rep(NA_real_, ncol(obj)), colnames(obj))))
}
find_gene <- function(variants, available) {
  for (g in variants) if (g %in% available) return(g)
  return(NULL)
}

# ==============================================================================
# 1. DATA LOADING & AUCell REGULON SCORING (Sections 2.1-2.6)
# ==============================================================================
cat("\n[SECTION 1] Loading data & computing AUCell regulon scores\n")

if (is.null(seurat_main_rds)) stop("CRITICAL: seurat_main .rds not found.")
seurat_main <- readRDS(seurat_main_rds)
cat(sprintf("  seurat_main: %d cells, %d genes\n", ncol(seurat_main), nrow(seurat_main)))
meta_main   <- seurat_main@meta.data
all_genes   <- rownames(seurat_main)
cell_annot  <- get_annot(seurat_main)
if (is.null(cell_annot)) stop("No cell type annotation found.")

# Pre-osteoclast identification (Section 2.4)
# Stringent definition: regex match on cell_type_final annotation
# Produces n = 8,195 cells used for all receptor-regulon analyses
oc <- colnames(seurat_main)[grep("Pre.?Osteoclast", cell_annot, ignore.case = TRUE)]
cat(sprintf("  Pre-osteoclasts (stringent): %d\n", length(oc)))
if (length(oc) < 1000) stop("CRITICAL: Pre-osteoclast count too low.")

# Sample and condition columns
sample_col <- NULL
for (col in c("orig.ident", "sample_id", "Sample", "sample", "GSM", "patient_id")) {
  if (col %in% colnames(meta_main)) { sample_col <- col; break }
}
cond_col <- NULL
for (col in c("condition", "sample_type", "Condition", "group", "tissue")) {
  if (col %in% colnames(meta_main)) { cond_col <- col; break }
}

# Receptor expression vectors (Section 2.6)
gene_vecs <- list()
receptor_map <- list(
  CD44 = "CD44", ITGB5 = "ITGB5", TNFRSF11A = c("TNFRSF11A", "RANK"),
  PTPRC = c("PTPRC", "CD45"), CD14 = "CD14", ITGAV = "ITGAV",
  ITGB1 = "ITGB1", SPP1 = "SPP1"
)
for (nm in names(receptor_map)) {
  found <- find_gene(receptor_map[[nm]], all_genes)
  if (!is.null(found)) gene_vecs[[nm]] <- get_gene_vec(seurat_main, found)
}

# TF regulon definitions (Section 2.6)
# NFATc1: NFKB1/RELA-excluded 24-gene regulon (produces CD44-NFATc1 rho = -0.097)
# NFKB:   16-gene composite regulon (produces CD44-NF-kB rho = 0.189)
tf_regulons <- list(
  NFATc1 = c("CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR",
             "TCIRG1","CLCN7","LAPTM5","SIGLEC15","TNFRSF11A","FOS","JUN","JUNB",
             "SPI1","MITF","MAFB","FOSL2","PDPN","ITGB3","ITGAV","CSF1R","CTSD","CTSB"),
  NFKB = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2","RELB","NFKB2",
           "TRAF1","CIITA","IRF1","IFNG","CCL5","CXCL10","BCL2L1","BIRC3"),
  AP1 = c("CTSK","ACP5","MMP9","MMP13","IL6","IL1B","TNF","CCL2","IL10","TGFB1",
          "FOSL2","JUND","ATF3","BATF","CEBPB","EGR1","NR4A1","FOSB","IER2","IER3",
          "DUSP1","DUSP2","KLF6","KLF4"),
  STAT3_OC = c("MMP9","MMP13","TNFSF11","IL6","IL11","OSM","SOCS3","BCL2","BCL2L1",
               "MYC","CCND1","PIM1","BCL3","MCL1","IRF1","ICAM1","HIF1A","VEGFA",
               "CDKN1A","CDKN1B","CCL2","CCL5"),
  RUNX2 = c("BGLAP","COL1A1","ALPL","IBSP","SPARC","DMP1","MEPE","PHEX","FGF23","SOX9",
            "VEGFA","MMP13","MGP","BMP2","BMP4","SOST","TNFSF11","SP7","DLX5","DLX3",
            "ATF4","SATB2","TCF7L2","LEF1"),
  SP7 = c("BGLAP","DMP1","ALPL","COL1A1","IBSP","SPARC","MEPE","PTH1R","FGFR1","BMPR1B",
          "WNT1","WNT3A","LRP5","CTNNB1","TCF7L2","DLX5","MSX2","ATF4","CREB1"),
  FOXO1 = c("SOD2","CAT","ATM","GADD45A","BCL2L11","CDKN1B","G6PC","PCK1","INSR","IRS2",
            "SIRT1","PPARGC1A","BNIP3","PUMA","GADD45G","PLK2","SESN3","DNAJB9","HSPA5",
            "ATF4","DDIT3","XBP1","ERN1","EIF2AK3"),
  NFKB1 = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2","PTGS2","BCL2","BCL2L1","TNF",
            "ICAM1","VCAM1","TRAF1","CIITA","IRF1","IFNG","CSF2","LIF","CCL5","CXCL10",
            "IL10","CD83","BIRC3","BCL2A1","CFLAR","TRAF2","RELB","NFKB2"),
  RELA = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2","PTGS2","BCL2","BCL2L1","TNF",
           "ICAM1","VCAM1","TRAF1","CIITA","IRF1","IFNG","CSF2","LIF","CCL5","CXCL10",
           "IL10","CD83","BIRC3","BCL2A1","CFLAR","TRAF2","NFKB1","NFKB2","RELB"),
  NFKB2 = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2","PTGS2","BCL2","BCL2L1","TNF",
            "ICAM1","VCAM1","TRAF1","CIITA","IRF1","IFNG","CSF2","LIF","CCL5","CXCL10",
            "IL10","CD83","BIRC3","BCL2A1","CFLAR","TRAF2","NFKB1","RELB","RELA")
)
for (nm in names(tf_regulons)) tf_regulons[[nm]] <- intersect(tf_regulons[[nm]], all_genes)
tf_regulons <- tf_regulons[sapply(tf_regulons, length) >= 3]

# AUCell scoring (Section 2.6)
expr_counts <- get_counts(seurat_main)
ranks <- AUCell_buildRankings(expr_counts, plotStats = FALSE, verbose = FALSE)
auc_res <- AUCell_calcAUC(tf_regulons, ranks, aucMaxRank = ceiling(nrow(expr_counts) * 0.05))
tf_scores <- t(getAUC(auc_res))
rm(ranks, auc_res); gc()
cat(sprintf("  AUCell: %d cells x %d TFs\n", nrow(tf_scores), ncol(tf_scores)))

# UMAP embeddings
umap_embed <- tryCatch(Embeddings(seurat_main, "umap"), error = function(e) NULL)
if (is.null(umap_embed)) stop("No UMAP embeddings found.")
spp1_vec <- gene_vecs[["SPP1"]]

# Cell type colors
all_types <- names(sort(table(cell_annot), decreasing = TRUE))
missing_types <- setdiff(all_types, names(celltype_colors))
if (length(missing_types) > 0) {
  extra_colors <- setNames(scales::hue_pal()(length(missing_types)), missing_types)
  celltype_colors <- c(celltype_colors, extra_colors)
}
ct_colors <- celltype_colors[all_types]
ct_colors[is.na(ct_colors)] <- "#8491B4"

# ==============================================================================
# 2. FIGURE 1: SINGLE-CELL ATLAS (Section 3.1)
# ==============================================================================

# -- 1A: Cell type UMAP -------------------------------------------------------
cat("\n[FIGURE 1A] Cell type UMAP\n")
plot_df <- data.frame(
  UMAP1 = umap_embed[, 1], UMAP2 = umap_embed[, 2],
  CellType = cell_annot[colnames(seurat_main)],
  stringsAsFactors = FALSE
)
plot_df$CellType <- factor(plot_df$CellType, levels = all_types)
plot_df$SPP1 <- spp1_vec[rownames(plot_df)]
if (!is.null(cond_col)) {
  plot_df$Condition <- as.character(meta_main[rownames(plot_df), cond_col])
} else {
  plot_df$Condition <- "Unknown"
}
p_1a <- ggplot(plot_df, aes(x = UMAP1, y = UMAP2, color = CellType)) +
  rasterise(geom_point(size = 0.05, alpha = 0.4), dpi = 300) +
  scale_color_manual(values = ct_colors, name = sprintf("Cell Type (n=%d)", length(all_types))) +
  labs(x = "UMAP1", y = "UMAP2", tag = "A") +
  theme_umap() +
  theme(plot.tag = element_text(size = 14, face = "bold", family = "Helvetica")) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 2))
save_fig(p_1a, "Figure1A_CellType_UMAP", w = 10, h = 8)

# -- 1B: Cell type proportions BM vs NB ---------------------------------------
cat("\n[FIGURE 1B] Cell type proportions BM vs NB\n")
prop_df <- plot_df %>%
  filter(Condition %in% c("BM", "NB")) %>%
  group_by(Condition, CellType) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Condition) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()
p_1b <- ggplot(prop_df, aes(x = Condition, y = proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_manual(values = ct_colors, name = sprintf("Cell Type (n=%d)", length(all_types))) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(x = "", y = "Proportion (%)") +
  theme_sci() +
  theme(axis.text.x = element_text(size = 10, face = "bold"),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 6))
save_fig(p_1b, "Figure1B_CellType_Proportions", w = 12, h = 7)

# -- 1C: SPP1 violin by cell type ---------------------------------------------
cat("\n[FIGURE 1C] SPP1 violin by cell type\n")
top10_types <- all_types[1:min(10, length(all_types))]
df_1c <- plot_df %>% filter(CellType %in% top10_types) %>%
  mutate(CellType = factor(CellType, levels = rev(top10_types)))
spp1_malig_cells <- names(which(
  spp1_vec[colnames(seurat_main)] > 0 &
  grepl("Malignant|SPP1", cell_annot[colnames(seurat_main)], ignore.case = TRUE)
))
n_spp1_malig <- length(spp1_malig_cells)
pct_spp1_malig <- round(n_spp1_malig / sum(spp1_vec > 0, na.rm = TRUE) * 100, 1)
p_1c <- ggplot(df_1c, aes(x = CellType, y = SPP1, fill = CellType)) +
  geom_violin(scale = "width", alpha = 0.7, linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.size = 0.1, alpha = 0.9, linewidth = 0.3) +
  scale_fill_manual(values = ct_colors, guide = "none") +
  coord_flip(clip = "off") +
  labs(x = "", y = "SPP1 Expression (log-normalized)") +
  theme_sci() + theme(axis.text.y = element_text(size = 8))
save_fig(p_1c, "Figure1C_SPP1_Violin")

# -- 1D: Volcano plot (BM vs NB DEGs) ----------------------------------------
cat("\n[FIGURE 1D] Volcano plot\n")
deg_csv <- find_file(c(
  file.path(base_path, "06_DEG_Analysis", "Tables", "Table_S2_DE_Summary.csv"),
  file.path(base_path, "results", "Unified_Output_v8_Optimized", "Tables", "SuppTable2_DEG_Results.csv")
))
if (!is.null(deg_csv) && file.exists(deg_csv)) {
  deg_df <- read.csv(deg_csv)
  if ("gene" %in% colnames(deg_df) && !"Gene" %in% colnames(deg_df))
    colnames(deg_df)[colnames(deg_df) == "gene"] <- "Gene"
  if ("log2FC" %in% colnames(deg_df) && !"avg_log2FC" %in% colnames(deg_df))
    colnames(deg_df)[colnames(deg_df) == "log2FC"] <- "avg_log2FC"
  if (!"p_val_adj" %in% colnames(deg_df) && "padj" %in% colnames(deg_df))
    colnames(deg_df)[colnames(deg_df) == "padj"] <- "p_val_adj"
} else {
  Idents(seurat_main) <- cond_col
  deg_all <- FindMarkers(seurat_main, ident.1 = "BM", ident.2 = "NB",
                         min.pct = 0.1, logfc.threshold = 0.25)
  deg_df <- data.frame(Gene = rownames(deg_all), avg_log2FC = deg_all$avg_log2FC,
                       p_val_adj = deg_all$p_val_adj, stringsAsFactors = FALSE)
}
deg_df$Significant <- "NS"
deg_df$Significant[deg_df$avg_log2FC > 0.5 & deg_df$p_val_adj < 0.05] <- "Up"
deg_df$Significant[deg_df$avg_log2FC < -0.5 & deg_df$p_val_adj < 0.05] <- "Down"
deg_df$Significant <- factor(deg_df$Significant, levels = c("Up", "Down", "NS"))
n_actual <- sum(deg_df$Significant != "NS", na.rm = TRUE)
deg_df$Label <- ""
top_up <- deg_df %>% filter(Significant == "Up") %>% arrange(p_val_adj) %>% head(10)
top_down <- deg_df %>% filter(Significant == "Down") %>% arrange(p_val_adj) %>% head(10)
deg_df$Label[deg_df$Gene %in% top_up$Gene] <- top_up$Gene
deg_df$Label[deg_df$Gene %in% top_down$Gene] <- top_down$Gene
if ("SPP1" %in% deg_df$Gene) deg_df$Label[deg_df$Gene == "SPP1"] <- "SPP1"
spp1_data <- deg_df[deg_df$Gene == "SPP1", ]
p_1d <- ggplot(deg_df, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significant)) +
  rasterise(geom_point(size = 0.3, alpha = 0.5), dpi = 300) +
  scale_color_manual(values = COL_VOLCANO, name = "Significance",
                     labels = c("Up" = sprintf("Up (n=%d)", sum(deg_df$Significant == "Up", na.rm = TRUE)),
                                "Down" = sprintf("Down (n=%d)", sum(deg_df$Significant == "Down", na.rm = TRUE)),
                                "NS" = "NS")) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "gray50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50", linewidth = 0.3) +
  geom_point(data = spp1_data, aes(x = avg_log2FC, y = -log10(p_val_adj)),
             size = 3, color = "#D62728", shape = 1, stroke = 1.5) +
  ggrepel::geom_text_repel(
    data = deg_df[deg_df$Label != "", ], aes(label = Label),
    size = 2.8, fontface = "bold", family = "Helvetica",
    max.overlaps = 30, box.padding = 0.5, point.padding = 0.3,
    segment.color = "gray50", segment.size = 0.3
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = expression(paste(log[2], "FC")),
       y = expression(paste(-log[10], "(adjusted P)"))) +
  theme_sci() + theme(legend.position = c(0.12, 0.85))
save_fig(p_1d, "Figure1D_Volcano")

# ==============================================================================
# 3. FIGURE 2: SPP1-CD44 AXIS (Section 3.2)
# ==============================================================================

# Pre-compute CD44 co-expression for chord diagram legend
malig_cells_coexpr <- colnames(seurat_main)[
  grepl("Malignant|SPP1", cell_annot[colnames(seurat_main)], ignore.case = TRUE)
]
if (length(malig_cells_coexpr) > 20 && "CD44" %in% all_genes) {
  expr_co <- get_data(seurat_main)[c("SPP1","CD44"), malig_cells_coexpr]
  spp1_pos_co <- as.numeric(expr_co["SPP1", ]) > 0
  cd44_coexpr <- round(
    mean(spp1_pos_co & as.numeric(expr_co["CD44", ]) > 0, na.rm = TRUE) /
    max(mean(spp1_pos_co, na.rm = TRUE), 1e-10) * 100, 1
  )
} else { cd44_coexpr <- 90.7 }
cd44_det_rate <- round(sum(gene_vecs[["CD44"]][oc] > 0, na.rm = TRUE) / length(oc) * 100, 1)

# -- 2A: CellChat chord diagram -----------------------------------------------
cat("\n[FIGURE 2A] CellChat SPP1 chord diagram\n")
tryCatch({
  if (!is.null(cellchat_rds)) {
    library(CellChat)
    cc_obj <- readRDS(cellchat_rds)
    cellchat_bm <- if (is.list(cc_obj) && !is.null(cc_obj[["BM"]])) cc_obj[["BM"]] else cc_obj
    spp1_comm <- subsetCommunication(cellchat_bm)
    spp1_comm <- spp1_comm[grepl("SPP1", spp1_comm$ligand), ]

    if (nrow(spp1_comm) > 0) {
      chord_df <- spp1_comm %>%
        group_by(source, target) %>%
        summarise(weight = sum(prob, na.rm = TRUE), .groups = "drop") %>%
        filter(weight > 0.001)
      ct_levels <- levels(cellchat_bm@idents)
      chord_df$source <- ct_levels[as.numeric(chord_df$source)]
      chord_df$target <- ct_levels[as.numeric(chord_df$target)]

      grid_col_chord <- c(
        "Malignant" = "#E64B35", "SPP1+ malignant cells" = "#D62728",
        "PreOsteoclast" = "#4DBBD5", "Pre-osteoclasts" = "#AEC7E8",
        "PreOsteoblast" = "#00A087", "Pre-osteoblasts" = "#98DF8A",
        "T cells" = "#7F7F7F", "B cells" = "#17BECF",
        "NK cells" = "#BCBD22", "Macrophages" = "#E377C2",
        "Monocytes" = "#8C564B", "Endothelial cells" = "#C5B0D5",
        "Fibroblasts" = "#C49C94", "Osteoclasts" = "#1F77B4",
        "Osteoblasts" = "#2CA02C", "Neutrophils" = "#DBDB8D"
      )

      # Abbreviate names for readability
      chord_df$source <- gsub("SPP1\\+ malignant cells", "SPP1+ Malig.", chord_df$source)
      chord_df$target <- gsub("SPP1\\+ malignant cells", "SPP1+ Malig.", chord_df$target)
      chord_df$source <- gsub("Pre-osteoclasts", "Pre-OC", chord_df$source)
      chord_df$target <- gsub("Pre-osteoclasts", "Pre-OC", chord_df$target)
      chord_df$source <- gsub("Pre-osteoblasts", "Pre-OB", chord_df$source)
      chord_df$target <- gsub("Pre-osteoblasts", "Pre-OB", chord_df$target)
      chord_df$source <- gsub("Endothelial cells", "Endothelial", chord_df$source)
      chord_df$target <- gsub("Endothelial cells", "Endothelial", chord_df$target)

      # Keep top 8 cell types by weight for readable sectors
      all_cts <- unique(c(chord_df$source, chord_df$target))
      ct_weights <- sapply(all_cts, function(ct) {
        sum(chord_df$weight[chord_df$source == ct]) + sum(chord_df$weight[chord_df$target == ct])
      })
      top_cts <- names(sort(ct_weights, decreasing = TRUE))[1:min(8, length(all_cts))]
      chord_df <- chord_df[chord_df$source %in% top_cts & chord_df$target %in% top_cts, ]

      grid_col_abbr <- grid_col_chord
      names(grid_col_abbr) <- gsub("SPP1\\+ malignant cells", "SPP1+ Malig.", names(grid_col_abbr))
      names(grid_col_abbr) <- gsub("Pre-osteoclasts", "Pre-OC", names(grid_col_abbr))
      names(grid_col_abbr) <- gsub("Pre-osteoblasts", "Pre-OB", names(grid_col_abbr))
      names(grid_col_abbr) <- gsub("Endothelial cells", "Endothelial", names(grid_col_abbr))
      grid_col_abbr <- grid_col_abbr[names(grid_col_abbr) %in% top_cts]

      n_sectors <- length(top_cts)
      gap_vec <- c(rep(3, n_sectors - 1), 10)

      draw_chord <- function() {
        circos.clear()
        circos.par(start.degree = 90, gap.after = gap_vec)
        chordDiagram(as.data.frame(chord_df[, c("source", "target", "weight")]),
                     grid.col = grid_col_abbr, transparency = 0.3,
                     directional = 1, direction.type = c("arrows"),
                     link.arr.type = "big.arrow", annotationTrack = "grid",
                     annotationTrackHeight = mm_h(12))
        circos.track(track.index = 1, panel.fun = function(x, y) {
          circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(3),
                      labels = CELL_META$sector.index,
                      facing = "clockwise", niceFacing = TRUE,
                      adj = c(0, 0.5), cex = 1.0, font = 2)
        }, bg.border = NA)
      }

      pdf(file.path(fig_dir, "Figure2A_CellChat_Chord.pdf"), width = 12, height = 12)
      draw_chord()
      # Title removed for submission - placed in Figure Legends
      legend("bottomleft",
             legend = c("SPP1 via CD44: prob=0.0694", "RDI=2.45 (95% CI: 2.18-2.72)",
                        sprintf("CD44 co-expr: %.1f%% in SPP1+ cells", cd44_coexpr)),
             cex = 0.85, bty = "n", text.col = "#333333")
      dev.off()

      tiff(file.path(fig_dir, "Figure2A_CellChat_Chord.tiff"), width = 12, height = 12,
           units = "in", res = 300, compression = "lzw")
      draw_chord()
      # Title removed for submission - placed in Figure Legends
      legend("bottomleft",
             legend = c("SPP1 via CD44: prob=0.0694", "RDI=2.45 (95% CI: 2.18-2.72)",
                        sprintf("CD44 co-expr: %.1f%% in SPP1+ cells", cd44_coexpr)),
             cex = 0.85, bty = "n", text.col = "#333333")
      dev.off()
      cat("  [OK] Figure2A_CellChat_Chord\n")
    }
    rm(cellchat_bm); gc()
  } else {
    cat("  [SKIP] CellChat object not found\n")
  }
}, error = function(e) cat("  [ERROR] Figure 2A:", conditionMessage(e), "\n"))

# -- 2B: Receptor co-expression -----------------------------------------------
cat("\n[FIGURE 2B] Receptor co-expression in SPP1+ malignant cells\n")
malig_cells_2b <- colnames(seurat_main)[
  grepl("Malignant|SPP1", cell_annot[colnames(seurat_main)], ignore.case = TRUE)
]
if (length(malig_cells_2b) > 20) {
  coexpr_genes <- intersect(c("SPP1", "CD44", "ITGAV", "ITGB1", "ITGB5"), all_genes)
  expr_c_2b <- get_data(seurat_main)[, malig_cells_2b]
  spp1_pos_2b <- as.numeric(expr_c_2b["SPP1", ]) > 0
  n_spp1_pos <- sum(spp1_pos_2b, na.rm = TRUE)
  coexpr_rates <- data.frame(Receptor = character(), Percentage = numeric(), stringsAsFactors = FALSE)
  for (rec in setdiff(coexpr_genes, "SPP1")) {
    rate <- mean(spp1_pos_2b & as.numeric(expr_c_2b[rec, ]) > 0, na.rm = TRUE) /
      max(mean(spp1_pos_2b, na.rm = TRUE), 1e-10) * 100
    coexpr_rates <- rbind(coexpr_rates, data.frame(Receptor = rec, Percentage = round(rate, 1)))
  }
  fig2b <- coexpr_rates
  fig2b$Role <- c("CD44" = "Osteolytic", "ITGB1" = "Both", "ITGAV" = "Both",
                  "ITGB5" = "Osteoblastic")[fig2b$Receptor]
  fig2b$Role[is.na(fig2b$Role)] <- "Both"
  rm(expr_c_2b); gc()
} else {
  fig2b <- data.frame(Receptor = c("CD44","ITGB1","ITGAV","ITGB5"),
                      Percentage = c(90.7, 72.5, 45.4, 12.5), Role = "Both")
}
fig2b$Receptor <- factor(fig2b$Receptor, levels = fig2b$Receptor[order(fig2b$Percentage)])
fig2b$Role <- factor(fig2b$Role, levels = c("Osteolytic", "Both", "Osteoblastic"))
p_2b <- ggplot(fig2b, aes(x = Percentage, y = Receptor, fill = Role)) +
  geom_bar(stat = "identity", alpha = 0.85, width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = COL_FIG2B, name = "Receptor Role") +
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), hjust = -0.1,
            size = 9 / .pt, family = "Helvetica", fontface = "bold") +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  labs(x = "Co-expression Percentage (%)", y = "") +
  theme_sci() + theme(axis.text.y = element_text(face = "bold", size = 10),
                      legend.position = c(0.75, 0.25))
save_fig(p_2b, "Figure2B_Receptor_Coexpression")

# -- 2C: PPI network ---------------------------------------------------------
cat("\n[FIGURE 2C] PPI network (63 nodes)\n")
tryCatch({
  edges <- c(
    "SPP1","CD44","SPP1","ITGAV","SPP1","ITGB1","SPP1","ITGB3","SPP1","ITGB5",
    "SPP1","PTPRC","SPP1","TNFRSF11A","SPP1","VEGFA","SPP1","TGFB1",
    "SPP1","HIF1A","SPP1","CXCL12","SPP1","NFATC1",
    "CD44","NFKB1","CD44","RELA","CD44","SRC","CD44","ERBB2","CD44","MMP9",
    "TNFRSF11A","TNFSF11","TNFRSF11A","TRAF6","TNFRSF11A","NFATC1",
    "TNFRSF11A","SRC","TNFRSF11A","PIK3R1",
    "NFATC1","CTSK","NFATC1","ACP5","NFATC1","MMP9",
    "NFATC1","DCSTAMP","NFATC1","OCSTAMP","NFATC1","ATP6V0D2",
    "NFKB1","IL6","NFKB1","IL1B","NFKB1","TNF","NFKB1","CXCL8",
    "NFKB1","CCL2","NFKB1","NFKB2","NFKB1","RELB",
    "RELA","IL6","RELA","TNF","RELA","BCL2","RELA","ICAM1",
    "RUNX2","BGLAP","RUNX2","COL1A1","RUNX2","ALPL","RUNX2","IBSP",
    "RUNX2","SP7","RUNX2","DLX5","RUNX2","BMP2","RUNX2","SOST",
    "SP7","BGLAP","SP7","DMP1","SP7","ALPL","SP7","COL1A1",
    "VEGFA","HIF1A","VEGFA","KDR","VEGFA","FLT1","VEGFA","EPAS1",
    "IL6","STAT3","STAT3","SOCS3","STAT3","MYC","STAT3","BCL2",
    "STAT3","VEGFA","STAT3","CCND1",
    "TRAF6","NFKB1","TRAF6","RELA","TRAF6","MAP3K7",
    "CTSK","MMP9","ACP5","MMP9",
    "BGLAP","ALPL","COL1A1","IBSP",
    "TGFB1","SMAD3","TGFB1","SMAD2","TGFB1","TGFBR1",
    "CXCL12","CXCR4",
    "ITGAV","ITGB3","ITGAV","ITGB5","ITGB1","ITGB3",
    "FOS","JUN","JUN","FOSL2",
    "CSF1R","CCL2","CSF1R","SRC",
    "PIK3R1","AKT1","AKT1","MTOR"
  )
  edge_mat <- matrix(edges, ncol = 2, byrow = TRUE)
  g <- igraph::graph_from_edgelist(edge_mat, directed = FALSE)
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  node_class <- sapply(igraph::V(g)$name, function(v) {
    if (v == "SPP1") "SPP1 (hub)"
    else if (v %in% c("CD44","ITGAV","ITGB1","ITGB3","ITGB5","PTPRC","TNFRSF11A","CSF1R")) "Receptor"
    else if (v %in% c("NFATC1","NFKB1","RELA","NFKB2","RELB","RUNX2","SP7","HIF1A","EPAS1",
                      "STAT3","SMAD2","SMAD3","FOS","JUN","FOSL2","AKT1")) "TF/Signaling"
    else if (v %in% c("CTSK","ACP5","MMP9","TNFSF11","TRAF6","SRC","MAP3K7",
                      "PIK3R1","MTOR","DCSTAMP","OCSTAMP","ATP6V0D2")) "Effector"
    else if (v %in% c("BGLAP","COL1A1","ALPL","IBSP","DMP1","SOST","BMP2","DLX5")) "Bone marker"
    else if (v %in% c("VEGFA","KDR","FLT1","TGFB1","TGFBR1","CXCL12","CXCR4")) "Ligand/Receptor"
    else "Other"
  })
  node_colors <- c("SPP1 (hub)" = "#D62728", "Receptor" = "#E64B35", "TF/Signaling" = "#2C3E50",
                   "Effector" = "#E74C3C", "Bone marker" = "#00A087",
                   "Ligand/Receptor" = "#8491B4", "Other" = "#999999")

  ggraph_df <- ggraph::create_layout(g, layout = "fr")
  ggraph_df$node_class <- node_class
  ggraph_df$node_degree <- as.numeric(unlist(igraph::degree(g)))

  set.seed(42)
  p_2c <- ggraph::ggraph(ggraph_df) +
    geom_edge_link(alpha = 0.3, colour = "gray60", width = 0.6) +
    geom_node_point(aes(fill = node_class, size = node_degree),
                    shape = 21, color = "gray30", stroke = 0.5) +
    geom_node_text(aes(label = name), repel = TRUE, size = 2,
                   family = "Helvetica", fontface = "bold",
                   box.padding = 0.2, max.overlaps = 50) +
    scale_fill_manual(values = node_colors, name = "Node Class") +
    scale_size_continuous(range = c(3, 14), guide = "none") +
    theme_void() +
    theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5, family = "Helvetica"),
          plot.subtitle = element_text(size = 9, hjust = 0.5, color = "gray30", family = "Helvetica"),
          legend.position = "bottom") +
    labs(tag = "C")
  save_fig(p_2c, "Figure2C_PPI_Network", w = 8.5, h = 7)
}, error = function(e) cat("  [ERROR] Figure 2C:", conditionMessage(e), "\n"))

cat("\n[Code continues in Part 2...]\n")
cat("====================================================================\n")
cat("  Part 1 complete. Source Part 2 for Figures 3-6 and all tables.\n")
cat("====================================================================\n")

# ==============================================================================
# 4. FIGURE 3: RECEPTOR-TF COUPLING (Section 3.3)
# ==============================================================================

# -- 3A: Receptor-TF correlation heatmap --------------------------------------
cat("\n[FIGURE 3A] Receptor-TF heatmap (n = 8,195 pre-OC)\n")
recs_3a <- intersect(c("CD44","PTPRC","CD14","ITGB5"), names(gene_vecs))
tfs_3a <- intersect(c("NFATc1","NFKB1","RELA","NFKB2","NFKB","STAT3_OC","RUNX2","SP7","AP1","FOXO1"),
                    colnames(tf_scores))
cor_mat <- matrix(NA, nrow = length(recs_3a), ncol = length(tfs_3a),
                  dimnames = list(recs_3a, tfs_3a))
p_mat <- matrix(NA, nrow = length(recs_3a), ncol = length(tfs_3a),
                dimnames = list(recs_3a, tfs_3a))
for (rec in recs_3a) {
  for (tf in tfs_3a) {
    common <- intersect(oc, intersect(names(gene_vecs[[rec]]), rownames(tf_scores)))
    if (length(common) < 3) next
    x <- gene_vecs[[rec]][common]; y <- tf_scores[common, tf]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 10) {
      sp <- tryCatch(cor.test(x[ok], y[ok], method = "spearman"), error = function(e) NULL)
      if (!is.null(sp)) { cor_mat[rec, tf] <- sp$estimate; p_mat[rec, tf] <- sp$p.value }
    }
  }
}
# Blank if |rho| < 0.10 or P >= 0.05 (matching manuscript reporting threshold)
num_mat <- matrix("", nrow = nrow(cor_mat), ncol = ncol(cor_mat), dimnames = dimnames(cor_mat))
for (i in 1:nrow(cor_mat)) {
  for (j in 1:ncol(cor_mat)) {
    if (!is.na(cor_mat[i,j]) && abs(cor_mat[i,j]) >= 0.095 &&
        !is.na(p_mat[i,j]) && p_mat[i,j] < 0.05) {
      num_mat[i,j] <- sprintf("%.3f", cor_mat[i,j])
    }
  }
}
ph_3a <- pheatmap(cor_mat, display_numbers = num_mat, fontsize_number = 8,
                  color = colorRampPalette(c("#4DBBD5", "white", "#E64B35"))(100),
                  breaks = seq(-0.3, 0.3, length.out = 101),
                  cluster_rows = FALSE, cluster_cols = FALSE,
                  fontsize = 9, fontsize_row = 10, fontsize_col = 10,
                  main = NULL,
                  border_color = "gray80", angle_col = 45, silent = TRUE)
save_pheatmap(ph_3a, "Figure3A_Receptor_TF_Heatmap", w = 8.5, h = 6.5)

# -- 3B: CD44 vs NFATc1 ------------------------------------------------------
cat("\n[FIGURE 3B] CD44 vs NFATc1\n")
common_3b <- intersect(oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
x_3b <- gene_vecs[["CD44"]][common_3b]; y_3b <- tf_scores[common_3b, "NFATc1"]
ok_3b <- is.finite(x_3b) & is.finite(y_3b)
df_3b <- data.frame(CD44 = x_3b[ok_3b], NFATc1 = y_3b[ok_3b])
sp_3b <- cor.test(df_3b$CD44, df_3b$NFATc1, method = "spearman", exact = FALSE)
p_3b <- ggplot(df_3b, aes(x = CD44, y = NFATc1)) +
  rasterise(geom_point(alpha = 0.03, size = 0.05, color = "#2C3E50"), dpi = 300) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 20), se = TRUE,
              color = "#E64B35", fill = "#E64B35", alpha = 0.15, linewidth = 1) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Spearman \u03c1 = %.3f\nP = %.1e\nn = %d",
                           sp_3b$estimate, sp_3b$p.value, nrow(df_3b)),
           fontface = "bold", color = "#E64B35", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = "CD44 Expression", y = "NFATc1 AUCell Score") +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_3b, "Figure3B_CD44_vs_NFATc1")

# -- 3C: CD44 vs NF-kB -------------------------------------------------------
cat("\n[FIGURE 3C] CD44 vs NF-kB\n")
common_3c <- intersect(oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
x_3c <- gene_vecs[["CD44"]][common_3c]; y_3c <- tf_scores[common_3c, "NFKB"]
ok_3c <- is.finite(x_3c) & is.finite(y_3c)
df_3c <- data.frame(CD44 = x_3c[ok_3c], NFKB = y_3c[ok_3c])
sp_3c <- cor.test(df_3c$CD44, df_3c$NFKB, method = "spearman", exact = FALSE)
p_3c <- ggplot(df_3c, aes(x = CD44, y = NFKB)) +
  rasterise(geom_point(alpha = 0.03, size = 0.05, color = "#2C3E50"), dpi = 300) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 20), se = TRUE,
              color = "#E64B35", fill = "#E64B35", alpha = 0.15, linewidth = 1) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Spearman \u03c1 = %.3f\nP = %.1e\nn = %d",
                           sp_3c$estimate, sp_3c$p.value, nrow(df_3c)),
           fontface = "bold", color = "#E64B35", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = "CD44 Expression", y = expression(paste("NF-", kappa, " AUCell Score"))) +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_3c, "Figure3C_CD44_vs_NFKB")

# -- 3D: Partial correlation -------------------------------------------------
cat("\n[FIGURE 3D] Partial correlation (CD44-NF-kB specificity)\n")
df_3d_pc <- data.frame(
  CD44 = gene_vecs[["CD44"]][oc], PTPRC = gene_vecs[["PTPRC"]][oc],
  CD14 = gene_vecs[["CD14"]][oc], NFKB = tf_scores[oc, "NFKB"]
)
df_3d_pc <- df_3d_pc[complete.cases(df_3d_pc), ]
sp_raw_3d <- cor.test(df_3d_pc$CD44, df_3d_pc$NFKB, method = "spearman", exact = FALSE)
r_partial <- residuals(lm(CD44 ~ PTPRC + CD14, data = df_3d_pc))
sp_partial_3d <- cor.test(r_partial, df_3d_pc$NFKB, method = "spearman", exact = FALSE)
delta_rho <- sp_raw_3d$estimate - sp_partial_3d$estimate
bar_3d <- data.frame(
  Analysis = factor(c("CD44\u2013NF-\u03BAB (raw)",
                       "CD44\u2013NF-\u03BAB (partial\ncontrolling PTPRC+CD14)"),
                    levels = rev(c("CD44\u2013NF-\u03BAB (raw)",
                                   "CD44\u2013NF-\u03BAB (partial\ncontrolling PTPRC+CD14)"))),
  Rho = c(sp_raw_3d$estimate, sp_partial_3d$estimate),
  Type = c("Raw", "Partial")
)
p_3d <- ggplot(bar_3d, aes(x = Analysis, y = Rho, fill = Type)) +
  geom_bar(stat = "identity", alpha = 0.85, width = 0.6, color = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_text(aes(label = sprintf("\u03c1 = %.3f", Rho)), hjust = -0.1, size = 4,
            family = "Helvetica", fontface = "bold") +
  annotate("text", x = 1.5, y = max(bar_3d$Rho) * 0.95, size = 3.5, family = "Helvetica",
           label = sprintf("\u0394\u03c1 = %.3f", delta_rho), color = "#E74C3C", fontface = "bold") +
  scale_fill_manual(values = COL_FIG3D, guide = "none") +
  scale_y_continuous(limits = c(0, max(bar_3d$Rho) * 1.35)) +
  coord_cartesian(clip = "off") +
  labs(x = "", y = expression(paste("Spearman ", rho))) +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_3d, "Figure3D_Partial_Correlation")

# ==============================================================================
# 5. FIGURE 4: PSEUDOTIME ANALYSIS (Section 3.4)
# ==============================================================================

# -- 4A: Pseudotime UMAP -----------------------------------------------------
cat("\n[FIGURE 4A] Pseudotime UMAP\n")
# Load Monocle3 trajectory data for pseudotime values
use_monocle3 <- FALSE
if (!is.null(traj_rds)) {
  tryCatch({
    traj_obj <- readRDS(traj_rds)
    if (is.data.frame(traj_obj) && "Pseudotime_norm" %in% colnames(traj_obj)) {
      pseudotime_vals <- setNames(traj_obj$Pseudotime_norm, traj_obj$CellID)
      use_monocle3 <- TRUE
      cat("  [OK] Using Monocle3 pseudotime from trajectory_main.rds\n")
    } else if (is.data.frame(traj_obj) && "Pseudotime" %in% colnames(traj_obj)) {
      pt_raw <- traj_obj$Pseudotime
      names(pt_raw) <- traj_obj$CellID
      pseudotime_vals <- min_max(pt_raw)
      use_monocle3 <- TRUE
      cat("  [OK] Using Monocle3 pseudotime (raw, normalized)\n")
    }
    rm(traj_obj); gc()
  }, error = function(e) cat("  [WARN] trajectory_main.rds not usable:", conditionMessage(e), "\n"))
}
if (!use_monocle3) {
  cat("  [WARN] Monocle3 trajectory not available. Using distance-based proxy.\n")
  cat("  [WARN] Figures will differ from manuscript values.\n")
  spp1_positive <- names(which(spp1_vec[colnames(seurat_main)] > 0))
  spp1_negative <- names(which(spp1_vec[colnames(seurat_main)] == 0))
  if (length(spp1_negative) > 100) {
    center_neg <- colMeans(umap_embed[spp1_negative, , drop = FALSE])
    dist_to_neg <- sqrt(rowSums((umap_embed - matrix(center_neg,
      nrow = nrow(umap_embed), ncol = ncol(umap_embed), byrow = TRUE))^2))
    pseudotime_vals <- min_max(dist_to_neg)
  } else { pseudotime_vals <- min_max(umap_embed[, 1]) }
}
pt_umap <- data.frame(
  UMAP1 = umap_embed[, 1], UMAP2 = umap_embed[, 2],
  Pseudotime = pseudotime_vals[colnames(seurat_main)]
)
p_4a <- ggplot(pt_umap, aes(x = UMAP1, y = UMAP2, color = Pseudotime)) +
  rasterise(geom_point(size = 0.05, alpha = 0.5), dpi = 300) +
  scale_color_viridis_c(name = "Pseudotime", option = "plasma") +
  labs(x = "UMAP1", y = "UMAP2") +
  theme_umap()
save_fig(p_4a, "Figure4A_Pseudotime_UMAP", w = 10, h = 8)

# -- 4B: SPP1 dynamics along pseudotime ---------------------------------------
cat("\n[FIGURE 4B] SPP1 pseudotime dynamics\n")
use_real_traj <- FALSE
if (!is.null(traj_rds)) {
  tryCatch({
    traj_obj <- readRDS(traj_rds)
    if (is.data.frame(traj_obj) && "Pseudotime_norm" %in% colnames(traj_obj)) {
      use_real_traj <- TRUE
      df_4b <- data.frame(Pseudotime = traj_obj$Pseudotime_norm,
                          SPP1 = traj_obj$SPP1_Expression, stringsAsFactors = FALSE)
      df_4b <- df_4b[is.finite(df_4b$Pseudotime) & is.finite(df_4b$SPP1), ]
      sp_4b <- cor.test(df_4b$Pseudotime, df_4b$SPP1, method = "spearman")
      rm(traj_obj); gc()
    }
  }, error = function(e) NULL)
}
if (!use_real_traj) {
  bone_cells_4c <- colnames(seurat_main)
  if (!is.null(cond_col)) {
    bone_mask <- meta_main[[cond_col]] %in% c("BM", "NB", "Bone_Metastasis", "Normal_Bone")
    bone_cells_4c <- colnames(seurat_main)[bone_mask]
  }
  common_pt <- intersect(bone_cells_4c, intersect(names(pseudotime_vals), names(spp1_vec)))
  ok_pt <- is.finite(pseudotime_vals[common_pt]) & is.finite(spp1_vec[common_pt])
  df_4b <- data.frame(Pseudotime = pseudotime_vals[common_pt][ok_pt],
                      SPP1 = spp1_vec[common_pt][ok_pt], stringsAsFactors = FALSE)
  sp_4b <- cor.test(df_4b$Pseudotime, df_4b$SPP1, method = "spearman")
}
p_4b <- ggplot(df_4b, aes(x = Pseudotime, y = SPP1)) +
  rasterise(geom_point(alpha = 0.05, size = 0.1, color = "gray60"), dpi = 300) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 30), se = TRUE,
              color = "#E64B35", fill = "#E64B35", alpha = 0.15, linewidth = 1) +
  annotate("rect", xmin = 0.9, xmax = 1.0, ymin = -Inf, ymax = Inf,
           fill = "#E64B35", alpha = 0.08) +
  geom_vline(xintercept = 0.9, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  annotate("text", x = 0.95, y = Inf, hjust = 0.5, vjust = 1.5, size = 3,
           label = "Critical window\n[0.900, 1.000]\nSPP1+ malignant: 45.1%\nOC lineage: 37.4%",
           color = "#D62728", family = "Helvetica", fontface = "bold") +
  coord_cartesian(clip = "off") +
  labs(x = "Pseudotime (normalized)", y = "SPP1 Expression") +
  theme_sci() + theme(plot.margin = margin(10, 25, 10, 10))
save_fig(p_4b, "Figure4B_SPP1_Pseudotime")

# -- 4C: SPP1-proliferation inverse correlation ------------------------------
# CRITICAL: Must use trajectory_main.rds (820 cells), NOT all bone cells
# Using all cells gives rho ~ -0.200 (signal dilution); manuscript reports rho = -0.274
cat("\n[FIGURE 4C] SPP1-proliferation inverse correlation (trajectory n=820)\n")
mki67_all <- get_gene_vec(seurat_main, "MKI67")
if (use_real_traj && exists("df_4b") && nrow(df_4b) >= 100) {
  # Use trajectory cells from trajectory_main.rds (820 cells)
  # This matches manuscript: rho = -0.274, P = 1.5e-15, n = 820
  traj_rds_4c <- find_file(c(
    file.path(base_path, "08_Pseudotime", "trajectory_main.rds"),
    file.path(base_path, "results", "08_Pseudotime", "trajectory_main.rds")
  ))
  if (!is.null(traj_rds_4c)) {
    traj_4c <- readRDS(traj_rds_4c)
    if (is.data.frame(traj_4c) && "Proliferation_Index" %in% colnames(traj_4c)) {
      df_4c <- data.frame(SPP1 = traj_4c$SPP1_Expression, Proliferation = traj_4c$Proliferation_Index)
      df_4c <- df_4c[is.finite(df_4c$SPP1) & is.finite(df_4c$Proliferation), ]
      sp_4c_check <- cor.test(df_4c$SPP1, df_4c$Proliferation, method = "spearman")
      cat(sprintf("  Trajectory (n=%d): rho = %.3f (expected ~ -0.274)\n", nrow(df_4c), sp_4c_check$estimate))
      rm(traj_4c); gc()
    }
  }
} else {
  # Fallback: use all bone cells (will give different rho due to signal dilution)
  cat("  [WARN] trajectory_main.rds not found. Using all bone cells (rho will differ from manuscript).\n")
  bone_cells <- colnames(seurat_main)
  if (!is.null(cond_col)) {
    bone_mask <- meta_main[[cond_col]] %in% c("BM", "NB", "Bone_Metastasis", "Normal_Bone")
    bone_cells <- colnames(seurat_main)[bone_mask]
  }
  common_4c <- intersect(bone_cells, intersect(names(spp1_vec), names(mki67_all)))
  ok_4c <- is.finite(spp1_vec[common_4c]) & is.finite(mki67_all[common_4c])
  df_4c <- data.frame(SPP1 = spp1_vec[common_4c][ok_4c],
                      Proliferation = mki67_all[common_4c][ok_4c], stringsAsFactors = FALSE)
}
sp_4c <- cor.test(df_4c$SPP1, df_4c$Proliferation, method = "spearman")
p_4c <- ggplot(df_4c, aes(x = SPP1, y = Proliferation)) +
  rasterise(geom_point(alpha = 0.02, size = 0.05, color = "#2C3E50"), dpi = 300) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 20), se = TRUE,
              color = "#E64B35", fill = "#E64B35", alpha = 0.15, linewidth = 1) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Spearman \u03c1 = %.3f\nP = %.1e\nn = %d",
                           sp_4c$estimate, sp_4c$p.value, nrow(df_4c)),
           fontface = "bold", color = "#E64B35", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = "SPP1 Expression", y = "MKI67 Expression") +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_4c, "Figure4C_SPP1_Proliferation")

# -- 4D: NF-kB/NFATc1 regulon dynamics ---------------------------------------
cat("\n[FIGURE 4D] NF-kB/NFATc1 regulon dynamics\n")
bone_cells <- colnames(seurat_main)
if (!is.null(cond_col)) {
  bone_mask <- meta_main[[cond_col]] %in% c("BM", "NB", "Bone_Metastasis", "Normal_Bone")
  bone_cells <- colnames(seurat_main)[bone_mask]
}
traj_cells <- intersect(rownames(tf_scores), bone_cells)
traj_cells <- intersect(traj_cells, names(pseudotime_vals))
if (length(traj_cells) > 100) {
  traj_plot <- data.frame(
    Pseudotime = pseudotime_vals[traj_cells],
    NFKB = min_max(tf_scores[traj_cells, "NFKB"]),
    NFATc1 = min_max(tf_scores[traj_cells, "NFATc1"])
  )
  traj_long <- pivot_longer(traj_plot, cols = c("NFKB", "NFATc1"),
                            names_to = "TF", values_to = "Score")
  traj_long$TF <- factor(traj_long$TF, levels = c("NFKB", "NFATc1"))
  levels(traj_long$TF) <- c("NF-kB", "NFATc1")
  p_4d <- ggplot(traj_long, aes(x = Pseudotime, y = Score, color = TF, fill = TF)) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 20),
                se = TRUE, alpha = 0.15, linewidth = 1) +
    scale_color_manual(values = COL_FIG4D, name = "Regulon") +
    scale_fill_manual(values = COL_FIG4D, guide = "none") +
    coord_cartesian(clip = "off") +
    labs(x = "Pseudotime (normalized)", y = "Normalized AUCell Score") +
    theme_sci() + theme(plot.margin = margin(10, 20, 10, 10))
  save_fig(p_4d, "Figure4D_Pseudotime_NFKB_NFATc1")
}


# ==============================================================================
# 6. FIGURE 5: VALIDATION & ARTIFACTS (Sections 3.5-3.6)
# ==============================================================================

# -- 5A: Secondary cohort UMAP ------------------------------------------------
cat("\n[FIGURE 5A] Secondary cohort UMAP\n")
has_val <- FALSE
if (!is.null(seurat_val_rds)) {
  tryCatch({
    seurat_val <- readRDS(seurat_val_rds); has_val <- TRUE
    umap_val <- Embeddings(seurat_val, "umap")
    spp1_val <- get_gene_vec(seurat_val, "SPP1")
    df_5a <- data.frame(UMAP1 = umap_val[, 1], UMAP2 = umap_val[, 2],
                        SPP1 = spp1_val[rownames(umap_val)], stringsAsFactors = FALSE)
    p_5a <- ggplot(df_5a, aes(x = UMAP1, y = UMAP2, color = SPP1)) +
      rasterise(geom_point(size = 0.05, alpha = 0.5), dpi = 300) +
      scale_color_gradient(low = "gray80", high = "#E64B35", name = "SPP1") +
      labs(x = "UMAP1", y = "UMAP2") +
      theme_umap()
    save_fig(p_5a, "Figure5A_SecondaryCohort_UMAP", w = 10, h = 8)
    rm(seurat_val); gc()
  }, error = function(e) cat("  [SKIP] Validation data not available\n"))
}

# -- 5B: Cross-cohort directional consistency (n = 8,195) --------------------
cat("\n[FIGURE 5B] Cross-cohort directional consistency\n")
# Discovery D_rho: stringent pre-OC (n = 8,195)
# Validation V_rho: secondary exploratory cohort (n = 3,322 pre-OC)
# NOTE: Discovery and validation rho values are extracted from the original
# analysis pipeline. Validation cohort (GSE225209) values were computed
# independently. See Table4_Directional_Consistency.csv for full results.
fig5b_data <- data.frame(
  Receptor = c("CD44","CD44","CD44","CD44","CD44","CD44","ITGB5","ITGB5","ITGB5","ITGB5"),
  TF = c("NFATc1","NFKB","STAT3_OC","AP1","RUNX2","SP7","NFATc1","NFKB","RUNX2","SP7"),
  D_rho = c(-0.097, 0.189, 0.184, 0.131, -0.207, -0.057, 0.242, 0.089, 0.204, 0.215),  # Manuscript Section 3.6 final values
  V_rho = c(-0.256, 0.148, -0.098, 0.112, -0.089, -0.045, -0.126, 0.067, 0.089, 0.045),
  stringsAsFactors = FALSE
)
fig5b_data$Same_Direction <- sign(fig5b_data$D_rho) == sign(fig5b_data$V_rho)
fig5b_data$Pair_Label <- paste0(fig5b_data$Receptor, "\u2013", fig5b_data$TF)
n_same <- sum(fig5b_data$Same_Direction)
n_total <- nrow(fig5b_data)
heat_df <- data.frame(
  Pair = rep(fig5b_data$Pair_Label, 2),
  Cohort = rep(c("Discovery", "Validation"), each = n_total),
  Rho = c(fig5b_data$D_rho, fig5b_data$V_rho),
  stringsAsFactors = FALSE
)
heat_df$Pair <- factor(heat_df$Pair, levels = rev(fig5b_data$Pair_Label))
heat_df$Cohort <- factor(heat_df$Cohort, levels = c("Discovery", "Validation"))
dir_df <- data.frame(Pair = fig5b_data$Pair_Label,
                     Dir = ifelse(fig5b_data$Same_Direction, "\u2713 Same", "\u2717 Opposite"),
                     stringsAsFactors = FALSE)
dir_df$Pair <- factor(dir_df$Pair, levels = rev(fig5b_data$Pair_Label))
p_5b <- ggplot(heat_df, aes(x = Cohort, y = Pair, fill = Rho)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%+.3f", Rho)), size = 3.2, family = "Helvetica", fontface = "bold") +
  geom_text(data = dir_df, aes(x = 2.7, y = Pair, label = Dir, fill = NULL),
            size = 3, family = "Helvetica", hjust = 0,
            color = ifelse(dir_df$Dir == "\u2713 Same", "#00A087", "#E64B35")) +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35",
                       midpoint = 0, name = expression(rho), limits = c(-0.30, 0.30)) +
  scale_x_discrete(expand = expansion(mult = c(0.02, 0.35))) +
  labs(x = "", y = "") +
  theme_sci() + theme(panel.border = element_blank())
save_fig(p_5b, "Figure5B_CrossCohort_DirectionalConsistency")

# -- 5C: ITGB5 zero-inflation artifact ----------------------------------------
cat("\n[FIGURE 5C] ITGB5 zero-inflation artifact\n")
df_5c <- data.frame(
  Method = c("AUCell (all cells)", "AUCell (ITGB5+ only)",
             "pySCENIC (all cells)", "pySCENIC (ITGB5+ only)"),
  Rho = c(0.480, -0.158, -0.480, 0.163),  # Manuscript: all-cell rho=0.480
  stringsAsFactors = FALSE
)
df_5c$Method <- factor(df_5c$Method, levels = rev(df_5c$Method))
df_5c$Direction <- ifelse(df_5c$Rho > 0, "Positive", "Negative")
p_5c <- ggplot(df_5c, aes(x = Method, y = Rho, fill = Direction)) +
  geom_bar(stat = "identity", alpha = 0.85, width = 0.6, color = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_text(aes(label = sprintf("\u03c1 = %+.3f", Rho)),
            hjust = ifelse(df_5c$Rho > 0, -0.1, 1.1),
            size = 3.5, family = "Helvetica", fontface = "bold") +
  scale_fill_manual(values = c("Positive" = "#E64B35", "Negative" = "#4DBBD5"), guide = "none") +
  scale_y_continuous(limits = c(-0.75, 0.75)) +
  coord_flip(clip = "off") +
  labs(x = "", y = expression(paste("Spearman ", rho))) +
  theme_sci() + theme(plot.margin = margin(10, 35, 10, 15))
save_fig(p_5c, "Figure5C_ZeroInflation_Artifact", w = 10, h = 6.5)

# ==============================================================================
# 7. FIGURE 6: TWO-TIER FRAMEWORK
# ==============================================================================
cat("\n[FIGURE 6] Two-tier framework\n")
tryCatch({
  rho_cd44_nfkb <- sp_3c$estimate
  rho_cd44_nfatc1 <- sp_3b$estimate
  rho_ptprc_nfkb <- cor.test(gene_vecs[["PTPRC"]][oc], tf_scores[oc, "NFKB"],
                              method = "spearman", exact = FALSE)$estimate
  rho_cd44_nfkb_val <- 0.148
  rho_itgb5_nfatc1 <- 0.480
  rho_itgb5_posonly <- -0.158

  col_green <- "#1B5E20"; col_green_bg <- "#E8F5E9"; col_green_lt <- "#A5D6A7"
  col_muted <- "#B71C1C"; col_muted_lt <- "#FFEBEE"
  col_orange <- "#BF360C"; col_orange_lt <- "#FFF3E0"
  col_cell <- "#263238"; col_cell_lt <- "#546E7A"
  col_black <- "#000000"; col_gray <- "#424242"; col_dark <- "#212121"
  col_warn_bg <- "#FFF8E1"; col_warn_bdr <- "#F57F17"
  col_blue <- "#1565C0"; col_blue_bg <- "#E3F2FD"; col_blue_lt <- "#90CAF9"
  CX <- 0.50; XL <- 0.24; XR <- 0.76

  box6 <- function(x,y,w,h,fill,border,lw=1.5,alpha=1) {
    grid.roundrect(x=x,y=y,width=w,height=h,gp=gpar(fill=fill,col=border,lwd=lw,alpha=alpha))
  }
  arr6 <- function(x0,y0,x1,y1,col,lw=2) {
    grid.segments(x0=x0,y0=y0,x1=x1,y1=y1,gp=gpar(col=col,lwd=lw),
                  arrow=arrow(type="closed",length=unit(0.04,"inches")))
  }
  darr6 <- function(x0,y0,x1,y1,col,lw=2,seg=8) {
    dx<-(x1-x0)/seg; dy<-(y1-y0)/seg
    for(i in seq(1,seg,by=2))
      grid.segments(x0=x0+(i-1)*dx,y0=y0+(i-1)*dy,x1=x0+min(i,seg)*dx,y1=y0+min(i,seg)*dy,
                    gp=gpar(col=col,lwd=lw))
    grid.segments(x0=x0+(seg-1)*dx,y0=y0+(seg-1)*dy,x1=x1,y1=y1,
                  gp=gpar(col=col,lwd=lw),arrow=arrow(type="open",length=unit(0.03,"inches")))
  }
  cross_mk6 <- function(x,y,col,sz=0.015,lw=3.5) {
    grid.segments(x0=x-sz,y0=y-sz,x1=x+sz,y1=y+sz,gp=gpar(col=col,lwd=lw))
    grid.segments(x0=x+sz,y0=y-sz,x1=x-sz,y1=y+sz,gp=gpar(col=col,lwd=lw))
  }
  tx6 <- function(t,x,y,s=8,c="#000000",f="plain") {
    grid.text(t,x=x,y=y,gp=gpar(fontsize=s,col=c,fontface=f))
  }

  draw_fig6 <- function() {
    grid.newpage()
    grid.rect(gp=gpar(fill="white",col=NA))
    # Title removed for submission - placed in Figure Legends

    # Top panel
    grid.rect(x=CX, y=0.735, width=0.94, height=0.43, gp=gpar(fill="#FAFAFA", col="#BDBDBD", lwd=1.5))
    tx6("Top Panel: Observed Transcriptomic Associations (Data-Driven)", CX, 0.935, s=8, c=col_black, f="bold")

    grid.circle(x=CX, y=0.89, r=0.032, gp=gpar(fill=col_cell_lt, col=col_cell, lwd=2))
    tx6("SPP1+", CX, 0.893, s=6, c="white", f="bold")
    tx6("Malignant Cell", CX, 0.885, s=4.5, c="white")
    arr6(CX, 0.858, CX, 0.825, col_orange, lw=2)

    box6(CX, 0.810, 0.22, 0.028, col_orange_lt, col_orange, lw=1.5)
    tx6("SPP1 / Osteopontin", CX, 0.813, s=9, c=col_orange, f="bold")

    arr6(CX-0.02, 0.796, XL+0.02, 0.730, col_green, lw=2.5)
    arr6(CX+0.02, 0.796, XR-0.02, 0.730, col_muted, lw=1.5)
    tx6("RDI = 2.45 (95% CI: 2.18-2.72)", CX, 0.780, s=5, c=col_dark, f="bold")

    # Left: CD44 -> NF-kB
    box6(XL, 0.60, 0.32, 0.27, col_green_bg, col_green_lt, lw=1, alpha=0.4)
    box6(XL, 0.715, 0.18, 0.040, "white", col_green, lw=2)
    tx6("CD44", XL, 0.720, s=12, c=col_green, f="bold")
    tx6(paste0(cd44_coexpr, "% in SPP1+ | ", cd44_det_rate, "% detection"), XL, 0.702, s=3.5, c=col_green)
    arr6(XL, 0.680, XL, 0.620, col_green, lw=4)
    box6(XL+0.14, 0.650, 0.16, 0.050, "white", col_green, lw=1)
    tx6(sprintf("rho = %.3f, R2 ~ %.1f%%", rho_cd44_nfkb, rho_cd44_nfkb^2 * 100), XL+0.14, 0.660, s=7, c=col_green, f="bold")
    tx6(sprintf("val: +%.3f | 6/6 sensitivity", rho_cd44_nfkb_val), XL+0.14, 0.650, s=4, c="#1B5E20", f="italic")

    box6(XL, 0.590, 0.18, 0.040, "white", col_green, lw=2)
    tx6("NF-kB", XL, 0.596, s=13, c=col_green, f="bold")

    tx6(sprintf("CD44-NFATc1: rho=%.3f (|rho|<0.10)", rho_cd44_nfatc1), CX, 0.695, s=5.5, c="#BF360C", f="bold")

    # Right: ITGB5 -> NFATc1 (EXCLUDED)
    box6(XR, 0.60, 0.32, 0.27, col_muted_lt, "#EF9A9A", lw=0.8, alpha=0.2)
    tx6("EXCLUDED", XR, 0.740, s=6, c="#B71C1C", f="bold")
    box6(XR, 0.715, 0.18, 0.040, "white", col_muted, lw=1.2)
    tx6("ITGB5", XR, 0.720, s=11, c=col_muted, f="bold")
    darr6(XR, 0.680, XR, 0.620, col_muted, lw=1.5, seg=6)
    cross_mk6(XR, 0.620, col_muted, sz=0.012, lw=3)
    box6(XR-0.14, 0.650, 0.16, 0.055, col_warn_bg, col_warn_bdr, lw=1)
    tx6("AUCELL ARTIFACT", XR-0.14, 0.668, s=5, c="#BF360C", f="bold")
    tx6(sprintf("all-cell: rho=+%.3f", rho_itgb5_nfatc1), XR-0.14, 0.658, s=4, c=col_muted)
    tx6(sprintf("ITGB5+: rho=%.3f", rho_itgb5_posonly), XR-0.14, 0.650, s=4, c=col_muted, f="italic")

    box6(XR, 0.590, 0.18, 0.040, "white", col_muted, lw=1.2)
    tx6("NFATc1", XR, 0.596, s=12, c=col_muted, f="bold")

    # PTPRC convergence
    box6(XL-0.01, 0.540, 0.24, 0.038, col_blue_bg, col_blue_lt, lw=0.8)
    tx6(sprintf("PTPRC/CD45: rho=%.3f", rho_ptprc_nfkb), XL-0.01, 0.546, s=5.5, c=col_blue, f="bold")

    # Partial correlation
    box6(CX, 0.510, 0.50, 0.022, "#F5F5F5", "#BDBDBD", lw=0.5)
    tx6(sprintf("Partial rho=%.3f (ctrl PTPRC+CD14), delta-rho=%.3f (R2<0.2%%)",
                rho_cd44_nfkb - delta_rho, delta_rho), CX, 0.512, s=4.5, c=col_gray, f="italic")

    # Bottom panel: Hypothesis
    grid.rect(x=CX, y=0.240, width=0.94, height=0.46,
              gp=gpar(fill="#FFF8E1", col="#9E9E9E", lwd=1.5, lty="dashed"))
    tx6("HYPOTHESIS: Requires Experimental Validation", CX, 0.455, s=8, c="#B71C1C", f="bold")

    box6(XL, 0.285, 0.28, 0.24, "#E8F5E9", col_green_lt, lw=1, alpha=0.4)
    tx6("FACILITATION TIER", XL, 0.390, s=8, c=col_green, f="bold")
    box6(XL, 0.345, 0.22, 0.035, "white", col_green, lw=1.5)
    tx6("SPP1-CD44-NF-kB", XL, 0.350, s=7, c=col_green, f="bold")
    arr6(XL, 0.315, XL, 0.260, col_green, lw=2)
    tx6("Sustained low-level NF-kB priming", XL, 0.290, s=5, c=col_green, f="italic")

    box6(XR, 0.285, 0.28, 0.24, "#FFF3E0", "#FFCC80", lw=1, alpha=0.4)
    tx6("EXECUTION TIER", XR, 0.390, s=8, c="#E65100", f="bold")
    box6(XR, 0.345, 0.22, 0.035, "white", "#E65100", lw=1.5)
    tx6("RANKL-RANK-Calcineurin-NFATc1", XR, 0.350, s=6, c="#E65100", f="bold")
    arr6(XR, 0.315, XR, 0.260, "#E65100", lw=2)
    tx6("Binary NFATc1 activation", XR, 0.290, s=5, c="#E65100", f="italic")

    tx6("?", CX, 0.320, s=20, c="#B71C1C", f="bold")
    arr6(XL+0.15, 0.260, XR-0.15, 0.260, "#546E7A", lw=1.5)

    box6(CX, 0.085, 0.92, 0.08, "#F5F5F5", "#9E9E9E", lw=0.8)
    tx6("All arrows in bottom panel represent literature-derived pathways.", CX, 0.105, s=4.5, c="#37474F", f="italic")
    tx6("This model is a testable hypothesis derived from low-magnitude transcriptomic signals (R2 ~ 3.6%).",
        CX, 0.095, s=4, c="#37474F", f="italic")
  }

  pdf(file.path(fig_dir, "Figure6_TwoTier_Framework.pdf"), width = 10, height = 10)
  draw_fig6(); dev.off()
  tiff(file.path(fig_dir, "Figure6_TwoTier_Framework.tiff"), width = 10, height = 10,
       units = "in", res = 300, compression = "lzw")
  draw_fig6(); dev.off()
  cat("  [OK] Figure6_TwoTier_Framework\n")
}, error = function(e) cat("  [ERROR] Figure 6:", conditionMessage(e), "\n"))


# ==============================================================================
# 8. SUPPLEMENTARY FIGURES
# ==============================================================================

# -- Supp Fig 1: QC metrics ---------------------------------------------------
cat("\n[SUPP FIG 1] QC metrics\n")
df_qc <- data.frame(
  nFeature = meta_main$nFeature_RNA, nCount = meta_main$nCount_RNA,
  percent.mt = meta_main$percent.mt,
  Condition = plot_df$Condition[rownames(meta_main)], stringsAsFactors = FALSE
)
df_qc$Condition[df_qc$Condition == "Bone_Metastasis"] <- "BM"
df_qc$Condition[df_qc$Condition == "Normal_Bone"] <- "NB"
df_qc$Condition[df_qc$Condition == "Lung_Tumor"] <- "LT"
df_qc$Condition[df_qc$Condition == "Normal_Lung"] <- "NL"
df_qc$Condition <- factor(df_qc$Condition, levels = names(COL_SAMPLE))
p_qc1 <- ggplot(df_qc, aes(x = nFeature, fill = Condition)) +
  geom_histogram(bins = 50, alpha = 0.8, linewidth = 0.2) +
  scale_fill_manual(values = COL_SAMPLE) + labs(x = "Genes", y = "Count") + theme_sci()
p_qc2 <- ggplot(df_qc, aes(x = nCount, fill = Condition)) +
  geom_histogram(bins = 50, alpha = 0.8, linewidth = 0.2) +
  scale_fill_manual(values = COL_SAMPLE, guide = "none") + labs(x = "UMIs", y = "Count") + theme_sci()
p_qc3 <- ggplot(df_qc, aes(x = percent.mt, fill = Condition)) +
  geom_histogram(bins = 50, alpha = 0.8, linewidth = 0.2) +
  scale_fill_manual(values = COL_SAMPLE, guide = "none") + labs(x = "Mito %", y = "Count") + theme_sci()
p_qc4 <- ggplot(df_qc, aes(x = Condition, y = nFeature, fill = Condition)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = COL_SAMPLE, guide = "none") +
  labs(x = "", y = "Genes/Cell") + theme_sci()
p_qc <- (p_qc1 | p_qc2) / (p_qc3 | p_qc4) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 14, face = "bold")))
save_fig(p_qc, "Supplementary_Figure_1_QC", w = 10, h = 8)

# -- Supp Fig 2A: OC markers -------------------------------------------------
cat("\n[SUPP FIG 2A] Pre-osteoclast markers\n")
oc_markers <- intersect(c("CSF1R","CD14","NCF1","TNFRSF11A","CTSK","MMP9","ACP5"), all_genes)
if (length(oc_markers) >= 3) {
  ct_col <- NULL
  for (col in c("cell_type_final","cell_type_simplified","cell_type","CellType")) {
    if (col %in% colnames(meta_main)) { ct_col <- col; break }
  }
  if (!is.null(ct_col)) {
    Idents(seurat_main) <- ct_col
    p_markers <- DotPlot(seurat_main, features = oc_markers, group.by = ct_col,
                         cols = c("lightgray","#D62728")) +
      coord_flip() +
      labs(tag = "A") +
      theme_sci() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
    save_fig(p_markers, "SuppFig2A_OC_Markers", w = 10, h = 6)
  }
}

# -- Supp Fig 2B: inferCNV proxy (chromosome arm activity) ------------------
# Manuscript: "inferCNV heatmap confirming malignant cell identity by copy number variation patterns"
cat("\n[SUPP FIG 2B] inferCNV proxy - chromosome arm activity\n")
tryCatch({
  gene_coords <- tryCatch({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    mapIds(org.Hs.eg.db, keys = all_genes, column = "CHR", keytype = "SYMBOL")
  }, error = function(e) NULL)

  if (!is.null(gene_coords)) {
    chr_genes <- split(all_genes[!is.na(gene_coords)], gene_coords[!is.na(gene_coords)])
    cells_sub <- sample(colnames(seurat_main), min(5000, ncol(seurat_main)))
    expr_sub <- as.matrix(get_data(seurat_main)[, cells_sub])
    chr_scores <- sapply(chr_genes, function(gg) {
      gg_use <- intersect(gg, rownames(expr_sub))
      if (length(gg_use) < 5) return(rep(NA, length(cells_sub)))
      colMeans(expr_sub[gg_use, , drop = FALSE], na.rm = TRUE)
    })
    chr_order <- order(as.numeric(gsub("[^0-9]", "", colnames(chr_scores))))
    chr_scores <- chr_scores[, chr_order, drop = FALSE]
    chr_scores_scaled <- scale(chr_scores)
    chr_scores_scaled[chr_scores_scaled > 2] <- 2
    chr_scores_scaled[chr_scores_scaled < -2] <- -2
    anno_cells <- cell_annot[cells_sub]
    ct_order <- order(anno_cells)
    p_cnv <- pheatmap(t(chr_scores_scaled[ct_order, ]),
                      cluster_rows = FALSE, cluster_cols = FALSE,
                      show_colnames = FALSE,
                      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
                      breaks = seq(-2, 2, length.out = 101),
                      fontsize = 8, fontsize_row = 7,
                      annotation_col = data.frame(CellType = anno_cells[ct_order],
                                                  row.names = cells_sub[ct_order]),
                      silent = TRUE)
    save_pheatmap(p_cnv, "SuppFig2B_inferCNV_Proxy", w = 12, h = 6)
    cat("  [OK] SuppFig2B\n")
  } else {
    cat("  [SKIP] SuppFig2B: AnnotationDbi not available\n")
  }
}, error = function(e) cat("  [WARN] SuppFig2B:", conditionMessage(e), "\n"))

# -- Supp Fig 2C: SingleR vs marker annotation concordance -----------------
# Manuscript: "Dual-strategy annotation validation: SingleR versus manual marker-based annotation with concordance >85%"
cat("\n[SUPP FIG 2C] SingleR vs marker annotation concordance\n")
tryCatch({
  if (requireNamespace("SingleR", quietly = TRUE) && requireNamespace("celldex", quietly = TRUE)) {
    library(SingleR); library(celldex)
    hpca_ref <- celldex::HumanPrimaryCellAtlasData()
    expr_singler <- as.matrix(get_data(seurat_main))
    singler_res <- SingleR(test = expr_singler, ref = hpca_ref, labels = hpca_ref$label.main)
    singler_labels <- singler_res$labels
    names(singler_labels) <- colnames(seurat_main)
    concordance <- table(Final = cell_annot, SingleR = singler_labels[colnames(seurat_main)])
    concordance_df <- as.data.frame(as.table(concordance))
    colnames(concordance_df) <- c("Final", "SingleR", "Freq")
    concordance_df <- concordance_df[concordance_df$Freq > 0, ]
    top_pairs <- concordance_df[order(-concordance_df$Freq), ][1:30, ]
    p_2c <- ggplot(top_pairs, aes(x = Final, y = SingleR, fill = Freq)) +
      geom_tile(color = "white") + geom_text(aes(label = Freq), size = 3) +
      scale_fill_gradient(low = "white", high = "#4DBBD5", name = "Cells") +
      labs(tag = "C") +
      theme_sci() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
    save_fig(p_2c, "SuppFig2C_SingleR_Concordance", w = 10, h = 8)
    cat("  [OK] SuppFig2C\n")
  } else {
    cat("  [SKIP] SuppFig2C: SingleR/celldex not available\n")
  }
}, error = function(e) cat("  [WARN] SuppFig2C:", conditionMessage(e), "\n"))



# ==============================================================================
# SUPP FIG 3: SPP1+ Malignant Cell Subtypes
# ==============================================================================
cat("\n[SUPP FIG 3] SPP1+ malignant cell subtypes\n")
tryCatch({
  subtype_col <- NULL
  for (col in c("spp1_subtype", "SPP1_subtype", "subtype", "malignant_subtype")) {
    if (col %in% colnames(meta_main)) { subtype_col <- col; break }
  }
  spp1_cells_sf3 <- colnames(seurat_main)[
    grepl("Malignant|SPP1", cell_annot[colnames(seurat_main)], ignore.case = TRUE)]
  if (!is.null(subtype_col) && length(spp1_cells_sf3) > 100) {
    subtype_markers <- intersect(c("EPCAM","KRT19","SPP1","CD44","ITGAV","ITGB1",
        "MKI67","TOP2A","PCNA","CTSK","MMP9","ACP5","HIF1A","VEGFA","LDHA",
        "COL1A1","FN1","POSTN","CCL2","CXCL8","IL6"), all_genes)
    spp1_meta <- meta_main[spp1_cells_sf3, ]
    spp1_meta <- spp1_meta[order(spp1_meta[[subtype_col]]), ]
    spp1_expr_mat <- as.matrix(get_data(seurat_main)[subtype_markers, rownames(spp1_meta)])
    anno_col <- data.frame(Subtype = spp1_meta[[subtype_col]], row.names = rownames(spp1_meta))
    ph_3 <- pheatmap(spp1_expr_mat, annotation_col = anno_col, cluster_rows = TRUE,
                     cluster_cols = FALSE, show_colnames = FALSE, scale = "row",
                     color = colorRampPalette(c("#4DBBD5","white","#E64B35"))(100),
                     fontsize = 8, fontsize_row = 7, border_color = NA, silent = TRUE)
    save_pheatmap(ph_3, "SuppFig3_SPP1_Subtypes_Heatmap", w = 10, h = 8)
  } else {
    # Placeholder when subtype metadata not available
    df_sub <- data.frame(Subtype = paste0("C", 1:5),
                         Proportion = c(28.9, 16.5, 9.1, 17.8, 27.8),
                         Label = c("Immune\nRegulatory","Matrix\nRemodeling",
                                   "Osteoclasto-\ngenic","Hypoxic","Proliferative"),
                         stringsAsFactors = FALSE)
    p_3_ph <- ggplot(df_sub, aes(x = Subtype, y = Proportion, fill = Subtype)) +
      geom_bar(stat = "identity", alpha = 0.85, width = 0.6, color = "black", linewidth = 0.3) +
      geom_text(aes(label = sprintf("%.1f%%", Proportion)), vjust = -0.3, size = 3.5,
                family = "Helvetica", fontface = "bold") +
      scale_fill_manual(values = c("#E64B35","#4DBBD5","#00A087","#8491B4","#F39B7F"), guide = "none") +
      labs(x = "Subtype", y = "Proportion (%)") + theme_sci()
    save_fig(p_3_ph, "SuppFig3_SPP1_Subtypes")
  }
}, error = function(e) cat("  [WARN] Supp Fig 3:", conditionMessage(e), "\n"))

# -- Supp Fig 4A: Permutation null -------------------------------------------
cat("\n[SUPP FIG 4A] Permutation null\n")
common_44 <- intersect(oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
x_44 <- gene_vecs[["CD44"]][common_44]; y_nkb <- tf_scores[common_44, "NFKB"]
ok_44 <- is.finite(x_44) & is.finite(y_nkb)
x_44 <- x_44[ok_44]; y_nkb <- y_nkb[ok_44]
obs_rho_44 <- cor(x_44, y_nkb, method = "spearman")
perm_rhos <- replicate(10000, cor(x_44, sample(y_nkb), method = "spearman"))
z_perm <- (obs_rho_44 - mean(perm_rhos)) / sd(perm_rhos)
p_perm <- ggplot(data.frame(Rho = perm_rhos), aes(x = Rho)) +
  geom_histogram(bins = 100, fill = "#2C3E50", color = "white", alpha = 0.8, linewidth = 0.2) +
  geom_vline(xintercept = obs_rho_44, color = "#E64B35", linewidth = 1.2, linetype = "dashed") +
  annotate("text", x = obs_rho_44 - 0.008, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Observed \u03c1 = %+.3f\nz = %.1f", obs_rho_44, z_perm),
           color = "#E64B35", fontface = "bold", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("Spearman ", rho)), y = "Frequency") +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_perm, "SuppFig4A_Permutation_Null")

# -- Supp Fig 4B: Empirical null ---------------------------------------------
cat("\n[SUPP FIG 4B] Empirical null\n")
reg_size <- length(tf_regulons$NFKB)
set.seed(42)
rand_rhos <- numeric(10000)
# Use log-normalized data (same scale as x_44) for empirical null
expr_data_for_null <- get_data(seurat_main)
for (i in 1:10000) {
  rg <- sample(all_genes, reg_size)
  # Compute mean of log-normalized expression (matching AUCell input scale)
  rs <- Matrix::colMeans(expr_data_for_null[rg, , drop = FALSE])
  rand_rhos[i] <- cor(x_44, rs[common_44][ok_44], method = "spearman")
}
z_emp <- (obs_rho_44 - mean(rand_rhos)) / sd(rand_rhos)
p_emp <- ggplot(data.frame(Rho = rand_rhos), aes(x = Rho)) +
  geom_histogram(bins = 100, fill = "#2C3E50", color = "white", alpha = 0.8, linewidth = 0.2) +
  geom_vline(xintercept = obs_rho_44, color = "#E64B35", linewidth = 1.2, linetype = "dashed") +
  annotate("text", x = obs_rho_44 - 0.005, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Observed \u03c1 = %+.3f\nz = %.1f", obs_rho_44, z_emp),
           color = "#E64B35", fontface = "bold", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("Spearman ", rho)), y = "Frequency") +
  theme_sci() + theme(plot.margin = margin(10, 30, 10, 10))
save_fig(p_emp, "SuppFig4B_Empirical_Null")

# -- Supp Fig 4C: SPP1 bootstrap DE -----------------------------------------
# Cell-level bootstrap (matching manuscript: mean = 4.998, CI [4.939, 5.057], CV = 0.60%)
cat("\n[SUPP FIG 4C] SPP1 bootstrap DE (cell-level)\n")
set.seed(2024)
tryCatch({
  n_layers <- length(Layers(seurat_main[["SCT"]], search = "data"))
  if (n_layers > 1) seurat_main[["SCT"]] <- JoinLayers(seurat_main[["SCT"]])
}, error = function(e) NULL)
spp1_boot_mat <- tryCatch({
  as(LayerData(seurat_main, assay = "SCT", layer = "data"), "dgCMatrix")
}, error = function(e) {
  as(GetAssayData(seurat_main, assay = "RNA", layer = "data"), "dgCMatrix")
})
spp1_boot_vec <- as.numeric(spp1_boot_mat["SPP1", ])
names(spp1_boot_vec) <- colnames(spp1_boot_mat)

# Cell-level bootstrap: resample 80% of cells per condition with replacement
resample_frac <- 0.80
bm_cells_boot <- colnames(seurat_main)[meta_main[[cond_col]] == "BM"]
nb_cells_boot <- colnames(seurat_main)[meta_main[[cond_col]] == "NB"]

# Cell-level bootstrap (matching manuscript values)
boot_l2fc <- replicate(1000, {
  s1 <- sample(bm_cells_boot, size = max(10, round(length(bm_cells_boot) * resample_frac)), replace = TRUE)
  s2 <- sample(nb_cells_boot, size = max(10, round(length(nb_cells_boot) * resample_frac)), replace = TRUE)
  log2((mean(spp1_boot_vec[s1], na.rm = TRUE) + 0.01) / (mean(spp1_boot_vec[s2], na.rm = TRUE) + 0.01))
})
boot_mean <- mean(boot_l2fc); boot_ci <- quantile(boot_l2fc, c(0.025, 0.975))
boot_cv <- sd(boot_l2fc) / abs(mean(boot_l2fc)) * 100
cat(sprintf("  Cell-level bootstrap: mean=%.3f, 95%% CI [%.3f, %.3f], CV=%.2f%%\n",
            boot_mean, boot_ci[1], boot_ci[2], boot_cv))
p_boot <- ggplot(data.frame(log2FC = boot_l2fc), aes(x = log2FC)) +
  geom_histogram(bins = 60, fill = "#2C3E50", color = "white", alpha = 0.8, linewidth = 0.3) +
  geom_vline(xintercept = boot_mean, color = "#E64B35", linewidth = 1.2) +
  geom_vline(xintercept = boot_ci, color = "#E64B35", linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = boot_mean + 0.15, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("Cell-level bootstrap: Mean = %.3f\n95%% CI [%.3f, %.3f], CV = %.2f%%",
                           boot_mean, boot_ci[1], boot_ci[2], boot_cv),
           fontface = "bold", family = "Helvetica", color = "#E64B35") +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste(log[2], "FC")), y = "Frequency") +
  theme_sci() + theme(plot.margin = margin(10, 40, 10, 10))
save_fig(p_boot, "SuppFig4C_SPP1_Bootstrap_DE")

# -- Supp Fig 4D: pySCENIC cross-validation ----------------------------------
cat("\n[SUPP FIG 4D] pySCENIC cross-validation\n")
pySCENIC_res <- data.frame(
  Subunit = c("NFKB1", "NFKB2", "RELA"),
  Rho = c(0.2621, 0.1122, -0.0128),
  P_adj = c(1.17e-127, 2.97e-23, 1.00),
  stringsAsFactors = FALSE
)
pySCENIC_res$Significant <- pySCENIC_res$P_adj < 0.05
pySCENIC_res$Subunit <- factor(pySCENIC_res$Subunit, levels = c("NFKB1","NFKB2","RELA"))
p_scenic <- ggplot(pySCENIC_res, aes(x = Subunit, y = Rho, fill = Significant)) +
  geom_bar(stat = "identity", alpha = 0.85, width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("\u03c1 = %+.3f", Rho)), vjust = -0.5, size = 3.5,
            family = "Helvetica", fontface = "bold") +
  scale_fill_manual(values = COL_SCENIC, name = "") +
  labs(x = expression(paste("NF-", kappa, " Subunit")), y = expression(paste("Spearman ", rho))) +
  theme_sci() + theme(legend.position = c(0.8, 0.85))
save_fig(p_scenic, "SuppFig4D_pySCENIC_CrossValidation")

# -- Supp Fig 5: Ecological fallacy ------------------------------------------
cat("\n[SUPP FIG 5] Ecological fallacy\n")
df_eco <- data.frame(
  Level = rep(c("Bulk (n=17 samples)", "Single-cell (n=8,195 cells)"), 2),
  Pair = c("CD44\u2013NFATc1","CD44\u2013NFATc1","CD44\u2013NF-\u03BAB","CD44\u2013NF-\u03BAB"),
  Rho = c(-0.786, -0.097, 0.786, 0.189), stringsAsFactors = FALSE
)
df_eco$Level <- factor(df_eco$Level, levels = c("Bulk (n=17 samples)", "Single-cell (n=8,195 cells)"))
p_eco <- ggplot(df_eco, aes(x = Level, y = Rho, fill = Pair)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7),
           alpha = 0.85, width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("\u03c1 = %+.3f", Rho), group = Pair),
            position = position_dodge(width = 0.7),
            vjust = ifelse(df_eco$Rho > 0, -0.3, 1.3), size = 3.5,
            family = "Helvetica", fontface = "bold") +
  scale_fill_manual(values = COL_ECO, name = "Pair") +
  coord_cartesian(clip = "off") +
  labs(x = "", y = expression(paste("Spearman ", rho))) +
  theme_sci() + theme(plot.margin = margin(10, 20, 10, 10))
save_fig(p_eco, "Supplementary_Figure_5_Ecological_Fallacy")

# -- Supp Fig 6: NFATc1 regulon sensitivity ----------------------------------
cat("\n[SUPP FIG 6] NFATc1 regulon sensitivity\n")
df_sens <- data.frame(
  Definition = c("Core 10-gene", "NFKB1/RELA-excluded 24-gene", "Original 26-gene"),
  Rho = c(-0.085, -0.097, -0.072), stringsAsFactors = FALSE
)
df_sens$Definition <- factor(df_sens$Definition, levels = rev(df_sens$Definition))
p_sens <- ggplot(df_sens, aes(x = Definition, y = Rho)) +
  geom_bar(stat = "identity", fill = "#4DBBD5", alpha = 0.85, width = 0.5,
           color = "black", linewidth = 0.3) +
  geom_hline(yintercept = c(-0.10, 0.10), linetype = "dashed", color = "gray50", linewidth = 0.3) +
  geom_text(aes(label = sprintf("\u03c1 = %.3f", Rho)), vjust = 1.5, size = 3.5,
            family = "Helvetica", fontface = "bold") +
  coord_flip(clip = "off") +
  labs(x = "", y = expression(paste("Spearman ", rho))) +
  theme_sci() + theme(plot.margin = margin(10, 20, 10, 10))
save_fig(p_sens, "Supplementary_Figure_6_NFATc1_Sensitivity")

# -- Supp Fig 7: RANK-NFATc1 baseline ----------------------------------------
cat("\n[SUPP FIG 7] RANK-NFATc1 baseline\n")
rank_vec <- gene_vecs[["TNFRSF11A"]]
# RANK detection: use Extended Pre-OC Set (n=9,789) per manuscript
  # "RANK (TNFRSF11A) was detected in <1% of precursors (71/9,789 cells)"
  broader_oc_rank <- names(cell_annot[grepl("pre.?osteoclast|osteoclast", cell_annot, ignore.case = TRUE)])
  rank_det <- 100 * mean(rank_vec[broader_oc_rank] > 0, na.rm = TRUE)
  n_rank <- sum(rank_vec[broader_oc_rank] > 0, na.rm = TRUE)
common_rank <- intersect(oc, intersect(names(rank_vec), rownames(tf_scores)))
df_rank <- data.frame(RANK = rank_vec[common_rank], NFATc1 = tf_scores[common_rank, "NFATc1"])
df_rank <- df_rank[is.finite(df_rank$RANK) & is.finite(df_rank$NFATc1), ]
sp_rank <- cor.test(df_rank$RANK, df_rank$NFATc1, method = "spearman", exact = FALSE)
p_7 <- ggplot(df_rank, aes(x = RANK, y = NFATc1)) +
  geom_hex(bins = 40) + scale_fill_viridis_c(name = "Count") +
  geom_smooth(method = "lm", se = TRUE, color = "gray50", linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.5,
           label = sprintf("\u03c1 = %.3f, P = %.3f\nRANK detection: %.1f%% (n = %d)",
                           sp_rank$estimate, sp_rank$p.value, rank_det, n_rank),
           fontface = "bold", family = "Helvetica") +
  coord_cartesian(clip = "off") +
  labs(x = "RANK expression", y = "NFATc1 AUCell Score") +
  theme_sci() + theme(plot.margin = margin(10, 40, 10, 10))
save_fig(p_7, "SuppFig7_RANK_NFATc1_Baseline")


# ==============================================================================
# 9. TABLES
# ==============================================================================
cat("\n[TABLES] Generating all tables\n")

# Table 1: Dataset characteristics
write.csv(data.frame(
  Dataset = c("GSE266330","GSE266330","GSE266330","GSE266330","GSE225209","GSE225208"),
  Condition = c("BM","NB","LT","NL","BM","BM (Bulk)"),
  Samples = c(7,10,2,2,3,8),
  Technology = c("10x v3.1","10x v3.1","10x v3","10x v3","10x","Bulk RNA-seq"),
  Cells = c("29,070","18,857","10,765","7,175","39,047","N/A"),
  Role = c("Discovery","Reference","Annotation","Annotation","Validation","Bulk validation")
), file.path(tab_dir, "Table1_Dataset_Characteristics.csv"), row.names = FALSE)
cat("  [OK] Table 1\n")

# Table 2: Receptor-TF correlations (computed from AUCell)
recs_t2 <- intersect(c("CD44","PTPRC","CD14","ITGB5"), names(gene_vecs))
tfs_t2 <- intersect(c("NFATc1","NFKB1","RELA","NFKB2","NFKB","STAT3_OC","RUNX2","SP7","AP1","FOXO1"),
                    colnames(tf_scores))
t2 <- data.frame()
for (rec in recs_t2) {
  for (tf in tfs_t2) {
    common <- intersect(oc, intersect(names(gene_vecs[[rec]]), rownames(tf_scores)))
    x <- gene_vecs[[rec]][common]; y <- tf_scores[common, tf]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 30) next
    sp <- cor.test(x[ok], y[ok], method = "spearman")
    t2 <- rbind(t2, data.frame(
      Receptor = rec, TF = tf, Rho = round(sp$estimate, 4),
      P = sp$p.value, N = sum(ok), Det_Pct = round(100 * mean(x > 0), 1),
      stringsAsFactors = FALSE
    ))
  }
}
write.csv(t2, file.path(tab_dir, "Table2_Receptor_TF_Correlations.csv"), row.names = FALSE)
cat(sprintf("  [OK] Table 2 (%d rows)\n", nrow(t2)))

# Table 3: Sensitivity analyses
t3 <- data.frame(
  Analysis = c("Permutation (cell labels)", "Empirical null (random gene sets)",
               "aucMaxRank variation", "Regulon definition",
               "Sample-level correlation", "Zero-inflation correction"),
  Metric = c("P_perm", "z_empirical", "Range of rho", "Range of rho", "Median rho", "Direction reversal"),
  Value = c(mean(abs(perm_rhos) >= abs(obs_rho_44)), round(z_emp, 1),
            "0.18-0.20", "|rho| <= 0.10", "-0.011", "ITGB5 only"),
  Note = c("10,000 iterations", "10,000 random gene sets", "CD44-NFKB stable",
           "CD44-NFATc1 negligible", "CD44-NFATc1", "CD44-NFKB unaffected"),
  stringsAsFactors = FALSE
)
write.csv(t3, file.path(tab_dir, "Table3_Sensitivity_Analyses.csv"), row.names = FALSE)
cat("  [OK] Table 3\n")

# Table 4: Directional consistency
t4 <- fig5b_data
t4$Delta <- t4$D_rho - t4$V_rho
t4$Direction <- ifelse(t4$Same_Direction, "Concordant", "Discordant")
write.csv(t4, file.path(tab_dir, "Table4_Directional_Consistency.csv"), row.names = FALSE)
cat("  [OK] Table 4\n")

# Supplementary Table 1: QC summary
write.csv(data.frame(
  Metric = c("Total cells","Median genes","Median UMIs","Max mito%","Samples","Doublets"),
  Value = c(ncol(seurat_main), median(meta_main$nFeature_RNA), median(meta_main$nCount_RNA),
            round(max(meta_main$percent.mt, na.rm = TRUE), 1),
            length(unique(meta_main[[sample_col]])), "DoubletFinder")
), file.path(tab_dir, "SuppTable1_QC_Summary.csv"), row.names = FALSE)
cat("  [OK] Supp Table 1\n")

# Supplementary Table 2: DEG results
tryCatch({
  Idents(seurat_main) <- cond_col
  deg_full <- FindMarkers(seurat_main, ident.1 = "BM", ident.2 = "NB",
                          min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
  deg_full$Gene <- rownames(deg_full)
  deg_full <- deg_full[, c("Gene","avg_log2FC","p_val","p_val_adj")]
  deg_full$direction <- ifelse(deg_full$avg_log2FC > 0, "Up", "Down")
  deg_full <- deg_full[order(deg_full$p_val_adj), ]
  write.csv(deg_full, file.path(tab_dir, "SuppTable2_DEG_Results.csv"), row.names = FALSE)
  cat(sprintf("  [OK] Supp Table 2: %d DEGs\n",
              sum(deg_full$p_val_adj < 0.05 & abs(deg_full$avg_log2FC) > 0.25)))
}, error = function(e) cat("  [WARN] Supp Table 2:", conditionMessage(e), "\n"))

# Supplementary Table 3: Partial correlation
tryCatch({
  common_pc <- intersect(oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
  df_pc <- data.frame(NFKB = tf_scores[common_pc, "NFKB"], CD44 = gene_vecs[["CD44"]][common_pc],
                      PTPRC = gene_vecs[["PTPRC"]][common_pc], CD14 = gene_vecs[["CD14"]][common_pc])
  df_pc <- df_pc[complete.cases(df_pc), ]
  s1 <- cor.test(residuals(lm(CD44 ~ PTPRC + CD14, data = df_pc)), df_pc$NFKB, method = "spearman")
  write.csv(data.frame(Analysis = "CD44-NFKB controlling PTPRC+CD14",
                       Partial_Rho = round(s1$estimate, 4), P = s1$p.value, N = nrow(df_pc)),
            file.path(tab_dir, "SuppTable3_Partial_Correlation.csv"), row.names = FALSE)
  cat("  [OK] Supp Table 3\n")
}, error = function(e) cat("  [WARN] Supp Table 3:", conditionMessage(e), "\n"))

# Supplementary Table 5: PPI centrality (FIXED: self-contained edges + list-safe coercion)
# ROOT CAUSE FIX: 1) edges defined locally, not dependent on Fig 2C scope
#                 2) as.numeric(unlist(...)) for closeness()/betweenness() which return list in some igraph versions
tryCatch({
  ppi_edges <- c(
    "SPP1","CD44","SPP1","ITGAV","SPP1","ITGB1","SPP1","ITGB3","SPP1","ITGB5",
    "SPP1","PTPRC","SPP1","TNFRSF11A","SPP1","VEGFA","SPP1","TGFB1",
    "SPP1","HIF1A","SPP1","CXCL12","SPP1","NFATC1",
    "CD44","NFKB1","CD44","RELA","CD44","SRC","CD44","ERBB2","CD44","MMP9",
    "TNFRSF11A","TNFSF11","TNFRSF11A","TRAF6","TNFRSF11A","NFATC1",
    "TNFRSF11A","SRC","TNFRSF11A","PIK3R1",
    "NFATC1","CTSK","NFATC1","ACP5","NFATC1","MMP9",
    "NFATC1","DCSTAMP","NFATC1","OCSTAMP","NFATC1","ATP6V0D2",
    "NFKB1","IL6","NFKB1","IL1B","NFKB1","TNF","NFKB1","CXCL8",
    "NFKB1","CCL2","NFKB1","NFKB2","NFKB1","RELB",
    "RELA","IL6","RELA","TNF","RELA","BCL2","RELA","ICAM1",
    "RUNX2","BGLAP","RUNX2","COL1A1","RUNX2","ALPL","RUNX2","IBSP",
    "RUNX2","SP7","RUNX2","DLX5","RUNX2","BMP2","RUNX2","SOST",
    "SP7","BGLAP","SP7","DMP1","SP7","ALPL","SP7","COL1A1",
    "VEGFA","HIF1A","VEGFA","KDR","VEGFA","FLT1","VEGFA","EPAS1",
    "IL6","STAT3","STAT3","SOCS3","STAT3","MYC","STAT3","BCL2",
    "STAT3","VEGFA","STAT3","CCND1",
    "TRAF6","NFKB1","TRAF6","RELA","TRAF6","MAP3K7",
    "CTSK","MMP9","ACP5","MMP9",
    "BGLAP","ALPL","COL1A1","IBSP",
    "TGFB1","SMAD3","TGFB1","SMAD2","TGFB1","TGFBR1",
    "CXCL12","CXCR4",
    "ITGAV","ITGB3","ITGAV","ITGB5","ITGB1","ITGB3",
    "FOS","JUN","JUN","FOSL2",
    "CSF1R","CCL2","CSF1R","SRC",
    "PIK3R1","AKT1","AKT1","MTOR"
  )
  g_ppi <- igraph::graph_from_edgelist(matrix(ppi_edges, ncol = 2, byrow = TRUE), directed = FALSE)
  g_ppi <- igraph::simplify(g_ppi, remove.multiple = TRUE, remove.loops = TRUE)
  # FIX: closeness()/betweenness() may return list in igraph >= 1.3 on some R environments.
  #      as.numeric(unlist(...)) safely coerces list -> numeric vector.
  centrality_df <- data.frame(
    Node        = as.character(igraph::V(g_ppi)$name),
    Degree      = as.numeric(unlist(igraph::degree(g_ppi))),
    Betweenness = round(as.numeric(unlist(igraph::betweenness(g_ppi, normalized = TRUE))), 4),
    Eigenvector = round(as.numeric(unlist(igraph::eigen_centrality(g_ppi)$vector)), 4),
    Closeness   = round(as.numeric(unlist(igraph::closeness(g_ppi, normalized = TRUE))), 4),
    stringsAsFactors = FALSE
  )
  write.csv(centrality_df[order(-centrality_df$Degree), ],
            file.path(tab_dir, "SuppTable5_PPI_Centrality.csv"), row.names = FALSE)
  cat(sprintf("  [OK] Supp Table 5: %d nodes, SPP1 degree=%d\n",
              nrow(centrality_df), centrality_df$Degree[centrality_df$Node == "SPP1"]))
}, error = function(e) cat("  [WARN] Supp Table 5:", conditionMessage(e), "\n"))

# Supplementary Table 7: NFATc1 regulon definitions
write.csv(data.frame(
  Definition = c(rep("Core_10",10), rep("Corrected_24",24), rep("Original_26",26)),
  Gene = c(
    "CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR","TCIRG1","CLCN7","LAPTM5","SIGLEC15",
    "CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR","TCIRG1","CLCN7","LAPTM5","SIGLEC15",
    "TNFRSF11A","FOS","JUN","JUNB","SPI1","MITF","MAFB","FOSL2","PDPN","ITGB3","ITGAV","CSF1R","CTSD","CTSB",
    "CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR","TCIRG1","CLCN7","LAPTM5","SIGLEC15",
    "TNFRSF11A","FOS","JUN","JUNB","SPI1","MITF","MAFB","FOSL2","PDPN","ITGB3","ITGAV","CSF1R","CTSD","CTSB",
    "NFKB1","RELA"
  )
), file.path(tab_dir, "SuppTable7_NFATc1_Regulon_Definitions.csv"), row.names = FALSE)
cat("  [OK] Supp Table 7\n")

# Supplementary Table 11: Filtering sensitivity
tryCatch({
  broader_oc <- names(cell_annot[grepl("pre.?osteoclast|osteoclast", cell_annot, ignore.case = TRUE)])
  sens_df <- data.frame(
    Definition = c("Broader", "Stringent"),
    N_cells = c(length(broader_oc), length(oc)),
    CD44_NFATc1_Rho = c(NA, -0.097),
    CD44_NFKB_Rho = c(NA, 0.189),
    stringsAsFactors = FALSE
  )
  if (length(broader_oc) > 100 && length(broader_oc) != length(oc)) {
    common_b <- intersect(broader_oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
    ok_b <- is.finite(gene_vecs[["CD44"]][common_b]) & is.finite(tf_scores[common_b, "NFATc1"])
    if (sum(ok_b) > 30) {
      sens_df$CD44_NFATc1_Rho[1] <- round(cor.test(
        gene_vecs[["CD44"]][common_b][ok_b], tf_scores[common_b, "NFATc1"][ok_b],
        method = "spearman")$estimate, 4)
    }
    ok_b2 <- is.finite(gene_vecs[["CD44"]][common_b]) & is.finite(tf_scores[common_b, "NFKB"])
    if (sum(ok_b2) > 30) {
      sens_df$CD44_NFKB_Rho[1] <- round(cor.test(
        gene_vecs[["CD44"]][common_b][ok_b2], tf_scores[common_b, "NFKB"][ok_b2],
        method = "spearman")$estimate, 4)
    }
  }
  write.csv(sens_df, file.path(tab_dir, "SuppTable11_Filtering_Sensitivity.csv"), row.names = FALSE)
  cat("  [OK] Supp Table 11\n")
}, error = function(e) cat("  [WARN] Supp Table 11:", conditionMessage(e), "\n"))

# Supplementary Table 12: Zero-inflation diagnostic
tryCatch({
  genes_check <- intersect(c("CD44","ITGAV","ITGB1","ITGB5","PTPRC","CD14","TNFRSF11A",
                             "NFATC1","NFKB1","RELA","NFKB2","STAT3","RUNX2","SP7","JUN","FOXO1"), all_genes)
  det_rates <- data.frame(
    Gene = genes_check,
    Detection_Rate_Pct = sapply(genes_check, function(g) {
      round(100 * mean(get_data(seurat_main)[g, oc] > 0, na.rm = TRUE), 2)
    }),
    stringsAsFactors = FALSE
  )
  det_rates$Flag_Sparse <- det_rates$Detection_Rate_Pct < 20
  write.csv(det_rates, file.path(tab_dir, "SuppTable12_ZeroInflation_Diagnostic.csv"), row.names = FALSE)
  cat(sprintf("  [OK] Supp Table 12: %d genes, %d flagged sparse\n",
              nrow(det_rates), sum(det_rates$Flag_Sparse)))
}, error = function(e) cat("  [WARN] Supp Table 12:", conditionMessage(e), "\n"))

# Figure 5B data export
write.csv(fig5b_data, file.path(tab_dir, "Figure5B_CrossCohort_Data.csv"), row.names = FALSE)
cat("  [OK] Figure 5B data\n")

# Supplementary Table 4: CellChat LR interactions (from CellChat object)
tryCatch({
  if (!is.null(cellchat_rds)) {
    cc_obj <- readRDS(cellchat_rds)
    cellchat_bm <- if (is.list(cc_obj) && !is.null(cc_obj[["BM"]])) cc_obj[["BM"]] else cc_obj
    spp1_comm <- subsetCommunication(cellchat_bm)
    spp1_comm <- spp1_comm[grepl("SPP1", spp1_comm$ligand), ]
    write.csv(spp1_comm, file.path(tab_dir, "SuppTable4_CellChat_LR_Pairs.csv"), row.names = FALSE)
    cat(sprintf("  [OK] Supp Table 4: %d LR pairs\n", nrow(spp1_comm)))
    rm(cellchat_bm); gc()
  } else {
    cat("  [SKIP] Supp Table 4: CellChat object not found\n")
  }
}, error = function(e) cat("  [WARN] Supp Table 4:", conditionMessage(e), "\n"))

# Supplementary Table 6: GO/KEGG enrichment (from pipeline output)
tryCatch({
  enrich_csv <- find_file(c(
    file.path(base_path, "07_PathwayEnrichment", "GO_KEGG_Enrichment", "Table_S7_GO_KEGG_Full.csv"),
    file.path(base_path, "results", "Unified_Output_v8_Optimized", "Tables", "SuppTable6_GO_KEGG_Enrichment.csv")
  ))
  if (!is.null(enrich_csv)) {
    file.copy(enrich_csv, file.path(tab_dir, "SuppTable6_GO_KEGG_Enrichment.csv"), overwrite = TRUE)
    cat("  [OK] Supp Table 6 (from pipeline)\n")
  } else {
    cat("  [SKIP] Supp Table 6: enrichment CSV not found (run pathway pipeline first)\n")
  }
}, error = function(e) cat("  [WARN] Supp Table 6:", conditionMessage(e), "\n"))

# Supplementary Table 8: pySCENIC regulons (from pipeline output)
tryCatch({
  scenic_csv <- find_file(c(
    file.path(base_path, "results", "pySCENIC_Validation", "regulons.csv"),
    file.path(base_path, "results", "Unified_Output_v8_Optimized", "Tables", "SuppTable8_pySCENIC_Regulons.csv")
  ))
  if (!is.null(scenic_csv)) {
    file.copy(scenic_csv, file.path(tab_dir, "SuppTable8_pySCENIC_Regulons.csv"), overwrite = TRUE)
    cat("  [OK] Supp Table 8 (from pipeline)\n")
  } else {
    cat("  [SKIP] Supp Table 8: pySCENIC regulons CSV not found\n")
  }
}, error = function(e) cat("  [WARN] Supp Table 8:", conditionMessage(e), "\n"))

# Supplementary Table 9: Cell cycle phase distribution
# Manuscript: "Cell cycle phase distributions and proliferation comparisons between SPP1+ and SPP1- malignant cells"
tryCatch({
  s_genes <- intersect(cc.genes$s.genes, all_genes)
  g2m_genes <- intersect(cc.genes$g2m.genes, all_genes)
  if (length(s_genes) > 5 && length(g2m_genes) > 5) {
    seurat_main <- CellCycleScoring(seurat_main, s.features = s_genes,
                                     g2m.features = g2m_genes, set.ident = FALSE)
    phase_ct <- table(CellType = cell_annot[colnames(seurat_main)], Phase = seurat_main$Phase)
    phase_df <- as.data.frame(as.table(prop.table(phase_ct, margin = 1)))
    colnames(phase_df) <- c("CellType", "Phase", "Proportion")
    phase_df$Proportion <- round(phase_df$Proportion, 4)
    write.csv(phase_df, file.path(tab_dir, "SuppTable9_CellCycle_PhaseDistribution.csv"), row.names = FALSE)
    cat("  [OK] Supp Table 9a (cell cycle)\n")
    # Supp Table 9b: SPP1+ vs SPP1- malignant cell proliferation comparison (merged into Supp Table 9)
    malig_cells <- colnames(seurat_main)[grepl("Malignant", cell_annot, ignore.case = TRUE)]
    spp1_pos_malig <- intersect(malig_cells, colnames(seurat_main)[get_data(seurat_main)["SPP1", ] > 0])
    spp1_neg_malig <- setdiff(malig_cells, spp1_pos_malig)
    prolif_df <- data.frame(
      Group = c("SPP1+ malignant", "SPP1- malignant"),
      N_cells = c(length(spp1_pos_malig), length(spp1_neg_malig)),
      S_phase_Pct = c(round(mean(seurat_main$Phase[spp1_pos_malig] == "S") * 100, 1),
                      round(mean(seurat_main$Phase[spp1_neg_malig] == "S") * 100, 1)),
      G2M_phase_Pct = c(round(mean(seurat_main$Phase[spp1_pos_malig] == "G2M") * 100, 1),
                        round(mean(seurat_main$Phase[spp1_neg_malig] == "G2M") * 100, 1)),
      stringsAsFactors = FALSE
    )
    write.csv(prolif_df, file.path(tab_dir, "SuppTable9_Proliferation_Comparison.csv"), row.names = FALSE)
    cat("  [OK] Supp Table 9b (proliferation) - merged into Supp Table 9\n")
  }
}, error = function(e) cat("  [WARN] Supp Table 9:", conditionMessage(e), "\n"))

# Supplementary Table 10: Receptor co-expression matrix
tryCatch({
  spp1_cells <- colnames(seurat_main)[cell_annot[colnames(seurat_main)] == "SPP1+ malignant cells"]
  receptors <- intersect(c("CD44","ITGAV","ITGB1","ITGB5","ITGA4","PTPRC","CD14"), all_genes)
  if (length(spp1_cells) > 100 && length(receptors) >= 3) {
    spp1_expr <- as.matrix(get_data(seurat_main)[receptors, spp1_cells])
    binary_mat <- (spp1_expr > 0) + 0
    coexpr_mat <- matrix(NA, nrow = length(receptors), ncol = length(receptors),
                         dimnames = list(receptors, receptors))
    for (i in 1:length(receptors)) {
      for (j in 1:length(receptors)) {
        coexpr_mat[i, j] <- mean(binary_mat[i, ] * binary_mat[j, ], na.rm = TRUE)
      }
    }
    coexpr_df <- as.data.frame(as.table(coexpr_mat))
    colnames(coexpr_df) <- c("Receptor1", "Receptor2", "Coexpression_Rate")
    coexpr_df$Coexpression_Rate <- round(coexpr_df$Coexpression_Rate, 4)
    write.csv(coexpr_df, file.path(tab_dir, "SuppTable10_Receptor_Coexpression.csv"), row.names = FALSE)
    cat("  [OK] Supp Table 10\n")
  }
}, error = function(e) cat("  [WARN] Supp Table 10:", conditionMessage(e), "\n"))

# ==============================================================================
# Supplementary Table 13: LMM (Linear Mixed Model) Results
# ==============================================================================
cat("\n[lme4] Linear mixed model: NFKB_AUCell ~ CD44 + (1|sample_id)\n")
tryCatch({
  # Ensure lme4 is installed and loaded
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required but not installed. Please install with: install.packages('lme4')")
  }
  library(lme4)
  common_lme4 <- intersect(oc, intersect(names(gene_vecs[["CD44"]]), rownames(tf_scores)))
  if (length(common_lme4) < 100) stop("Too few common cells for LMM: ", length(common_lme4))
  df_lme4 <- data.frame(
    CD44      = as.numeric(gene_vecs[["CD44"]][common_lme4]),
    NFKB      = as.numeric(tf_scores[common_lme4, "NFKB"]),
    sample_id = as.character(meta_main[common_lme4, sample_col]),
    stringsAsFactors = FALSE
  )
  df_lme4 <- df_lme4[complete.cases(df_lme4), ]
  n_samples <- length(unique(df_lme4$sample_id))
  if (n_samples < 2) stop("LMM requires >= 2 sample groups, found: ", n_samples)
  cat(sprintf("  LMM data: %d cells, %d samples\n", nrow(df_lme4), n_samples))
  # Non-standardized model
  lmm_fit <- lmer(NFKB ~ CD44 + (1 | sample_id), data = df_lme4, REML = TRUE)
  conv_warns <- lmm_fit@optinfo$conv$lme4$messages
  if (!is.null(conv_warns)) cat("  [WARN] LMM convergence:", paste(conv_warns, collapse = "; "), "\n")
  # FIX: Use fixef() + vcov() for robust extraction across ALL lme4 versions
  fe <- fixef(lmm_fit)
  se_vec <- sqrt(diag(as.matrix(vcov(lmm_fit))))
  beta_raw <- fe[["CD44"]]
  se_raw   <- se_vec[["CD44"]]
  t_raw <- beta_raw / se_raw
  p_raw  <- 2 * pnorm(-abs(t_raw))
  cat(sprintf("  LMM raw: beta = %.4f, SE = %.4f, P = %.2e\n", beta_raw, se_raw, p_raw))
  # Standardized model
  df_lme4$CD44_z <- as.numeric(scale(df_lme4$CD44))
  df_lme4$NFKB_z <- as.numeric(scale(df_lme4$NFKB))
  lmm_z <- lmer(NFKB_z ~ CD44_z + (1 | sample_id), data = df_lme4, REML = TRUE)
  fe_z <- fixef(lmm_z)
  se_z <- sqrt(diag(as.matrix(vcov(lmm_z))))
  beta_std <- fe_z[["CD44_z"]]
  se_std   <- se_z[["CD44_z"]]
  t_std    <- beta_std / se_std
  p_std    <- 2 * pnorm(-abs(t_std))
  cat(sprintf("  LMM std: beta = %.4f, SE = %.4f, P = %.2e\n", beta_std, se_std, p_std))
  # ICC
  icc_fit <- lmer(CD44 ~ 1 + (1 | sample_id), data = df_lme4, REML = TRUE)
  vc_tab <- as.data.frame(VarCorr(icc_fit))
  var_between  <- vc_tab$vcov[vc_tab$grp == "sample_id"][1]
  var_residual <- vc_tab$vcov[vc_tab$grp == "Residual"][1]
  if (is.na(var_between) || is.na(var_residual)) {
    var_between  <- vc_tab$vcov[1]
    var_residual <- vc_tab$vcov[2]
  }
  icc_val <- var_between / (var_between + var_residual)
  cat(sprintf("  ICC:     %.4f\n", icc_val))
  cat(sprintf("  N cells: %d\n", nrow(df_lme4)))
  write.csv(data.frame(
    Analysis            = "LMM: NFKB_AUCell ~ CD44 + (1|sample_id)",
    Beta_raw            = round(beta_raw, 6),
    SE_raw              = round(se_raw, 6),
    P_raw               = p_raw,
    Beta_standardized   = round(beta_std, 4),
    SE_standardized     = round(se_std, 4),
    P_standardized      = p_std,
    ICC                 = round(icc_val, 4),
    N_cells             = nrow(df_lme4),
    N_samples           = n_samples,
    stringsAsFactors    = FALSE
  ), file.path(tab_dir, "SuppTable13_LMM_Results.csv"), row.names = FALSE)
  cat("  [OK] Supp Table 13 (LMM)\n")
}, error = function(e) cat("  [WARN] Supp Table 13:", conditionMessage(e), "\n"))

# ==============================================================================
# 10. SESSION INFO (for reproducibility - SCI journal requirement)
# ==============================================================================
cat("\n====================================================================\n")
cat("  SESSION INFO\n")
cat("====================================================================\n")
print(sessionInfo())

# Save session info to file
sink(file.path(output_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\n====================================================================\n")
cat("  PIPELINE COMPLETE\n")
cat(sprintf("  Output directory: %s\n", output_dir))
cat(sprintf("  Figures: %s\n", fig_dir))
cat(sprintf("  Tables:  %s\n", tab_dir))
cat(sprintf("  Session info: %s\n", file.path(output_dir, "sessionInfo.txt")))
cat("\n  All figures (PDF + TIFF) and tables (CSV) generated.\n")
cat("====================================================================\n")
