#!/usr/bin/env Rscript
# ==============================================================================
# Archival exploratory code: GSE225209 broad osteoclast-lineage AUCell analysis
# Source: user-supplied historical workbook, worksheet "Sheet15", exact blocks
# lines 21-141, 253-274 and 515-574. Unrelated discovery/CPTAC/bootstrap modules
# were omitted. The broad rule includes mature osteoclasts and pre-osteoclasts;
# its alternative 24-gene NFATc1 and 29-gene NFKB sets differ from the main analysis.
# Therefore this is NOT a same-parameter replication of the strict-pre-OC analysis.
# Only the broken opening quote in base_path was repaired. Not newly executed.
# ==============================================================================
# ==============================================================================
# 0. 环境设置
# ==============================================================================
set.seed(2024)
options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

base_path <- "/home/y7000/R analysis"
output_dir <- file.path(base_path, "results", "Validation_Enhancement")
fig_dir <- file.path(output_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
# --- 包加载 ---
cat("[0] Loading packages...\n")
for (pkg in c("Seurat","dplyr","ggplot2","patchwork","ggrepel","Matrix","scales")) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, quiet = TRUE); library(pkg, character.only = TRUE)
  }
}
if (!require("AUCell", quietly = TRUE)) {
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("AUCell", update = FALSE, ask = FALSE); library(AUCell)
}
cat("  Packages loaded.\n")
# --- 图形设置 ---
theme_sci <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(plot.title = element_text(size=12, face="bold", hjust=0.5),
          plot.subtitle = element_text(size=9, hjust=0.5, color="gray30"),
          axis.title = element_text(size=11, face="bold"),
          axis.text = element_text(size=9, color="black"),
          panel.border = element_rect(fill=NA, color="black", linewidth=0.5))
}
COL <- c(BM="#E64B35", NB="#4DBBD5", NFKB="#00A087", NFATc1="#3B9AB2",
         CD44="#2C3E50", ITGB5="#4DBBD5", Significant="#E64B35", NS="gray70")
save_fig <- function(p, fn, w=8.5, h=6.5) {
  ggsave(file.path(fig_dir,paste0(fn,".pdf")), p, width=w, height=h,
         dpi=600, device=cairo_pdf, bg="white")
  ggsave(file.path(fig_dir,paste0(fn,".tiff")), p, width=w, height=h,
         dpi=300, device="tiff", bg="white", compression="lzw")
  cat("  [OK]", fn, "\n")
}
# ==============================================================================
# 0b. 从磁盘加载数据 (只加载需要的, 不重复加载)
# ==============================================================================
cat("\n[0b] Loading data from disk...\n")
# ★ 只加载一个主Seurat对象 (不加载3份)
seurat_main <- NULL
seurat_val <- NULL
# 优先加载带scores的版本 (Part 5输出, 包含gene set scores)
paths_main <- c(
  file.path(base_path, "07_PathwayEnrichment", "seurat_main_with_scores_v2.rds"),
  file.path(base_path, "05_CellAnnotation_Optimized", "seurat_annotated_optimized.rds")
)
for (fp in paths_main) {
  if (file.exists(fp)) {
    seurat_main <- readRDS(fp)
    cat(sprintf("  [OK] seurat_main: %s (%.0f MB)\n", basename(fp),
                file.info(fp)$size / 1e6))
    break
  }
}
paths_val <- c(
  file.path(base_path, "07_PathwayEnrichment", "seurat_val_with_scores_v2.rds"),
  file.path(base_path, "03_ProcessedData_Validation", "seurat_GSE225209_annotated.rds")
)
for (fp in paths_val) {
  if (file.exists(fp)) {
    seurat_val <- readRDS(fp)
    cat(sprintf("  [OK] seurat_val: %s (%.0f MB)\n", basename(fp),
                file.info(fp)$size / 1e6))
    break
  }
}
gc()
cat(sprintf("  Memory after loading: %.1f GB\n",
            memory.size()[2] / 1024))  # Windows; Linux用下面的
tryCatch(cat(sprintf("  Memory: %.1f GB\n",
                     as.numeric(system("ps -o rss= -p $$", intern=TRUE)) / 1e6)),
         error = function(e) NULL)
# 提取辅助函数 (SPARSE, 不转dense)
get_sparse_expr <- function(obj, genes) {
  # 只提取指定基因的sparse表达, 不转dense
  available <- intersect(genes, rownames(obj))
  if (length(available) == 0) return(NULL)
  tryCatch({
    mat <- GetAssayData(obj, assay = "SCT", layer = "data")
  }, error = function(e) {
    mat <<- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"),
                     error = function(e2) LayerData(obj, assay = "RNA", layer = "data"))
  })
  mat[available, , drop = FALSE]  # 返回sparse子矩阵
}
# 提取单基因表达向量 (最省内存, 保留细胞名)
get_gene_vec <- function(obj, gene) {
  v <- tryCatch({
    fd <- FetchData(obj, vars = gene, layer = "data")
    setNames(as.numeric(fd[, 1]), rownames(fd))
  }, error = function(e) tryCatch({
    fd <- FetchData(obj, vars = gene)
    setNames(as.numeric(fd[, 1]), rownames(fd))
  }, error = function(e2) {
    setNames(rep(NA_real_, ncol(obj)), colnames(obj))
  }))
  v
}
get_annot <- function(obj) {
  meta <- obj@meta.data
  for (col in c("cell_type_simplified","cell_type_final","cell_type","CellType","celltype")) {
    if (col %in% colnames(meta)) {
      a <- as.character(meta[[col]]); names(a) <- colnames(obj); return(a)
    }
  }
  NULL
}
has_main <- !is.null(seurat_main)
has_val <- !is.null(seurat_val)
cat(sprintf("\n  seurat_main: %s (%d cells)\n",
            ifelse(has_main, "OK", "NOT LOADED"),
            ifelse(has_main, ncol(seurat_main), 0)))
cat(sprintf("  seurat_val:  %s (%d cells)\n",
            ifelse(has_val, "OK", "NOT LOADED"),
            ifelse(has_val, ncol(seurat_val), 0)))

# Historical regulon definitions used for this exploratory comparison.
    tf_regulons <- list(
      NFATc1 = c("CTSK","ACP5","DCSTAMP","OCSTAMP","ATP6V0D2","CALCR",
                 "MMP9","ITGB3","SLC7A8","TCIRG1","CLCN7","OSCAR",
                 "SIGLEC15","CA2","ANXA2","PPARG","TNFSF11",
                 "TNFRSF11A","FOS","JUN","JUNB","SPI1","MITF","MAFB"),
      NFKB = c("TNFAIP3","NFKBIA","IL6","IL1B","CXCL8","CCL2",
               "PTGS2","BCL2","BCL2L1","TNF","ICAM1","VCAM1",
               "RELB","NFKB2","TRAF1","CIITA","IRF1","IFNG",
               "CSF2","LIF","CCL5","CXCL10","IL10","CD83",
               "BIRC3","BCL2A1","CFLAR","TRAF2"),
      AP1 = c("CTSK","ACP5","MMP9","MMP13","IL6","IL1B",
              "TNF","CCL2","IL10","TGFB1","FOSL2","JUND",
              "ATF3","BATF","CEBPB","EGR1","NR4A1","FOSB",
              "IER2","IER3","DUSP1","DUSP2","KLF6","KLF4"),
      STAT3_OC = c("MMP9","MMP13","TNFSF11","IL6","IL11","OSM",
                   "SOCS3","BCL2","BCL2L1","MYC","CCND1","PIM1",
                   "BCL3","MCL1","IRF1","ICAM1","HIF1A","VEGFA",
                   "CDKN1A","CDKN1B","CCL2","CCL5"),
      RUNX2 = c("BGLAP","COL1A1","ALPL","IBSP","SPARC","DMP1","MEPE",
                "PHEX","FGF23","SOX9","VEGFA","MMP13","MGP","BMP2",
                "BMP4","SOST","TNFSF11","SP7","DLX5","DLX3",
                "ATF4","SATB2","TCF7L2","LEF1"),

# Historical broad-lineage validation block.
# ==============================================================================
# 8. 验证队列AUCell (需seurat_val)
# ==============================================================================
cat("\n================================================================================\n")
cat(" [8] Validation Cohort AUCell\n")
cat("================================================================================\n")
if (has_val && !is.null(seurat_val)) {
  annot_val <- get_annot(seurat_val)
  if (!is.null(annot_val)) {
    oc_val <- names(annot_val[grepl("pre.?osteoclast|osteoclast",
                                    annot_val, ignore.case=TRUE)])
    cat(sprintf("  Validation PreOsteoclast: %d cells\n", length(oc_val)))
    
    if (length(oc_val) >= 30 && exists("tf_regulons")) {
      # sparse counts
      evc <- tryCatch(
        GetAssayData(seurat_val, assay="RNA", layer="counts"),
        error = function(e) tryCatch(
          LayerData(seurat_val, assay="RNA", layer="counts"),
          error = function(e2) NULL))
      
      if (!is.null(evc)) {
        # 过滤regulon
        tv <- lapply(tf_regulons, function(g) intersect(g, rownames(evc)))
        tv <- tv[sapply(tv, length) >= 3]
        
        rkv <- AUCell_buildRankings(evc, plotStats=FALSE, verbose=FALSE)
        aucv <- AUCell_calcAUC(tv, rkv, aucMaxRank=ceiling(nrow(evc)*0.05))
        tf_scores_val <- t(getAUC(aucv))
        rm(rkv, evc); gc()
        
        # 受体-TF相关
        recs_v <- intersect(c("CD44","ITGAV","ITGB1","ITGB3","ITGB5","ITGA4"),
                            rownames(seurat_val))
        val_cor <- data.frame()
        cat("\n  Validation Receptor-TF:\n")
        # ★ 安全交集
        oc_val_safe <- intersect(oc_val, rownames(tf_scores_val))
        cat(sprintf("  Matched validation cells: %d / %d\n",
                    length(oc_val_safe), length(oc_val)))
        for (rec in recs_v) {
          r_e <- get_gene_vec(seurat_val, rec)
          rec_oc <- intersect(oc_val_safe, names(r_e))
          if (sum(r_e[rec_oc]>0, na.rm=TRUE) < 10) next
          for (tf in intersect(c("NFATc1","NFKB","AP1","STAT3_OC"),
                               colnames(tf_scores_val))) {
            ok <- is.finite(r_e[rec_oc]) & is.finite(tf_scores_val[rec_oc, tf])
            if (sum(ok) < 20) next
            sp <- cor.test(r_e[rec_oc][ok], tf_scores_val[rec_oc[ok], tf],
                           method="spearman")
            val_cor <- rbind(val_cor, data.frame(
              Receptor=rec, TF=tf, Rho=round(sp$estimate,4), P=sp$p.value,
              stringsAsFactors=FALSE))
            cat(sprintf("    %s × %s: rho=%.4f P=%.2e\n",
                        rec, tf, sp$estimate, sp$p.value))
          }
        }
        write.csv(val_cor, file.path(output_dir,"Receptor_TF_Validation.csv"),
                  row.names=FALSE)
        

cat("\n--- Full R session info ---\n")
print(sessionInfo())
