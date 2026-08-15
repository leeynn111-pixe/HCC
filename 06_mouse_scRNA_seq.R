# 06_mouse_scRNA_seq.R
# Mouse HCC single-cell RNA-seq analysis
# Seurat v4 + Harmony workflow
#
# Study design:
#   LP_01, LP_02, LP_03
#   IPA_LP_01, IPA_LP_02, IPA_LP_03
#
# Main modules:
#   01_QC_filtering
#   02_Harmony_integration_clustering_UMAP_PC30_resolution0.5
#   03_cell_annotation
#   04_TAM_analysis
#   05_CD8T_analysis
#   06_pathway_analysis
#
# IMPORTANT:
# 1. This script is written for Seurat v4 syntax.
# 2. Edit sample_dirs below to point to the six Cell Ranger/DNBelab
#    filtered gene-barcode matrices.
# 3. Cell annotation is marker-guided. Review markers and manually edit
#    cluster_to_celltype after inspecting DotPlot/FeaturePlot.
# 4. Group-level biological comparisons should be performed at the SAMPLE
#    level whenever possible, rather than treating individual cells as
#    independent biological replicates.

# ============================================================
# 0. Packages
# ============================================================

cran_pkgs <- c(
  "dplyr", "ggplot2", "patchwork", "data.table",
  "future", "ggpubr", "pheatmap", "Matrix"
)

install_cran_if_missing <- function(pkgs) {
  installed <- rownames(installed.packages())
  miss <- setdiff(pkgs, installed)
  if (length(miss) > 0) install.packages(miss)
}
install_cran_if_missing(cran_pkgs)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c("clusterProfiler", "org.Mm.eg.db", "enrichplot")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

if (!requireNamespace("Seurat", quietly = TRUE)) {
  install.packages("Seurat")
}
if (!requireNamespace("harmony", quietly = TRUE)) {
  install.packages("harmony")
}

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(patchwork)
library(data.table)
library(future)
library(ggpubr)
library(pheatmap)
library(Matrix)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

set.seed(2026)
options(future.globals.maxSize = 20 * 1024^3)

outdir <- "mouse_scRNA_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 01_QC_filtering
# ============================================================

# ---- 01A. Sample information ----
# Replace paths with the actual filtered matrix directories.
sample_dirs <- c(
  LP_01     = "data/LP_01/filtered_feature_bc_matrix",
  LP_02     = "data/LP_02/filtered_feature_bc_matrix",
  LP_03     = "data/LP_03/filtered_feature_bc_matrix",
  IPA_LP_01 = "data/IPA_LP_01/filtered_feature_bc_matrix",
  IPA_LP_02 = "data/IPA_LP_02/filtered_feature_bc_matrix",
  IPA_LP_03 = "data/IPA_LP_03/filtered_feature_bc_matrix"
)

sample_group <- c(
  LP_01     = "LP",
  LP_02     = "LP",
  LP_03     = "LP",
  IPA_LP_01 = "IPA_LP",
  IPA_LP_02 = "IPA_LP",
  IPA_LP_03 = "IPA_LP"
)

# ---- 01B. QC thresholds ----
# Modify if your manuscript used different thresholds.
min_features <- 200
max_features <- 7500
max_percent_mt <- 20
max_percent_hb <- 5

seu_list <- list()

for (sid in names(sample_dirs)) {

  message("Reading sample: ", sid)

  counts <- Read10X(data.dir = sample_dirs[[sid]])

  seu <- CreateSeuratObject(
    counts = counts,
    project = sid,
    min.cells = 3,
    min.features = 200
  )

  seu$sample_id <- sid
  seu$group <- sample_group[[sid]]

  # Mouse mitochondrial genes usually start with "mt-".
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")

  # Mouse hemoglobin genes: Hba/Hbb.
  seu[["percent.hb"]] <- PercentageFeatureSet(
    seu,
    pattern = "^Hb[ab]"
  )

  seu_list[[sid]] <- seu
}

# Merge all samples before QC visualization
SEU_raw <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = names(seu_list),
  project = "Mouse_HCC_scRNA"
)

# QC violin plots before filtering
p_qc_before <- VlnPlot(
  SEU_raw,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt",
    "percent.hb"
  ),
  group.by = "sample_id",
  pt.size = 0,
  ncol = 2
)

ggsave(
  file.path(outdir, "01_QC_before_filtering.pdf"),
  p_qc_before,
  width = 12,
  height = 8
)

# Filter each sample independently
seu_list_qc <- lapply(
  seu_list,
  function(seu) {
    subset(
      seu,
      subset =
        nFeature_RNA >= min_features &
        nFeature_RNA <= max_features &
        percent.mt <= max_percent_mt &
        percent.hb <= max_percent_hb
    )
  }
)

# Cell counts before/after filtering
qc_summary <- data.frame(
  sample_id = names(seu_list),
  group = sample_group[names(seu_list)],
  cells_before = sapply(seu_list, ncol),
  cells_after = sapply(seu_list_qc, ncol)
)
qc_summary$retention_rate <- qc_summary$cells_after / qc_summary$cells_before

write.csv(
  qc_summary,
  file.path(outdir, "01_QC_summary.csv"),
  row.names = FALSE
)

SEU_qc <- merge(
  x = seu_list_qc[[1]],
  y = seu_list_qc[-1],
  add.cell.ids = names(seu_list_qc),
  project = "Mouse_HCC_scRNA_QC"
)

p_qc_after <- VlnPlot(
  SEU_qc,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt",
    "percent.hb"
  ),
  group.by = "sample_id",
  pt.size = 0,
  ncol = 2
)

ggsave(
  file.path(outdir, "01_QC_after_filtering.pdf"),
  p_qc_after,
  width = 12,
  height = 8
)

saveRDS(
  SEU_qc,
  file.path(outdir, "01_SEU_QC_filtered.rds")
)

# ============================================================
# 02_Harmony_integration_clustering_UMAP_PC30_resolution0.5
# ============================================================

SEU <- SEU_qc
DefaultAssay(SEU) <- "RNA"

SEU <- NormalizeData(
  SEU,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

SEU <- FindVariableFeatures(
  SEU,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

SEU <- ScaleData(
  SEU,
  vars.to.regress = c("percent.mt"),
  verbose = FALSE
)

SEU <- RunPCA(
  SEU,
  npcs = 50,
  verbose = FALSE
)

# PCA diagnostic
pdf(file.path(outdir, "02_PCA_ElbowPlot.pdf"), width = 6, height = 5)
print(ElbowPlot(SEU, ndims = 50))
dev.off()

# Harmony integration by sample
SEU <- RunHarmony(
  object = SEU,
  group.by.vars = "sample_id",
  reduction = "pca",
  assay.use = "RNA",
  dims.use = 1:30,
  verbose = TRUE
)

# Neighbors / clustering / UMAP using Harmony dimensions 1:30
SEU <- FindNeighbors(
  SEU,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)

SEU <- FindClusters(
  SEU,
  resolution = 0.5,
  algorithm = 1,
  verbose = FALSE
)

SEU <- RunUMAP(
  SEU,
  reduction = "harmony",
  dims = 1:30,
  n.neighbors = 30,
  min.dist = 0.3,
  verbose = FALSE
)

# UMAPs
p_umap_cluster <- DimPlot(
  SEU,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Harmony UMAP: resolution = 0.5")

p_umap_sample <- DimPlot(
  SEU,
  reduction = "umap",
  group.by = "sample_id"
)

p_umap_group <- DimPlot(
  SEU,
  reduction = "umap",
  group.by = "group"
)

ggsave(
  file.path(outdir, "02_UMAP_clusters.pdf"),
  p_umap_cluster,
  width = 7,
  height = 6
)

ggsave(
  file.path(outdir, "02_UMAP_by_sample.pdf"),
  p_umap_sample,
  width = 8,
  height = 6
)

ggsave(
  file.path(outdir, "02_UMAP_by_group.pdf"),
  p_umap_group,
  width = 7,
  height = 6
)

saveRDS(
  SEU,
  file.path(outdir, "02_SEU_Harmony_PC30_res0.5.rds")
)

# ============================================================
# 03_cell_annotation
# ============================================================

# ---- 03A. Find cluster markers ----
Idents(SEU) <- "seurat_clusters"

all_markers <- FindAllMarkers(
  SEU,
  assay = "RNA",
  slot = "data",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

write.csv(
  all_markers,
  file.path(outdir, "03_all_cluster_markers.csv"),
  row.names = FALSE
)

top10_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  )

write.csv(
  top10_markers,
  file.path(outdir, "03_top10_cluster_markers.csv"),
  row.names = FALSE
)

# ---- 03B. Canonical lineage markers for mouse HCC ----
major_markers <- list(
  T_cells = c("Cd3d", "Cd3e", "Trbc1", "Trbc2"),
  CD8_T = c("Cd8a", "Cd8b1", "Nkg7", "Ccl5"),
  CD4_T = c("Cd4", "Il7r", "Ltb"),
  NK = c("Nkg7", "Klrd1", "Klrk1", "Ncr1"),
  B_cells = c("Cd79a", "Ms4a1", "Cd74", "H2-Aa"),
  Plasma_cells = c("Jchain", "Mzb1", "Sdc1"),
  Macrophages = c("Adgre1", "Csf1r", "Cd68", "Lyz2"),
  Monocytes = c("Ly6c2", "Ccr2", "S100a8", "S100a9"),
  Dendritic_cells = c("Itgax", "Flt3", "Clec10a", "Xcr1"),
  Neutrophils = c("S100a8", "S100a9", "Ly6g", "Csf3r"),
  Endothelial = c("Pecam1", "Kdr", "Emcn", "Vwf"),
  Fibroblasts = c("Col1a1", "Col1a2", "Dcn", "Lum"),
  Hepatocyte_tumor = c("Alb", "Afp", "Krt8", "Krt18", "Epcam")
)

marker_vec <- unique(unlist(major_markers))
marker_vec <- marker_vec[marker_vec %in% rownames(SEU)]

p_dot <- DotPlot(
  SEU,
  features = marker_vec,
  group.by = "seurat_clusters"
) +
  RotatedAxis()

ggsave(
  file.path(outdir, "03_major_celltype_marker_DotPlot.pdf"),
  p_dot,
  width = 16,
  height = 8
)

# ---- 03C. MANUAL cluster annotation ----
# IMPORTANT:
# Inspect 03_top10_cluster_markers.csv and 03_major_celltype_marker_DotPlot.pdf,
# then edit this mapping to match your actual clusters.
#
# Example only:
cluster_to_celltype <- c(
  # "0" = "Macrophages",
  # "1" = "CD8_T",
  # "2" = "Hepatocyte_tumor",
  # "3" = "B_cells",
  # "4" = "Endothelial",
  # "5" = "Fibroblasts",
  # "6" = "NK",
  # "7" = "CD4_T"
)

if (length(cluster_to_celltype) == 0) {

  warning(
    "cluster_to_celltype is empty. ",
    "The script will temporarily use cluster IDs as celltype labels. ",
    "Edit cluster_to_celltype after marker inspection for final analysis."
  )

  SEU$celltype <- paste0(
    "Cluster_",
    as.character(SEU$seurat_clusters)
  )

} else {

  current_clusters <- as.character(SEU$seurat_clusters)
  mapped <- cluster_to_celltype[current_clusters]

  SEU$celltype <- ifelse(
    is.na(mapped),
    paste0("Unassigned_", current_clusters),
    mapped
  )
}

SEU$celltype <- factor(SEU$celltype)

p_celltype <- DimPlot(
  SEU,
  reduction = "umap",
  group.by = "celltype",
  label = TRUE,
  repel = TRUE
)

ggsave(
  file.path(outdir, "03_UMAP_cell_annotation.pdf"),
  p_celltype,
  width = 8,
  height = 7
)

# Cell type proportions per sample
celltype_prop <- SEU@meta.data %>%
  count(sample_id, group, celltype, name = "n_cells") %>%
  group_by(sample_id) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells
  ) %>%
  ungroup()

write.csv(
  celltype_prop,
  file.path(outdir, "03_celltype_proportion_by_sample.csv"),
  row.names = FALSE
)

saveRDS(
  SEU,
  file.path(outdir, "03_SEU_annotated.rds")
)

# ============================================================
# 04_TAM_analysis
# ============================================================

# This module requires celltype annotation containing macrophages/TAMs.
# Modify these labels if your final annotation uses different names.
tam_labels <- c(
  "Macrophages",
  "Macrophage",
  "TAM",
  "TAMs"
)

tam_cells <- rownames(SEU@meta.data)[
  SEU$celltype %in% tam_labels
]

if (length(tam_cells) >= 50) {

  TAM <- subset(
    SEU,
    cells = tam_cells
  )

  DefaultAssay(TAM) <- "RNA"

  # Re-run dimensionality reduction within TAMs
  TAM <- NormalizeData(TAM, verbose = FALSE)
  TAM <- FindVariableFeatures(
    TAM,
    selection.method = "vst",
    nfeatures = 2500,
    verbose = FALSE
  )
  TAM <- ScaleData(
    TAM,
    vars.to.regress = "percent.mt",
    verbose = FALSE
  )
  TAM <- RunPCA(
    TAM,
    npcs = 30,
    verbose = FALSE
  )

  TAM <- RunHarmony(
    TAM,
    group.by.vars = "sample_id",
    reduction = "pca",
    dims.use = 1:20,
    verbose = FALSE
  )

  TAM <- FindNeighbors(
    TAM,
    reduction = "harmony",
    dims = 1:20,
    verbose = FALSE
  )

  TAM <- FindClusters(
    TAM,
    resolution = 0.4,
    verbose = FALSE
  )

  TAM <- RunUMAP(
    TAM,
    reduction = "harmony",
    dims = 1:20,
    verbose = FALSE
  )

  p_tam_umap <- DimPlot(
    TAM,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE
  )

  ggsave(
    file.path(outdir, "04_TAM_recluster_UMAP.pdf"),
    p_tam_umap,
    width = 7,
    height = 6
  )

  # TAM subtype marker genes relevant to this study
  tam_marker_sets <- list(
    M2_like_lipid_laden = c(
      "Arg1", "Trem2", "Mif", "Fabp5",
      "Apoc1", "Plin2", "Lpl", "Lgals3"
    ),
    Inflammatory_M1_like = c(
      "Il1b", "Tnf", "Cxcl9", "Cxcl10",
      "Nos2", "H2-Ab1", "Cd86"
    ),
    Resident_Kupffer_like = c(
      "Clec4f", "Timd4", "Vsig4", "Marco"
    ),
    Monocyte_like = c(
      "Ly6c2", "Ccr2", "S100a8", "S100a9"
    ),
    Lipid_metabolism = c(
      "Plin2", "Apoc1", "Fabp5", "Lpl",
      "Cd36", "Soat1", "Abca1"
    ),
    Autophagy_lipophagy = c(
      "Becn1", "Atg5", "Atg7", "Map1lc3b",
      "Sqstm1", "Lamp1", "Lamp2"
    )
  )

  tam_marker_vec <- unique(unlist(tam_marker_sets))
  tam_marker_vec <- tam_marker_vec[
    tam_marker_vec %in% rownames(TAM)
  ]

  p_tam_dot <- DotPlot(
    TAM,
    features = tam_marker_vec,
    group.by = "seurat_clusters"
  ) +
    RotatedAxis()

  ggsave(
    file.path(outdir, "04_TAM_marker_DotPlot.pdf"),
    p_tam_dot,
    width = 15,
    height = 7
  )

  # Module scores
  score_sets <- lapply(
    tam_marker_sets,
    function(x) intersect(x, rownames(TAM))
  )
  score_sets <- score_sets[
    sapply(score_sets, length) >= 2
  ]

  if ("M2_like_lipid_laden" %in% names(score_sets)) {
    TAM <- AddModuleScore(
      TAM,
      features = list(score_sets$M2_like_lipid_laden),
      name = "M2_lipid_score"
    )
  }

  if ("Lipid_metabolism" %in% names(score_sets)) {
    TAM <- AddModuleScore(
      TAM,
      features = list(score_sets$Lipid_metabolism),
      name = "Lipid_metabolism_score"
    )
  }

  if ("Autophagy_lipophagy" %in% names(score_sets)) {
    TAM <- AddModuleScore(
      TAM,
      features = list(score_sets$Autophagy_lipophagy),
      name = "Autophagy_lipophagy_score"
    )
  }

  # Cluster markers
  Idents(TAM) <- "seurat_clusters"
  tam_markers <- FindAllMarkers(
    TAM,
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25
  )

  write.csv(
    tam_markers,
    file.path(outdir, "04_TAM_cluster_markers.csv"),
    row.names = FALSE
  )

  # LP vs IPA_LP differential expression across TAMs
  Idents(TAM) <- "group"

  tam_deg <- FindMarkers(
    TAM,
    ident.1 = "IPA_LP",
    ident.2 = "LP",
    test.use = "wilcox",
    min.pct = 0.10,
    logfc.threshold = 0.10
  )

  tam_deg$gene <- rownames(tam_deg)
  tam_deg <- tam_deg %>%
    arrange(p_val_adj)

  write.csv(
    tam_deg,
    file.path(outdir, "04_TAM_DEG_IPA_LP_vs_LP.csv"),
    row.names = FALSE
  )

  # TAM cluster proportions per biological sample
  tam_prop <- TAM@meta.data %>%
    count(
      sample_id,
      group,
      seurat_clusters,
      name = "n_cells"
    ) %>%
    group_by(sample_id) %>%
    mutate(
      total_TAM = sum(n_cells),
      proportion = n_cells / total_TAM
    ) %>%
    ungroup()

  write.csv(
    tam_prop,
    file.path(outdir, "04_TAM_cluster_proportion_by_sample.csv"),
    row.names = FALSE
  )

  saveRDS(
    TAM,
    file.path(outdir, "04_TAM_reclustered.rds")
  )

} else {

  warning(
    "TAM analysis skipped because no macrophage/TAM annotation ",
    "was found or too few TAM cells were available. ",
    "Edit tam_labels after final cell annotation."
  )
}

# ============================================================
# 05_CD8T_analysis
# ============================================================

cd8_labels <- c(
  "CD8_T",
  "CD8 T",
  "CD8T",
  "CD8+ T"
)

cd8_cells <- rownames(SEU@meta.data)[
  SEU$celltype %in% cd8_labels
]

if (length(cd8_cells) >= 50) {

  CD8T <- subset(
    SEU,
    cells = cd8_cells
  )

  DefaultAssay(CD8T) <- "RNA"

  CD8T <- NormalizeData(CD8T, verbose = FALSE)
  CD8T <- FindVariableFeatures(
    CD8T,
    selection.method = "vst",
    nfeatures = 2500,
    verbose = FALSE
  )
  CD8T <- ScaleData(
    CD8T,
    vars.to.regress = "percent.mt",
    verbose = FALSE
  )
  CD8T <- RunPCA(
    CD8T,
    npcs = 30,
    verbose = FALSE
  )

  CD8T <- RunHarmony(
    CD8T,
    group.by.vars = "sample_id",
    reduction = "pca",
    dims.use = 1:20,
    verbose = FALSE
  )

  CD8T <- FindNeighbors(
    CD8T,
    reduction = "harmony",
    dims = 1:20,
    verbose = FALSE
  )

  CD8T <- FindClusters(
    CD8T,
    resolution = 0.4,
    verbose = FALSE
  )

  CD8T <- RunUMAP(
    CD8T,
    reduction = "harmony",
    dims = 1:20,
    verbose = FALSE
  )

  p_cd8_umap <- DimPlot(
    CD8T,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE
  )

  ggsave(
    file.path(outdir, "05_CD8T_recluster_UMAP.pdf"),
    p_cd8_umap,
    width = 7,
    height = 6
  )

  cd8_marker_sets <- list(
    Naive_memory = c(
      "Tcf7", "Ccr7", "Sell", "Lef1", "Il7r"
    ),
    Effector_cytotoxic = c(
      "Ifng", "Gzmb", "Prf1", "Nkg7", "Ccl5"
    ),
    Gzmk_transition = c(
      "Gzmk", "Ccl5", "Cd44", "Ltb"
    ),
    Exhaustion = c(
      "Tox", "Pdcd1", "Lag3", "Havcr2",
      "Tigit", "Ctla4"
    ),
    Proliferation = c(
      "Mki67", "Top2a", "Tuba1b", "Stmn1"
    )
  )

  cd8_marker_vec <- unique(unlist(cd8_marker_sets))
  cd8_marker_vec <- cd8_marker_vec[
    cd8_marker_vec %in% rownames(CD8T)
  ]

  p_cd8_dot <- DotPlot(
    CD8T,
    features = cd8_marker_vec,
    group.by = "seurat_clusters"
  ) +
    RotatedAxis()

  ggsave(
    file.path(outdir, "05_CD8T_marker_DotPlot.pdf"),
    p_cd8_dot,
    width = 14,
    height = 7
  )

  # Module scores
  cd8_score_sets <- lapply(
    cd8_marker_sets,
    function(x) intersect(x, rownames(CD8T))
  )

  cd8_score_sets <- cd8_score_sets[
    sapply(cd8_score_sets, length) >= 2
  ]

  if ("Effector_cytotoxic" %in% names(cd8_score_sets)) {
    CD8T <- AddModuleScore(
      CD8T,
      features = list(cd8_score_sets$Effector_cytotoxic),
      name = "Effector_score"
    )
  }

  if ("Exhaustion" %in% names(cd8_score_sets)) {
    CD8T <- AddModuleScore(
      CD8T,
      features = list(cd8_score_sets$Exhaustion),
      name = "Exhaustion_score"
    )
  }

  # Cluster markers
  Idents(CD8T) <- "seurat_clusters"

  cd8_markers <- FindAllMarkers(
    CD8T,
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25
  )

  write.csv(
    cd8_markers,
    file.path(outdir, "05_CD8T_cluster_markers.csv"),
    row.names = FALSE
  )

  # LP vs IPA_LP differential expression
  Idents(CD8T) <- "group"

  cd8_deg <- FindMarkers(
    CD8T,
    ident.1 = "IPA_LP",
    ident.2 = "LP",
    test.use = "wilcox",
    min.pct = 0.10,
    logfc.threshold = 0.10
  )

  cd8_deg$gene <- rownames(cd8_deg)
  cd8_deg <- cd8_deg %>%
    arrange(p_val_adj)

  write.csv(
    cd8_deg,
    file.path(outdir, "05_CD8T_DEG_IPA_LP_vs_LP.csv"),
    row.names = FALSE
  )

  # CD8 cluster proportions per biological sample
  cd8_prop <- CD8T@meta.data %>%
    count(
      sample_id,
      group,
      seurat_clusters,
      name = "n_cells"
    ) %>%
    group_by(sample_id) %>%
    mutate(
      total_CD8T = sum(n_cells),
      proportion = n_cells / total_CD8T
    ) %>%
    ungroup()

  write.csv(
    cd8_prop,
    file.path(outdir, "05_CD8T_cluster_proportion_by_sample.csv"),
    row.names = FALSE
  )

  # IFNG expression by group
  if ("Ifng" %in% rownames(CD8T)) {

    p_ifng <- VlnPlot(
      CD8T,
      features = "Ifng",
      group.by = "group",
      pt.size = 0
    )

    ggsave(
      file.path(outdir, "05_CD8T_Ifng_expression.pdf"),
      p_ifng,
      width = 5,
      height = 4
    )
  }

  saveRDS(
    CD8T,
    file.path(outdir, "05_CD8T_reclustered.rds")
  )

} else {

  warning(
    "CD8 T-cell analysis skipped because no CD8 annotation ",
    "was found or too few CD8 T cells were available. ",
    "Edit cd8_labels after final cell annotation."
  )
}

# ============================================================
# 06_pathway_analysis
# ============================================================

# Helper function: GO + KEGG enrichment from Seurat DEG table
run_mouse_enrichment <- function(
    deg_table,
    prefix,
    logfc_col = "avg_log2FC",
    padj_col = "p_val_adj",
    padj_cutoff = 0.05,
    abs_logfc_cutoff = 0.25) {

  if (is.null(deg_table) || nrow(deg_table) == 0) {
    message("No DEGs available for ", prefix)
    return(NULL)
  }

  if (!"gene" %in% colnames(deg_table)) {
    stop("DEG table must contain a 'gene' column.")
  }

  sig <- deg_table %>%
    filter(
      !is.na(.data[[padj_col]]),
      .data[[padj_col]] < padj_cutoff,
      abs(.data[[logfc_col]]) >= abs_logfc_cutoff
    )

  if (nrow(sig) < 5) {
    message("Too few significant DEGs for enrichment: ", prefix)
    return(NULL)
  }

  # Split up/down
  sig_up <- sig %>%
    filter(.data[[logfc_col]] > 0)

  sig_down <- sig %>%
    filter(.data[[logfc_col]] < 0)

  perform_enrich <- function(gene_symbols, direction) {

    if (length(gene_symbols) < 5) return(NULL)

    gene_map <- bitr(
      unique(gene_symbols),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Mm.eg.db
    )

    if (is.null(gene_map) || nrow(gene_map) < 5) return(NULL)

    # GO Biological Process
    ego <- enrichGO(
      gene = gene_map$ENTREZID,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20,
      readable = TRUE
    )

    ego_df <- as.data.frame(ego)

    write.csv(
      ego_df,
      file.path(
        outdir,
        paste0(
          "06_",
          prefix,
          "_",
          direction,
          "_GO_BP.csv"
        )
      ),
      row.names = FALSE
    )

    if (nrow(ego_df) > 0) {

      p_go <- enrichplot::dotplot(
        ego,
        showCategory = min(20, nrow(ego_df))
      ) +
        ggtitle(
          paste0(
            prefix,
            " ",
            direction,
            ": GO BP"
          )
        )

      ggsave(
        file.path(
          outdir,
          paste0(
            "06_",
            prefix,
            "_",
            direction,
            "_GO_BP_dotplot.pdf"
          )
        ),
        p_go,
        width = 8,
        height = 6
      )
    }

    # KEGG
    ekegg <- enrichKEGG(
      gene = gene_map$ENTREZID,
      organism = "mmu",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20
    )

    ekegg_df <- as.data.frame(ekegg)

    write.csv(
      ekegg_df,
      file.path(
        outdir,
        paste0(
          "06_",
          prefix,
          "_",
          direction,
          "_KEGG.csv"
        )
      ),
      row.names = FALSE
    )

    if (nrow(ekegg_df) > 0) {

      p_kegg <- enrichplot::dotplot(
        ekegg,
        showCategory = min(20, nrow(ekegg_df))
      ) +
        ggtitle(
          paste0(
            prefix,
            " ",
            direction,
            ": KEGG"
          )
        )

      ggsave(
        file.path(
          outdir,
          paste0(
            "06_",
            prefix,
            "_",
            direction,
            "_KEGG_dotplot.pdf"
          )
        ),
        p_kegg,
        width = 8,
        height = 6
      )
    }

    invisible(
      list(
        GO = ego,
        KEGG = ekegg
      )
    )
  }

  res_up <- perform_enrich(
    sig_up$gene,
    "UP_in_IPA_LP"
  )

  res_down <- perform_enrich(
    sig_down$gene,
    "DOWN_in_IPA_LP"
  )

  invisible(
    list(
      up = res_up,
      down = res_down
    )
  )
}

# Run pathway enrichment for TAM and CD8 T cells if available
if (exists("tam_deg")) {

  tam_enrich <- run_mouse_enrichment(
    deg_table = tam_deg,
    prefix = "TAM_IPA_LP_vs_LP"
  )
}

if (exists("cd8_deg")) {

  cd8_enrich <- run_mouse_enrichment(
    deg_table = cd8_deg,
    prefix = "CD8T_IPA_LP_vs_LP"
  )
}

# ============================================================
# 06B. Pathway/module scores directly relevant to the study
# ============================================================

study_gene_sets <- list(
  TAM_M2_like = c(
    "Arg1", "Trem2", "Mif", "Fabp5",
    "Apoc1", "Plin2"
  ),
  Lipid_droplet_metabolism = c(
    "Plin2", "Apoc1", "Fabp5", "Lpl",
    "Cd36", "Soat1", "Abca1"
  ),
  Autophagy_lipophagy = c(
    "Becn1", "Atg5", "Atg7",
    "Map1lc3b", "Sqstm1", "Lamp1", "Lamp2"
  ),
  CD8_effector = c(
    "Ifng", "Gzmb", "Prf1", "Nkg7", "Ccl5"
  ),
  CD8_exhaustion = c(
    "Tox", "Pdcd1", "Lag3", "Havcr2", "Tigit"
  )
)

# TAM score summary at sample level
if (exists("TAM")) {

  valid_sets_tam <- lapply(
    study_gene_sets[c(
      "TAM_M2_like",
      "Lipid_droplet_metabolism",
      "Autophagy_lipophagy"
    )],
    function(x) intersect(x, rownames(TAM))
  )

  for (nm in names(valid_sets_tam)) {

    genes <- valid_sets_tam[[nm]]

    if (length(genes) >= 2) {

      TAM <- AddModuleScore(
        TAM,
        features = list(genes),
        name = paste0(nm, "_")
      )

      score_col <- paste0(nm, "_1")

      score_summary <- TAM@meta.data %>%
        group_by(sample_id, group) %>%
        summarise(
          mean_score = mean(.data[[score_col]], na.rm = TRUE),
          .groups = "drop"
        )

      write.csv(
        score_summary,
        file.path(
          outdir,
          paste0(
            "06_TAM_",
            nm,
            "_sample_level_scores.csv"
          )
        ),
        row.names = FALSE
      )
    }
  }
}

# CD8 score summary at sample level
if (exists("CD8T")) {

  valid_sets_cd8 <- lapply(
    study_gene_sets[c(
      "CD8_effector",
      "CD8_exhaustion"
    )],
    function(x) intersect(x, rownames(CD8T))
  )

  for (nm in names(valid_sets_cd8)) {

    genes <- valid_sets_cd8[[nm]]

    if (length(genes) >= 2) {

      CD8T <- AddModuleScore(
        CD8T,
        features = list(genes),
        name = paste0(nm, "_")
      )

      score_col <- paste0(nm, "_1")

      score_summary <- CD8T@meta.data %>%
        group_by(sample_id, group) %>%
        summarise(
          mean_score = mean(.data[[score_col]], na.rm = TRUE),
          .groups = "drop"
        )

      write.csv(
        score_summary,
        file.path(
          outdir,
          paste0(
            "06_CD8T_",
            nm,
            "_sample_level_scores.csv"
          )
        ),
        row.names = FALSE
      )
    }
  }
}

# ============================================================
# 07. Save final objects / reproducibility information
# ============================================================

saveRDS(
  SEU,
  file.path(outdir, "05_mouse_scRNA_seq_final_SEU.rds")
)

if (exists("TAM")) {
  saveRDS(
    TAM,
    file.path(outdir, "05_mouse_scRNA_seq_final_TAM.rds")
  )
}

if (exists("CD8T")) {
  saveRDS(
    CD8T,
    file.path(outdir, "05_mouse_scRNA_seq_final_CD8T.rds")
  )
}

analysis_parameters <- data.frame(
  Parameter = c(
    "Seurat major clustering PCs",
    "Seurat major clustering resolution",
    "Major clustering reduction",
    "Harmony batch variable",
    "TAM reclustering dimensions",
    "TAM reclustering resolution",
    "CD8T reclustering dimensions",
    "CD8T reclustering resolution",
    "DEG test",
    "GO ontology",
    "KEGG organism"
  ),
  Value = c(
    "1:30",
    "0.5",
    "Harmony",
    "sample_id",
    "1:20",
    "0.4",
    "1:20",
    "0.4",
    "Wilcoxon",
    "BP",
    "mmu"
  )
)

write.csv(
  analysis_parameters,
  file.path(outdir, "analysis_parameters.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

message("Mouse scRNA-seq analysis script completed.")
message("Results saved to: ", outdir)
