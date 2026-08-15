# ==============================================================
# 08_IPA_BMDM__proteomics_analysis.R
# IPA-treated BMDM proteomics
#
# Groups:
#   TCM      : TCM_1.raw, TCM_2.raw, TCM_3.raw
#   100IPA   : 100IPA_1.raw, 100IPA_2.raw, 100IPA_3.raw
#   500IPA   : 500IPA_1.raw, 500IPA_2.raw, 500IPA_3.raw
#
# Pairwise comparisons:
#   100IPA vs TCM
#   500IPA vs TCM
#   500IPA vs 100IPA
#
# Significant proteins:
#   FoldChange >= 2 or <= 0.5, and P < 0.05
# ==============================================================

# ---------- 1. Packages ----------
# install.packages(c("readxl", "tidyverse", "ggrepel", "ggVennDiagram"))
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("limma", "clusterProfiler", "org.Mm.eg.db", "enrichplot"))

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(limma)
  library(ggrepel)
  library(ggVennDiagram)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
})

# ---------- 2. Parameters ----------
infile <- "data/IPA_BMDM_proteomics.xlsx"
sheet_name <- "report.pg_matrix"

outdir <- "results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "figures"), showWarnings = FALSE)
dir.create(file.path(outdir, "differential"), showWarnings = FALSE)
dir.create(file.path(outdir, "enrichment"), showWarnings = FALSE)
dir.create(file.path(outdir, "overlap"), showWarnings = FALSE)

raw_samples <- c(
  "TCM_1.raw", "TCM_2.raw", "TCM_3.raw",
  "100IPA_1.raw", "100IPA_2.raw", "100IPA_3.raw",
  "500IPA_1.raw", "500IPA_2.raw", "500IPA_3.raw"
)

new_samples <- c(
  "TCM_01", "TCM_02", "TCM_03",
  "IPA100_01", "IPA100_02", "IPA100_03",
  "IPA500_01", "IPA500_02", "IPA500_03"
)

tcm    <- new_samples[1:3]
ipa100 <- new_samples[4:6]
ipa500 <- new_samples[7:9]
samples <- new_samples

min_detect <- 2
fc_cutoff <- 2
p_cutoff <- 0.05
set.seed(20260814)

# ---------- 3. Read data ----------
dat <- read_excel(infile, sheet = sheet_name)
stopifnot(all(c("Protein.Group", "Protein.Names", "Genes") %in% names(dat)))
stopifnot(all(raw_samples %in% names(dat)))

names(dat)[match(raw_samples, names(dat))] <- new_samples
dat <- dat %>% mutate(across(all_of(samples), as.numeric))

write_csv(dat, file.path(outdir, "01_raw_protein_matrix.csv"))

# ---------- 4. Filter proteins ----------
# Keep proteins detected in >=2/3 samples in at least one group.
keep <- rowSums(!is.na(dat[, tcm])) >= min_detect |
        rowSums(!is.na(dat[, ipa100])) >= min_detect |
        rowSums(!is.na(dat[, ipa500])) >= min_detect

dat_f <- dat[keep, ]
write_csv(dat_f, file.path(outdir, "02_filtered_protein_matrix.csv"))

# ---------- 5. log2 + median normalization ----------
mat <- as.matrix(dat_f[, samples])
rownames(mat) <- make.unique(dat_f$Protein.Group)

mat[mat <= 0] <- NA
mat <- log2(mat)

sample_median <- apply(mat, 2, median, na.rm = TRUE)
mat_norm <- sweep(mat, 2, sample_median, "-") + median(sample_median)

write_csv(
  data.frame(Protein.Group = rownames(mat_norm), mat_norm, check.names = FALSE),
  file.path(outdir, "03_log2_median_normalized_matrix.csv")
)

# ---------- 6. Missing-value imputation ----------
# Left-shifted Gaussian imputation for low-abundance missing proteins.
impute_left <- function(x, shift = 1.8, width = 0.3) {
  miss <- is.na(x)
  if (!any(miss)) return(x)

  obs <- x[!miss]
  s <- sd(obs, na.rm = TRUE)
  if (!is.finite(s) || s == 0) s <- 0.1

  x[miss] <- rnorm(
    sum(miss),
    mean = mean(obs, na.rm = TRUE) - shift * s,
    sd = width * s
  )
  x
}

mat_imp <- apply(mat_norm, 2, impute_left)
rownames(mat_imp) <- rownames(mat_norm)

write_csv(
  data.frame(Protein.Group = rownames(mat_imp), mat_imp, check.names = FALSE),
  file.path(outdir, "04_imputed_matrix.csv")
)

# ---------- 7. PCA ----------
pca_mat <- mat_imp[apply(mat_imp, 1, sd) > 0, , drop = FALSE]
pca <- prcomp(t(pca_mat), center = TRUE, scale. = TRUE)
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  rownames_to_column("Sample") %>%
  mutate(
    Group = case_when(
      Sample %in% tcm ~ "TCM",
      Sample %in% ipa100 ~ "100IPA",
      Sample %in% ipa500 ~ "500IPA"
    )
  )

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
  geom_point(size = 4) +
  stat_ellipse(linewidth = 0.8) +
  theme_classic(base_size = 14) +
  labs(
    x = sprintf("PC1 (%.1f%%)", variance[1]),
    y = sprintf("PC2 (%.1f%%)", variance[2]),
    title = "PCA of IPA-treated BMDM proteome"
  )

ggsave(file.path(outdir, "figures", "01_PCA.pdf"), p_pca, 6, 5)
ggsave(file.path(outdir, "figures", "01_PCA.png"), p_pca, 6, 5, dpi = 300)
write_csv(pca_df, file.path(outdir, "05_PCA_scores.csv"))

# ---------- 8. limma differential analysis ----------
group <- factor(
  rep(c("TCM", "IPA100", "IPA500"), each = 3),
  levels = c("TCM", "IPA100", "IPA500")
)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

contrast_mat <- makeContrasts(
  IPA100_vs_TCM = IPA100 - TCM,
  IPA500_vs_TCM = IPA500 - TCM,
  IPA500_vs_IPA100 = IPA500 - IPA100,
  levels = design
)

fit <- lmFit(mat_imp, design)
fit <- contrasts.fit(fit, contrast_mat)
fit <- eBayes(fit)

meta <- dat_f %>%
  transmute(
    Protein.Group = make.unique(Protein.Group),
    Protein.Names,
    Genes,
    First.Protein.Description
  )

get_de <- function(coef_name) {
  topTable(fit, coef = coef_name, number = Inf, sort.by = "none") %>%
    rownames_to_column("Protein.Group") %>%
    rename(log2FC = logFC, P_value = P.Value, FDR = adj.P.Val) %>%
    mutate(
      FoldChange = 2^log2FC,
      Direction = case_when(
        FoldChange >= fc_cutoff & P_value < p_cutoff ~ "Up",
        FoldChange <= 1 / fc_cutoff & P_value < p_cutoff ~ "Down",
        TRUE ~ "NS"
      )
    ) %>%
    left_join(meta, by = "Protein.Group") %>%
    select(
      Protein.Group, Protein.Names, Genes, First.Protein.Description,
      log2FC, FoldChange, P_value, FDR, Direction, everything()
    )
}

comparisons <- colnames(contrast_mat)
de_list <- setNames(lapply(comparisons, get_de), comparisons)

for (nm in comparisons) {
  write_csv(
    de_list[[nm]],
    file.path(outdir, "differential", paste0(nm, "_all.csv"))
  )
  write_csv(
    filter(de_list[[nm]], Direction != "NS"),
    file.path(outdir, "differential", paste0(nm, "_significant.csv"))
  )
  write_csv(
    filter(de_list[[nm]], Direction == "Up"),
    file.path(outdir, "differential", paste0(nm, "_UP.csv"))
  )
  write_csv(
    filter(de_list[[nm]], Direction == "Down"),
    file.path(outdir, "differential", paste0(nm, "_DOWN.csv"))
  )
}

# ---------- 9. Volcano plots ----------
plot_volcano <- function(res, title, file_tag) {
  pdat <- res %>%
    mutate(
      mlog10P = -log10(pmax(P_value, 1e-300)),
      Label = if_else(is.na(Genes) | Genes == "", Protein.Group, Genes)
    )

  lab <- pdat %>%
    filter(Direction != "NS") %>%
    arrange(P_value) %>%
    slice_head(n = 15)

  p <- ggplot(pdat, aes(log2FC, mlog10P, color = Direction)) +
    geom_point(alpha = 0.75, size = 1.8) +
    geom_vline(xintercept = c(-1, 1), linetype = 2) +
    geom_hline(yintercept = -log10(p_cutoff), linetype = 2) +
    geom_text_repel(
      data = lab, aes(label = Label),
      size = 3, max.overlaps = 30
    ) +
    theme_classic(base_size = 14) +
    labs(
      x = "log2 Fold Change",
      y = "-log10(P value)",
      title = title
    )

  ggsave(file.path(outdir, "figures", paste0(file_tag, "_volcano.pdf")), p, 7, 6)
  ggsave(
    file.path(outdir, "figures", paste0(file_tag, "_volcano.png")),
    p, 7, 6, dpi = 300
  )
}

plot_volcano(de_list$IPA100_vs_TCM, "100IPA vs TCM", "02_IPA100_vs_TCM")
plot_volcano(de_list$IPA500_vs_TCM, "500IPA vs TCM", "03_IPA500_vs_TCM")
plot_volcano(de_list$IPA500_vs_IPA100, "500IPA vs 100IPA", "04_IPA500_vs_IPA100")

# ---------- 10. Gene ID conversion ----------
gene_map <- bitr(
  unique(na.omit(dat_f$Genes)),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

universe <- unique(gene_map$ENTREZID)
write_csv(gene_map, file.path(outdir, "06_gene_symbol_to_entrez.csv"))

get_entrez <- function(res, direction) {
  genes <- res %>%
    filter(Direction == direction, !is.na(Genes), Genes != "") %>%
    pull(Genes) %>%
    unique()

  gene_map %>%
    filter(SYMBOL %in% genes) %>%
    pull(ENTREZID) %>%
    unique()
}

# ---------- 11. GO / KEGG enrichment ----------
save_enrich <- function(x, prefix) {
  tab <- as.data.frame(x)
  write_csv(tab, file.path(outdir, "enrichment", paste0(prefix, ".csv")))
  if (nrow(tab) == 0) return(invisible(NULL))

  p <- dotplot(x, showCategory = min(15, nrow(tab))) + ggtitle(prefix)
  ggsave(file.path(outdir, "figures", paste0(prefix, ".pdf")), p, 8, 6)
  ggsave(file.path(outdir, "figures", paste0(prefix, ".png")), p, 8, 6, dpi = 300)
}

run_enrichment <- function(res, comparison, direction) {
  genes <- get_entrez(res, direction)
  if (length(genes) < 5) return(invisible(NULL))

  for (ont in c("BP", "CC", "MF")) {
    ego <- enrichGO(
      gene = genes,
      universe = universe,
      OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID",
      ont = ont,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    )
    save_enrich(ego, paste(comparison, direction, "GO", ont, sep = "_"))
  }

  ekegg <- enrichKEGG(
    gene = genes,
    universe = universe,
    organism = "mmu",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  save_enrich(ekegg, paste(comparison, direction, "KEGG", sep = "_"))
}

for (nm in comparisons) {
  run_enrichment(de_list[[nm]], nm, "Up")
  run_enrichment(de_list[[nm]], nm, "Down")
}

# ---------- 12. Common UP proteins: 100IPA and 500IPA vs TCM ----------
up100 <- de_list$IPA100_vs_TCM %>%
  filter(Direction == "Up") %>%
  pull(Protein.Group) %>%
  unique()

up500 <- de_list$IPA500_vs_TCM %>%
  filter(Direction == "Up") %>%
  pull(Protein.Group) %>%
  unique()

common_up <- intersect(up100, up500)

overlap_tab <- meta %>%
  filter(Protein.Group %in% common_up) %>%
  left_join(
    de_list$IPA100_vs_TCM %>%
      select(Protein.Group, log2FC_100 = log2FC, FC_100 = FoldChange, P_100 = P_value),
    by = "Protein.Group"
  ) %>%
  left_join(
    de_list$IPA500_vs_TCM %>%
      select(Protein.Group, log2FC_500 = log2FC, FC_500 = FoldChange, P_500 = P_value),
    by = "Protein.Group"
  ) %>%
  arrange(P_100, P_500)

write_csv(
  overlap_tab,
  file.path(outdir, "overlap", "common_UP_100IPA_500IPA_vs_TCM.csv")
)

venn_list <- list(
  `100IPA vs TCM UP` = up100,
  `500IPA vs TCM UP` = up500
)

p_venn <- ggVennDiagram(venn_list, label_alpha = 0) +
  theme_void() +
  labs(title = "Common upregulated proteins")

ggsave(file.path(outdir, "figures", "05_common_UP_Venn.pdf"), p_venn, 6, 5)
ggsave(
  file.path(outdir, "figures", "05_common_UP_Venn.png"),
  p_venn, 6, 5, dpi = 300
)

# Optional: enrich common upregulated proteins
common_genes <- overlap_tab %>%
  filter(!is.na(Genes), Genes != "") %>%
  pull(Genes) %>%
  unique()

common_entrez <- gene_map %>%
  filter(SYMBOL %in% common_genes) %>%
  pull(ENTREZID) %>%
  unique()

if (length(common_entrez) >= 5) {
  common_go <- enrichGO(
    gene = common_entrez,
    universe = universe,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )
  save_enrich(common_go, "Common_UP_GO_BP")

  common_kegg <- enrichKEGG(
    gene = common_entrez,
    universe = universe,
    organism = "mmu",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  save_enrich(common_kegg, "Common_UP_KEGG")
}

# ---------- 13. Summary ----------
summary_tab <- tibble(
  Comparison = comparisons,
  Up = sapply(de_list, function(x) sum(x$Direction == "Up")),
  Down = sapply(de_list, function(x) sum(x$Direction == "Down"))
)

write_csv(summary_tab, file.path(outdir, "07_differential_summary.csv"))
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))

message(
  "Analysis completed. Common UP proteins in 100IPA and 500IPA vs TCM: ",
  length(common_up)
)
