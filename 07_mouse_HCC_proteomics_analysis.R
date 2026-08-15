# ==============================================================
# 07_mouse_HCC_proteomics_analysis
# Comparison: IPA+LP vs LP
# Input:
#   data/protein_intensity.csv
# Optional:
#   data/TAM_DEG.csv
#
# Differential proteins:
#   FC >= 2 or FC <= 0.5, and P < 0.05
# ==============================================================

# ---------- 1. Packages ----------
# install.packages(c("tidyverse", "ggrepel"))
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("limma", "AnnotationDbi", "org.Mm.eg.db",
#                        "clusterProfiler", "enrichplot"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(ggrepel)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(clusterProfiler)
  library(enrichplot)
})

# ---------- 2. Parameters ----------
infile  <- "data/protein_intensity.csv"
tamfile <- "data/TAM_DEG.csv"
outdir  <- "results"

lp  <- paste0("LP_0", 1:5)
ipa <- paste0("IPA_LP_0", 1:5)
samples <- c(lp, ipa)

min_detect <- 3
fc_cutoff  <- 2
p_cutoff   <- 0.05
set.seed(20260814)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "figures"), showWarnings = FALSE)
dir.create(file.path(outdir, "enrichment"), showWarnings = FALSE)
dir.create(file.path(outdir, "TAM_overlap"), showWarnings = FALSE)

# ---------- 3. Read and filter ----------
dat <- read_csv(infile, show_col_types = FALSE)
stopifnot("Protein.Group" %in% names(dat), all(samples %in% names(dat)))

dat <- dat %>% mutate(across(all_of(samples), as.numeric))
write_csv(dat, file.path(outdir, "01_raw_matrix.csv"))

keep <- rowSums(!is.na(dat[, lp])) >= min_detect |
        rowSums(!is.na(dat[, ipa])) >= min_detect

dat_f <- dat[keep, ]
write_csv(dat_f, file.path(outdir, "02_filtered_matrix.csv"))

# ---------- 4. log2 + median normalization + imputation ----------
mat <- as.matrix(dat_f[, samples])
rownames(mat) <- dat_f$Protein.Group
mat[mat <= 0] <- NA
mat <- log2(mat)

med <- apply(mat, 2, median, na.rm = TRUE)
mat_n <- sweep(mat, 2, med, "-") + median(med)

impute_left <- function(x, shift = 1.8, width = 0.3) {
  miss <- is.na(x)
  if (!any(miss)) return(x)
  obs <- x[!miss]
  s <- sd(obs, na.rm = TRUE)
  if (!is.finite(s) || s == 0) s <- 0.1
  x[miss] <- rnorm(sum(miss), mean(obs) - shift * s, width * s)
  x
}

mat_i <- apply(mat_n, 2, impute_left)
rownames(mat_i) <- rownames(mat_n)

write_csv(data.frame(Protein.Group = rownames(mat_n), mat_n, check.names = FALSE),
          file.path(outdir, "03_log2_normalized_matrix.csv"))
write_csv(data.frame(Protein.Group = rownames(mat_i), mat_i, check.names = FALSE),
          file.path(outdir, "04_imputed_matrix.csv"))

# ---------- 5. PCA ----------
pca_mat <- mat_i[apply(mat_i, 1, sd) > 0, , drop = FALSE]
pca <- prcomp(t(pca_mat), center = TRUE, scale. = TRUE)
var <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  rownames_to_column("Sample") %>%
  mutate(Group = if_else(Sample %in% ipa, "IPA+LP", "LP"))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
  geom_point(size = 4) +
  stat_ellipse(linewidth = 0.8) +
  theme_classic(base_size = 14) +
  labs(x = sprintf("PC1 (%.1f%%)", var[1]),
       y = sprintf("PC2 (%.1f%%)", var[2]),
       title = "PCA of mouse HCC proteome")

ggsave(file.path(outdir, "figures", "PCA.pdf"), p_pca, 6, 5)
ggsave(file.path(outdir, "figures", "PCA.png"), p_pca, 6, 5, dpi = 300)
write_csv(pca_df, file.path(outdir, "05_PCA_scores.csv"))

# ---------- 6. Differential analysis: IPA+LP vs LP ----------
group <- factor(c(rep("LP", 5), rep("IPA_LP", 5)),
                levels = c("LP", "IPA_LP"))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

fit <- lmFit(mat_i, design)
fit <- contrasts.fit(fit, makeContrasts(IPA_LP - LP, levels = design))
fit <- eBayes(fit)

res <- topTable(fit, number = Inf, sort.by = "none") %>%
  rownames_to_column("Protein.Group") %>%
  rename(log2FC = logFC, P_value = P.Value, FDR = adj.P.Val) %>%
  mutate(FoldChange = 2^log2FC,
         Direction = case_when(
           FoldChange >= fc_cutoff & P_value < p_cutoff ~ "Up",
           FoldChange <= 1 / fc_cutoff & P_value < p_cutoff ~ "Down",
           TRUE ~ "NS"
         ))

# ---------- 7. UniProt annotation ----------
map0 <- tibble(Protein.Group = res$Protein.Group,
               UNIPROT = res$Protein.Group) %>%
  separate_rows(UNIPROT, sep = ";") %>%
  mutate(UNIPROT = str_trim(UNIPROT)) %>%
  distinct()

anno <- AnnotationDbi::select(
  org.Mm.eg.db, keys = unique(map0$UNIPROT), keytype = "UNIPROT",
  columns = c("SYMBOL", "ENTREZID")
)

map <- map0 %>% left_join(anno, by = "UNIPROT") %>% distinct()
anno_group <- map %>%
  group_by(Protein.Group) %>%
  summarise(
    SYMBOL = paste(unique(na.omit(SYMBOL)), collapse = ";"),
    ENTREZID = paste(unique(na.omit(ENTREZID)), collapse = ";"),
    .groups = "drop"
  ) %>%
  mutate(across(c(SYMBOL, ENTREZID), ~na_if(.x, "")))

res <- res %>% left_join(anno_group, by = "Protein.Group")

write_csv(map, file.path(outdir, "06_UniProt_annotation.csv"))
write_csv(res, file.path(outdir, "07_differential_proteins_all.csv"))
write_csv(filter(res, Direction != "NS"),
          file.path(outdir, "08_differential_proteins_significant.csv"))
write_csv(filter(res, Direction == "Up"),
          file.path(outdir, "08a_UP_proteins.csv"))
write_csv(filter(res, Direction == "Down"),
          file.path(outdir, "08b_DOWN_proteins.csv"))

# ---------- 8. Volcano plot ----------
vol <- res %>%
  mutate(mlog10P = -log10(pmax(P_value, 1e-300)),
         Label = if_else(is.na(SYMBOL), Protein.Group,
                         str_extract(SYMBOL, "^[^;]+")))

labs_top <- vol %>% filter(Direction != "NS") %>%
  arrange(P_value) %>% slice_head(n = 15)

p_vol <- ggplot(vol, aes(log2FC, mlog10P, color = Direction)) +
  geom_point(alpha = 0.75, size = 1.7) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) +
  geom_hline(yintercept = -log10(p_cutoff), linetype = 2) +
  geom_text_repel(data = labs_top, aes(label = Label),
                  size = 3, max.overlaps = 30) +
  theme_classic(base_size = 14) +
  labs(x = "log2 Fold Change (IPA+LP / LP)",
       y = "-log10(P value)",
       title = "IPA+LP vs LP")

ggsave(file.path(outdir, "figures", "Volcano.pdf"), p_vol, 7, 6)
ggsave(file.path(outdir, "figures", "Volcano.png"), p_vol, 7, 6, dpi = 300)

# ---------- 9. GO / KEGG enrichment ----------
universe <- unique(na.omit(map$ENTREZID))

get_entrez <- function(direction) {
  ids <- res %>% filter(Direction == direction) %>% pull(Protein.Group)
  map %>% filter(Protein.Group %in% ids, !is.na(ENTREZID)) %>%
    pull(ENTREZID) %>% unique()
}

save_enrich <- function(x, name) {
  tab <- as.data.frame(x)
  write_csv(tab, file.path(outdir, "enrichment", paste0(name, ".csv")))
  if (nrow(tab) == 0) return(invisible(NULL))
  p <- dotplot(x, showCategory = min(15, nrow(tab))) + ggtitle(name)
  ggsave(file.path(outdir, "figures", paste0(name, ".pdf")), p, 8, 6)
  ggsave(file.path(outdir, "figures", paste0(name, ".png")), p, 8, 6, dpi = 300)
}

run_enrich <- function(direction) {
  genes <- get_entrez(direction)
  if (length(genes) < 5) return(invisible(NULL))

  for (ont in c("BP", "CC", "MF")) {
    ego <- enrichGO(
      gene = genes, universe = universe, OrgDb = org.Mm.eg.db,
      keyType = "ENTREZID", ont = ont, pAdjustMethod = "BH",
      pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE
    )
    save_enrich(ego, paste0("GO_", ont, "_", direction))
  }

  ekegg <- enrichKEGG(
    gene = genes, universe = universe, organism = "mmu",
    pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2
  )
  save_enrich(ekegg, paste0("KEGG_", direction))
}

run_enrich("Up")
run_enrich("Down")

# ---------- 10. Proteomics × TAM scRNA-seq overlap ----------
# TAM_DEG.csv recommended columns:
# gene, TAM_subtype, avg_log2FC, p_val_adj
# FC direction should also be IPA+LP vs LP.

if (file.exists(tamfile)) {
  tam <- read_csv(tamfile, show_col_types = FALSE)
  req <- c("gene", "TAM_subtype", "avg_log2FC", "p_val_adj")
  stopifnot(all(req %in% names(tam)))

  tam_sig <- tam %>%
    filter(p_val_adj < 0.05, abs(avg_log2FC) >= 0.25) %>%
    mutate(Direction_scRNA = if_else(avg_log2FC > 0, "Up", "Down"),
           gene_key = toupper(gene))

  prot_gene <- res %>%
    select(Protein.Group, log2FC, FoldChange, P_value, FDR, Direction) %>%
    inner_join(map %>% select(Protein.Group, SYMBOL) %>% filter(!is.na(SYMBOL)),
               by = "Protein.Group") %>%
    mutate(gene_key = toupper(SYMBOL)) %>%
    arrange(P_value) %>%
    distinct(gene_key, .keep_all = TRUE)

  overlap <- prot_gene %>%
    filter(Direction != "NS") %>%
    inner_join(tam_sig, by = "gene_key") %>%
    mutate(Concordance = if_else(Direction == Direction_scRNA,
                                 "Same_direction", "Opposite_direction"))

  same <- overlap %>% filter(Concordance == "Same_direction")

  write_csv(overlap,
            file.path(outdir, "TAM_overlap", "all_shared_genes_proteins.csv"))
  write_csv(same,
            file.path(outdir, "TAM_overlap", "same_direction_overlap.csv"))
  write_csv(filter(same, Direction == "Up"),
            file.path(outdir, "TAM_overlap", "UP_protein_UP_gene.csv"))
  write_csv(filter(same, Direction == "Down"),
            file.path(outdir, "TAM_overlap", "DOWN_protein_DOWN_gene.csv"))

  summary_tab <- same %>%
    count(TAM_subtype, Direction, name = "Overlap_n")

  write_csv(summary_tab,
            file.path(outdir, "TAM_overlap", "overlap_summary.csv"))

  p_ol <- ggplot(summary_tab,
                 aes(TAM_subtype, Overlap_n, fill = Direction)) +
    geom_col(position = "dodge") +
    coord_flip() +
    theme_classic(base_size = 13) +
    labs(x = NULL, y = "Overlapping genes/proteins",
         title = "Proteomics × TAM scRNA-seq")

  ggsave(file.path(outdir, "figures", "TAM_overlap.pdf"), p_ol, 7, 6)
  ggsave(file.path(outdir, "figures", "TAM_overlap.png"),
         p_ol, 7, 6, dpi = 300)
}

# ---------- 11. Session info ----------
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))

message(
  "Done. Significant proteins: ",
  sum(res$Direction == "Up"), " Up / ",
  sum(res$Direction == "Down"), " Down."
)
