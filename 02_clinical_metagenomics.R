# 02_clinical_metagenomics.R
# Clinical fecal metagenomic analysis for HCC cohort (R vs NR)
#
# Main analyses:
# 1. Alpha diversity: Shannon and inverse Simpson
# 2. Beta diversity: Bray-Curtis NMDS + stress
# 3. Taxonomic composition: genus- and species-level stacked bar plots
# 4. LEfSe across all taxonomic levels + cladogram (LDA > 2.0)
# 5. Bacterial species-level LEfSe (LDA > 2.5)
# 6. Bacterial functional clustering / enrichment analysis
#
# -------------------------
# REQUIRED INPUT FILES
# -------------------------
# 1) metadata.tsv
#    SampleID    Response
#    R_01        R
#    NR_01       NR
#
# 2) taxa_abundance.tsv
#    First column = FeatureID; remaining columns = samples
#    Abundance can be counts or non-negative abundance values.
#    Example:
#    FeatureID   R_01   R_02   NR_01 ...
#    F001        12     8      1
#
# 3) taxonomy.tsv
#    FeatureID   Kingdom   Phylum   Class   Order   Family   Genus   Species
#
# OPTIONAL FUNCTION INPUTS
# 4) kegg_ko_abundance.tsv
#    First column = KO; remaining columns = samples
#
# 5) ko_to_pathway.tsv
#    pathway    KO
#    ko04142    Kxxxxx
#
# 6) kegg_pathway_abundance.tsv
#    First column = Pathway; remaining columns = samples
#
# Notes:
# - Response must be "R" or "NR".
# - The script assumes samples are columns in abundance matrices.
# - LEfSe uses microbiomeMarker::run_lefse().
# - If taxonomy labels contain prefixes such as k__ / p__ / g__, they are retained.

# ============================================================
# 0. Package installation and loading
# ============================================================
cran_pkgs <- c(
  "tidyverse", "vegan", "phyloseq", "ggpubr",
  "scales", "patchwork", "pheatmap", "RColorBrewer"
)

install_if_missing <- function(pkgs) {
  installed <- rownames(installed.packages())
  miss <- setdiff(pkgs, installed)
  if (length(miss) > 0) install.packages(miss)
}
install_if_missing(setdiff(cran_pkgs, c("phyloseq")))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("phyloseq", quietly = TRUE)) BiocManager::install("phyloseq", ask = FALSE)
if (!requireNamespace("microbiomeMarker", quietly = TRUE)) {
  BiocManager::install("microbiomeMarker", ask = FALSE)
}
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  BiocManager::install("clusterProfiler", ask = FALSE)
}

library(tidyverse)
library(vegan)
library(phyloseq)
library(ggpubr)
library(scales)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(microbiomeMarker)
library(clusterProfiler)

# ============================================================
# 1. Paths and parameters
# ============================================================
metadata_file <- "metadata.tsv"
taxa_abundance_file <- "taxa_abundance.tsv"
taxonomy_file <- "taxonomy.tsv"

ko_abundance_file <- "kegg_ko_abundance.tsv"
ko_to_pathway_file <- "ko_to_pathway.tsv"
pathway_abundance_file <- "kegg_pathway_abundance.tsv"

outdir <- "clinical_metagenomics_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

group_col <- "Response"

# Number of taxa shown in composition plots
top_genus_n <- 15
top_species_n <- 20

# LEfSe thresholds
lefse_all_lda <- 2.0
lefse_species_lda <- 2.5
lefse_kw_p <- 0.05
lefse_wilcoxon_p <- 0.05

set.seed(2026)

# ============================================================
# 2. Read data
# ============================================================
metadata <- read.delim(
  metadata_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("SampleID", group_col) %in% colnames(metadata))) {
  stop("metadata.tsv must contain SampleID and Response columns.")
}

metadata <- metadata %>%
  mutate(
    SampleID = as.character(SampleID),
    Response = factor(toupper(trimws(Response)), levels = c("NR", "R"))
  )

abund_raw <- read.delim(
  taxa_abundance_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxonomy <- read.delim(
  taxonomy_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"FeatureID" %in% colnames(abund_raw)) stop("taxa_abundance.tsv needs FeatureID.")
if (!"FeatureID" %in% colnames(taxonomy)) stop("taxonomy.tsv needs FeatureID.")

# Keep only samples present in both metadata and abundance table
sample_ids <- intersect(metadata$SampleID, colnames(abund_raw))
if (length(sample_ids) < 2) stop("Too few matched samples between metadata and abundance matrix.")

metadata <- metadata %>%
  filter(SampleID %in% sample_ids) %>%
  arrange(match(SampleID, sample_ids))

abund <- abund_raw %>%
  select(FeatureID, all_of(metadata$SampleID))

# Numeric matrix: taxa x samples
otu_mat <- as.matrix(abund[, -1, drop = FALSE])
rownames(otu_mat) <- abund$FeatureID
storage.mode(otu_mat) <- "numeric"
otu_mat[is.na(otu_mat)] <- 0
otu_mat[otu_mat < 0] <- 0

# Match taxonomy to abundance features
taxonomy <- taxonomy %>%
  filter(FeatureID %in% rownames(otu_mat)) %>%
  distinct(FeatureID, .keep_all = TRUE)

common_features <- intersect(rownames(otu_mat), taxonomy$FeatureID)
otu_mat <- otu_mat[common_features, , drop = FALSE]
taxonomy <- taxonomy[match(common_features, taxonomy$FeatureID), , drop = FALSE]

# Ensure standard taxonomy columns exist
tax_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
for (x in tax_ranks) {
  if (!x %in% colnames(taxonomy)) taxonomy[[x]] <- NA_character_
}

tax_mat <- as.matrix(taxonomy[, tax_ranks, drop = FALSE])
rownames(tax_mat) <- taxonomy$FeatureID

meta_df <- as.data.frame(metadata)
rownames(meta_df) <- meta_df$SampleID

ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  tax_table(tax_mat),
  sample_data(meta_df)
)

# Remove zero-sum taxa/samples
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps <- prune_samples(sample_sums(ps) > 0, ps)

# Relative abundance object
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

# ============================================================
# 3. Alpha diversity: Shannon and inverse Simpson
# ============================================================
species_sample <- t(as(otu_table(ps), "matrix"))

alpha_df <- data.frame(
  SampleID = rownames(species_sample),
  Shannon = vegan::diversity(species_sample, index = "shannon"),
  InvSimpson = vegan::diversity(species_sample, index = "invsimpson"),
  stringsAsFactors = FALSE
) %>%
  left_join(metadata, by = "SampleID")

write.csv(alpha_df, file.path(outdir, "alpha_diversity_Shannon_InvSimpson.csv"),
          row.names = FALSE)

alpha_stats <- bind_rows(
  wilcox.test(Shannon ~ Response, data = alpha_df, exact = FALSE) %>%
    broom::tidy() %>%
    mutate(Index = "Shannon"),
  wilcox.test(InvSimpson ~ Response, data = alpha_df, exact = FALSE) %>%
    broom::tidy() %>%
    mutate(Index = "InvSimpson")
)
write.csv(alpha_stats, file.path(outdir, "alpha_diversity_statistics.csv"),
          row.names = FALSE)

p_shannon <- ggplot(alpha_df, aes(x = Response, y = Shannon)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  theme_classic(base_size = 13) +
  labs(x = NULL, y = "Shannon index")

p_invsimpson <- ggplot(alpha_df, aes(x = Response, y = InvSimpson)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  theme_classic(base_size = 13) +
  labs(x = NULL, y = "Inverse Simpson index")

ggsave(file.path(outdir, "Alpha_Shannon.pdf"), p_shannon, width = 4.5, height = 4.5)
ggsave(file.path(outdir, "Alpha_InvSimpson.pdf"), p_invsimpson, width = 4.5, height = 4.5)

# ============================================================
# 4. NMDS: Bray-Curtis + STRESS
# ============================================================
# Use relative abundance and sample x taxa matrix
nmds_mat <- t(as(otu_table(ps_rel), "matrix"))

nmds <- vegan::metaMDS(
  nmds_mat,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE,
  trace = FALSE
)

stress_value <- nmds$stress
writeLines(
  paste0("NMDS stress = ", signif(stress_value, 5)),
  file.path(outdir, "NMDS_stress.txt")
)

nmds_scores <- as.data.frame(vegan::scores(nmds, display = "sites"))
nmds_scores$SampleID <- rownames(nmds_scores)
nmds_scores <- nmds_scores %>% left_join(metadata, by = "SampleID")

write.csv(nmds_scores, file.path(outdir, "NMDS_coordinates.csv"), row.names = FALSE)

# Optional PERMANOVA, useful for reporting global group separation
bray_dist <- vegan::vegdist(nmds_mat, method = "bray")
perm <- vegan::adonis2(bray_dist ~ Response, data = metadata, permutations = 999)
capture.output(perm, file = file.path(outdir, "NMDS_PERMANOVA.txt"))

p_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, shape = Response)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(aes(group = Response), type = "t", level = 0.95,
               linewidth = 0.7, show.legend = FALSE) +
  theme_classic(base_size = 13) +
  labs(
    x = "NMDS1",
    y = "NMDS2",
    subtitle = paste0("Bray-Curtis; stress = ", signif(stress_value, 3))
  )

ggsave(file.path(outdir, "NMDS_BrayCurtis.pdf"), p_nmds, width = 6, height = 5)

# ============================================================
# 5. Taxonomic composition stacked bar plots
# ============================================================
make_composition_plot <- function(ps_obj, rank, top_n, outfile) {

  ps_rank <- tax_glom(ps_obj, taxrank = rank, NArm = FALSE)
  ps_rank <- transform_sample_counts(ps_rank, function(x) x / sum(x))

  df <- psmelt(ps_rank)

  # Replace missing/blank taxonomy labels
  df[[rank]] <- as.character(df[[rank]])
  df[[rank]][is.na(df[[rank]]) | trimws(df[[rank]]) == ""] <- "Unclassified"

  mean_abund <- df %>%
    group_by(.data[[rank]]) %>%
    summarise(mean_abundance = mean(Abundance), .groups = "drop") %>%
    arrange(desc(mean_abundance))

  top_taxa <- head(mean_abund[[rank]], top_n)

  df <- df %>%
    mutate(
      Taxon = ifelse(.data[[rank]] %in% top_taxa, .data[[rank]], "Others")
    ) %>%
    group_by(Sample, Response, Taxon) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    mutate(Percentage = Abundance * 100)

  write.csv(
    df,
    file.path(outdir, paste0("composition_", tolower(rank), "_long.csv")),
    row.names = FALSE
  )

  p <- ggplot(df, aes(x = Sample, y = Percentage, fill = Taxon)) +
    geom_col(width = 0.95) +
    facet_grid(~Response, scales = "free_x", space = "free_x") +
    scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      legend.title = element_blank(),
      panel.spacing = unit(0.6, "lines")
    ) +
    labs(x = NULL, y = "Relative abundance")

  ggsave(file.path(outdir, outfile), p, width = 14, height = 6)
  p
}

p_genus <- make_composition_plot(
  ps,
  rank = "Genus",
  top_n = top_genus_n,
  outfile = "Composition_Genus_stacked_bar.pdf"
)

p_species <- make_composition_plot(
  ps,
  rank = "Species",
  top_n = top_species_n,
  outfile = "Composition_Species_stacked_bar.pdf"
)

# ============================================================
# 6. LEfSe: all taxonomic levels, LDA > 2.0 + cladogram
# ============================================================
# microbiomeMarker documentation supports taxa_rank = "all".
# CPM normalization is used before LEfSe.
lefse_all <- microbiomeMarker::run_lefse(
  ps = ps,
  group = group_col,
  taxa_rank = "all",
  transform = "identity",
  norm = "CPM",
  kw_cutoff = lefse_kw_p,
  wilcoxon_cutoff = lefse_wilcoxon_p,
  lda_cutoff = lefse_all_lda,
  bootstrap_n = 30,
  multigrp_strat = FALSE
)

lefse_all_table <- as.data.frame(microbiomeMarker::marker_table(lefse_all))
write.csv(
  lefse_all_table,
  file.path(outdir, "LEfSe_all_taxonomic_levels_LDA2.csv"),
  row.names = FALSE
)

p_cladogram <- microbiomeMarker::plot_cladogram(
  lefse_all,
  only_marker = FALSE
)

ggsave(
  file.path(outdir, "LEfSe_all_levels_cladogram_LDA2.pdf"),
  p_cladogram,
  width = 10,
  height = 10
)

# Also save effect-size bar plot
p_lefse_all_bar <- microbiomeMarker::plot_ef_bar(lefse_all)
ggsave(
  file.path(outdir, "LEfSe_all_levels_LDA2_bar.pdf"),
  p_lefse_all_bar,
  width = 8,
  height = 8
)

# ============================================================
# 7. Bacterial species-level LEfSe, LDA > 2.5
# ============================================================
taxdf <- as.data.frame(tax_table(ps))
taxdf$FeatureID <- rownames(taxdf)

bacterial_features <- taxdf %>%
  filter(
    !is.na(Kingdom),
    grepl("Bacteria", Kingdom, ignore.case = TRUE)
  ) %>%
  pull(FeatureID)

if (length(bacterial_features) > 0) {

  ps_bacteria <- prune_taxa(taxa_names(ps) %in% bacterial_features, ps)

  lefse_species <- microbiomeMarker::run_lefse(
    ps = ps_bacteria,
    group = group_col,
    taxa_rank = "Species",
    transform = "identity",
    norm = "CPM",
    kw_cutoff = lefse_kw_p,
    wilcoxon_cutoff = lefse_wilcoxon_p,
    lda_cutoff = lefse_species_lda,
    bootstrap_n = 30,
    multigrp_strat = FALSE
  )

  lefse_species_table <- as.data.frame(
    microbiomeMarker::marker_table(lefse_species)
  )

  write.csv(
    lefse_species_table,
    file.path(outdir, "LEfSe_bacterial_species_LDA2.5.csv"),
    row.names = FALSE
  )

  p_lefse_species <- microbiomeMarker::plot_ef_bar(lefse_species)
  ggsave(
    file.path(outdir, "LEfSe_bacterial_species_LDA2.5_bar.pdf"),
    p_lefse_species,
    width = 8,
    height = 8
  )
}

# ============================================================
# 8. Functional analysis: differential KEGG pathways + clustering
# ============================================================
if (file.exists(pathway_abundance_file)) {

  pathway_raw <- read.delim(
    pathway_abundance_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  pathway_id_col <- colnames(pathway_raw)[1]
  pathway_ids <- pathway_raw[[1]]

  pathway_samples <- intersect(metadata$SampleID, colnames(pathway_raw))
  pathway_mat <- as.matrix(pathway_raw[, pathway_samples, drop = FALSE])
  rownames(pathway_mat) <- pathway_ids
  storage.mode(pathway_mat) <- "numeric"
  pathway_mat[is.na(pathway_mat)] <- 0

  # Relative abundance by sample
  col_sums <- colSums(pathway_mat)
  col_sums[col_sums == 0] <- 1
  pathway_rel <- sweep(pathway_mat, 2, col_sums, "/")

  # Differential pathway analysis: Wilcoxon R vs NR
  meta_sub <- metadata %>%
    filter(SampleID %in% pathway_samples) %>%
    arrange(match(SampleID, pathway_samples))

  diff_pathway <- lapply(rownames(pathway_rel), function(pathway) {

    x <- as.numeric(pathway_rel[pathway, meta_sub$SampleID])
    g <- meta_sub$Response

    p <- tryCatch(
      wilcox.test(x ~ g, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )

    mean_R <- mean(x[g == "R"], na.rm = TRUE)
    mean_NR <- mean(x[g == "NR"], na.rm = TRUE)

    data.frame(
      Pathway = pathway,
      mean_R = mean_R,
      mean_NR = mean_NR,
      log2FC_R_vs_NR = log2((mean_R + 1e-10) / (mean_NR + 1e-10)),
      P_value = p
    )
  }) %>%
    bind_rows() %>%
    mutate(FDR = p.adjust(P_value, method = "BH")) %>%
    arrange(P_value)

  write.csv(
    diff_pathway,
    file.path(outdir, "KEGG_pathway_differential_analysis.csv"),
    row.names = FALSE
  )

  # Top variable pathways for hierarchical clustering heatmap
  pathway_var <- apply(pathway_rel, 1, var, na.rm = TRUE)
  top_pathways <- names(sort(pathway_var, decreasing = TRUE))[
    seq_len(min(30, length(pathway_var)))
  ]

  heat_mat <- pathway_rel[top_pathways, meta_sub$SampleID, drop = FALSE]
  heat_mat <- t(scale(t(heat_mat)))
  heat_mat[!is.finite(heat_mat)] <- 0

  ann_col <- data.frame(Response = meta_sub$Response)
  rownames(ann_col) <- meta_sub$SampleID

  pdf(file.path(outdir, "KEGG_pathway_hierarchical_clustering_heatmap.pdf"),
      width = 10, height = 10)
  pheatmap(
    heat_mat,
    annotation_col = ann_col,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_colnames = FALSE,
    fontsize_row = 7,
    border_color = NA,
    main = "Top variable KEGG pathways"
  )
  dev.off()
}

# ============================================================
# 9. Functional enrichment from differential KOs (optional)
# ============================================================
if (file.exists(ko_abundance_file) && file.exists(ko_to_pathway_file)) {

  ko_raw <- read.delim(
    ko_abundance_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  ko_ids <- ko_raw[[1]]
  ko_samples <- intersect(metadata$SampleID, colnames(ko_raw))

  ko_mat <- as.matrix(ko_raw[, ko_samples, drop = FALSE])
  rownames(ko_mat) <- ko_ids
  storage.mode(ko_mat) <- "numeric"
  ko_mat[is.na(ko_mat)] <- 0

  meta_ko <- metadata %>%
    filter(SampleID %in% ko_samples) %>%
    arrange(match(SampleID, ko_samples))

  ko_diff <- lapply(rownames(ko_mat), function(ko) {

    x <- as.numeric(ko_mat[ko, meta_ko$SampleID])
    g <- meta_ko$Response

    p <- tryCatch(
      wilcox.test(x ~ g, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )

    mean_R <- mean(x[g == "R"], na.rm = TRUE)
    mean_NR <- mean(x[g == "NR"], na.rm = TRUE)

    data.frame(
      KO = ko,
      mean_R = mean_R,
      mean_NR = mean_NR,
      log2FC_R_vs_NR = log2((mean_R + 1e-10) / (mean_NR + 1e-10)),
      P_value = p
    )
  }) %>%
    bind_rows() %>%
    mutate(FDR = p.adjust(P_value, method = "BH"))

  write.csv(
    ko_diff,
    file.path(outdir, "KEGG_KO_differential_analysis.csv"),
    row.names = FALSE
  )

  # Define differential KOs; modify threshold if manuscript uses another rule
  sig_ko <- ko_diff %>%
    filter(!is.na(P_value), P_value < 0.05, abs(log2FC_R_vs_NR) > log2(1.2)) %>%
    pull(KO)

  term2gene <- read.delim(
    ko_to_pathway_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  if (!all(c("pathway", "KO") %in% colnames(term2gene))) {
    stop("ko_to_pathway.tsv must contain columns named pathway and KO.")
  }

  if (length(sig_ko) > 0) {
    enrich_res <- clusterProfiler::enricher(
      gene = sig_ko,
      universe = rownames(ko_mat),
      TERM2GENE = term2gene[, c("pathway", "KO")],
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )

    enrich_df <- as.data.frame(enrich_res)
    write.csv(
      enrich_df,
      file.path(outdir, "KEGG_KO_pathway_enrichment.csv"),
      row.names = FALSE
    )

    if (nrow(enrich_df) > 0) {
      p_enrich <- dotplot(enrich_res, showCategory = min(20, nrow(enrich_df))) +
        ggtitle("KEGG functional enrichment")
      ggsave(
        file.path(outdir, "KEGG_KO_pathway_enrichment_dotplot.pdf"),
        p_enrich,
        width = 8,
        height = 6
      )
    }
  }
}

# ============================================================
# 10. Session information
# ============================================================
capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

message("Clinical metagenomics analysis completed.")
message("Results saved to: ", outdir)
