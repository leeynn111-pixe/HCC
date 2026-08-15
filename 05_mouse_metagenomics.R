# 05_mouse_metagenomics.R
# Mouse fecal metagenomic analysis
#
# Main analyses:
#   1. Bray-Curtis PCoA
#   2. PERMANOVA (999 permutations)
#   3. Bacterial species-level LEfSe (LDA > 3.0)
#   4. Bacterial functional clustering and KEGG enrichment
#   5. Correlation between C. butyricum and C. sporogenes abundance
#
# ============================================================
# REQUIRED INPUT FILES
# ============================================================
#
# 1) mouse_metadata.tsv
#    SampleID    Group
#    LP_01       LP
#    CB_LP_01    CB_LP
#
# 2) mouse_taxa_abundance.tsv
#    First column: FeatureID
#    Remaining columns: samples
#    Values: non-negative abundance/count data
#
# 3) mouse_taxonomy.tsv
#    FeatureID    Kingdom    Phylum    Class    Order    Family    Genus    Species
#
# OPTIONAL FUNCTION FILES
#
# 4) mouse_kegg_pathway_abundance.tsv
#    First column: Pathway
#    Remaining columns: samples
#
# 5) mouse_kegg_ko_abundance.tsv
#    First column: KO
#    Remaining columns: samples
#
# 6) ko_to_pathway.tsv
#    pathway    KO
#
# IMPORTANT:
# - "Group" can contain 2 or more experimental groups.
# - For LEfSe, microbiomeMarker::run_lefse() is used.
# - Functional differential analysis below assumes TWO groups.
#   If >2 groups are present, Kruskal-Wallis is used for pathway screening.
# - Species names should be checked against your taxonomy table.
#
# ============================================================
# 0. Packages
# ============================================================

cran_pkgs <- c(
  "tidyverse",
  "vegan",
  "ape",
  "ggpubr",
  "pheatmap",
  "RColorBrewer",
  "scales",
  "broom"
)

install_cran_if_missing <- function(pkgs) {
  installed <- rownames(installed.packages())
  missing <- setdiff(pkgs, installed)
  if (length(missing) > 0) {
    install.packages(missing)
  }
}

install_cran_if_missing(cran_pkgs)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c(
  "phyloseq",
  "microbiomeMarker",
  "clusterProfiler",
  "enrichplot"
)

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

library(tidyverse)
library(vegan)
library(ape)
library(phyloseq)
library(microbiomeMarker)
library(clusterProfiler)
library(enrichplot)
library(ggpubr)
library(pheatmap)
library(RColorBrewer)
library(scales)
library(broom)

# ============================================================
# 1. Files and parameters
# ============================================================

metadata_file       <- "mouse_metadata.tsv"
taxa_abundance_file <- "mouse_taxa_abundance.tsv"
taxonomy_file       <- "mouse_taxonomy.tsv"

pathway_file        <- "mouse_kegg_pathway_abundance.tsv"
ko_file             <- "mouse_kegg_ko_abundance.tsv"
ko2pathway_file     <- "ko_to_pathway.tsv"

outdir <- "mouse_metagenomics_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

group_col <- "Group"

# PERMANOVA
permutations_n <- 999

# LEfSe
lefse_lda_cutoff <- 3.0
lefse_kw_cutoff <- 0.05
lefse_wilcoxon_cutoff <- 0.05

# Species matching.
# Modify these regular expressions if your taxonomy table uses another naming format.
cb_pattern <- "(Clostridium[_ ]butyricum|C[.]?[_ ]butyricum)"
cs_pattern <- "(Clostridium[_ ]sporogenes|C[.]?[_ ]sporogenes)"

# Functional heatmap
top_function_n <- 30

set.seed(2026)

# ============================================================
# 2. Read metadata / taxonomy / abundance
# ============================================================

metadata <- read.delim(
  metadata_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("SampleID", group_col) %in% colnames(metadata))) {
  stop("mouse_metadata.tsv must contain SampleID and Group columns.")
}

metadata <- metadata %>%
  mutate(
    SampleID = as.character(SampleID),
    Group = factor(trimws(as.character(Group)))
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

if (!"FeatureID" %in% colnames(abund_raw)) {
  stop("mouse_taxa_abundance.tsv must contain FeatureID.")
}

if (!"FeatureID" %in% colnames(taxonomy)) {
  stop("mouse_taxonomy.tsv must contain FeatureID.")
}

# Match samples
sample_ids <- intersect(metadata$SampleID, colnames(abund_raw))

if (length(sample_ids) < 3) {
  stop("Too few matched samples between metadata and abundance matrix.")
}

metadata <- metadata %>%
  filter(SampleID %in% sample_ids)

# Keep the metadata order in abundance matrix
sample_ids <- metadata$SampleID

abund <- abund_raw %>%
  select(FeatureID, all_of(sample_ids))

otu_mat <- as.matrix(abund[, -1, drop = FALSE])
rownames(otu_mat) <- abund$FeatureID
storage.mode(otu_mat) <- "numeric"

otu_mat[is.na(otu_mat)] <- 0
otu_mat[otu_mat < 0] <- 0

# Standard taxonomy ranks
tax_ranks <- c(
  "Kingdom", "Phylum", "Class",
  "Order", "Family", "Genus", "Species"
)

for (rank in tax_ranks) {
  if (!rank %in% colnames(taxonomy)) {
    taxonomy[[rank]] <- NA_character_
  }
}

# Match features
taxonomy <- taxonomy %>%
  distinct(FeatureID, .keep_all = TRUE)

common_features <- intersect(rownames(otu_mat), taxonomy$FeatureID)

otu_mat <- otu_mat[common_features, , drop = FALSE]
taxonomy <- taxonomy[
  match(common_features, taxonomy$FeatureID),
  ,
  drop = FALSE
]

tax_mat <- as.matrix(
  taxonomy[, tax_ranks, drop = FALSE]
)

rownames(tax_mat) <- taxonomy$FeatureID

meta_df <- as.data.frame(metadata)
rownames(meta_df) <- meta_df$SampleID

ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  tax_table(tax_mat),
  sample_data(meta_df)
)

ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps <- prune_samples(sample_sums(ps) > 0, ps)

# Relative abundance
ps_rel <- transform_sample_counts(
  ps,
  function(x) x / sum(x)
)

# ============================================================
# 3. Bray-Curtis PCoA
# ============================================================

sample_taxa_rel <- t(as(otu_table(ps_rel), "matrix"))

bray_dist <- vegan::vegdist(
  sample_taxa_rel,
  method = "bray"
)

# Classical PCoA
pcoa_res <- ape::pcoa(bray_dist)

pcoa_df <- as.data.frame(
  pcoa_res$vectors[, 1:2, drop = FALSE]
)

colnames(pcoa_df)[1:2] <- c("PCoA1", "PCoA2")
pcoa_df$SampleID <- rownames(pcoa_df)

pcoa_df <- pcoa_df %>%
  left_join(metadata, by = "SampleID")

# Percentage variance explained
eig_rel <- pcoa_res$values$Relative_eig
pc1_var <- eig_rel[1] * 100
pc2_var <- eig_rel[2] * 100

write.csv(
  pcoa_df,
  file.path(outdir, "PCoA_BrayCurtis_coordinates.csv"),
  row.names = FALSE
)

# ============================================================
# 4. PERMANOVA
# ============================================================

metadata_perm <- metadata %>%
  filter(SampleID %in% rownames(sample_taxa_rel)) %>%
  arrange(match(SampleID, rownames(sample_taxa_rel)))

# Important: distance matrix and metadata must have identical sample order
sample_taxa_rel_perm <- sample_taxa_rel[
  metadata_perm$SampleID,
  ,
  drop = FALSE
]

bray_perm <- vegan::vegdist(
  sample_taxa_rel_perm,
  method = "bray"
)

permanova_formula <- as.formula(
  paste0("bray_perm ~ ", group_col)
)

permanova_res <- vegan::adonis2(
  permanova_formula,
  data = metadata_perm,
  permutations = permutations_n
)

capture.output(
  permanova_res,
  file = file.path(outdir, "PCoA_PERMANOVA_999permutations.txt")
)

permanova_df <- as.data.frame(permanova_res)
permanova_df$Term <- rownames(permanova_df)

write.csv(
  permanova_df,
  file.path(outdir, "PCoA_PERMANOVA_results.csv"),
  row.names = FALSE
)

# Extract PERMANOVA p and R2 for plot subtitle
perm_R2 <- permanova_df$R2[1]
perm_p <- permanova_df$`Pr(>F)`[1]

p_pcoa <- ggplot(
  pcoa_df,
  aes(
    x = PCoA1,
    y = PCoA2,
    shape = .data[[group_col]]
  )
) +
  geom_point(size = 3.5, alpha = 0.9) +
  stat_ellipse(
    aes(group = .data[[group_col]]),
    type = "t",
    level = 0.95,
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = paste0("PCoA1 (", round(pc1_var, 1), "%)"),
    y = paste0("PCoA2 (", round(pc2_var, 1), "%)"),
    shape = "Group",
    subtitle = paste0(
      "Bray-Curtis PERMANOVA: R² = ",
      signif(perm_R2, 3),
      ", P = ",
      signif(perm_p, 3)
    )
  )

ggsave(
  file.path(outdir, "PCoA_BrayCurtis_PERMANOVA.pdf"),
  p_pcoa,
  width = 6.3,
  height = 5.3
)

ggsave(
  file.path(outdir, "PCoA_BrayCurtis_PERMANOVA.png"),
  p_pcoa,
  width = 6.3,
  height = 5.3,
  dpi = 300
)

# Optional dispersion test:
# PERMANOVA can be influenced by differences in within-group dispersion.
disp <- vegan::betadisper(
  bray_perm,
  group = metadata_perm[[group_col]]
)

disp_test <- vegan::permutest(
  disp,
  permutations = permutations_n
)

capture.output(
  disp_test,
  file = file.path(outdir, "PERMDISP_999permutations.txt")
)

# ============================================================
# 5. Bacterial species-level LEfSe, LDA > 3
# ============================================================

taxdf <- as.data.frame(tax_table(ps))
taxdf$FeatureID <- rownames(taxdf)

# Retain bacterial features only
bacterial_features <- taxdf %>%
  filter(
    !is.na(Kingdom),
    grepl("Bacteria", Kingdom, ignore.case = TRUE)
  ) %>%
  pull(FeatureID)

if (length(bacterial_features) == 0) {
  warning(
    "No bacterial features were identified from Kingdom. ",
    "Check taxonomy labels such as Bacteria/k__Bacteria."
  )
} else {

  ps_bacteria <- prune_taxa(
    taxa_names(ps) %in% bacterial_features,
    ps
  )

  # Remove features without valid species annotation
  tax_bac <- as.data.frame(tax_table(ps_bacteria))

  valid_species <- rownames(tax_bac)[
    !is.na(tax_bac$Species) &
      trimws(as.character(tax_bac$Species)) != "" &
      !grepl(
        "unclassified|uncultured|unknown",
        as.character(tax_bac$Species),
        ignore.case = TRUE
      )
  ]

  ps_bacteria_species <- prune_taxa(
    taxa_names(ps_bacteria) %in% valid_species,
    ps_bacteria
  )

  if (ntaxa(ps_bacteria_species) > 0) {

    lefse_species <- microbiomeMarker::run_lefse(
      ps = ps_bacteria_species,
      group = group_col,
      taxa_rank = "Species",
      transform = "identity",
      norm = "CPM",
      kw_cutoff = lefse_kw_cutoff,
      wilcoxon_cutoff = lefse_wilcoxon_cutoff,
      lda_cutoff = lefse_lda_cutoff,
      bootstrap_n = 30,
      multigrp_strat = FALSE
    )

    lefse_species_table <- as.data.frame(
      microbiomeMarker::marker_table(lefse_species)
    )

    write.csv(
      lefse_species_table,
      file.path(
        outdir,
        "LEfSe_bacterial_species_LDA3.csv"
      ),
      row.names = FALSE
    )

    if (nrow(lefse_species_table) > 0) {

      p_lefse <- microbiomeMarker::plot_ef_bar(
        lefse_species
      )

      ggsave(
        file.path(
          outdir,
          "LEfSe_bacterial_species_LDA3_bar.pdf"
        ),
        p_lefse,
        width = 8,
        height = 8
      )

      ggsave(
        file.path(
          outdir,
          "LEfSe_bacterial_species_LDA3_bar.png"
        ),
        p_lefse,
        width = 8,
        height = 8,
        dpi = 300
      )
    }

  } else {
    warning("No valid bacterial species remained after filtering.")
  }
}

# ============================================================
# 6. Functional clustering: KEGG pathway abundance
# ============================================================

if (file.exists(pathway_file)) {

  pathway_raw <- read.delim(
    pathway_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  pathway_ids <- as.character(pathway_raw[[1]])
  pathway_samples <- intersect(
    metadata$SampleID,
    colnames(pathway_raw)
  )

  pathway_mat <- as.matrix(
    pathway_raw[, pathway_samples, drop = FALSE]
  )

  rownames(pathway_mat) <- pathway_ids
  storage.mode(pathway_mat) <- "numeric"

  pathway_mat[is.na(pathway_mat)] <- 0
  pathway_mat[pathway_mat < 0] <- 0

  # Relative abundance normalization by sample
  cs <- colSums(pathway_mat)
  cs[cs == 0] <- 1

  pathway_rel <- sweep(
    pathway_mat,
    2,
    cs,
    "/"
  )

  meta_func <- metadata %>%
    filter(SampleID %in% pathway_samples) %>%
    arrange(match(SampleID, pathway_samples))

  pathway_rel <- pathway_rel[
    ,
    meta_func$SampleID,
    drop = FALSE
  ]

  group_levels <- levels(droplevels(meta_func$Group))

  # --------------------------------------------
  # 6A. Differential functional pathways
  # --------------------------------------------

  pathway_diff <- lapply(
    rownames(pathway_rel),
    function(pathway) {

      x <- as.numeric(
        pathway_rel[pathway, meta_func$SampleID]
      )

      g <- droplevels(meta_func$Group)

      if (nlevels(g) == 2) {

        lev1 <- levels(g)[1]
        lev2 <- levels(g)[2]

        mean1 <- mean(x[g == lev1], na.rm = TRUE)
        mean2 <- mean(x[g == lev2], na.rm = TRUE)

        p <- tryCatch(
          wilcox.test(x ~ g, exact = FALSE)$p.value,
          error = function(e) NA_real_
        )

        data.frame(
          Pathway = pathway,
          Test = "Wilcoxon",
          Group1 = lev1,
          Group2 = lev2,
          Mean_Group1 = mean1,
          Mean_Group2 = mean2,
          log2FC_Group2_vs_Group1 =
            log2((mean2 + 1e-10) / (mean1 + 1e-10)),
          P_value = p
        )

      } else {

        p <- tryCatch(
          kruskal.test(x ~ g)$p.value,
          error = function(e) NA_real_
        )

        data.frame(
          Pathway = pathway,
          Test = "Kruskal-Wallis",
          Group1 = NA,
          Group2 = NA,
          Mean_Group1 = NA,
          Mean_Group2 = NA,
          log2FC_Group2_vs_Group1 = NA,
          P_value = p
        )
      }
    }
  ) %>%
    bind_rows() %>%
    mutate(
      FDR = p.adjust(P_value, method = "BH")
    ) %>%
    arrange(P_value)

  write.csv(
    pathway_diff,
    file.path(
      outdir,
      "KEGG_pathway_differential_analysis.csv"
    ),
    row.names = FALSE
  )

  # --------------------------------------------
  # 6B. Hierarchical clustering heatmap
  # --------------------------------------------

  pathway_var <- apply(
    pathway_rel,
    1,
    var,
    na.rm = TRUE
  )

  pathway_var <- pathway_var[
    is.finite(pathway_var)
  ]

  top_pathways <- names(
    sort(
      pathway_var,
      decreasing = TRUE
    )
  )[
    seq_len(
      min(
        top_function_n,
        length(pathway_var)
      )
    )
  ]

  if (length(top_pathways) > 1) {

    heat_mat <- pathway_rel[
      top_pathways,
      meta_func$SampleID,
      drop = FALSE
    ]

    # Row-wise Z-score
    heat_z <- t(
      scale(
        t(heat_mat)
      )
    )

    heat_z[!is.finite(heat_z)] <- 0

    ann_col <- data.frame(
      Group = meta_func$Group
    )
    rownames(ann_col) <- meta_func$SampleID

    pdf(
      file.path(
        outdir,
        "KEGG_function_hierarchical_clustering_heatmap.pdf"
      ),
      width = 10,
      height = 10
    )

    pheatmap(
      heat_z,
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
}

# ============================================================
# 7. KO -> KEGG pathway enrichment
# ============================================================

if (
  file.exists(ko_file) &&
  file.exists(ko2pathway_file)
) {

  ko_raw <- read.delim(
    ko_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  ko_ids <- as.character(ko_raw[[1]])

  ko_samples <- intersect(
    metadata$SampleID,
    colnames(ko_raw)
  )

  ko_mat <- as.matrix(
    ko_raw[, ko_samples, drop = FALSE]
  )

  rownames(ko_mat) <- ko_ids
  storage.mode(ko_mat) <- "numeric"

  ko_mat[is.na(ko_mat)] <- 0
  ko_mat[ko_mat < 0] <- 0

  meta_ko <- metadata %>%
    filter(SampleID %in% ko_samples) %>%
    arrange(match(SampleID, ko_samples))

  ko_mat <- ko_mat[
    ,
    meta_ko$SampleID,
    drop = FALSE
  ]

  g <- droplevels(meta_ko$Group)

  if (nlevels(g) == 2) {

    lev1 <- levels(g)[1]
    lev2 <- levels(g)[2]

    ko_diff <- lapply(
      rownames(ko_mat),
      function(ko) {

        x <- as.numeric(
          ko_mat[ko, meta_ko$SampleID]
        )

        mean1 <- mean(
          x[g == lev1],
          na.rm = TRUE
        )

        mean2 <- mean(
          x[g == lev2],
          na.rm = TRUE
        )

        p <- tryCatch(
          wilcox.test(
            x ~ g,
            exact = FALSE
          )$p.value,
          error = function(e) NA_real_
        )

        data.frame(
          KO = ko,
          Group1 = lev1,
          Group2 = lev2,
          Mean_Group1 = mean1,
          Mean_Group2 = mean2,
          log2FC_Group2_vs_Group1 =
            log2((mean2 + 1e-10) / (mean1 + 1e-10)),
          P_value = p
        )
      }
    ) %>%
      bind_rows() %>%
      mutate(
        FDR = p.adjust(P_value, method = "BH")
      ) %>%
      arrange(P_value)

    write.csv(
      ko_diff,
      file.path(
        outdir,
        "KEGG_KO_differential_analysis.csv"
      ),
      row.names = FALSE
    )

    # Default differential KO threshold:
    # P < 0.05 and |FC| > 1.2
    sig_ko <- ko_diff %>%
      filter(
        !is.na(P_value),
        P_value < 0.05,
        abs(log2FC_Group2_vs_Group1) > log2(1.2)
      ) %>%
      pull(KO)

    ko2pathway <- read.delim(
      ko2pathway_file,
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE
    )

    if (!all(
      c("pathway", "KO") %in%
        colnames(ko2pathway)
    )) {
      stop(
        "ko_to_pathway.tsv must contain ",
        "columns named pathway and KO."
      )
    }

    if (length(sig_ko) > 0) {

      enrich_res <- clusterProfiler::enricher(
        gene = sig_ko,
        universe = rownames(ko_mat),
        TERM2GENE =
          ko2pathway[, c("pathway", "KO")],
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2
      )

      enrich_df <- as.data.frame(
        enrich_res
      )

      write.csv(
        enrich_df,
        file.path(
          outdir,
          "KEGG_KO_pathway_enrichment.csv"
        ),
        row.names = FALSE
      )

      if (nrow(enrich_df) > 0) {

        p_enrich <- enrichplot::dotplot(
          enrich_res,
          showCategory = min(
            20,
            nrow(enrich_df)
          )
        ) +
          ggtitle(
            paste0(
              "KEGG functional enrichment: ",
              lev2,
              " vs ",
              lev1
            )
          )

        ggsave(
          file.path(
            outdir,
            "KEGG_KO_pathway_enrichment_dotplot.pdf"
          ),
          p_enrich,
          width = 8,
          height = 6
        )
      }
    }

  } else {

    message(
      "KO enrichment module skipped: ",
      "current implementation requires exactly 2 groups."
    )
  }
}

# ============================================================
# 8. C. butyricum vs C. sporogenes correlation
# ============================================================

# Species-level agglomeration
ps_species <- tax_glom(
  ps_rel,
  taxrank = "Species",
  NArm = FALSE
)

species_df <- psmelt(
  ps_species
)

species_df$Species <- as.character(
  species_df$Species
)

# Inspect candidate taxonomy names and save them.
cb_candidates <- species_df %>%
  filter(
    !is.na(Species),
    grepl(
      cb_pattern,
      Species,
      ignore.case = TRUE
    )
  ) %>%
  distinct(Species)

cs_candidates <- species_df %>%
  filter(
    !is.na(Species),
    grepl(
      cs_pattern,
      Species,
      ignore.case = TRUE
    )
  ) %>%
  distinct(Species)

write.csv(
  cb_candidates,
  file.path(
    outdir,
    "C_butyricum_taxonomy_matches.csv"
  ),
  row.names = FALSE
)

write.csv(
  cs_candidates,
  file.path(
    outdir,
    "C_sporogenes_taxonomy_matches.csv"
  ),
  row.names = FALSE
)

if (
  nrow(cb_candidates) == 0 ||
  nrow(cs_candidates) == 0
) {

  warning(
    "Could not automatically identify C. butyricum and/or ",
    "C. sporogenes. Check the two taxonomy match CSV files ",
    "and modify cb_pattern / cs_pattern."
  )

} else {

  # Sum abundance if more than one matched taxon entry exists
  cb_abundance <- species_df %>%
    filter(
      !is.na(Species),
      grepl(
        cb_pattern,
        Species,
        ignore.case = TRUE
      )
    ) %>%
    group_by(Sample) %>%
    summarise(
      C_butyricum = sum(Abundance),
      .groups = "drop"
    )

  cs_abundance <- species_df %>%
    filter(
      !is.na(Species),
      grepl(
        cs_pattern,
        Species,
        ignore.case = TRUE
      )
    ) %>%
    group_by(Sample) %>%
    summarise(
      C_sporogenes = sum(Abundance),
      .groups = "drop"
    )

  correlation_df <- metadata %>%
    select(SampleID, Group) %>%
    left_join(
      cb_abundance,
      by = c("SampleID" = "Sample")
    ) %>%
    left_join(
      cs_abundance,
      by = c("SampleID" = "Sample")
    ) %>%
    mutate(
      C_butyricum = replace_na(
        C_butyricum,
        0
      ),
      C_sporogenes = replace_na(
        C_sporogenes,
        0
      )
    )

  write.csv(
    correlation_df,
    file.path(
      outdir,
      "C_butyricum_C_sporogenes_abundance.csv"
    ),
    row.names = FALSE
  )

  # Spearman correlation is preferred for microbial relative abundance.
  cor_test <- cor.test(
    correlation_df$C_butyricum,
    correlation_df$C_sporogenes,
    method = "spearman",
    exact = FALSE
  )

  cor_summary <- data.frame(
    Method = "Spearman",
    N = nrow(correlation_df),
    Rho = unname(cor_test$estimate),
    P_value = cor_test$p.value
  )

  write.csv(
    cor_summary,
    file.path(
      outdir,
      "C_butyricum_C_sporogenes_Spearman_correlation.csv"
    ),
    row.names = FALSE
  )

  rho_val <- unname(
    cor_test$estimate
  )
  p_val <- cor_test$p.value

  # Add a small pseudocount ONLY for plotting on log10 axes.
  # Correlation is calculated on the original relative abundance above.
  positive_vals <- c(
    correlation_df$C_butyricum[
      correlation_df$C_butyricum > 0
    ],
    correlation_df$C_sporogenes[
      correlation_df$C_sporogenes > 0
    ]
  )

  if (length(positive_vals) > 0) {
    pseudo <- min(positive_vals) / 2
  } else {
    pseudo <- 1e-8
  }

  correlation_plot_df <- correlation_df %>%
    mutate(
      C_butyricum_plot =
        C_butyricum + pseudo,
      C_sporogenes_plot =
        C_sporogenes + pseudo
    )

  p_cor <- ggplot(
    correlation_plot_df,
    aes(
      x = C_butyricum_plot,
      y = C_sporogenes_plot,
      shape = Group
    )
  ) +
    geom_point(
      size = 3.2,
      alpha = 0.9
    ) +
    geom_smooth(
      aes(group = 1),
      method = "lm",
      se = TRUE,
      linewidth = 0.7,
      inherit.aes = TRUE
    ) +
    scale_x_log10() +
    scale_y_log10() +
    theme_classic(
      base_size = 13
    ) +
    labs(
      x = expression(
        italic("C. butyricum") ~
          "relative abundance"
      ),
      y = expression(
        italic("C. sporogenes") ~
          "relative abundance"
      ),
      shape = "Group",
      subtitle = paste0(
        "Spearman rho = ",
        round(rho_val, 3),
        ", P = ",
        signif(p_val, 3)
      )
    )

  ggsave(
    file.path(
      outdir,
      "C_butyricum_C_sporogenes_correlation.pdf"
    ),
    p_cor,
    width = 5.5,
    height = 5
  )

  ggsave(
    file.path(
      outdir,
      "C_butyricum_C_sporogenes_correlation.png"
    ),
    p_cor,
    width = 5.5,
    height = 5,
    dpi = 300
  )

  # ----------------------------------------------------------
  # Optional: correlation within each treatment group
  # ----------------------------------------------------------

  group_cor <- correlation_df %>%
    group_by(Group) %>%
    group_modify(
      ~{
        if (
          nrow(.x) >= 3 &&
          sd(.x$C_butyricum) > 0 &&
          sd(.x$C_sporogenes) > 0
        ) {

          test <- cor.test(
            .x$C_butyricum,
            .x$C_sporogenes,
            method = "spearman",
            exact = FALSE
          )

          tibble(
            N = nrow(.x),
            Rho = unname(test$estimate),
            P_value = test$p.value
          )

        } else {

          tibble(
            N = nrow(.x),
            Rho = NA_real_,
            P_value = NA_real_
          )
        }
      }
    )

  write.csv(
    group_cor,
    file.path(
      outdir,
      "C_butyricum_C_sporogenes_correlation_by_group.csv"
    ),
    row.names = FALSE
  )
}

# ============================================================
# 9. Save reproducibility information
# ============================================================

capture.output(
  sessionInfo(),
  file = file.path(
    outdir,
    "sessionInfo.txt"
  )
)

message(
  "Mouse metagenomics analysis completed."
)
message(
  "Results saved to: ",
  outdir
)
