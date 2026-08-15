# 04_mouse_metabolomics.R
# Mouse serum untargeted metabolomics analysis
#
# Main analyses:
#   1. PCA analysis with group P value
#      - PCA on log2-transformed and scaled metabolite abundance matrix
#      - PERMANOVA (999 permutations) for overall group separation
#   2. Differential metabolite analysis
#      - OPLS-DA / PLS-DA VIP score
#      - Differential metabolites: VIP > 1 and P < 0.05
#   3. Differential metabolite hierarchical clustering
#   4. KEGG enrichment analysis
#   5. GO enrichment analysis (optional; requires a valid metabolite-to-GO mapping)
#   6. Spearman correlation:
#      - IPA vs C. butyricum abundance
#      - IPA vs C. sporogenes abundance
#
# ============================================================
# REQUIRED INPUT FILES
# ============================================================
#
# 1) mouse_metabolomics_metadata.tsv
#    SampleID    Group
#    LP_01       LP
#    LP_02       LP
#    CB_LP_01    CB_LP
#    CB_LP_02    CB_LP
#
# 2) mouse_serum_metabolite_abundance.tsv
#    First column: Metabolite
#    Remaining columns: sample IDs
#
# Example:
# Metabolite                 LP_01   LP_02   CB_LP_01 ...
# Indole-3-propionic acid    4.2     3.9     10.8
#
# 3) mouse_microbe_abundance.tsv
#    SampleID    C_butyricum    C_sporogenes
#
# ============================================================
# OPTIONAL ENRICHMENT FILES
# ============================================================
#
# 4) metabolite_to_kegg_pathway.tsv
#    Pathway    Metabolite
#
# 5) metabolite_to_go.tsv
#    GO    Metabolite
#
# NOTE:
# GO terms annotate genes/proteins rather than metabolites directly.
# The GO module should only be used when a biologically justified
# metabolite-to-GO mapping is available (for example via
# metabolite-associated genes/proteins). Otherwise, report KEGG only.
#
# ============================================================
# 0. Packages
# ============================================================

cran_pkgs <- c(
  "tidyverse",
  "vegan",
  "ggpubr",
  "ggrepel",
  "pheatmap",
  "RColorBrewer",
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

if (!requireNamespace("ropls", quietly = TRUE)) {
  BiocManager::install("ropls", ask = FALSE, update = FALSE)
}

if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
}

if (!requireNamespace("enrichplot", quietly = TRUE)) {
  BiocManager::install("enrichplot", ask = FALSE, update = FALSE)
}

library(tidyverse)
library(vegan)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(broom)
library(ropls)
library(clusterProfiler)
library(enrichplot)

# ============================================================
# 1. Files and analysis parameters
# ============================================================

metadata_file <- "mouse_metabolomics_metadata.tsv"
metabolite_file <- "mouse_serum_metabolite_abundance.tsv"
microbe_file <- "mouse_microbe_abundance.tsv"

kegg_mapping_file <- "metabolite_to_kegg_pathway.tsv"
go_mapping_file <- "metabolite_to_go.tsv"

outdir <- "mouse_metabolomics_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

group_col <- "Group"

# Differential metabolite thresholds
vip_cutoff <- 1.0
p_cutoff <- 0.05

# PCA/PERMANOVA
permutations_n <- 999

# Heatmap
top_heatmap_n <- 50

# If the abundance matrix provided by the metabolomics company has already
# been log-transformed, change this to FALSE.
use_log2 <- TRUE

# IPA name matching
ipa_pattern <- paste0(
  "(Indole[-_ ]?3[-_ ]?propionic acid|",
  "indole[-_ ]?3[-_ ]?propionate|",
  "\\bIPA\\b)"
)

set.seed(2026)

# ============================================================
# 2. Read metadata and metabolite abundance matrix
# ============================================================

metadata <- read.delim(
  metadata_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("SampleID", group_col) %in% colnames(metadata))) {
  stop("mouse_metabolomics_metadata.tsv must contain SampleID and Group.")
}

metadata <- metadata %>%
  mutate(
    SampleID = as.character(SampleID),
    Group = factor(trimws(as.character(Group)))
  )

if (nlevels(droplevels(metadata$Group)) != 2) {
  stop(
    "This differential-metabolomics script is designed for exactly two groups. ",
    "Check mouse_metabolomics_metadata.tsv."
  )
}

met_raw <- read.delim(
  metabolite_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (ncol(met_raw) < 3) {
  stop(
    "mouse_serum_metabolite_abundance.tsv must contain ",
    "a metabolite column and sample columns."
  )
}

colnames(met_raw)[1] <- "Metabolite"
met_raw$Metabolite <- as.character(met_raw$Metabolite)

# Match sample IDs
sample_ids <- intersect(metadata$SampleID, colnames(met_raw))

if (length(sample_ids) < 4) {
  stop("Too few matched samples between metadata and metabolite matrix.")
}

metadata <- metadata %>%
  filter(SampleID %in% sample_ids)

# Preserve metadata order
sample_ids <- metadata$SampleID

met_mat <- as.matrix(
  met_raw[, sample_ids, drop = FALSE]
)

rownames(met_mat) <- make.unique(met_raw$Metabolite)
storage.mode(met_mat) <- "numeric"

# Missing values are set to 0 here.
# If your company uses another imputation rule, replace this step accordingly.
met_mat[is.na(met_mat)] <- 0

if (any(met_mat < 0, na.rm = TRUE)) {
  warning(
    "Negative values were detected. Check whether the input matrix ",
    "is already transformed/centered before applying log2."
  )
}

# Remove zero-variance metabolites
met_var <- apply(
  met_mat,
  1,
  var,
  na.rm = TRUE
)

met_mat <- met_mat[
  is.finite(met_var) & met_var > 0,
  ,
  drop = FALSE
]

# Samples x metabolites
x_raw <- t(met_mat)

# Log2 transformation
if (use_log2) {
  x_proc <- log2(x_raw + 1)
} else {
  x_proc <- x_raw
}

# Z-score scaling for PCA
x_scaled <- scale(x_proc)
x_scaled[!is.finite(x_scaled)] <- 0

metadata <- metadata[
  match(rownames(x_scaled), metadata$SampleID),
  ,
  drop = FALSE
]

group <- droplevels(metadata$Group)
group_levels <- levels(group)
group1 <- group_levels[1]
group2 <- group_levels[2]

# ============================================================
# 3. PCA analysis
# ============================================================

pca_res <- prcomp(
  x_scaled,
  center = FALSE,
  scale. = FALSE
)

pca_var <- summary(pca_res)$importance[2, ] * 100

pca_df <- as.data.frame(
  pca_res$x[, 1:2, drop = FALSE]
)

pca_df$SampleID <- rownames(pca_df)

pca_df <- pca_df %>%
  left_join(
    metadata[, c("SampleID", group_col)],
    by = "SampleID"
  )

write.csv(
  pca_df,
  file.path(outdir, "PCA_scores.csv"),
  row.names = FALSE
)

# ============================================================
# 4. PCA group P value: PERMANOVA
# ============================================================

# PCA itself has no intrinsic group-comparison P value.
# PERMANOVA on the processed metabolomic distance matrix is used here
# to test overall separation between the two treatment groups.

euclidean_dist <- dist(
  x_scaled,
  method = "euclidean"
)

metadata_perm <- metadata[
  match(rownames(x_scaled), metadata$SampleID),
  ,
  drop = FALSE
]

permanova_formula <- as.formula(
  paste0("euclidean_dist ~ ", group_col)
)

permanova_res <- vegan::adonis2(
  permanova_formula,
  data = metadata_perm,
  permutations = permutations_n
)

permanova_df <- as.data.frame(permanova_res)
permanova_df$Term <- rownames(permanova_df)

write.csv(
  permanova_df,
  file.path(outdir, "PCA_PERMANOVA_results.csv"),
  row.names = FALSE
)

capture.output(
  permanova_res,
  file = file.path(outdir, "PCA_PERMANOVA_999permutations.txt")
)

perm_R2 <- permanova_df$R2[1]
perm_p <- permanova_df$`Pr(>F)`[1]

# Optional PERMDISP check
disp <- vegan::betadisper(
  euclidean_dist,
  group = metadata_perm[[group_col]]
)

disp_test <- vegan::permutest(
  disp,
  permutations = permutations_n
)

capture.output(
  disp_test,
  file = file.path(outdir, "PCA_PERMDISP_999permutations.txt")
)

# PC1 / PC2 univariate comparisons
pc_stats <- bind_rows(
  wilcox.test(
    as.formula(paste0("PC1 ~ ", group_col)),
    data = pca_df,
    exact = FALSE
  ) %>%
    broom::tidy() %>%
    mutate(Component = "PC1"),

  wilcox.test(
    as.formula(paste0("PC2 ~ ", group_col)),
    data = pca_df,
    exact = FALSE
  ) %>%
    broom::tidy() %>%
    mutate(Component = "PC2")
)

write.csv(
  pc_stats,
  file.path(outdir, "PCA_PC1_PC2_group_statistics.csv"),
  row.names = FALSE
)

# PCA figure
p_pca <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    shape = .data[[group_col]]
  )
) +
  geom_point(
    size = 3.5,
    alpha = 0.9
  ) +
  stat_ellipse(
    aes(group = .data[[group_col]]),
    type = "t",
    level = 0.95,
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = paste0(
      "PC1 (",
      round(pca_var[1], 1),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      round(pca_var[2], 1),
      "%)"
    ),
    shape = "Group",
    subtitle = paste0(
      "PERMANOVA: R² = ",
      signif(perm_R2, 3),
      ", P = ",
      signif(perm_p, 3)
    )
  )

ggsave(
  file.path(outdir, "PCA_mouse_serum_metabolomics.pdf"),
  p_pca,
  width = 6.2,
  height = 5.2
)

ggsave(
  file.path(outdir, "PCA_mouse_serum_metabolomics.png"),
  p_pca,
  width = 6.2,
  height = 5.2,
  dpi = 300
)

# ============================================================
# 5. OPLS-DA / PLS-DA and VIP score
# ============================================================

# OPLS-DA is attempted first.
# If the data structure cannot support an orthogonal component,
# the script falls back to PLS-DA.

opls_model <- tryCatch(
  {
    ropls::opls(
      x = x_proc,
      y = group,
      predI = 1,
      orthoI = 1,
      scaleC = "standard",
      permI = 100,
      fig.pdfC = "none",
      info.txtC = "none"
    )
  },
  error = function(e) {
    message(
      "OPLS-DA failed; switching to PLS-DA. Reason: ",
      e$message
    )

    ropls::opls(
      x = x_proc,
      y = group,
      predI = 2,
      orthoI = 0,
      scaleC = "standard",
      permI = 100,
      fig.pdfC = "none",
      info.txtC = "none"
    )
  }
)

vip <- ropls::getVipVn(opls_model)

vip_df <- data.frame(
  Metabolite = names(vip),
  VIP = as.numeric(vip),
  stringsAsFactors = FALSE
)

write.csv(
  vip_df,
  file.path(outdir, "OPLSDA_VIP_scores.csv"),
  row.names = FALSE
)

capture.output(
  summary(opls_model),
  file = file.path(outdir, "OPLSDA_model_summary.txt")
)

# ============================================================
# 6. Differential metabolite analysis
#    VIP > 1 and P < 0.05
# ============================================================

diff_res <- lapply(
  colnames(x_proc),
  function(met) {

    values_proc <- x_proc[, met]
    values_raw <- x_raw[, met]

    # Student's t-test is used to match the metabolomics method.
    t_res <- tryCatch(
      t.test(values_proc ~ group),
      error = function(e) NULL
    )

    p_value <- if (is.null(t_res)) {
      NA_real_
    } else {
      t_res$p.value
    }

    mean_g1 <- mean(
      values_raw[group == group1],
      na.rm = TRUE
    )

    mean_g2 <- mean(
      values_raw[group == group2],
      na.rm = TRUE
    )

    log2FC <- log2(
      (mean_g2 + 1e-10) /
        (mean_g1 + 1e-10)
    )

    data.frame(
      Metabolite = met,
      Group1 = group1,
      Group2 = group2,
      Mean_Group1 = mean_g1,
      Mean_Group2 = mean_g2,
      log2FC_Group2_vs_Group1 = log2FC,
      P_value = p_value
    )
  }
) %>%
  bind_rows() %>%
  left_join(
    vip_df,
    by = "Metabolite"
  ) %>%
  mutate(
    FDR = p.adjust(
      P_value,
      method = "BH"
    ),
    Differential = case_when(
      !is.na(VIP) &
        VIP > vip_cutoff &
        P_value < p_cutoff &
        log2FC_Group2_vs_Group1 > 0 ~ "Up",
      !is.na(VIP) &
        VIP > vip_cutoff &
        P_value < p_cutoff &
        log2FC_Group2_vs_Group1 < 0 ~ "Down",
      TRUE ~ "Not significant"
    )
  ) %>%
  arrange(P_value)

write.csv(
  diff_res,
  file.path(outdir, "all_metabolites_differential_analysis.csv"),
  row.names = FALSE
)

sig_metabolites <- diff_res %>%
  filter(
    !is.na(VIP),
    VIP > vip_cutoff,
    P_value < p_cutoff
  )

write.csv(
  sig_metabolites,
  file.path(outdir, "differential_metabolites_VIP1_P0.05.csv"),
  row.names = FALSE
)

# ============================================================
# 7. Volcano plot
# ============================================================

p_volcano <- ggplot(
  diff_res,
  aes(
    x = log2FC_Group2_vs_Group1,
    y = -log10(P_value),
    shape = Differential
  )
) +
  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +
  geom_hline(
    yintercept = -log10(p_cutoff),
    linetype = 2
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = paste0(
      "log2 fold change (",
      group2,
      " / ",
      group1,
      ")"
    ),
    y = "-log10(P value)",
    shape = NULL
  )

ggsave(
  file.path(outdir, "Differential_metabolites_volcano.pdf"),
  p_volcano,
  width = 6,
  height = 5
)

# ============================================================
# 8. Differential metabolite clustering heatmap
# ============================================================

if (nrow(sig_metabolites) >= 2) {

  heat_mets <- sig_metabolites %>%
    arrange(P_value) %>%
    slice_head(
      n = min(
        top_heatmap_n,
        n()
      )
    ) %>%
    pull(Metabolite)

  heat_mets <- intersect(
    heat_mets,
    colnames(x_proc)
  )

  heat_mat <- t(
    x_proc[
      metadata$SampleID,
      heat_mets,
      drop = FALSE
    ]
  )

  heat_z <- t(
    scale(
      t(heat_mat)
    )
  )

  heat_z[!is.finite(heat_z)] <- 0

  annotation_col <- data.frame(
    Group = metadata$Group
  )
  rownames(annotation_col) <- metadata$SampleID

  pdf(
    file.path(
      outdir,
      "Differential_metabolites_clustering_heatmap.pdf"
    ),
    width = 10,
    height = 10
  )

  pheatmap(
    heat_z,
    annotation_col = annotation_col,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_colnames = TRUE,
    border_color = NA,
    fontsize_row = 7,
    fontsize_col = 7,
    main = "Differential mouse serum metabolites"
  )

  dev.off()
}

# ============================================================
# 9. KEGG enrichment analysis
# ============================================================

if (
  file.exists(kegg_mapping_file) &&
  nrow(sig_metabolites) > 0
) {

  kegg_map <- read.delim(
    kegg_mapping_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  if (!all(
    c("Pathway", "Metabolite") %in%
      colnames(kegg_map)
  )) {
    stop(
      "metabolite_to_kegg_pathway.tsv must contain ",
      "Pathway and Metabolite columns."
    )
  }

  kegg_enrich <- clusterProfiler::enricher(
    gene = sig_metabolites$Metabolite,
    universe = diff_res$Metabolite,
    TERM2GENE =
      kegg_map[, c("Pathway", "Metabolite")],
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20
  )

  kegg_enrich_df <- as.data.frame(
    kegg_enrich
  )

  write.csv(
    kegg_enrich_df,
    file.path(
      outdir,
      "KEGG_enrichment_differential_metabolites.csv"
    ),
    row.names = FALSE
  )

  if (nrow(kegg_enrich_df) > 0) {

    p_kegg <- enrichplot::dotplot(
      kegg_enrich,
      showCategory = min(
        20,
        nrow(kegg_enrich_df)
      )
    ) +
      ggtitle(
        "KEGG enrichment of differential metabolites"
      )

    ggsave(
      file.path(
        outdir,
        "KEGG_enrichment_dotplot.pdf"
      ),
      p_kegg,
      width = 8,
      height = 6
    )
  }
}

# ============================================================
# 10. GO enrichment analysis (OPTIONAL)
# ============================================================

# GO is not inherently a metabolite ontology.
# Run this only if a justified metabolite-to-GO mapping is available.

if (
  file.exists(go_mapping_file) &&
  nrow(sig_metabolites) > 0
) {

  go_map <- read.delim(
    go_mapping_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  if (!all(
    c("GO", "Metabolite") %in%
      colnames(go_map)
  )) {
    stop(
      "metabolite_to_go.tsv must contain GO and Metabolite columns."
    )
  }

  go_enrich <- clusterProfiler::enricher(
    gene = sig_metabolites$Metabolite,
    universe = diff_res$Metabolite,
    TERM2GENE =
      go_map[, c("GO", "Metabolite")],
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20
  )

  go_enrich_df <- as.data.frame(
    go_enrich
  )

  write.csv(
    go_enrich_df,
    file.path(
      outdir,
      "GO_enrichment_differential_metabolites.csv"
    ),
    row.names = FALSE
  )

  if (nrow(go_enrich_df) > 0) {

    p_go <- enrichplot::dotplot(
      go_enrich,
      showCategory = min(
        20,
        nrow(go_enrich_df)
      )
    ) +
      ggtitle(
        "GO enrichment of metabolite-associated functions"
      )

    ggsave(
      file.path(
        outdir,
        "GO_enrichment_dotplot.pdf"
      ),
      p_go,
      width = 8,
      height = 6
    )
  }
}

# ============================================================
# 11. Find IPA in metabolite matrix
# ============================================================

met_names <- colnames(x_raw)

ipa_matches <- met_names[
  grepl(
    ipa_pattern,
    met_names,
    ignore.case = TRUE,
    perl = TRUE
  )
]

write.csv(
  data.frame(
    IPA_match = ipa_matches
  ),
  file.path(
    outdir,
    "IPA_metabolite_name_matches.csv"
  ),
  row.names = FALSE
)

if (length(ipa_matches) == 0) {

  warning(
    "Indole-3-propionic acid (IPA) was not automatically found. ",
    "Check the metabolite name and modify ipa_pattern if necessary."
  )

} else {

  # If multiple names match, use the first match.
  ipa_name <- ipa_matches[1]

  ipa_df <- data.frame(
    SampleID = rownames(x_raw),
    IPA = as.numeric(
      x_raw[, ipa_name]
    ),
    stringsAsFactors = FALSE
  )

  write.csv(
    ipa_df,
    file.path(
      outdir,
      "IPA_abundance_mouse_serum.csv"
    ),
    row.names = FALSE
  )

  # ==========================================================
  # 12. Merge mouse microbiome abundance data
  # ==========================================================

  if (!file.exists(microbe_file)) {

    warning(
      "mouse_microbe_abundance.tsv not found. ",
      "IPA-microbiome correlation analysis was skipped."
    )

  } else {

    microbe_df <- read.delim(
      microbe_file,
      header = TRUE,
      sep = "\t",
      check.names = FALSE,
      stringsAsFactors = FALSE
    )

    required_microbe_cols <- c(
      "SampleID",
      "C_butyricum",
      "C_sporogenes"
    )

    if (!all(
      required_microbe_cols %in%
        colnames(microbe_df)
    )) {
      stop(
        "mouse_microbe_abundance.tsv must contain: ",
        paste(
          required_microbe_cols,
          collapse = ", "
        )
      )
    }

    corr_df <- metadata %>%
      select(
        SampleID,
        Group
      ) %>%
      left_join(
        ipa_df,
        by = "SampleID"
      ) %>%
      left_join(
        microbe_df[
          ,
          required_microbe_cols
        ],
        by = "SampleID"
      )

    write.csv(
      corr_df,
      file.path(
        outdir,
        "IPA_microbiome_correlation_input.csv"
      ),
      row.names = FALSE
    )

    # ========================================================
    # 13. Overall IPA vs C. butyricum correlation
    # ========================================================

    cb_df <- corr_df %>%
      filter(
        !is.na(IPA),
        !is.na(C_butyricum)
      )

    cor_cb <- NULL

    if (
      nrow(cb_df) >= 3 &&
      sd(cb_df$IPA) > 0 &&
      sd(cb_df$C_butyricum) > 0
    ) {

      cor_cb <- cor.test(
        cb_df$IPA,
        cb_df$C_butyricum,
        method = "spearman",
        exact = FALSE
      )

      cb_summary <- data.frame(
        Comparison = "IPA vs C. butyricum",
        Method = "Spearman",
        N = nrow(cb_df),
        Rho = unname(cor_cb$estimate),
        P_value = cor_cb$p.value
      )

    } else {

      cb_summary <- data.frame(
        Comparison = "IPA vs C. butyricum",
        Method = "Spearman",
        N = nrow(cb_df),
        Rho = NA_real_,
        P_value = NA_real_
      )
    }

    # ========================================================
    # 14. Overall IPA vs C. sporogenes correlation
    # ========================================================

    cs_df <- corr_df %>%
      filter(
        !is.na(IPA),
        !is.na(C_sporogenes)
      )

    cor_cs <- NULL

    if (
      nrow(cs_df) >= 3 &&
      sd(cs_df$IPA) > 0 &&
      sd(cs_df$C_sporogenes) > 0
    ) {

      cor_cs <- cor.test(
        cs_df$IPA,
        cs_df$C_sporogenes,
        method = "spearman",
        exact = FALSE
      )

      cs_summary <- data.frame(
        Comparison = "IPA vs C. sporogenes",
        Method = "Spearman",
        N = nrow(cs_df),
        Rho = unname(cor_cs$estimate),
        P_value = cor_cs$p.value
      )

    } else {

      cs_summary <- data.frame(
        Comparison = "IPA vs C. sporogenes",
        Method = "Spearman",
        N = nrow(cs_df),
        Rho = NA_real_,
        P_value = NA_real_
      )
    }

    corr_summary <- bind_rows(
      cb_summary,
      cs_summary
    )

    write.csv(
      corr_summary,
      file.path(
        outdir,
        "IPA_microbiome_Spearman_correlations.csv"
      ),
      row.names = FALSE
    )

    # ========================================================
    # 15. Correlation plots
    # ========================================================

    if (!is.null(cor_cb)) {

      p_cb <- ggplot(
        cb_df,
        aes(
          x = C_butyricum,
          y = IPA,
          shape = Group
        )
      ) +
        geom_point(
          size = 3,
          alpha = 0.9
        ) +
        geom_smooth(
          aes(group = 1),
          method = "lm",
          se = TRUE,
          linewidth = 0.7
        ) +
        theme_classic(base_size = 13) +
        labs(
          x = expression(
            italic("C. butyricum") ~
              "relative abundance"
          ),
          y = "Serum IPA level",
          shape = "Group",
          subtitle = paste0(
            "Spearman rho = ",
            round(
              unname(cor_cb$estimate),
              3
            ),
            ", P = ",
            signif(
              cor_cb$p.value,
              3
            )
          )
        )

      ggsave(
        file.path(
          outdir,
          "Correlation_IPA_C_butyricum.pdf"
        ),
        p_cb,
        width = 5.5,
        height = 5
      )

      ggsave(
        file.path(
          outdir,
          "Correlation_IPA_C_butyricum.png"
        ),
        p_cb,
        width = 5.5,
        height = 5,
        dpi = 300
      )
    }

    if (!is.null(cor_cs)) {

      p_cs <- ggplot(
        cs_df,
        aes(
          x = C_sporogenes,
          y = IPA,
          shape = Group
        )
      ) +
        geom_point(
          size = 3,
          alpha = 0.9
        ) +
        geom_smooth(
          aes(group = 1),
          method = "lm",
          se = TRUE,
          linewidth = 0.7
        ) +
        theme_classic(base_size = 13) +
        labs(
          x = expression(
            italic("C. sporogenes") ~
              "relative abundance"
          ),
          y = "Serum IPA level",
          shape = "Group",
          subtitle = paste0(
            "Spearman rho = ",
            round(
              unname(cor_cs$estimate),
              3
            ),
            ", P = ",
            signif(
              cor_cs$p.value,
              3
            )
          )
        )

      ggsave(
        file.path(
          outdir,
          "Correlation_IPA_C_sporogenes.pdf"
        ),
        p_cs,
        width = 5.5,
        height = 5
      )

      ggsave(
        file.path(
          outdir,
          "Correlation_IPA_C_sporogenes.png"
        ),
        p_cs,
        width = 5.5,
        height = 5,
        dpi = 300
      )
    }

    # ========================================================
    # 16. Correlation within each treatment group
    # ========================================================

    group_corr <- corr_df %>%
      group_by(Group) %>%
      group_modify(
        ~{

          cb_sub <- .x %>%
            filter(
              !is.na(IPA),
              !is.na(C_butyricum)
            )

          cs_sub <- .x %>%
            filter(
              !is.na(IPA),
              !is.na(C_sporogenes)
            )

          cb_test <- if (
            nrow(cb_sub) >= 3 &&
            sd(cb_sub$IPA) > 0 &&
            sd(cb_sub$C_butyricum) > 0
          ) {
            cor.test(
              cb_sub$IPA,
              cb_sub$C_butyricum,
              method = "spearman",
              exact = FALSE
            )
          } else {
            NULL
          }

          cs_test <- if (
            nrow(cs_sub) >= 3 &&
            sd(cs_sub$IPA) > 0 &&
            sd(cs_sub$C_sporogenes) > 0
          ) {
            cor.test(
              cs_sub$IPA,
              cs_sub$C_sporogenes,
              method = "spearman",
              exact = FALSE
            )
          } else {
            NULL
          }

          tibble(
            N_total = nrow(.x),
            N_IPA_C_butyricum = nrow(cb_sub),
            IPA_C_butyricum_rho =
              ifelse(
                is.null(cb_test),
                NA,
                unname(cb_test$estimate)
              ),
            IPA_C_butyricum_P =
              ifelse(
                is.null(cb_test),
                NA,
                cb_test$p.value
              ),
            N_IPA_C_sporogenes = nrow(cs_sub),
            IPA_C_sporogenes_rho =
              ifelse(
                is.null(cs_test),
                NA,
                unname(cs_test$estimate)
              ),
            IPA_C_sporogenes_P =
              ifelse(
                is.null(cs_test),
                NA,
                cs_test$p.value
              )
          )
        }
      )

    write.csv(
      group_corr,
      file.path(
        outdir,
        "IPA_microbiome_correlations_by_group.csv"
      ),
      row.names = FALSE
    )
  }
}

# ============================================================
# 17. Save analysis parameters and session information
# ============================================================

analysis_parameters <- data.frame(
  Parameter = c(
    "group1",
    "group2",
    "VIP cutoff",
    "P-value cutoff",
    "PCA distance",
    "PERMANOVA permutations",
    "OPLS-DA permutations",
    "correlation method",
    "log2 transform"
  ),
  Value = c(
    group1,
    group2,
    vip_cutoff,
    p_cutoff,
    "Euclidean",
    permutations_n,
    100,
    "Spearman",
    use_log2
  )
)

write.csv(
  analysis_parameters,
  file.path(
    outdir,
    "analysis_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    outdir,
    "sessionInfo.txt"
  )
)

message(
  "Mouse serum metabolomics analysis completed."
)
message(
  "Comparison: ",
  group2,
  " vs ",
  group1
)
message(
  "Results saved to: ",
  outdir
)
