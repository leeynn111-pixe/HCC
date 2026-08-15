# 03_clinical_serum_metabolomics.R
# Clinical serum untargeted metabolomics analysis for the 58-patient HCC cohort
#
# Main analyses:
#   1. PCA analysis + group P value
#      - PCA based on log2-transformed, scaled metabolite matrix
#      - PERMANOVA (999 permutations) on Euclidean distance
#      - PC1 / PC2 group comparison also exported
#   2. Differential metabolite analysis
#      - OPLS-DA / PLS-DA VIP score
#      - Differential metabolites defined as VIP > 1 and P < 0.05
#   3. Differential metabolite clustering heatmap
#   4. KEGG enrichment analysis
#   5. GO enrichment analysis (optional; requires metabolite-to-GO mapping)
#   6. Correlation:
#      - IPA vs C. butyricum
#      - IPA vs C. sporogenes
#
# ============================================================
# REQUIRED INPUT FILES
# ============================================================
#
# 1) clinical_metabolomics_metadata.tsv
#    SampleID    Response
#    R_01        R
#    ...
#    NR_01       NR
#
# 2) clinical_serum_metabolite_abundance.tsv
#    First column: Metabolite
#    Remaining columns: sample IDs
#    Values should be processed/normalized metabolite abundance values.
#
# Example:
# Metabolite                 R_01   R_02   NR_01 ...
# Indole-3-propionic acid    12.3   10.8    4.1
#
# 3) clinical_microbe_abundance.tsv
#    SampleID    C_butyricum    C_sporogenes
#
# ============================================================
# OPTIONAL ANNOTATION / ENRICHMENT FILES
# ============================================================
#
# 4) metabolite_annotation.tsv
#    Metabolite    KEGG_ID    HMDB_ID
#
# 5) metabolite_to_kegg_pathway.tsv
#    Pathway    Metabolite
#
# 6) metabolite_to_go.tsv
#    GO    Metabolite
#
# IMPORTANT:
# GO is not a native metabolite ontology enrichment. The GO module should
# only be used if a justified metabolite-to-GO mapping was generated from
# metabolite-associated genes/proteins. Otherwise, use KEGG enrichment only.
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
# 1. Files and parameters
# ============================================================

metadata_file <- "clinical_metabolomics_metadata.tsv"
metabolite_file <- "clinical_serum_metabolite_abundance.tsv"
microbe_file <- "clinical_microbe_abundance.tsv"

annotation_file <- "metabolite_annotation.tsv"
kegg_mapping_file <- "metabolite_to_kegg_pathway.tsv"
go_mapping_file <- "metabolite_to_go.tsv"

outdir <- "clinical_serum_metabolomics_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

group_col <- "Response"

# Differential-metabolite thresholds
vip_cutoff <- 1.0
p_cutoff <- 0.05

# PCA / PERMANOVA
permutations_n <- 999

# Heatmap
top_heatmap_n <- 50

# IPA matching pattern. Modify if your matrix uses another name.
ipa_pattern <- paste0(
  "(Indole[-_ ]?3[-_ ]?propionic acid|",
  "indole[-_ ]?3[-_ ]?propionate|",
  "\\bIPA\\b)"
)

set.seed(2026)

# ============================================================
# 2. Read and prepare data
# ============================================================

metadata <- read.delim(
  metadata_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("SampleID", group_col) %in% colnames(metadata))) {
  stop("clinical_metabolomics_metadata.tsv must contain SampleID and Response.")
}

metadata <- metadata %>%
  mutate(
    SampleID = as.character(SampleID),
    Response = factor(
      toupper(trimws(as.character(Response))),
      levels = c("NR", "R")
    )
  )

met_raw <- read.delim(
  metabolite_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (ncol(met_raw) < 3) {
  stop("Metabolite abundance table must contain metabolite names and sample columns.")
}

metabolite_col <- colnames(met_raw)[1]
colnames(met_raw)[1] <- "Metabolite"

met_raw$Metabolite <- as.character(met_raw$Metabolite)

# Match samples between metadata and metabolite matrix
sample_ids <- intersect(metadata$SampleID, colnames(met_raw))

if (length(sample_ids) < 3) {
  stop("Too few matched samples between metadata and metabolite abundance table.")
}

metadata <- metadata %>%
  filter(SampleID %in% sample_ids)

sample_ids <- metadata$SampleID

met_mat <- as.matrix(
  met_raw[, sample_ids, drop = FALSE]
)

rownames(met_mat) <- make.unique(met_raw$Metabolite)
storage.mode(met_mat) <- "numeric"

# Handle missing / negative values conservatively
met_mat[is.na(met_mat)] <- 0

if (any(met_mat < 0, na.rm = TRUE)) {
  warning(
    "Negative values detected. The script assumes non-negative abundance data. ",
    "Check whether your input matrix is already transformed."
  )
}

# Remove zero-variance metabolites
met_var <- apply(met_mat, 1, var, na.rm = TRUE)
met_mat <- met_mat[
  is.finite(met_var) & met_var > 0,
  ,
  drop = FALSE
]

# Samples x metabolites
x_raw <- t(met_mat)

# Log transformation.
# If your company already supplied log-transformed values, set use_log2 <- FALSE.
use_log2 <- TRUE

if (use_log2) {
  x_proc <- log2(x_raw + 1)
} else {
  x_proc <- x_raw
}

# Z-score scaling for PCA / OPLS-DA
x_scaled <- scale(x_proc)
x_scaled[!is.finite(x_scaled)] <- 0

# Ensure metadata order exactly matches matrix rows
metadata <- metadata[
  match(rownames(x_scaled), metadata$SampleID),
  ,
  drop = FALSE
]

# ============================================================
# 3. PCA + P value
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

# ------------------------------------------------------------
# 3A. PERMANOVA P value for overall metabolomic separation
# ------------------------------------------------------------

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

# ------------------------------------------------------------
# 3B. PC1 and PC2 univariate group P values
# ------------------------------------------------------------

pc_stats <- bind_rows(
  wilcox.test(PC1 ~ Response, data = pca_df, exact = FALSE) %>%
    broom::tidy() %>%
    mutate(Component = "PC1"),
  wilcox.test(PC2 ~ Response, data = pca_df, exact = FALSE) %>%
    broom::tidy() %>%
    mutate(Component = "PC2")
)

write.csv(
  pc_stats,
  file.path(outdir, "PCA_PC1_PC2_group_statistics.csv"),
  row.names = FALSE
)

# PCA plot
p_pca <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    shape = Response
  )
) +
  geom_point(
    size = 3.5,
    alpha = 0.9
  ) +
  stat_ellipse(
    aes(group = Response),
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
    shape = "Response",
    subtitle = paste0(
      "PERMANOVA: R² = ",
      signif(perm_R2, 3),
      ", P = ",
      signif(perm_p, 3)
    )
  )

ggsave(
  file.path(outdir, "PCA_R_vs_NR.pdf"),
  p_pca,
  width = 6.2,
  height = 5.2
)

ggsave(
  file.path(outdir, "PCA_R_vs_NR.png"),
  p_pca,
  width = 6.2,
  height = 5.2,
  dpi = 300
)

# ============================================================
# 4. OPLS-DA / VIP score
# ============================================================

group_vector <- metadata$Response

# Try OPLS-DA first: 1 predictive + 1 orthogonal component.
# If the model fails because of the data structure, fall back to PLS-DA.
opls_model <- tryCatch(
  {
    ropls::opls(
      x = x_proc,
      y = group_vector,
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
      "OPLS-DA failed; falling back to PLS-DA. Reason: ",
      e$message
    )
    ropls::opls(
      x = x_proc,
      y = group_vector,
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
# 5. Differential metabolite analysis
#    VIP > 1 and P < 0.05
# ============================================================

group <- metadata$Response

diff_res <- lapply(
  colnames(x_proc),
  function(met) {

    values <- x_proc[, met]

    # Primary statistical test:
    # Student's t-test, matching the metabolomics method described previously.
    t_res <- tryCatch(
      t.test(values ~ group),
      error = function(e) NULL
    )

    if (is.null(t_res)) {
      p_value <- NA_real_
    } else {
      p_value <- t_res$p.value
    }

    mean_R <- mean(
      values[group == "R"],
      na.rm = TRUE
    )

    mean_NR <- mean(
      values[group == "NR"],
      na.rm = TRUE
    )

    # FC is calculated from ORIGINAL abundance scale for interpretability
    original_values <- x_raw[, met]

    original_mean_R <- mean(
      original_values[group == "R"],
      na.rm = TRUE
    )

    original_mean_NR <- mean(
      original_values[group == "NR"],
      na.rm = TRUE
    )

    log2FC <- log2(
      (original_mean_R + 1e-10) /
        (original_mean_NR + 1e-10)
    )

    data.frame(
      Metabolite = met,
      Mean_R = original_mean_R,
      Mean_NR = original_mean_NR,
      log2FC_R_vs_NR = log2FC,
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
        log2FC_R_vs_NR > 0 ~ "Up",
      !is.na(VIP) &
        VIP > vip_cutoff &
        P_value < p_cutoff &
        log2FC_R_vs_NR < 0 ~ "Down",
      TRUE ~ "Not significant"
    )
  ) %>%
  arrange(
    P_value
  )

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
# 6. Volcano-style differential plot
# ============================================================

p_volcano <- ggplot(
  diff_res,
  aes(
    x = log2FC_R_vs_NR,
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
    x = "log2 fold change (R / NR)",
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
# 7. Differential metabolite clustering heatmap
# ============================================================

if (nrow(sig_metabolites) >= 2) {

  heat_mets <- sig_metabolites %>%
    arrange(P_value) %>%
    slice_head(n = min(top_heatmap_n, n())) %>%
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

  # Row Z-score
  heat_z <- t(
    scale(
      t(heat_mat)
    )
  )

  heat_z[!is.finite(heat_z)] <- 0

  annotation_col <- data.frame(
    Response = metadata$Response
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
    show_colnames = FALSE,
    border_color = NA,
    fontsize_row = 7,
    main = "Differential serum metabolites"
  )

  dev.off()
}

# ============================================================
# 8. KEGG enrichment analysis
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

  if (!all(c("Pathway", "Metabolite") %in% colnames(kegg_map))) {
    stop(
      "metabolite_to_kegg_pathway.tsv must contain Pathway and Metabolite columns."
    )
  }

  # Enrichment uses metabolite names as IDs.
  # Names must match the abundance matrix / mapping file.
  kegg_enrich <- clusterProfiler::enricher(
    gene = sig_metabolites$Metabolite,
    universe = diff_res$Metabolite,
    TERM2GENE = kegg_map[, c("Pathway", "Metabolite")],
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20
  )

  kegg_enrich_df <- as.data.frame(
    kegg_enrich
  )

  write.csv(
    kegg_enrich_df,
    file.path(outdir, "KEGG_enrichment_differential_metabolites.csv"),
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
      file.path(outdir, "KEGG_enrichment_dotplot.pdf"),
      p_kegg,
      width = 8,
      height = 6
    )
  }
}

# ============================================================
# 9. GO enrichment analysis (OPTIONAL)
# ============================================================

# NOTE:
# GO terms annotate genes/proteins, not metabolites directly.
# Only run this block if metabolite_to_go.tsv contains a valid mapping
# derived from metabolite-associated genes/proteins.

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

  if (!all(c("GO", "Metabolite") %in% colnames(go_map))) {
    stop(
      "metabolite_to_go.tsv must contain GO and Metabolite columns."
    )
  }

  go_enrich <- clusterProfiler::enricher(
    gene = sig_metabolites$Metabolite,
    universe = diff_res$Metabolite,
    TERM2GENE = go_map[, c("GO", "Metabolite")],
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20
  )

  go_enrich_df <- as.data.frame(
    go_enrich
  )

  write.csv(
    go_enrich_df,
    file.path(outdir, "GO_enrichment_differential_metabolites.csv"),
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
      file.path(outdir, "GO_enrichment_dotplot.pdf"),
      p_go,
      width = 8,
      height = 6
    )
  }
}

# ============================================================
# 10. IPA identification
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
  file.path(outdir, "IPA_metabolite_name_matches.csv"),
  row.names = FALSE
)

if (length(ipa_matches) == 0) {

  warning(
    "IPA was not automatically found in the metabolite matrix. ",
    "Check IPA_metabolite_name_matches.csv and modify ipa_pattern."
  )

} else {

  # If more than one name matches, the first is used.
  ipa_name <- ipa_matches[1]

  ipa_df <- data.frame(
    SampleID = rownames(x_raw),
    IPA = as.numeric(
      x_raw[, ipa_name]
    ),
    stringsAsFactors = FALSE
  )

  # ==========================================================
  # 11. Merge microbiome data
  # ==========================================================

  if (!file.exists(microbe_file)) {

    warning(
      "clinical_microbe_abundance.tsv not found. ",
      "IPA-microbe correlation module skipped."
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
        "clinical_microbe_abundance.tsv must contain: ",
        paste(
          required_microbe_cols,
          collapse = ", "
        )
      )
    }

    corr_df <- metadata %>%
      select(
        SampleID,
        Response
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
      ) %>%
      filter(
        !is.na(IPA),
        !is.na(C_butyricum),
        !is.na(C_sporogenes)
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
    # 12. IPA vs C. butyricum: Spearman
    # ========================================================

    cor_cb <- cor.test(
      corr_df$IPA,
      corr_df$C_butyricum,
      method = "spearman",
      exact = FALSE
    )

    cb_summary <- data.frame(
      Comparison = "IPA vs C. butyricum",
      Method = "Spearman",
      N = nrow(corr_df),
      Rho = unname(cor_cb$estimate),
      P_value = cor_cb$p.value
    )

    # ========================================================
    # 13. IPA vs C. sporogenes: Spearman
    # ========================================================

    cor_cs <- cor.test(
      corr_df$IPA,
      corr_df$C_sporogenes,
      method = "spearman",
      exact = FALSE
    )

    cs_summary <- data.frame(
      Comparison = "IPA vs C. sporogenes",
      Method = "Spearman",
      N = nrow(corr_df),
      Rho = unname(cor_cs$estimate),
      P_value = cor_cs$p.value
    )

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
    # 14. Correlation plots
    # ========================================================

    p_cb <- ggplot(
      corr_df,
      aes(
        x = C_butyricum,
        y = IPA,
        shape = Response
      )
    ) +
      geom_point(
        size = 3,
        alpha = 0.85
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
        shape = "Response",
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

    p_cs <- ggplot(
      corr_df,
      aes(
        x = C_sporogenes,
        y = IPA,
        shape = Response
      )
    ) +
      geom_point(
        size = 3,
        alpha = 0.85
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
        shape = "Response",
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

    # ========================================================
    # 15. Optional within-response-group correlations
    # ========================================================

    group_corr <- corr_df %>%
      group_by(Response) %>%
      group_modify(
        ~{

          cb_test <- if (
            nrow(.x) >= 3 &&
            sd(.x$IPA) > 0 &&
            sd(.x$C_butyricum) > 0
          ) {
            cor.test(
              .x$IPA,
              .x$C_butyricum,
              method = "spearman",
              exact = FALSE
            )
          } else {
            NULL
          }

          cs_test <- if (
            nrow(.x) >= 3 &&
            sd(.x$IPA) > 0 &&
            sd(.x$C_sporogenes) > 0
          ) {
            cor.test(
              .x$IPA,
              .x$C_sporogenes,
              method = "spearman",
              exact = FALSE
            )
          } else {
            NULL
          }

          tibble(
            N = nrow(.x),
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
        "IPA_microbiome_correlations_by_response_group.csv"
      ),
      row.names = FALSE
    )
  }
}

# ============================================================
# 16. Save session information
# ============================================================

capture.output(
  sessionInfo(),
  file = file.path(
    outdir,
    "sessionInfo.txt"
  )
)

message(
  "Clinical serum metabolomics analysis completed."
)
message(
  "Results saved to: ",
  outdir
)
