##############################################################################
# Reproducing figures from:
#   van den Hurk et al. (2022). Druggable transcriptomic pathways revealed in
#   Parkinson's patient-derived midbrain neurons. npj Parkinson's Disease 8:134.
#   https://doi.org/10.1038/s41531-022-00400-0
#
# Outputs
#   Fig 2D        number of up/down dysregulated genes per dataset
#   Fig 2E        volcano plot (bulk-iN-Mixed)
#   Fig 2F        housekeeping gene expression (GAPDH, ACTB)
#   Fig 3A        log2 fold changes of the top 20 genes by D.overall
#   Fig 3E/F      HPO phenotype enrichment (style reproduction)
#   Fig 4         GO:BP GSEA and input files for Cytoscape EnrichmentMap
#   Extra         exploratory PCA of dataset-level averages (my own addition)
#
# These are approximate reproductions: the analysis starts from the paper's
# gene-level supplementary table, not from raw reads, and some steps (gene set
# versions, theme assignment) differ from the original.
#
# Setup
#   1. Download the gene-level supplementary table from the paper's page.
#   2. Save it as data/vandenHurk_paper_data.xlsx
#   3. Set the working directory to the repository folder and run:
#      source("van_den_hurk_figures.R")
##############################################################################

# Install once if needed:
# install.packages(c("readxl", "dplyr", "tidyr", "stringr", "ggplot2",
#                    "pheatmap", "patchwork", "ggrepel", "matrixStats",
#                    "msigdbr", "BiocManager"))
# BiocManager::install("fgsea")

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(pheatmap)
library(grid)
library(patchwork)
library(ggrepel)
library(matrixStats)
library(fgsea)
library(msigdbr)

data_file <- file.path("data", "vandenHurk_paper_data.xlsx")
fig_dir   <- "figures"
res_dir   <- "results"

if (!file.exists(data_file)) {
  stop("Data file not found: ", data_file, " (see Setup at the top of the script)")
}
dir.create(fig_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)

# ---- 1. Load data ----------------------------------------------------------
# The sheet has a two-row header (dataset group, then variable name), so both
# rows are skipped and column names are assigned here.
id_block <- c(
  "ensembl_gene_id", "external_gene_name",
  "expression_Midbrain_NX", "expressed_Midbrain",
  "D.overall", "Rank.overall",
  "nstudies_expressed", "nstudies_up", "nstudies_down",
  "directionality_score"
)
dataset_fields <- c(
  "expressed", "meanTPM_PD", "meanTPM_Control",
  "TPM_pval", "TPM_avgLog2FC",
  "counts_pval", "counts_avgLog2FC",
  "combined_pval", "combined_pval_adj", "combined_avgLog2FC",
  "desirability.pval", "desirability.FC", "desirability.MidbrainExpr",
  "D.dataset", "Rank.dataset"
)
datasets <- c(
  "sc-iPS-PatchSeq", "sc-iPS-10XSeq",
  "bulk-iPS-Dopa", "bulk-iPS-Mixed",
  "bulk-iN-Dopa", "bulk-iN-Mixed"
)
dataset_block <- unlist(lapply(datasets, function(d) paste0(d, "__", dataset_fields)))

raw <- read_excel(data_file, sheet = 1, skip = 2, col_names = FALSE)
stopifnot(ncol(raw) == length(id_block) + length(dataset_block))
colnames(raw) <- c(id_block, dataset_block)

# Everything except gene IDs/names and the "expressed" flags is numeric
text_cols <- c("ensembl_gene_id", "external_gene_name", "expressed_Midbrain",
               grep("__expressed$", names(raw), value = TRUE))
df <- raw %>%
  mutate(across(-all_of(text_cols), as.numeric))

cat("Loaded", nrow(df), "genes x", ncol(df), "columns\n")

# One row per gene symbol (highest D.overall), expressed in >= 1 study.
# Used for the enrichment analyses and the PCA.
genes_df <- df %>%
  filter(!is.na(external_gene_name), external_gene_name != "",
         !is.na(D.overall), nstudies_expressed >= 1) %>%
  group_by(external_gene_name) %>%
  slice_max(order_by = D.overall, n = 1, with_ties = FALSE) %>%
  ungroup()

gene_ranks <- sort(setNames(genes_df$D.overall, genes_df$external_gene_name),
                   decreasing = TRUE)
cat("Ranked gene list:", length(gene_ranks), "genes\n")

# ---- 2. Fig 2D: dysregulated genes per dataset -----------------------------
# Cutoff: P < 0.05 and fold change >= 1.25 in either direction
fc_cutoff <- log2(1.25)

fig2d <- bind_rows(lapply(datasets, function(d) {
  p  <- df[[paste0(d, "__combined_pval")]]
  fc <- df[[paste0(d, "__combined_avgLog2FC")]]
  tibble(
    dataset   = d,
    direction = c("Up", "Down"),
    n_genes   = c(sum(p < 0.05 & fc >=  fc_cutoff, na.rm = TRUE),
                  sum(p < 0.05 & fc <= -fc_cutoff, na.rm = TRUE))
  )
}))

# Down counts are plotted as negative values so the bars diverge from zero
nudge <- max(fig2d$n_genes) * 0.05
fig2d <- fig2d %>%
  mutate(
    dataset     = factor(dataset, levels = rev(datasets)),
    signed_n    = ifelse(direction == "Down", -n_genes, n_genes),
    label_pos   = signed_n + ifelse(direction == "Down", -nudge, nudge),
    label_hjust = ifelse(direction == "Down", 1, 0)
  )
max_val <- max(fig2d$n_genes) * 1.25

p2d <- ggplot(fig2d, aes(x = dataset, y = signed_n)) +
  geom_col(fill = "grey60", width = 0.65) +
  geom_text(aes(y = label_pos, label = n_genes, hjust = label_hjust), size = 3.5) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_y_continuous(limits = c(-max_val, max_val), labels = abs) +
  coord_flip(clip = "off") +
  annotate("text", x = length(datasets) + 0.8, y = c(-0.6, 0.6) * max_val,
           label = c("Downregulated", "Upregulated"),
           fontface = "italic", size = 3.5) +
  labs(title = "Fig 2D: dysregulated genes per dataset",
       subtitle = "P < 0.05 and fold change \u2265 1.25",
       x = NULL, y = "Number of differentially expressed genes") +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(30, 10, 10, 10))

print(p2d)
ggsave(file.path(fig_dir, "fig2D_up_down_genes.png"), p2d,
       width = 7, height = 5, bg = "white")

# ---- 3. Fig 2E: volcano plot (bulk-iN-Mixed) -------------------------------
volcano_dataset <- "bulk-iN-Mixed"
volcano_df <- tibble(
  pval   = df[[paste0(volcano_dataset, "__combined_pval")]],
  log2FC = df[[paste0(volcano_dataset, "__combined_avgLog2FC")]],
  D      = df[[paste0(volcano_dataset, "__D.dataset")]]
) %>%
  filter(!is.na(pval), !is.na(log2FC))

p2e <- ggplot(volcano_df, aes(x = log2FC, y = -log10(pval), color = D)) +
  geom_point(alpha = 0.6, size = 0.8) +
  scale_color_gradient(low = "lightblue", high = "darkred",
                       name = "Dysregulation\nscore (D)") +
  geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = paste("Fig 2E: volcano plot,", volcano_dataset),
       x = "log2 fold change (PD vs Control)", y = "-log10(p-value)") +
  theme_minimal()

print(p2e)
ggsave(file.path(fig_dir, "fig2E_volcano.png"), p2e,
       width = 6.5, height = 5.5, bg = "white")

# ---- 4. Fig 2F: housekeeping genes -----------------------------------------
hk_genes <- c("GAPDH", "ACTB")

fig2f <- bind_rows(lapply(datasets, function(d) {
  df %>%
    filter(external_gene_name %in% hk_genes) %>%
    transmute(external_gene_name, dataset = d,
              PD      = .data[[paste0(d, "__meanTPM_PD")]],
              Control = .data[[paste0(d, "__meanTPM_Control")]])
})) %>%
  pivot_longer(c(PD, Control), names_to = "group", values_to = "meanTPM") %>%
  mutate(dataset = factor(dataset, levels = datasets))

p2f <- ggplot(fig2f, aes(x = dataset, y = meanTPM, fill = group)) +
  geom_col(position = "dodge") +
  facet_wrap(~external_gene_name, scales = "free_y") +
  labs(title = "Fig 2F: housekeeping genes", x = NULL, y = "Mean TPM", fill = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p2f)
ggsave(file.path(fig_dir, "fig2F_housekeeping_genes.png"), p2f,
       width = 7, height = 4.5, bg = "white")

print(df %>% filter(external_gene_name %in% hk_genes) %>%
        select(external_gene_name, D.overall))

# ---- 5. Fig 3A: heatmap of the top 20 genes by D.overall -------------------
top20 <- df %>% arrange(desc(D.overall)) %>% slice_head(n = 20)

to_matrix <- function(suffix) {
  m <- as.matrix(top20[, paste0(datasets, suffix)])
  dimnames(m) <- list(top20$external_gene_name, datasets)
  m
}
fc_matrix   <- to_matrix("__combined_avgLog2FC")
pval_matrix <- to_matrix("__combined_pval")

# Heatmap of effect sizes with significance stars.
# fc_matrix and pval_matrix must have the same dimensions (genes x datasets).
# Stars are based on unadjusted p-values.
plot_significance_heatmap <- function(fc_matrix, pval_matrix, title, filename,
                                      thresholds = c(0.05, 0.01, 0.001, 0.0001),
                                      stars = c("*", "**", "***", "****"),
                                      width = 7, height = 6) {
  stopifnot(identical(dim(fc_matrix), dim(pval_matrix)),
            length(thresholds) == length(stars))
  
  # Apply loosest to strictest, so the strictest threshold met wins
  star_matrix <- matrix("", nrow(pval_matrix), ncol(pval_matrix),
                        dimnames = dimnames(pval_matrix))
  for (i in order(thresholds, decreasing = TRUE)) {
    star_matrix[!is.na(pval_matrix) & pval_matrix < thresholds[i]] <- stars[i]
  }
  
  limit <- max(abs(fc_matrix), na.rm = TRUE)
  ph <- pheatmap(fc_matrix,
                 cluster_rows = FALSE, cluster_cols = FALSE,
                 color = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
                 breaks = seq(-limit, limit, length.out = 101),
                 display_numbers = star_matrix,
                 number_color = "black", fontsize_number = 12,
                 main = title, silent = TRUE)
  
  legend_text <- paste("Unadjusted p-value:",
                       paste(stars, "<", format(thresholds, scientific = FALSE,
                                                drop0trailing = TRUE, trim = TRUE),
                             collapse = "    "))
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(y = 1, height = 0.95, just = "top"))
    grid.draw(ph$gtable)
    popViewport()
    grid.text(legend_text, y = 0.02, gp = gpar(fontsize = 9, fontface = "italic"))
  }
  
  draw()
  png(filename, width = width, height = height, units = "in", res = 200)
  draw()
  dev.off()
  invisible(ph)
}

plot_significance_heatmap(
  fc_matrix, pval_matrix,
  title    = "Fig 3A: top 20 genes by D.overall (log2FC)",
  filename = file.path(fig_dir, "fig3A_top20_heatmap.png")
)

# ---- 6. Fig 3E/F: HPO phenotype enrichment ---------------------------------
# Tests whether genes annotated to each Human Phenotype Ontology (HPO) term
# are concentrated near the top of the D.overall ranking. Schizophrenia is
# included as a comparison term.
#
# The annotation file is updated over time. It is downloaded once and the
# local copy is reused; results can differ with a different HPO release.
hpo_file <- file.path("data", "phenotype_to_genes.txt")
if (!file.exists(hpo_file)) {
  download.file("https://purl.obolibrary.org/obo/hp/hpoa/phenotype_to_genes.txt",
                hpo_file, mode = "wb")
}
hpo_raw <- read.delim(hpo_file, comment.char = "#", quote = "",
                      stringsAsFactors = FALSE)
stopifnot(all(c("hpo_id", "gene_symbol") %in% names(hpo_raw)))

hpo_terms_E <- c(
  "HP:0001300" = "Parkinsonism",
  "HP:0000726" = "Dementia",
  "HP:0100753" = "Schizophrenia"
)
hpo_terms_F <- c(
  "HP:0002304" = "Akinesia",
  "HP:0002067" = "Bradykinesia",
  "HP:0100660" = "Dyskinesia",
  "HP:0002172" = "Postural instability",
  "HP:0002063" = "Rigidity",
  "HP:0002322" = "Resting tremor"
)

build_gene_sets <- function(terms) {
  sets <- lapply(names(terms), function(id) {
    genes <- hpo_raw$gene_symbol[hpo_raw$hpo_id == id]
    unique(genes[!is.na(genes) & genes != ""])
  })
  setNames(sets, unname(terms))
}

# D.overall is never negative, so only positive enrichment is tested
run_hpo_gsea <- function(gene_sets) {
  set.seed(42)
  fgsea(pathways = gene_sets, stats = gene_ranks, scoreType = "pos",
        eps = 0, nPermSimple = 10000) %>%
    as_tibble() %>%
    arrange(desc(NES)) %>%
    select(pathway, NES, pval, padj, size)
}

# Weighted running enrichment score (Subramanian et al. 2005), for plotting
running_es <- function(stats, gene_set) {
  hit  <- names(stats) %in% gene_set
  step <- ifelse(hit, abs(stats) / sum(abs(stats[hit])), -1 / sum(!hit))
  data.frame(position = seq_along(stats), es = unname(cumsum(step)), hit = hit)
}

sig_label <- function(term, tab) {
  p <- tab$padj[match(term, tab$pathway)]
  tier <- if (is.na(p)) "ns" else if (p < 0.001) "***" else
    if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
  paste(term, tier)
}

# Three stacked panels: enrichment curves, hit positions, D.overall decay
plot_hpo_panel <- function(gene_sets, tab, title, colors) {
  terms <- names(gene_sets)
  curves <- bind_rows(lapply(terms, function(t) {
    cbind(running_es(gene_ranks, gene_sets[[t]]), term = t)
  }))
  curves$term <- factor(curves$term, levels = terms)
  
  p_curve <- ggplot(curves, aes(position, es, color = term)) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = colors, name = "HPO term", breaks = terms,
                       labels = vapply(terms, sig_label, character(1), tab = tab,
                                       USE.NAMES = FALSE)) +
    labs(title = title, x = NULL, y = "Enrichment score") +
    theme_minimal()
  
  p_ticks <- ggplot(filter(curves, hit),
                    aes(position, factor(term, levels = rev(terms)), color = term)) +
    geom_point(shape = "|", size = 4) +
    scale_color_manual(values = colors, guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
  
  decay <- data.frame(position = seq_along(gene_ranks), D = unname(gene_ranks),
                      gene = names(gene_ranks))
  p_decay <- ggplot(decay, aes(position, D)) +
    geom_line() +
    geom_point(data = head(decay, 3), size = 1) +
    geom_text_repel(data = head(decay, 3), aes(label = gene),
                    nudge_x = nrow(decay) * 0.15, direction = "y",
                    segment.linetype = "dotted", size = 3,
                    fontface = "italic", seed = 42) +
    annotate("text", x = nrow(decay) * 0.3, y = max(decay$D) * 0.6,
             label = "\u2190 more dysregulated", hjust = 0, size = 3) +
    labs(x = "Position in ranked gene list", y = expression(D[overall])) +
    theme_minimal()
  
  (p_curve / p_ticks / p_decay) + plot_layout(heights = c(3, 1, 1.5))
}

colors_E <- c("Parkinsonism" = "firebrick", "Dementia" = "royalblue",
              "Schizophrenia" = "black")
colors_F <- c("Akinesia" = "midnightblue", "Bradykinesia" = "purple4",
              "Dyskinesia" = "orchid", "Postural instability" = "deeppink3",
              "Rigidity" = "hotpink", "Resting tremor" = "goldenrod")

for (panel in list(
  list(id = "fig3E", terms = hpo_terms_E, colors = colors_E,
       title = "Fig 3E: Parkinsonism, dementia and schizophrenia"),
  list(id = "fig3F", terms = hpo_terms_F, colors = colors_F,
       title = "Fig 3F: PD motor symptoms")
)) {
  sets <- build_gene_sets(panel$terms)
  tab  <- run_hpo_gsea(sets)
  print(tab)
  write.csv(tab, file.path(res_dir, paste0(panel$id, "_hpo_gsea.csv")),
            row.names = FALSE)
  p <- plot_hpo_panel(sets, tab, panel$title, panel$colors)
  print(p)
  ggsave(file.path(fig_dir, paste0(panel$id, "_hpo_enrichment.png")), p,
         width = 7, height = 7, bg = "white")
}

# ---- 7. Exploratory PCA (not a figure from the paper) ----------------------
# The supplementary table has only group averages, so each dataset's PD and
# Control mean TPM is treated as one pseudo-sample (12 points). These are not
# biological replicates and the plot should not be read as a per-patient PCA.
expr <- as.matrix(genes_df[, c(paste0(datasets, "__meanTPM_PD"),
                               paste0(datasets, "__meanTPM_Control"))])
colnames(expr) <- c(paste0(datasets, "_PD"), paste0(datasets, "_Control"))
expr <- log2(expr + 1)
expr <- expr[rowSums(!is.finite(expr)) == 0, ]

top_var <- order(rowVars(expr), decreasing = TRUE)[1:500]
pca <- prcomp(t(expr[top_var, ]), center = TRUE, scale. = TRUE)
var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     sample = colnames(expr),
                     group = rep(c("PD", "Control"), each = length(datasets)))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 4, alpha = 0.85) +
  geom_text_repel(size = 3, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c(PD = "firebrick", Control = "steelblue"), name = NULL) +
  labs(title = "Exploratory PCA of dataset-level averages",
       x = paste0("PC1 (", var_pct[1], "% variance)"),
       y = paste0("PC2 (", var_pct[2], "% variance)")) +
  theme_minimal() +
  theme(legend.position = "top")

print(p_pca)
ggsave(file.path(fig_dir, "pca_dataset_averages.png"), p_pca,
       width = 7, height = 6, bg = "white")

# ---- 8. Fig 4: GO biological process GSEA (network is built in Cytoscape) ------------------------
# msigdbr 10 renamed the category arguments
go_bp <- if (packageVersion("msigdbr") >= "10.0.0") {
  msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
} else {
  msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")
}

min_size <- 15
max_size <- 500
pathways <- split(go_bp$gene_symbol, go_bp$gs_name)
pathways <- pathways[lengths(pathways) >= min_size & lengths(pathways) <= max_size]
cat("GO:BP gene sets after size filter:", length(pathways), "\n")

set.seed(42)
gsea_go <- fgsea(pathways = pathways, stats = gene_ranks, scoreType = "pos",
                 minSize = min_size, maxSize = max_size, eps = 0) %>%
  as_tibble() %>%
  filter(!is.na(padj), !is.na(NES), padj < 0.01)
cat("Significant pathways (padj < 0.01):", nrow(gsea_go), "\n")
stopifnot(nrow(gsea_go) >= 2)

write.csv(gsea_go %>% select(pathway, NES, pval, padj, size),
          file.path(res_dir, "fig4_go_bp_gsea.csv"), row.names = FALSE)

# Theme labels are assigned to the top 150 pathways by adjusted p-value
top_paths <- gsea_go %>% arrange(padj) %>% slice_head(n = 150)

clean_name <- function(x) tolower(gsub("_", " ", sub("^GOBP_", "", x)))

# Assign each pathway to one of six themes by keyword matching on its name.
# This is my own simple substitute for manual or AutoAnnotate clustering, so
# assignments can be imperfect. Ties go to the theme listed first.
theme_keywords <- list(
  "Cellular & Oxidative Stress Responses" = c(
    "stress", "oxidative", "reactive oxygen", "apopto", "autophag", "lysosom",
    "unfolded protein", "misfold", "chaperone", "detoxification", "xenobiotic",
    "ferroptosis", "necro", "hypoxia", "heat shock", "protein folding", "dna damage"
  ),
  "Energy & Metabolism" = c(
    "metabolic", "metabolism", "lipid", "fatty acid", "cholesterol", "steroid",
    "glucose", "glycolysis", "mitochondri", "oxidative phosphorylation",
    "carbohydrate", "amino acid", "nucleotide", "purine", "pyrimidine", "ketone",
    "insulin", "glycogen", "phospholipid", "sphingolipid", "glycerolipid",
    "monosaccharide"
  ),
  "Glia, Inflammation & Immunity" = c(
    "immune", "inflammat", "cytokine", "leukocyte", "lymphocyte", "t cell",
    "b cell", "interferon", "interleukin", "antigen", "glia", "glial",
    "microglia", "astrocyte", "chemotaxis", "complement", "macrophage",
    "neutrophil", "hematopoie", "myeloid"
  ),
  "Neurotransmission & Synaptic Function" = c(
    "synap", "neurotransmitter", "postsynap", "presynap", "action potential",
    "glutamate receptor", "gaba", "dopamine", "neuropeptide", "neuromuscular",
    "potassium ion", "sodium ion", "calcium ion", "learning", "memory",
    "synaptic vesicle", "synaptic plasticity"
  ),
  "Cytoskeleton & Neuromorphogenesis" = c(
    "actin", "cytoskelet", "microtubule", "filament", "cell adhesion", "cadherin",
    "integrin", "extracellular matrix", "collagen", "cell junction",
    "lamellipodium", "filopodium", "dendrite", "axon", "neuron projection",
    "neurite", "morphogenesis", "wnt signaling", "notch signaling",
    "cell migration", "cell polarity"
  ),
  "Intracellular Trafficking" = c(
    "transport", "trafficking", "vesicle", "golgi", "endosom", "exocytosis",
    "endocytosis", "secretion", "protein localization", "protein targeting",
    "ubiquitin", "proteasom", "recycling", "clathrin"
  )
)

classify_theme <- function(pathway) {
  name <- clean_name(pathway)
  scores <- sapply(theme_keywords, function(k) sum(str_detect(name, fixed(k))))
  if (max(scores) == 0) "Unclassified" else names(which.max(scores))
}

nodes_df <- top_paths %>%
  transmute(name = pathway, NES, padj, size,
            cluster = vapply(pathway, classify_theme, character(1)))
print(table(nodes_df$cluster))

write.table(nodes_df %>% select(Name = name, Theme = cluster),
            file.path(res_dir, "pathway_themes_for_cytoscape.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- 9. Export files for Cytoscape EnrichmentMap ---------------------------
gmt <- vapply(names(pathways), function(p) {
  paste(c(p, clean_name(p), pathways[[p]]), collapse = "\t")
}, character(1))
writeLines(gmt, file.path(res_dir, "genesets_for_cytoscape.gmt"))

write.table(
  gsea_go %>% transmute(Name = pathway, Description = clean_name(pathway),
                        pvalue = pval, qvalue = padj, phenotype = 1),
  file.path(res_dir, "enrichment_results_for_cytoscape.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(data.frame(gene = names(gene_ranks), score = unname(gene_ranks)),
            file.path(res_dir, "ranked_genes.rnk"),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# ---- 10. Record package versions -------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(res_dir, "session_info.txt"))
cat("Done. Figures are in", fig_dir, "and tables are in", res_dir, "\n")