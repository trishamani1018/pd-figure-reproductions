##############################################################################
# Redrawing Figures 2 and 3 from:
#   Gomez-Garre et al. (2022). Transcriptomic analysis reveals an association
#   of FCGBP with Parkinson's disease. npj Parkinson's Disease 8:157.
#   https://doi.org/10.1038/s41531-022-00415-7
#
# Scope: this is NOT a re-analysis of raw data (the paper's RNA-seq counts are
# available only on request). The figures are redrawn from numbers reported in
# the paper and its supplementary material, entered by hand below.
#
# Outputs (saved in figures/)
#   Fig 2       Venn diagram of differentially expressed genes (DEGs)
#   Fig 3A/C    log2 fold change of the 16 validated genes (the paper plots
#               relative quantification, so this is an adaptation)
#   Fig 3B/D    volcano plots of the 16 validated genes
#
# Run: set the working directory to this script's folder, then
#   source("gomez_garre_figures.R")
##############################################################################

# install.packages(c("dplyr", "tidyr", "ggplot2", "ggrepel", "VennDiagram"))

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(VennDiagram)
library(grid)

fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE)


##############################################################################
# FIGURE 2 - Venn diagram of DEGs per comparison
##############################################################################
# Four sets:
#   A = CENT vs HCi     (304 total DEGs)
#   B = dnPD vs CENT    (876 total DEGs)
#   C = dnPD vs HCg     (186 total DEGs)
#   D = HCg vs HCi      (7103 total DEGs)

# ---- 1.1 Exclusive region counts, as shown in the paper's Fig 2 ----------
excl <- list(
  A_only = 44,    # CENT vs HCi only
  B_only = 440,   # dnPD vs CENT only
  C_only = 11,    # dnPD vs HCg only          -> TMEM64, PAQR7
  D_only = 6308,  # HCg vs HCi only           -> NOTCH1
  AB     = 30,    # CENT-HCi & dnPD-CENT only
  AC     = 0,     # CENT-HCi & dnPD-HCg only
  AD     = 222,   # CENT-HCi & HCg-HCi only
  BC     = 1,     # dnPD-CENT & dnPD-HCg only -> FCGBP
  BD     = 396,   # dnPD-CENT & HCg-HCi only
  CD     = 163,   # dnPD-HCg & HCg-HCi only   -> NFRKB, KDM5B, ADGRE2,
  #   HDAC7, NEK6, PRKCD, CBL, STK10, IGF1R
  ABC    = 0,     # CENT-HCi & dnPD-CENT & dnPD-HCg only
  ABD    = 3,     # CENT-HCi & dnPD-CENT & HCg-HCi only
  ACD    = 5,     # CENT-HCi & dnPD-HCg & HCg-HCi only -> SERINC5, RPS17
  BCD    = 6,     # dnPD-CENT & dnPD-HCg & HCg-HCi only -> PKIA
  ABCD   = 0      # all four
)

# ---- 1.2 draw.quad.venn() needs inclusive totals, so sum the regions -----
# Argument order: 1 = C, 2 = D, 3 = A, 4 = B

area1 <- excl$C_only + excl$AC + excl$BC + excl$CD + excl$ABC + excl$ACD + excl$BCD + excl$ABCD
area2 <- excl$D_only + excl$AD + excl$BD + excl$CD + excl$ABD + excl$ACD + excl$BCD + excl$ABCD
area3 <- excl$A_only + excl$AB + excl$AC + excl$AD + excl$ABC + excl$ABD + excl$ACD + excl$ABCD
area4 <- excl$B_only + excl$AB + excl$BC + excl$BD + excl$ABC + excl$ABD + excl$BCD + excl$ABCD

n12  <- excl$CD  + excl$ACD + excl$BCD + excl$ABCD   # C ∩ D
n13  <- excl$AC  + excl$ABC + excl$ACD + excl$ABCD   # C ∩ A
n14  <- excl$BC  + excl$ABC + excl$BCD + excl$ABCD   # C ∩ B
n23  <- excl$AD  + excl$ABD + excl$ACD + excl$ABCD   # D ∩ A
n24  <- excl$BD  + excl$ABD + excl$BCD + excl$ABCD   # D ∩ B
n34  <- excl$AB  + excl$ABC + excl$ABD + excl$ABCD   # A ∩ B
n123 <- excl$ACD + excl$ABCD                          # C ∩ D ∩ A
n124 <- excl$BCD + excl$ABCD                          # C ∩ D ∩ B
n134 <- excl$ABC + excl$ABCD                          # C ∩ A ∩ B
n234 <- excl$ABD + excl$ABCD                          # D ∩ A ∩ B
n1234 <- excl$ABCD

# Check the regions add up to the DEG totals for each comparison
stopifnot(area1 == 186, area2 == 7103, area3 == 304, area4 == 876)

# ---- 1.3 Draw the 4-way Venn diagram -------------------------------------
venn <- draw.quad.venn(
  area1 = area1, area2 = area2, area3 = area3, area4 = area4,
  n12 = n12, n13 = n13, n14 = n14, n23 = n23, n24 = n24, n34 = n34,
  n123 = n123, n124 = n124, n134 = n134, n234 = n234, n1234 = n1234,
  category = c("dnPD vs HCg", "HCg vs HCi", "CENT vs HCi", "dnPD vs CENT"),
  fill = c("slateblue2", "lightcoral", "gold", "palegreen3"),
  alpha = 0.5,
  cat.col = c("darkblue", "darkred", "goldenrod4", "darkgreen"),
  cat.cex = 1.1,
  cex = 1.1,
  fontfamily = "sans",
  cat.fontfamily = "sans",
  ind = FALSE   # don't auto-draw yet - we draw it ourselves below, twice
)

# ---- 1.4 Gene-name callouts ----------------------------------------------
# Positions are in npc units (0 to 1) and were tuned by eye for the saved PNG
# size, so they may look shifted in the Plots pane.

add_label_with_arrow <- function(label, x0, y0, x1, y1, hjust = 0.5,
                                 line_x0 = NULL, line_y0 = NULL) {
  # line_x0/line_y0 default to the text position, but pass your own values
  # to start the arrow further away from the label so it doesn't overlap it
  if (is.null(line_x0)) line_x0 <- x0
  if (is.null(line_y0)) line_y0 <- y0
  
  grid.text(label, x = x0, y = y0, hjust = hjust,
            gp = gpar(fontsize = 11, fontface = "italic"))
  grid.segments(x0 = line_x0, y0 = line_y0, x1 = x1, y1 = y1,
                arrow = arrow(length = unit(0.08, "inches"), type = "closed"),
                gp = gpar(col = "black", lwd = 1.2))
}

draw_fig2_complete <- function() {
  grid.newpage()
  grid.draw(venn)
  
  add_label_with_arrow("TMEM64\nPAQR7", x0 = 0.03, y0 = 0.55, x1 = 0.115, y1 = 0.55,
                       hjust = 0, line_x0 = 0.11)
  add_label_with_arrow("NOTCH1", x0 = 0.97, y0 = 0.50, x1 = 0.885, y1 = 0.55,
                       hjust = 1, line_x0 = 0.90, line_y0 = 0.52)
  add_label_with_arrow("FCGBP", x0 = 0.10, y0 = 0.42, x1 = 0.265, y1 = 0.42,
                       hjust = 0, line_x0 = 0.17)
  add_label_with_arrow("PKIA", x0 = 0.10, y0 = 0.36, x1 = 0.40, y1 = 0.33,
                       hjust = 0, line_x0 = 0.16)
  add_label_with_arrow("SERINC5\nRPS17", x0 = 0.90, y0 = 0.38, x1 = 0.73, y1 = 0.38,
                       hjust = 1, line_x0 = 0.83)
  add_label_with_arrow(
    "NFRKB\nKDM5B\nADGRE2\nHDAC7\nNEK6\nPRKCD\nCBL\nSTK10\nIGF1R",
    x0 = 0.5, y0 = 0.02, x1 = 0.5, y1 = 0.205, hjust = 0.5, line_y0 = 0.18
  )
}

draw_fig2_complete()

png(file.path(fig_dir, "fig2_venn_diagram.png"),
    width = 1800, height = 1600, res = 200)
draw_fig2_complete()
dev.off()


##############################################################################
# FIGURE 3 - validation of the 16 selected genes (qPCR)
##############################################################################
#   Panels A, B: adPD (advanced PD) vs HCs (healthy controls)
#   Panels C, D: PD-sib (healthy siblings of PD patients) vs HCs

# ---- 2.1 Values entered from the paper's supplementary material -----------
val_data <- tribble(
  ~gene,     ~log2FC_adPD, ~padj_adPD, ~log2FC_PDsib, ~padj_PDsib,
  "NEK6",      0.1309,    0.639,   0.7681,  3.80e-23,
  "KDM5B",     0.1865,    0.275,   0.9123,  3.70e-28,
  "NFRKB",     0.0000,    0.984,   1.0122,  4.30e-23,
  "ADGRE2",    0.2079,    0.214,   1.2594,  3.30e-42,
  "HDAC7",    -0.0130,    1.000,   0.6098,  6.70e-16,
  "CBL",       0.1814,    0.705,   0.7102,  4.80e-08,
  "PRKCD",     0.0909,    0.705,   0.9971,  1.40e-38,
  "STK10",     0.0370,    1.000,   1.7727,  0.00e+00,
  "TMEM64",    0.0000,    1.050,   0.0272,  1.00e+00,
  "SERINC5",  -0.0970,    0.919,   0.6544,  1.70e-14,
  "IGF1R",     0.1362,    0.639,   1.1808,  1.10e-37,
  "PAQR7",     0.1712,    0.639,   1.0482,  8.10e-23,
  "PKIA",     -0.0233,    0.955,  -0.0634,  1.00e+00,
  "FCGBP",     1.1230,    0.041,   1.1953,  8.60e-05,
  "RPS17",    -0.0893,    1.000,  -4.1078,  0.00e+00,
  "NOTCH1",    0.1296,    0.685,   1.5558,  0.00e+00
)

# NOTE: TMEM64 padj_adPD was entered as 1.050, which is not a possible
# p-value. Check it against the supplementary table. It is capped at 1 here.
val_data <- val_data %>% mutate(padj_adPD = pmin(padj_adPD, 1))

# The paper's cutoffs: fold change >= 2 (|log2FC| >= 1) and adjusted p < 0.05
classify <- function(log2FC, padj) {
  case_when(
    padj >= 0.05 ~ "Insignificant",
    log2FC >=  1 ~ "up-regulated",
    log2FC <= -1 ~ "down-regulated",
    TRUE         ~ "Flat"    # significant p-value, but below the fold-change cutoff
  )
}
val_data <- val_data %>%
  mutate(result_adPD  = classify(log2FC_adPD, padj_adPD),
         result_PDsib = classify(log2FC_PDsib, padj_PDsib))

# P-values reported as 0 are set to 1e-300 so -log10() stays finite. Their
# height on the volcano plot is therefore a placeholder.
val_data <- val_data %>%
  mutate(
    padj_adPD_plot  = ifelse(padj_adPD  <= 0, 1e-300, padj_adPD),
    padj_PDsib_plot = ifelse(padj_PDsib <= 0, 1e-300, padj_PDsib)
  )

result_colors <- c(
  "up-regulated"   = "firebrick",
  "down-regulated" = "steelblue",
  "Flat"           = "grey60",
  "Insignificant"  = "grey60"
)

# ---- 2.2 Fig 3A / 3C style: bar plot of log2FC per gene ------------------
bar_long <- val_data %>%
  select(gene, log2FC_adPD, result_adPD, log2FC_PDsib, result_PDsib) %>%
  pivot_longer(
    cols = c(log2FC_adPD, log2FC_PDsib),
    names_to = "comparison", values_to = "log2FC"
  ) %>%
  mutate(
    result = ifelse(comparison == "log2FC_adPD", result_adPD, result_PDsib),
    comparison = recode(comparison,
                        log2FC_adPD  = "adPD vs HCs (Fig 3A)",
                        log2FC_PDsib = "PD-sib vs HCs (Fig 3C)")
  ) %>%
  select(gene, comparison, log2FC, result)

p3ac <- ggplot(bar_long, aes(x = reorder(gene, log2FC), y = log2FC, fill = result)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~comparison) +
  scale_fill_manual(values = result_colors, name = "Result") +
  labs(
    title = "Fig 3A/C: 16-gene validation results",
    x = NULL, y = "log2 fold change (vs healthy controls)"
  ) +
  theme_minimal()

print(p3ac)
ggsave(file.path(fig_dir, "fig3AC_gene_barplot.png"), p3ac, width = 9, height = 5.5, bg = "white")

# ---- 2.3 Fig 3B / 3D style: volcano plots --------------------------------
make_volcano <- function(data, log2fc_col, padj_col, result_col, title) {
  ggplot(data, aes(x = .data[[log2fc_col]], y = -log10(.data[[padj_col]]),
                   color = .data[[result_col]], label = gene)) +
    geom_point(size = 2.5) +
    geom_text_repel(size = 3, show.legend = FALSE, max.overlaps = 20) +
    scale_color_manual(values = result_colors, name = "Result") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    labs(title = title, x = "log2 fold change", y = "-log10(adjusted p-value)") +
    theme_minimal()
}

p3b <- make_volcano(val_data, "log2FC_adPD", "padj_adPD_plot", "result_adPD",
                    "Fig 3B: adPD vs HCs")
p3d <- make_volcano(val_data, "log2FC_PDsib", "padj_PDsib_plot", "result_PDsib",
                    "Fig 3D: PD-sib vs HCs")

print(p3b)
ggsave(file.path(fig_dir, "fig3B_volcano_adPD.png"), p3b, width = 7, height = 5.5, bg = "white")

print(p3d)
ggsave(file.path(fig_dir, "fig3D_volcano_PDsib.png"), p3d, width = 7, height = 5.5, bg = "white")

writeLines(capture.output(sessionInfo()), "session_info.txt")
