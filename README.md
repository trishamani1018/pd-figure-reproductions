# Reproducing Figures from Parkinson's Disease Transcriptomics Studies

## Goal
To reproduce key transcriptomic analyses from published Parkinson's disease papers in R, evaluating differential gene expression and pathway enrichment through visualizations while developing a reproducible workflow and a critical understanding of each study's computational methods.

## Papers
- van den Hurk et al. (2022), *npj Parkinson's Disease*: https://www.nature.com/articles/s41531-022-00400-0
- Gómez-Garre et al. (2022), *npj Parkinson's Disease*: https://www.nature.com/articles/s41531-022-00415-7

## Figures
| Script | Paper and figure | Data source |
|---|---|---|
| van-den-hurk/van_den_hurk_figures.R | van den Hurk, Figs 2D–F, 3A, 3E/F; Fig 4 (network built in Cytoscape) | Paper's supplementary table |
| gomez-garre/gomez_garre_figures.R | Gómez-Garre, Figs 2 and 3 | Values reported in the paper and supplement |

The van den Hurk analysis starts from gene-level supplementary data. The Gómez-Garre figures are redrawn from reported values, since raw counts are available only on request.


## How to run (van den Hurk)
1. Download the gene-level supplementary table from the [paper](https://doi.org/10.1038/s41531-022-00400-0).
2. Save it as `van-den-hurk/data/vandenHurk_paper_data.xlsx`.
3. In RStudio, open the script, set the working directory to the source file location and run it.

## How to run (Gómez-Garre)
1. In RStudio, open `gomez-garre/gomez_garre_figures.R`.
2. Set the working directory to the source file location.
3. Click **Source**. No data download is needed, since the values are in the script.

## Tools
- **Language:** R
- **Data handling:** readxl, dplyr, tidyr, stringr
- **Enrichment analysis:** fgsea, msigdbr, Human Phenotype Ontology
- **Visualization:** ggplot2, ggrepel, pheatmap, patchwork, VennDiagram
- **Network analysis:** Cytoscape (EnrichmentMap, AutoAnnotate)


