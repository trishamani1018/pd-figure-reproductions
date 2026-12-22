# Reproducing Figures from Parkinson's Disease Transcriptomics Studies

## Goal
To reproduce key transcriptomic analyses from published Parkinson's disease papers in R, evaluating differential gene expression and pathway enrichment through visualizations while developing a reproducible workflow and a critical understanding of each study's computational methods.

## Papers
- van den Hurk et al. (2022), *npj Parkinson's Disease*: https://www.nature.com/articles/s41531-022-00400-0
- Gómez-Garre et al. (2022), *npj Parkinson's Disease*: https://www.nature.com/articles/s41531-022-00415-7

## Figures
| Script | Paper and figure | Data source |
|---|---|---|
| van-den-hurk/van_den_hurk_figures.R | van den Hurk, Figs 2D–F, 3A, 3E/F; GO analysis for Fig 4 | Paper's supplementary table |


## How to run (van den Hurk)
1. Download the gene-level supplementary table from the [paper](https://doi.org/10.1038/s41531-022-00400-0).
2. Save it as `van-den-hurk/data/vandenHurk_paper_data.xlsx`.
3. In RStudio, open the script, set the working directory to the source file location and run it.

## Tools
R (ggplot2, pheatmap, fgsea, msigdbr), Cytoscape


