# sle-sjd-atlas

Code for the analyses in "A computational framework and single-cell atlas explorer for the cell-type-resolved comparison of systemic lupus erythematosus and Sjögren's disease" (Núñez-Nepomuceno et al., in preparation).

Public single-cell RNA-seq datasets of peripheral blood mononuclear cells from systemic lupus erythematosus (SLE) and Sjögren's disease (SjD), each with its own healthy controls, are integrated into one atlas. Cell-type composition, gene expression and pathway enrichment are compared between each disease and its controls and between the two diseases.

## Explorer

The results can be browsed with the atlas explorer at https://genyo-bioinformatics.github.io/sle-sjd-atlas/: gene expression on the UMAP, differential expression per cell type, pathway enrichment and cell-type composition. Its code is in `explorer/` (see `explorer/README.md`); the built site is published on the `gh-pages` branch.

## Data

| Dataset | Disease | Source |
|---|---|---|
| GSE174188 | SLE | GEO (record), Human Cell Atlas (reads), CELLxGENE (labels) |
| GSE135779 (adult arm) | SLE | GEO (count matrices) |
| GSE253568 | SjD | GEO (hashtag labels), Sequence Read Archive PRJNA1066294 (reads) |
| GSE316482 | SjD | GEO (count matrices) |
| HRA003613 | SjD | GSA-Human (record, controlled access), Zenodo 10884425 (count matrix) |

## Software

Analyses were run in the container image `ghcr.io/genyo-bioinformatics/sle-sjd-atlas:atlas-final-2026.10` (digest `sha256:6a59ca9653b1d071955973b4352186e816127b63da46da6d360b078a23ea451e`), whose recipe and package versions are in `container/`. Only the image is published. A SIF is obtained from it with `apptainer pull sle-sjd-atlas.sif docker://ghcr.io/genyo-bioinformatics/sle-sjd-atlas@sha256:6a59ca9653b1d071955973b4352186e816127b63da46da6d360b078a23ea451e`. Main packages: scanpy 1.12.4, anndata 0.13.4, scvi-tools 1.5.1, leidenalg 0.12.0, CellTypist 1.7.1, decoupler 2.2.0, pertpy 1.4.0, PyDESeq2 0.5.4, celda 1.28.0 (DecontX), scDblFinder 1.26.9, fgsea 1.38.0, cellsnp-lite 1.2.3 and vireoSNP 0.5.9. Cell Ranger 10.0.0 was run outside the container.

The scripts in `pipeline_py/` are numbered in the order they run, from data input (00: `00_genotype.py`, `00_inputs.py`) to pathway enrichment (06), followed by the figure scripts (`07_figure_data.py`, `08_figures.R`), which write Figures 2 to 4, the values of Table 1 and the supplementary figures and tables. Figure 1 is `fig1_pipeline.tex`, and Figure 5 is made from screenshots of the explorer. `cellranger.sh` runs Cell Ranger for each 10x library of the datasets reprocessed from reads.

## Citation

Núñez-Nepomuceno D, Liñares-Blanco J, Martín-Gómez A, Alarcón-Riquelme ME, Carmona-Sáez P. A computational framework and single-cell atlas explorer for the cell-type-resolved comparison of systemic lupus erythematosus and Sjögren's disease. In preparation.
