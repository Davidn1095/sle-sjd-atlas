# Reference for the viewer's pathway heatmap test: the rows, row order, columns and cell colours of Figure 4, computed with
# the lines of pipeline_py/08_figures.R that build it (copied verbatim below; marked where they are) from the same files.
# Usage (atlas container): Rscript fig4_reference.R <FIG_DATA folder> <output .json>
suppressPackageStartupMessages({ library(data.table); library(circlize); library(jsonlite) })
args <- commandArgs(TRUE)
DATA <- args[1]

# --- 08_figures.R: format_pathway_label, ct_display, read_ct, LINEAGE / CT_ORDER (verbatim) ---
format_pathway_label <- function(x) {
  s <- sub("^HALLMARK_", "", x); s <- tolower(gsub("_", " ", s))
  s <- tools::toTitleCase(s)
  acro <- c("Ifn"="IFN", "Il2"="IL2", "Il6"="IL6", "Uv"="UV", "Dna"="DNA",
            "Myc"="MYC", "Mtorc1"="MTORC1", "Mtor"="MTOR", "Pi3k"="PI3K",
            "Akt"="AKT", "Tnfa"="TNFA", "Nfkb"="NFKB", "Tgf"="TGF",
            "E2f"="E2F", "G2m"="G2M", "P53"="P53", "Wnt"="WNT",
            "Stat3"="STAT3", "Stat5"="STAT5", "Jak"="JAK", "Kras"="KRAS",
            "Ros"="ROS", "V1"="V1", "V2"="V2")
  for (k in names(acro)) s <- gsub(paste0("\\b", k, "\\b"), acro[k], s)
  s
}
ct_display <- function(x) replace(x, x == "MAIT and gamma-delta T", "MAIT and γδ T")
read_ct <- function(...) {
  x <- fread(...)
  for (c in intersect(c("cell_type", "Cell Type"), names(x))) set(x, j = c, value = ct_display(x[[c]]))
  x
}
LINEAGE <- c("Naive CD4 T" = "CD4 T", "Memory CD4 T" = "CD4 T", "Regulatory T" = "CD4 T",
             "Naive CD8 T" = "CD8 T", "CD8 effector memory T" = "CD8 T", "CD8 effector T (TEMRA)" = "CD8 T",
             "MAIT and γδ T" = "Unconventional T", "NK" = "NK cells",
             "Cycling T&NK" = "NK cells",  # 2026-11-03: the 16th type of the intersect run, next to NK
             "Naive B" = "B cells", "Memory B" = "B cells",
             "Classical monocytes" = "Monocytes", "Non-classical monocytes" = "Monocytes",
             "cDC2" = "DCs", "pDC" = "DCs", "HSPC" = "Progenitor")
CT_ORDER <- names(LINEAGE)
# --- 08_figures.R: gsea table (verbatim) ---
gsea <- rbindlist(list(read_ct(file.path(DATA, "gsea_SLE_vs_control.tsv"))[, `:=`(contrast = "SLE vs HC", block = "SLE")],
                       read_ct(file.path(DATA, "gsea_SjD_vs_control.tsv"))[, `:=`(contrast = "SjD vs HC", block = "SjD")],
                       read_ct(file.path(DATA, "indirect_gsea.tsv"))[, `:=`(contrast = "SLE vs SjD", block = "SLE vs SjD")]),
                  use.names = TRUE, fill = TRUE)
# --- 08_figures.R, Fig 4: rows, order, columns and colours (verbatim) ---
gsea[, pathway := format_pathway_label(gene_set)]
cts <- intersect(CT_ORDER, unique(gsea$cell_type))
sig_paths <- unique(gsea[padj < 0.05, pathway])
ord <- gsea[block %in% c("SLE", "SjD") & pathway %in% sig_paths, .(m = mean(score, na.rm = TRUE)), by = .(pathway, block)][
  , .(tot = sum(abs(m))), by = pathway][order(-tot), pathway]
ord <- c(ord, setdiff(sig_paths, ord))
mat_of <- function(b) {
  m <- matrix(NA_real_, length(ord), length(cts), dimnames = list(ord, cts))
  s <- gsea[block == b & pathway %in% ord & cell_type %in% cts & padj < 0.05]  # white: adjusted p >= 0.05
  m[cbind(s$pathway, s$cell_type)] <- s$score
  m
}
m_sle <- mat_of("SLE"); m_sjd <- mat_of("SjD"); m_ind <- mat_of("SLE vs SjD")
max_abs <- min(4, max(abs(c(m_sle, m_sjd, m_ind)), na.rm = TRUE))
col_fun <- colorRamp2(c(-max_abs, 0, max_abs), c("#2166AC", "white", "#B2182B"))
# --- end of the copied lines ---

gene_set_of <- unique(gsea[, .(pathway, gene_set)])[match(ord, pathway), gene_set]
cells <- rbindlist(lapply(list(`SLE vs HC` = m_sle, `SjD vs HC` = m_sjd, `SLE vs SjD` = m_ind), function(m) {
  i <- which(!is.na(m), arr.ind = TRUE)
  data.table(gene_set = gene_set_of[i[, 1]], cell_type = cts[i[, 2]], nes = m[i], colour = substr(col_fun(m[i]), 1, 7))
}), idcol = "contrast")
# not from 08_figures.R: the viewer's per-gene log2 fold change heatmap uses the same colours with fixed limits of +-4;
# its reference colours on a grid of log2FC values (step 0.001)
col_fun4 <- colorRamp2(c(-4, 0, 4), c("#2166AC", "white", "#B2182B"))
lfc_grid <- round(seq(-4.5, 4.5, by = 0.001), 3)
write_json(list(gene_sets = gene_set_of, labels = ord, cell_types = cts, max_abs = max_abs, cells = cells,
                lfc4 = list(from = -4.5, step = 0.001, colours = substr(col_fun4(lfc_grid), 1, 7))),
           args[2], digits = NA, auto_unbox = TRUE, pretty = FALSE)
cat(length(ord), "rows,", length(cts), "cell types, max_abs", max_abs, ",", nrow(cells), "coloured cells\n")
