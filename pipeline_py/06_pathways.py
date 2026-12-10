# Gene set enrichment analysis (GSEA) of the differential expression between conditions, per cell type.
# Plots are written to files.
# Gene sets: MSigDB Hallmark, release 2025.1 (pipeline_py/reference/h.all.v2025.1.Hs.symbols.gmt) instead of Reactome.
# GSEA: fgsea (Bioconductor; fgseaMultilevel with its defaults, through rpy2) instead of decoupler's dc.mt.gsea.
# Multiple testing: Benjamini-Hochberg across all cell type x gene set tests of each contrast together, instead of within
# each cell type.
# Usage: python 06_pathways.py   (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default run)
# Input: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/04_differential_expression/<contrast>/all/de_all_cell_types.tsv
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/06_pathways/<contrast>/: gsea.tsv (cell type, gene set, score, p-value,
#   adjusted p-value, log2err), figures/barplot_<cell type>.png; 06_pathways/fgsea_settings.txt (fgsea version, seed)

import warnings

warnings.filterwarnings(
    "ignore",
    message=r".*The method obs_vector is deprecated.*",
    category=FutureWarning,
)

warnings.filterwarnings(
    "ignore",
    message=r".*Tight layout not applied.*",
    category=UserWarning,
)

import logging
import os

import decoupler as dc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import rpy2.rinterface_lib.callbacks as rcb
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
from rpy2.robjects.conversion import localconverter
from scipy.stats import false_discovery_control

from config import OUT_ROOT, PIPELINE_DIR, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)

sc.set_figure_params(figsize=(3, 3), frameon=False)

rcb.logger.setLevel(logging.ERROR)
ro.r("suppressMessages(library(fgsea))")
FGSEA_SEED = 42

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out_root = run / "06_pathways"


def safe(name):  # cell-type names as file names
    return "".join(c if c.isalnum() or c in "-." else "_" for c in str(name))


# MSigDB Hallmark gene sets, release 2025.1, from a file in the repository
gmt = PIPELINE_DIR / "reference" / "h.all.v2025.1.Hs.symbols.gmt"

hallmark = dc.pp.read_gmt(gmt)

geneset_size = hallmark.groupby("source").size()
hallmark = hallmark.loc[
    [15 < geneset_size.loc[gset] < 500 for gset in hallmark["source"]]
]
log(f"Hallmark 2025.1: {hallmark['source'].nunique()} gene sets of 15-500 genes")
ro.globalenv["pathways"] = ro.ListVector({gset: ro.StrVector(genes.tolist()) for gset, genes in hallmark.groupby("source")["target"]})
fgsea_version = ro.r('as.character(packageVersion("fgsea"))')[0]
out_root.mkdir(parents=True, exist_ok=True)
(out_root / "fgsea_settings.txt").write_text(f"fgsea {fgsea_version}, fgseaMultilevel with default arguments\nset.seed({FGSEA_SEED}) before each call (one call per contrast x cell type)\np-values: fgsea's raw pval; Benjamini-Hochberg across all cell type x gene set tests of each contrast\n")
log(f"fgsea {fgsea_version}, seed {FGSEA_SEED}")

for contrast in ["SLE_vs_control", "SjD_vs_control"]:
    res_df = pd.read_csv(run / "04_differential_expression" / contrast / "all" / "de_all_cell_types.tsv", sep="\t")

    # one row per cell type; genes without a statistic are left out
    data = res_df.pivot_table(index="cell_type", columns="variable", values="stat")
    out = out_root / contrast
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    # fgsea (Bioconductor; Korotkevich et al. 2021, bioRxiv 060012). Its default, fgseaMultilevel, estimates small
    # p-values to arbitrary precision (down to eps = 1e-50), as Benjamini-Hochberg over about 1,250 tests per contrast
    # needs; decoupler's dc.mt.gsea (decoupler 2.2.0) computes p-values from 1,000 permutations, with no +1, so a p-value
    # can be 0.
    # fgsea is run with its defaults, once per cell type with all gene sets, ranked by the PyDESeq2 Wald statistic of that
    # cell type's own genes (those kept by the expression filters of 04_differential_expression.py). Its raw p-values are
    # used; its padj (within one call, i.e. within the cell type) is not. Benjamini-Hochberg is applied once to all p-values
    # of the contrast. R's seed is set before each call, so each cell type's result does not depend on the order of calls.
    scores, pvalues, log2errs = {}, {}, {}
    for cell_type in data.index:
        row = data.loc[cell_type].dropna()
        stats = ro.FloatVector(row.to_numpy(dtype=float))
        stats.names = ro.StrVector(row.index.astype(str).tolist())
        ro.globalenv["stats"] = stats
        ro.r(f"set.seed({FGSEA_SEED}); res <- as.data.frame(fgsea(pathways = pathways, stats = stats))"
             "[, c('pathway', 'pval', 'NES', 'log2err')]")
        with localconverter(ro.default_converter + pandas2ri.converter):
            res = ro.conversion.rpy2py(ro.globalenv["res"])
        for r in res.itertuples(index=False):
            scores[(cell_type, r.pathway)] = r.NES
            pvalues[(cell_type, r.pathway)] = r.pval
            log2errs[(cell_type, r.pathway)] = r.log2err
    score = pd.Series(scores).unstack()
    pvalue = pd.Series(pvalues).unstack()
    flat = pvalue.stack().dropna()
    padj = pd.Series(false_discovery_control(flat.values, method="bh"), index=flat.index).unstack()
    table = pd.concat({"score": score.stack().dropna(), "pvalue": flat, "padj": padj.stack().dropna(),
                       "log2err": pd.Series(log2errs)}, axis=1)
    table.index.names = ["cell_type", "gene_set"]
    table.reset_index().sort_values(["padj", "cell_type"]).to_csv(out / "gsea.tsv", sep="\t", index=False)

    for cell_type in score.index:
        mask = (padj.loc[[cell_type]].T < 0.05).iloc[:, 0].fillna(False)
        if not mask.any():
            continue
        score_ct = score.loc[[cell_type], mask]

        fig = dc.pl.barplot(data=score_ct, name=cell_type, top=15, return_fig=True)

        ax = fig.axes[0]
        ax.tick_params(axis="y", labelsize=8)
        fig.savefig(fig_dir / f"barplot_{safe(cell_type)}.png", dpi=150, bbox_inches="tight")
        plt.close("all")
    log(f"{contrast}: {len(table)} cell type x gene set tests; adjusted p < 0.05 in {int((table['padj'] < 0.05).sum())}")
log("done")
