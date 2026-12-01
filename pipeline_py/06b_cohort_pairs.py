# Direction of the SLE vs SjD differences across cohorts (supplementary): each SLE cohort is compared
# with each SjD cohort, and the direction of every difference of the atlas is compared with that of each cohort pair.
# Not a notebook port: nothing is fitted, the script reads the results of steps 04 and 04b. The indirect comparison is
# that of 07_figure_data.py (difference of the two log2FC vs controls over its SE, Wald z, BH within cell type), and the
# gene set enrichment on z is that of 07_figure_data.py with the settings of 06_pathways.py (Hallmark 2025.1,
# fgseaMultilevel defaults, set.seed(42) before each cell type, BH across all cell type x gene set tests of a comparison).
# The comparison of the atlas (SLE vs SjD with all cohorts) is computed here with the same functions, since 07 runs
# later; 07_figure_data.py stops if the differences it finds are not those of this script.
# Differences of the atlas:
#   genes      gene and cell-type pairs classed as higher in SLE or higher in SjD: differentially expressed vs HC in
#              either disease (adjusted p < 0.05 and |log2FC| >= 1), adjusted p < 0.05 and |difference| >= 1. The
#              equivalence test plays no part in these two classes, so it is not repeated
#   gene sets  cell type x gene set results with adjusted p < 0.05
# A cohort pair can test a gene when both cohorts have a log2FC and SE for it in the cell type, and a gene set when fgsea
# gives it a p-value there. Same direction: the sign of the difference (genes) or of the NES (gene sets) is that of the
# atlas, with no threshold on its size or significance. The six pairs share cohorts with each other and with the atlas, so
# they are not independent of each other nor a replication.
# Usage: python 06b_cohort_pairs.py   (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default
#        run; after steps 04 and 04b; QOS short, 2 cores, 8 GB, about 2 min)
# Input: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/: 04_differential_expression/<contrast>/all/de_all_cell_types.tsv,
#        04b_percohort_de/de_<dataset>.tsv.gz; reference/h.all.v2025.1.Hs.symbols.gmt
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/06b_cohort_pairs/
#   indirect_<SLE dataset>_vs_<SjD dataset>.tsv.gz  the indirect comparison of the pair (columns as indirect.tsv.gz of
#                        07_figure_data.py without the equivalence test; different: classed as higher in either cohort)
#   gsea_<SLE dataset>_vs_<SjD dataset>.tsv         fgsea on its z statistics
#   genes_by_pair.tsv, gene_sets_by_pair.tsv        one row per difference of the atlas and cohort pair: value in the atlas
#                        (_atlas) and in the pair, adjusted p in the pair, whether the pair could test it and whether its
#                        direction is the same
#   genes.tsv            per gene difference of the atlas: the difference, the pairs that could test it (pairs_tested) and
#                        those of them with the same direction (pairs_same)
#   gene_set_results.tsv the same per cell type x gene set result of the atlas
#   gene_sets.tsv        per gene set: cell types significant in the atlas (n_significant) and those of them with the same
#                        direction in every pair that could test them (n_same)
#   (genes.tsv and gene_sets.tsv are Table S2 of Additional file 1)
import logging
import os

import decoupler as dc
import numpy as np
import pandas as pd
import rpy2.rinterface_lib.callbacks as rcb
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
from rpy2.robjects.conversion import localconverter
from scipy.stats import false_discovery_control, norm

from config import DATASETS, OUT_ROOT, PIPELINE_DIR, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)

rcb.logger.setLevel(logging.ERROR)
ro.r("suppressMessages(library(fgsea))")
FGSEA_SEED = 42  # as 06_pathways.py

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out = run / "06b_cohort_pairs"
out.mkdir(parents=True, exist_ok=True)

hallmark = dc.pp.read_gmt(PIPELINE_DIR / "reference" / "h.all.v2025.1.Hs.symbols.gmt")
ro.globalenv["pathways"] = ro.ListVector({g: ro.StrVector(t.tolist()) for g, t in hallmark.groupby("source")["target"]})


def indirect(sle, sjd):
    """Indirect comparison of two DE tables (SLE and SjD, each vs its own controls), as 07_figure_data.py."""
    cols = ["variable", "cell_type", "log_fc", "lfcSE", "stat", "adj_p_value"]
    m = sle[cols].merge(sjd[cols], on=["cell_type", "variable"], suffixes=("_sle", "_sjd"))
    m = m.dropna(subset=["log_fc_sle", "lfcSE_sle", "log_fc_sjd", "lfcSE_sjd"])
    m["diff"] = m["log_fc_sle"] - m["log_fc_sjd"]
    m["se"] = np.sqrt(m["lfcSE_sle"] ** 2 + m["lfcSE_sjd"] ** 2)
    m["z"] = m["diff"] / m["se"]
    m["pvalue"] = 2 * norm.sf(np.abs(m["z"]))
    m["padj"] = m.groupby("cell_type")["pvalue"].transform(lambda p: false_discovery_control(p.to_numpy(), method="bh"))
    for d in ("sle", "sjd"):
        m[f"deg_{d}"] = (m[f"adj_p_value_{d}"] < 0.05) & (m[f"log_fc_{d}"].abs() >= 1)
    m["different"] = (m.deg_sle | m.deg_sjd) & (m["padj"] < 0.05) & (m["diff"].abs() >= 1)
    return m


def gsea(m):
    """fgsea on the z statistics of an indirect comparison, as 07_figure_data.py (settings of 06_pathways.py)."""
    res = []
    for ct, g in m.groupby("cell_type"):
        stats = ro.FloatVector(g["z"].to_numpy(dtype=float))
        stats.names = ro.StrVector(g["variable"].astype(str).tolist())
        ro.globalenv["stats"] = stats
        ro.r(f"set.seed({FGSEA_SEED}); res <- as.data.frame(fgsea(pathways = pathways, stats = stats))"
             "[, c('pathway', 'pval', 'NES', 'log2err')]")
        with localconverter(ro.default_converter + pandas2ri.converter):
            res.append(ro.conversion.rpy2py(ro.globalenv["res"]).assign(cell_type=ct))
    gs = pd.concat(res).rename(columns={"pathway": "gene_set", "NES": "score", "pval": "pvalue"}).dropna(subset=["pvalue"])
    gs["padj"] = false_discovery_control(gs["pvalue"].to_numpy(), method="bh")
    return gs[["cell_type", "gene_set", "score", "pvalue", "padj", "log2err"]].sort_values(["padj", "cell_type"])


def by_pair(atlas, pair_tables, key, value):
    """One row per difference of the atlas and cohort pair: tested, and same direction as the atlas."""
    rows = []
    for (sle, sjd), t in pair_tables.items():
        x = atlas[key + [value]].merge(t[key + [value, "padj"]], on=key, how="left", suffixes=("_atlas", ""), validate="one_to_one")
        rows.append(x.assign(sle_cohort=sle, sjd_cohort=sjd))
    r = pd.concat(rows)
    r["tested"] = r[value].notna()
    r["same"] = r["tested"] & (np.sign(r[value]) == np.sign(r[f"{value}_atlas"]))
    return r


def count_pairs(atlas, r, key):
    """Per difference of the atlas: the pairs that could test it and those with the same direction."""
    n = r.groupby(key).agg(pairs_tested=("tested", "sum"), pairs_same=("same", "sum")).reset_index()
    return atlas.merge(n, on=key, how="left", validate="one_to_one")


# --- the comparison of the atlas: the differences whose direction is checked ---
joint = {d: pd.read_csv(run / "04_differential_expression" / f"{d}_vs_control" / "all" / "de_all_cell_types.tsv", sep="\t")
         for d in ("SLE", "SjD")}
atlas = indirect(joint["SLE"], joint["SjD"])
genes = atlas.loc[atlas["different"], ["variable", "cell_type", "diff", "padj"]].reset_index(drop=True)
atlas_gs = gsea(atlas)
sets = atlas_gs.loc[atlas_gs["padj"] < 0.05, ["gene_set", "cell_type", "score", "padj"]].reset_index(drop=True)
log(f"atlas, SLE vs SjD: {len(genes)} gene differences, {len(sets)} gene set differences")

# --- each SLE cohort against each SjD cohort ---
cohort = {d: pd.read_csv(run / "04b_percohort_de" / f"de_{d}.tsv.gz", sep="\t") for d in DATASETS["dataset"]}
pair_genes, pair_sets = {}, {}
for sle in DATASETS.loc[DATASETS.disease == "SLE", "dataset"]:
    for sjd in DATASETS.loc[DATASETS.disease == "SjD", "dataset"]:
        m = indirect(cohort[sle], cohort[sjd])
        gs = gsea(m)
        m.to_csv(out / f"indirect_{sle}_vs_{sjd}.tsv.gz", sep="\t", index=False)
        gs.to_csv(out / f"gsea_{sle}_vs_{sjd}.tsv", sep="\t", index=False)
        pair_genes[(sle, sjd)], pair_sets[(sle, sjd)] = m, gs
        log(f"{sle} vs {sjd}: {len(m)} gene x cell type pairs in {m.cell_type.nunique()} cell types, {int(m.different.sum())} "
            f"different; {len(gs)} gene set tests, {int((gs.padj < 0.05).sum())} with padj < 0.05")

# --- directions ---
gene_key, set_key = ["variable", "cell_type"], ["gene_set", "cell_type"]
g_pairs = by_pair(genes, pair_genes, gene_key, "diff")
s_pairs = by_pair(sets, pair_sets, set_key, "score")
g_pairs.to_csv(out / "genes_by_pair.tsv", sep="\t", index=False)
s_pairs.to_csv(out / "gene_sets_by_pair.tsv", sep="\t", index=False)
genes, sets = count_pairs(genes, g_pairs, gene_key), count_pairs(sets, s_pairs, set_key)
genes.to_csv(out / "genes.tsv", sep="\t", index=False)
sets.to_csv(out / "gene_set_results.tsv", sep="\t", index=False)
for t in (genes, sets):  # a difference that no pair could test has no direction to compare
    t["same"] = (t["pairs_tested"] > 0) & (t["pairs_same"] == t["pairs_tested"])
summary = sets.groupby("gene_set").agg(n_significant=("same", "size"), n_same=("same", "sum")).reset_index()
summary = summary.sort_values(["n_significant", "n_same", "gene_set"], ascending=[False, False, True])
summary.to_csv(out / "gene_sets.tsv", sep="\t", index=False)

n_pairs = len(pair_genes)
log(f"genes: same direction in every cohort pair that could test them, {int(genes.same.sum())} of the "
    f"{int((genes.pairs_tested > 0).sum())} that could be tested (of {len(genes)}); tested in all {n_pairs} pairs: "
    f"{int((genes.pairs_tested == n_pairs).sum())}")
log(f"gene sets: {int(sets.same.sum())} of {len(sets)}; tested in all {n_pairs} pairs: {int((sets.pairs_tested == n_pairs).sum())}; "
    + "; ".join(f"{r.gene_set.removeprefix('HALLMARK_')} {r.n_same} of {r.n_significant}" for r in summary.head(6).itertuples()))
log("done")
