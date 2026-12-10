# Differential gene expression between conditions: pseudobulk per donor and cell type, PyDESeq2 per cell type.
# Feature selection by edgeR::filterByExpr with the model's design. Plots are written to files.
# Two contrasts, each on its own datasets: SLE vs controls (SLE datasets) and SjD vs controls (SjD datasets). Design
# ~ batch + sex + condition (inferred sex; batch = dataset, or Perez's processing cohort), batch dropped when only one is
# present. All donors are used.
# Usage: python 04_differential_expression.py   (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default run)
# Input: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/atlas.h5ad (layer "counts"; obs donor_id, dataset, condition, inferred_sex)
#        and 03_annotation/cells_manual_annotation.tsv.gz (manual cell-type labels)
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/04_differential_expression/<contrast>/all/
#   de_<cell type>.tsv (PyDESeq2 results), de_all_cell_types.tsv, design.txt, figures/*.png

import warnings

warnings.filterwarnings("ignore")

import os

import decoupler as dc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pertpy as pt
import scanpy as sc

from config import DATASETS, OUT_ROOT, batch_of, excluded_labels, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri, pandas2ri
from rpy2.robjects.conversion import localconverter

ro.r("suppressMessages(library(edgeR))")

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out_root = run / "04_differential_expression"


def save(fig_dir, name, fig=None):  # plots are written to files instead of displayed
    fig_dir.mkdir(parents=True, exist_ok=True)
    (fig or plt.gcf()).savefig(fig_dir / name, dpi=150, bbox_inches="tight")
    plt.close("all")


def safe(name):  # cell-type names as file names
    return "".join(c if c.isalnum() or c in "-." else "_" for c in str(name))


# The input is the atlas of 02_integration.py, whose layer "counts" holds the ambient-corrected counts, with the
# manual cell-type labels of 03_annotation.py; cells without a label are not used. QC and gene filtering were done in
# 01_quality_control.py and 02_integration.py.
adata = sc.read_h5ad(run / "atlas.h5ad")
for key in list(adata.layers):
    if key != "counts":
        del adata.layers[key]
adata.X = None
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
adata.obs["cell_type"] = labels["manual_celltype_annotation"].reindex(adata.obs_names)
adata = adata[adata.obs["cell_type"].notna() & ~excluded_labels(adata.obs)].copy()
adata.obs["sex"] = adata.obs["inferred_sex"].astype(str)
adata.obs["batch"] = batch_of(adata.obs).values
log(f"{adata.n_obs} labelled cells, {adata.obs['cell_type'].nunique()} cell types")

contrasts = {
    f"{disease}_vs_control": (disease, DATASETS.loc[DATASETS.disease == disease, "dataset"].tolist())
    for disease in ["SLE", "SjD"]
}

for contrast, (case, datasets) in contrasts.items():
    for subset in ["all"]:
        sub = adata[adata.obs["dataset"].isin(datasets) & adata.obs["condition"].isin([case, "control"])]
        sub = sub.copy()
        out = out_root / contrast / subset
        fig = out / "figures"
        out.mkdir(parents=True, exist_ok=True)
        log(f"{contrast} / {subset}: {sub.n_obs} cells, {sub.obs['donor_id'].nunique()} donors")

        # one pseudobulk sample per donor (each donor has one condition)
        sub.obs["sample"] = pd.Categorical(sub.obs["donor_id"].astype(str))

        adata_pb = dc.pp.pseudobulk(
            sub, sample_col="sample",
            groups_col="cell_type",
            layer="counts",
            mode="sum"
        )

        dc.pl.filter_samples(
            adata=adata_pb,
            groupby=["condition", "cell_type", "dataset"],
            min_cells=10,
            min_counts=1000,
            figsize=(5, 8),
        )
        save(fig, "filter_samples.png")

        dc.pp.filter_samples(adata_pb, min_cells=10,min_counts=1000)

        dc.pl.obsbar(adata=adata_pb, y="cell_type", hue="condition", figsize=(6, 3))
        save(fig, "obsbar_cell_type.png")

        adata_pb.layers['counts'] = adata_pb.X.copy()

        sc.pp.normalize_total(adata_pb, target_sum=1e6)
        sc.pp.log1p(adata_pb)
        sc.pp.scale(adata_pb, max_value=10)
        sc.tl.pca(adata_pb)

        dc.pp.swap_layer(adata=adata_pb, key="counts", inplace=True)

        adata_pb.obs["psbulk_counts_log"] = np.log(adata_pb.obs["psbulk_counts"])
        adata_pb.obs["psbulk_cells_log"] = np.log(adata_pb.obs["psbulk_cells"])

        dc.tl.rankby_obsm(adata_pb, key="X_pca",  # obs columns with at least two levels only (exploratory, no
                          obs_keys=[c for c in adata_pb.obs.columns if adata_pb.obs[c].nunique() >= 2])  # effect on the DE): within a contrast "disease" has one level, and ANOVA needs two groups
        sc.pl.pca_variance_ratio(adata_pb, show=False)
        save(fig, "pca_variance_ratio.png")
        f = dc.pl.obsm(
            adata=adata_pb,
            return_fig=True,
            nvar=5,
            titles=["PC scores", "Adjusted p-values"],
            figsize=(10, 5)
        )
        save(fig, "pca_covariates.png", f)

        adata_pb.obs = adata_pb.obs.sort_index(axis=1)
        covariates = [c for c in ["condition", "dataset", "batch", "sex", "cell_type", "psbulk_counts_log", "psbulk_cells_log"] if c in adata_pb.obs]
        sc.pl.pca(adata_pb, color=covariates, ncols=2, size=300, show=False)
        save(fig, "pca.png")

        results = []
        for cell_type in sorted(adata_pb.obs["cell_type"].unique()):
            adata_ct = adata_pb[adata_pb.obs["cell_type"] == cell_type].copy()
            n = adata_ct.obs["condition"].value_counts()
            if n.get(case, 0) < 2 or n.get("control", 0) < 2:
                log(f"  {cell_type}: skipped ({n.get(case, 0)} {case}, {n.get('control', 0)} control pseudobulk samples)")
                continue
            ct_fig = fig / safe(cell_type)

            dc.pl.filter_by_prop(
                adata=adata_ct,
                min_prop=0.1,
                min_smpls=2,
            )
            save(ct_fig, "filter_by_prop.png")

            # edgeR::filterByExpr with design = model.matrix(~ batch + sex + condition), the model fitted below.
            # edgeR's documentation: MinSampleSize "is the smallest group sample size or, more generally, the minimum
            # inverse leverage computed from the design matrix", and group is only "an alternative way to specify the
            # design matrix when there is only one explanatory factor"; with covariates the minimum sample size comes
            # from the design, not from group.
            terms_ct = [c for c in ["batch", "sex"] if adata_ct.obs[c].nunique() > 1] + ["condition"]
            counts_ct = adata_ct.X.toarray() if hasattr(adata_ct.X, "toarray") else np.asarray(adata_ct.X)
            with localconverter(ro.default_converter + numpy2ri.converter + pandas2ri.converter):
                ro.globalenv["y"] = counts_ct.T.astype(float)
                ro.globalenv["md"] = adata_ct.obs[terms_ct].astype(str).reset_index(drop=True)
            ro.r(f"design <- model.matrix(~ {' + '.join(terms_ct)}, data = md); "
                 "keep <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); "
                 "mss <- 1 / max(hat(design))")
            keep = np.asarray(ro.r("keep"), dtype=bool)
            log(f"  {cell_type}: edgeR MinSampleSize {float(ro.r('mss')[0]):.1f}, {int(keep.sum())} genes kept by filterByExpr")
            adata_ct = adata_ct[:, keep].copy()
            dc.pp.filter_by_prop(
                adata=adata_ct,
                min_prop=0.1,
                min_smpls=2,
            )
            log(f"  {cell_type}: {adata_ct.n_vars} genes after filter_by_prop")

            # design ~ batch + sex + condition; a covariate with one level in this cell
            # type (one batch, or one sex) is dropped, since it cannot be estimated
            terms = [c for c in ["batch", "sex"] if adata_ct.obs[c].nunique() > 1] + ["condition"]
            design = "~ " + " + ".join(terms)
            pds2 = pt.tl.PyDESeq2(adata=adata_ct,design=design)

            pds2.fit()

            pds2.plot_disp_ests()
            save(ct_fig, "dispersion_estimates.png")

            res_df = pds2.test_contrasts(pds2.contrast(
                column="condition",
                baseline="control",
                group_to_compare=case),
                n_cpus=len(os.sched_getaffinity(0)),
            )

            res_df.to_csv(out / f"de_{safe(cell_type)}.tsv", sep="\t", index=False)
            results.append(res_df.assign(cell_type=cell_type, design=design, n_case=int(n[case]), n_control=int(n["control"])))

            pds2.plot_volcano(res_df, log2fc_threshold=0)
            save(ct_fig, "volcano.png")

            pds2.plot_ma(res_df)
            save(ct_fig, "ma.png")

            log(f"  {cell_type}: {design}; {int(n[case])} {case} vs {int(n['control'])} control; "
                f"{int((res_df['adj_p_value'] < 0.05).sum())} genes with adjusted p < 0.05")

        if results:
            pd.concat(results).to_csv(out / "de_all_cell_types.tsv", sep="\t", index=False)
log("done")
