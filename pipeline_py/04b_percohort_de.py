# Per-cohort differential expression and its fixed-effect meta-analysis (supplementary).
# Pseudobulk, feature selection (edgeR::filterByExpr with the model's design) and PyDESeq2 as in step 04, without its
# exploratory plots.
# Each dataset is fitted alone, each disease against that dataset's own controls, with step 04's design minus the
# terms that have one level in the dataset: ~ batch + sex + condition, where batch remains only in Perez (its processing
# cohorts Perez_1-4). Then, per disease, cell type and gene, a fixed-effect (inverse-variance) meta-analysis of the
# per-cohort log2FC with Cochran's Q and I^2, compared with step 04's joint model.
# Usage: python 04b_percohort_de.py   (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default run; after step 04)
# Input: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/atlas.h5ad (layer "counts"), 03_annotation/cells_manual_annotation.tsv.gz,
#        04_differential_expression/<contrast>/all/de_all_cell_types.tsv (joint model)
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/04b_percohort_de/
#   de_<dataset>.tsv.gz (PyDESeq2 results per cell type), meta.tsv.gz (per disease, cell type and gene: number of
#   cohorts k, fixed-effect log2FC and SE, Wald p, BH-adjusted p within disease and cell type, Q, its p, I^2, the joint
#   model's log2FC, SE and adjusted p, and the log2FC of each cohort)

import warnings

warnings.filterwarnings("ignore")

import os

import decoupler as dc
import h5py
import anndata as ad
import numpy as np
import pandas as pd
import pertpy as pt
from scipy import stats

from config import DATASETS, OUT_ROOT, batch_of, excluded_labels, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri, pandas2ri
from rpy2.robjects.conversion import localconverter

ro.r("suppressMessages(library(edgeR))")

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out = run / "04b_percohort_de"
out.mkdir(parents=True, exist_ok=True)
ncpu = len(os.sched_getaffinity(0))

# as step 04: the counts of the atlas of 02_integration.py with the manual cell-type labels of 03_annotation.py;
# cells without a label, labelled low quality or platelets are not used
with h5py.File(run / "atlas.h5ad", "r") as f:
    adata = ad.AnnData(obs=ad.io.read_elem(f["obs"]), var=ad.io.read_elem(f["var"]))
    adata.layers["counts"] = ad.io.read_elem(f["layers/counts"])
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
adata.obs["cell_type"] = labels["manual_celltype_annotation"].reindex(adata.obs_names)
adata = adata[adata.obs["cell_type"].notna() & ~excluded_labels(adata.obs)].copy()
adata.obs["sex"] = adata.obs["inferred_sex"].astype(str)
adata.obs["batch"] = batch_of(adata.obs).values
log(f"{adata.n_obs} labelled cells, {adata.obs['cell_type'].nunique()} cell types")

results = []
for _, row in DATASETS.iterrows():
    dataset, case = row["dataset"], row["disease"]
    sub = adata[(adata.obs["dataset"] == dataset) & adata.obs["condition"].isin([case, "control"])].copy()
    log(f"{dataset} ({case}): {sub.n_obs} cells, {sub.obs['donor_id'].nunique()} donors")

    # one pseudobulk sample per donor (step 04)
    sub.obs["sample"] = pd.Categorical(sub.obs["donor_id"].astype(str))

    adata_pb = dc.pp.pseudobulk(
        sub, sample_col="sample",
        groups_col="cell_type",
        layer="counts",
        mode="sum"
    )
    del sub

    dc.pp.filter_samples(adata_pb, min_cells=10,min_counts=1000)

    res_ds = []
    for cell_type in sorted(adata_pb.obs["cell_type"].unique()):
        adata_ct = adata_pb[adata_pb.obs["cell_type"] == cell_type].copy()
        n = adata_ct.obs["condition"].value_counts()
        if n.get(case, 0) < 2 or n.get("control", 0) < 2:
            log(f"  {cell_type}: skipped ({n.get(case, 0)} {case}, {n.get('control', 0)} control pseudobulk samples)")
            continue

        # edgeR::filterByExpr with the model's design, as in step 04
        terms = [c for c in ["batch", "sex"] if adata_ct.obs[c].nunique() > 1] + ["condition"]
        counts_ct = adata_ct.X.toarray() if hasattr(adata_ct.X, "toarray") else np.asarray(adata_ct.X)
        with localconverter(ro.default_converter + numpy2ri.converter + pandas2ri.converter):
            ro.globalenv["y"] = counts_ct.T.astype(float)
            ro.globalenv["md"] = adata_ct.obs[terms].astype(str).reset_index(drop=True)
        ro.r(f"design <- model.matrix(~ {' + '.join(terms)}, data = md); "
             "keep <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7)")
        adata_ct = adata_ct[:, np.asarray(ro.r("keep"), dtype=bool)].copy()
        dc.pp.filter_by_prop(
            adata=adata_ct,
            min_prop=0.1,
            min_smpls=2,
        )

        design = "~ " + " + ".join(terms)
        pds2 = pt.tl.PyDESeq2(adata=adata_ct,design=design)

        pds2.fit()

        res_df = pds2.test_contrasts(pds2.contrast(
            column="condition",
            baseline="control",
            group_to_compare=case),
            n_cpus=ncpu,
        )

        res_ds.append(res_df.assign(dataset=dataset, disease=case, cell_type=cell_type, design=design,
                                    n_case=int(n[case]), n_control=int(n["control"])))
        log(f"  {cell_type}: {design}; {int(n[case])} {case} vs {int(n['control'])} control; {adata_ct.n_vars} genes; "
            f"{int(((res_df['adj_p_value'] < 0.05) & (res_df['log_fc'].abs() >= 1)).sum())} DEGs")
    if res_ds:
        res_ds = pd.concat(res_ds)
        res_ds.to_csv(out / f"de_{dataset}.tsv.gz", sep="\t", index=False)
        results.append(res_ds)

# fixed-effect (inverse-variance) meta-analysis of the per-cohort log2FC, per disease, cell type and gene:
# weight w = 1 / SE^2, estimate sum(w * log2FC) / sum(w), SE 1 / sqrt(sum(w)), Wald p, BH within disease
# and cell type; Cochran's Q = sum(w * (log2FC - estimate)^2) on k - 1 degrees of freedom; I^2 = max(0, (Q - (k - 1)) / Q).
# A gene enters from every cohort where it was tested (passed the filters and has a log2FC and SE).
pc = pd.concat(results).dropna(subset=["log_fc", "lfcSE"])
pc["w"] = 1 / pc["lfcSE"] ** 2
pc["wb"] = pc["w"] * pc["log_fc"]
key = ["disease", "cell_type", "variable"]
meta = pc.groupby(key).agg(k=("log_fc", "size"), sw=("w", "sum"), swb=("wb", "sum")).reset_index()
meta["meta_log_fc"] = meta["swb"] / meta["sw"]
meta["meta_se"] = 1 / np.sqrt(meta["sw"])
pc = pc.merge(meta[key + ["meta_log_fc"]], on=key)
pc["q"] = pc["w"] * (pc["log_fc"] - pc["meta_log_fc"]) ** 2
meta = meta.merge(pc.groupby(key)["q"].sum().rename("Q").reset_index(), on=key)
meta["Q_p_value"] = np.where(meta["k"] > 1, stats.chi2.sf(meta["Q"], np.maximum(meta["k"] - 1, 1)), np.nan)
meta["I2"] = np.where((meta["k"] > 1) & (meta["Q"] > 0), np.clip((meta["Q"] - (meta["k"] - 1)) / meta["Q"], 0, 1), np.nan)
meta["meta_p_value"] = 2 * stats.norm.sf(np.abs(meta["meta_log_fc"] / meta["meta_se"]))
meta["meta_adj_p_value"] = meta.groupby(["disease", "cell_type"])["meta_p_value"].transform(
    lambda p: stats.false_discovery_control(p.to_numpy(), method="bh"))
joint = pd.concat(pd.read_csv(run / "04_differential_expression" / f"{d}_vs_control" / "all" / "de_all_cell_types.tsv",
                              sep="\t").assign(disease=d) for d in ["SLE", "SjD"])
meta = meta.merge(joint[key + ["log_fc", "lfcSE", "adj_p_value"]].rename(
    columns={"log_fc": "joint_log_fc", "lfcSE": "joint_se", "adj_p_value": "joint_adj_p_value"}), on=key, how="left")
wide = pc.pivot_table(index=key, columns="dataset", values="log_fc").add_prefix("log_fc_").reset_index()
meta = meta.drop(columns=["sw", "swb"]).merge(wide, on=key, how="left")
meta.to_csv(out / "meta.tsv.gz", sep="\t", index=False)
for d, x in meta.dropna(subset=["joint_log_fc"]).groupby("disease"):
    jd = (x["joint_adj_p_value"] < 0.05) & (x["joint_log_fc"].abs() >= 1)
    log(f"{d}: {len(x)} genes in both; log2FC r (joint, meta) {np.corrcoef(x['joint_log_fc'], x['meta_log_fc'])[0, 1]:.3f}; "
        f"joint DEGs {int(jd.sum())}, same sign in the meta-analysis {(np.sign(x.loc[jd, 'joint_log_fc']) == np.sign(x.loc[jd, 'meta_log_fc'])).mean():.3f}, "
        f"tested in > 1 cohort {(x.loc[jd, 'k'] > 1).mean():.3f}, I2 > 0.5 {(x.loc[jd, 'I2'] > 0.5).mean():.3f}")
log("done")
