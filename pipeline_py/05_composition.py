# Compositional analysis of cell-type counts per donor with scCODA.
# Plots are written to files.
# One model with all donors: formula batch + sex + condition (batch = dataset, or Perez's processing
# cohort), condition levels control, SLE and SjD,
# reference cell type cDC2; fitted with base level control (SLE vs control, SjD vs control) and with base level SLE
# (SjD vs SLE, the adjusted indirect comparison).
# Usage: python 05_composition.py   (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default run;
#   SCCODA_BASES=control or SLE runs one of the two fits, default both)
# Input: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/atlas.h5ad (obs only: donor_id, sample_id, dataset, condition) and
#        03_annotation/cells_manual_annotation.tsv.gz (manual cell-type labels)
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/05_composition/: reference_cell_type.txt; figures/ (boxplots, stacked
#   barplot); <contrast>/ for SLE_vs_control, SjD_vs_control and SjD_vs_SLE: effects.tsv (at FDR 0.2) and
#   credible_effects.tsv (all covariates of its fit); base_<level>/figures/effects_barplot.png

import logging
import warnings

logging.getLogger("matplotlib").setLevel(logging.WARNING)
warnings.filterwarnings("ignore")
warnings.simplefilter("ignore")

import os

import anndata as ad
import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pertpy as pt

from config import OUT_ROOT, batch_of, excluded_labels, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out_root = run / "05_composition"


def save(fig_dir, name, fig=None):  # plots are written to files instead of displayed
    fig_dir.mkdir(parents=True, exist_ok=True)
    (fig or plt.gcf()).savefig(fig_dir / name, dpi=150, bbox_inches="tight")
    plt.close("all")


# cell metadata of the atlas of 02_integration.py with the manual cell-type labels of 03_annotation.py; cells
# without a label are not used. scCODA uses only the cell metadata, so no expression is loaded.
with h5py.File(run / "atlas.h5ad", "r") as f:
    obs = ad.io.read_elem(f["obs"])[["donor_id", "sample_id", "dataset", "condition", "inferred_sex"]].copy()
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
obs["cell_type"] = labels["manual_celltype_annotation"].reindex(obs.index)
obs["batch"] = batch_of(obs).values
obs["sex"] = obs.pop("inferred_sex").astype(str)
obs = obs[obs["cell_type"].notna() & ~excluded_labels(obs)]
for c in obs.columns:
    obs[c] = obs[c].astype(str)

# One model with all donors: formula batch + sex + condition, condition levels control (HC), SLE and SjD, reference cell
# type cDC2. Fitted twice with
# the same data, prior and rng_key: with base level control it gives SLE vs HC and SjD vs HC; with base level SLE it gives
# SjD vs SLE, the adjusted indirect comparison (SLE and SjD donors come from different datasets; every dataset has its
# own controls, so the dataset effects are estimated from them).
REFERENCE = "cDC2"
fits = {"control": ["SLE", "SjD"], "SLE": ["SjD"]}
fits = {k: v for k, v in fits.items() if k in os.environ.get("SCCODA_BASES", "control,SLE").split(",")}
adata = ad.AnnData(obs=obs)
log(f"one model: {adata.n_obs} cells, {obs['donor_id'].nunique()} donors, {obs['cell_type'].nunique()} cell types")

sccoda_model = pt.tl.Sccoda()
sccoda_data = sccoda_model.load(
    adata,
    type="cell_level",
    generate_sample_level=True,
    cell_type_identifier="cell_type",
    sample_identifier="donor_id",
    covariate_obs=["condition", "batch", "sex"],
)
fig_all = out_root / "figures"

sccoda_model.plot_boxplots(
    sccoda_data,
    modality_key="coda",
    feature_name="condition",
    figsize=(12, 5),
    add_dots=True,
)
save(fig_all, "boxplots.png")

sccoda_model.plot_stacked_barplot(
    sccoda_data, modality_key="coda", feature_name="condition", figsize=(4, 2)
)
save(fig_all, "stacked_barplot.png")

automatic = sccoda_model.prepare(sccoda_data.copy(), modality_key="coda", formula="batch + sex + condition",
                                 reference_cell_type="automatic")["coda"].uns["scCODA_params"]["reference_cell_type"]
(out_root / "reference_cell_type.txt").write_text(f"{REFERENCE}\nrule: fixed; pertpy's automatic choice for this model: {automatic}\n")
log(f"reference cell type {REFERENCE} (pertpy's automatic choice: {automatic})")

for base, levels in fits.items():
    formula = f"batch + sex + C(condition, Treatment('{base}'))"
    data = sccoda_data.copy()

    data = sccoda_model.prepare(
        data,
        modality_key="coda",
        formula=formula,
        reference_cell_type=REFERENCE,
    )
    sccoda_model.run_nuts(data, modality_key="coda", rng_key=42)

    # the effects are written after set_fdr, not here: before it the table holds the effects at
    # pertpy's default FDR of 0.05, not at the FDR 0.2 of the credible effects and the barplot

    sccoda_model.set_fdr(data, 0.2)
    params = data["coda"].uns["scCODA_params"]  # pertpy misaligns its SD column (values in cell-type-major
    beta = np.asarray(params["mcmc"]["samples"]["beta"])  # order, rows covariate-major), so the SD of each effect is
    # taken from its MCMC samples (draws x covariates x cell types)
    credible = sccoda_model.credible_effects(data, modality_key="coda")
    for level in levels:
        cov = f"C(condition, Treatment('{base}'))[T.{level}]"
        effect_key = f"effect_df_{cov}"
        contrast = f"{level}_vs_{base}"  # SLE_vs_control, SjD_vs_control, SjD_vs_SLE
        out = out_root / contrast
        out.mkdir(parents=True, exist_ok=True)
        effects = data["coda"].varm[effect_key].copy()
        effects["SD"] = beta[:, params["covariate_names"].index(cov), :].std(axis=0, ddof=1)
        effects.to_csv(out / "effects.tsv", sep="\t")

        credible.to_frame("credible").to_csv(out / "credible_effects.tsv", sep="\t")
        n = int(credible.xs(cov, level="Covariate").sum())
        log(f"{contrast}: formula {formula}; reference cell type {REFERENCE}; threshold_prob "
            f"{params['threshold_prob']:.3f}; credible effects at FDR 0.2: {n}")

    sccoda_model.plot_effects_barplot(
        data, modality_key="coda", covariates="condition"
    )
    save(out_root / f"base_{base}" / "figures", "effects_barplot.png")
log("done")
