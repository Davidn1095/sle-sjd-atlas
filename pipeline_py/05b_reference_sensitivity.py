# Reference sensitivity of the scCODA composition model: step 05's model refitted with each of six
# reference cell types, one fit per reference and base level; then a summary of the credible effects across references.
# Model: as step 05, one model with all donors, formula batch + sex + C(condition, Treatment(<base>)), rng_key 42, FDR 0.2.
# References: cDC2 (step 05's) and the five next cell types whose proportions vary least across donors, Regulatory T,
# Non-classical monocytes, NK, CD8 effector memory T and pDC. Sampler diagnostics per fit: divergences (numpyro's
# "diverging" field, collected on top of pertpy's), acceptance, tree-depth saturation, step size, and per parameter the
# split R-hat and effective sample size of the single chain.
# Usage: python 05b_reference_sensitivity.py <base> <reference>   one fit; base control or SLE, the reference with "_" for
#        spaces (e.g. Regulatory_T); one Slurm job per fit (QOS short)
#        python 05b_reference_sensitivity.py --summary              after the 12 fits
#        (PIPELINE_OUT and ATLAS_RUN=<folder of 02_integration.py> must be set: no default run)
# Input: as step 05 (atlas.h5ad obs, 03_annotation/cells_manual_annotation.tsv.gz)
# Output: $PIPELINE_OUT/py/atlas/<ATLAS_RUN>/05b_reference_sensitivity/
#   base_<base>__<reference>.tsv   effects of every condition covariate of the fit (pertpy's table, SD from the samples,
#                                  credible at FDR 0.2)
#   diag_base_<base>__<reference>.tsv  sampler diagnostics of the fit
#   reference_sensitivity.tsv      (--summary) per contrast and cell type: references with a credible effect / references
#                                  tested (the cell type itself excluded), sign of the credible effects, the cDC2 fit's
#                                  log2 fold change and the range over references, and all_references (yes/no);
#                                  SLE vs SjD is the base-SLE fit with its sign reversed, as in step 05 and Fig 2e
#   diagnostics.tsv                (--summary) the 12 fits' diagnostics

import logging
import warnings

logging.getLogger("matplotlib").setLevel(logging.WARNING)
warnings.filterwarnings("ignore")
warnings.simplefilter("ignore")

import os
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pertpy as pt
import numpyro.infer.mcmc as numpyro_mcmc
from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

from config import OUT_ROOT, batch_of, excluded_labels, log, run_required
run_required("PIPELINE_OUT", "ATLAS_RUN")  # no default run (config.py)

run = OUT_ROOT / "atlas" / os.environ["ATLAS_RUN"]
out = run / "05b_reference_sensitivity"
out.mkdir(parents=True, exist_ok=True)
REFERENCES = ["cDC2", "Regulatory T", "Non-classical monocytes", "NK", "CD8 effector memory T", "pDC"]
CONTRASTS = {"SLE vs HC": ("control", "SLE", 1), "SjD vs HC": ("control", "SjD", 1), "SLE vs SjD": ("SLE", "SjD", -1)}


def tag(base, ref):  # file names
    return f"base_{base}__{ref.replace(' ', '_')}"


if sys.argv[1:] == ["--summary"]:
    fits = {(b, r): out / f"{tag(b, r)}.tsv" for b in ("control", "SLE") for r in REFERENCES}
    missing = [str(p.name) for p in fits.values() if not p.exists()]
    if missing:
        sys.exit(f"missing fits: {missing}")
    r = pd.concat(pd.read_csv(p, sep="\t") for p in fits.values())
    rows = []
    for k, (base, lev, s) in CONTRASTS.items():
        x = r[(r.base == base) & (r.covariate == f"C(condition, Treatment('{base}'))[T.{lev}]")].copy()
        x["lfc"] = s * x["log2-fold change"]
        for ct in x.cell_type.unique():
            y = x[(x.cell_type == ct) & (x.reference != ct)]
            cr = y[y.credible.astype(str) == "True"]
            sign = "+" if len(cr) and (cr.lfc > 0).all() else "-" if len(cr) and (cr.lfc < 0).all() else ("mixed" if len(cr) else "")
            l0 = x[(x.cell_type == ct) & (x.reference == "cDC2")].lfc
            rows.append(dict(contrast=k, cell_type=ct, credible_with=f"{len(cr)}/{len(y)}", n_credible=len(cr), n_references=len(y),
                             sign_credible=sign, log2FC_cDC2=round(float(l0.iloc[0]), 4) if len(l0) else np.nan,
                             log2FC_min=round(float(y.lfc.min()), 4), log2FC_max=round(float(y.lfc.max()), 4),
                             all_references="yes" if len(y) and len(cr) == len(y) else "no"))
    t = pd.DataFrame(rows)
    t.to_csv(out / "reference_sensitivity.tsv", sep="\t", index=False)
    d = pd.concat([pd.read_csv(out / f"diag_{tag(b, ref)}.tsv", sep="\t", index_col=0)["value"].rename(f"{b}/{ref}")
                   for b, ref in fits], axis=1).T if all((out / f"diag_{tag(b, ref)}.tsv").exists() for b, ref in fits) else None  # one row per fit
    if d is not None:
        d.to_csv(out / "diagnostics.tsv", sep="\t")
    log("effects credible with every reference: " + ", ".join(f"{k} {int((t[t.contrast == k].all_references == 'yes').sum())}" for k in CONTRASTS))
    sys.exit(0)

base, reference = sys.argv[1], sys.argv[2].replace("_", " ")
assert base in ("control", "SLE") and reference in REFERENCES, (base, reference)

# numpyro's "diverging" field is collected with pertpy's extra fields (pertpy tracks potential energy, number
# of steps, step size and acceptance only); collecting a field does not change the sampling
_run = numpyro_mcmc.MCMC.run


def _run_with_divergences(self, *args, extra_fields=(), **kwargs):
    return _run(self, *args, extra_fields=tuple(extra_fields) + ("diverging",), **kwargs)


numpyro_mcmc.MCMC.run = _run_with_divergences

# as step 05: the cell table of atlas.h5ad with the manual labels; cells without a label, labelled low quality
# or platelets are not used
with h5py.File(run / "atlas.h5ad", "r") as f:
    obs = ad.io.read_elem(f["obs"])[["donor_id", "sample_id", "dataset", "condition", "inferred_sex"]].copy()
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
obs["cell_type"] = labels["manual_celltype_annotation"].reindex(obs.index)
obs["batch"] = batch_of(obs).values
obs["sex"] = obs.pop("inferred_sex").astype(str)
obs = obs[obs["cell_type"].notna() & ~excluded_labels(obs)]
for c in obs.columns:
    obs[c] = obs[c].astype(str)
adata = ad.AnnData(obs=obs)

sccoda_model = pt.tl.Sccoda()
sccoda_data = sccoda_model.load(
    adata,
    type="cell_level",
    generate_sample_level=True,
    cell_type_identifier="cell_type",
    sample_identifier="donor_id",
    covariate_obs=["condition", "batch", "sex"],
)

formula = f"batch + sex + C(condition, Treatment('{base}'))"
sccoda_data = sccoda_model.prepare(
    sccoda_data,
    modality_key="coda",
    formula=formula,
    reference_cell_type=reference,
)
sccoda_model.run_nuts(sccoda_data, modality_key="coda", rng_key=42)

sccoda_model.set_fdr(sccoda_data, 0.2)

credible = sccoda_model.credible_effects(sccoda_data, modality_key="coda")
s = sccoda_data["coda"]
params = s.uns["scCODA_params"]
beta = np.asarray(params["mcmc"]["samples"]["beta"])
rows = []
for key in [k for k in s.varm if k.startswith("effect_df_") and "condition" in k]:
    cov = key.removeprefix("effect_df_")
    eff = s.varm[key].copy()
    eff["SD"] = beta[:, params["covariate_names"].index(cov), :].std(axis=0, ddof=1)
    eff["credible"] = credible.xs(cov, level="Covariate").reindex(eff.index).values
    eff.insert(0, "covariate", cov)
    rows.append(eff)
res = pd.concat(rows)
res.insert(0, "reference", reference)
res.insert(0, "base", base)
res.to_csv(out / f"{tag(base, reference)}.tsv", sep="\t", index_label="cell_type")

# sampler diagnostics: one chain, so R-hat is the split R-hat of that chain
ef = sccoda_model.mcmc.get_extra_fields()
samples = sccoda_model.mcmc.get_samples(group_by_chain=True)
steps = np.asarray(ef["num_steps"])
diag = {"base": base, "reference": reference, "num_chains": sccoda_model.mcmc.num_chains, "num_samples": steps.size,
        "divergences": int(np.asarray(ef["diverging"]).sum()), "mean_accept_prob": float(np.asarray(ef["accept_prob"]).mean()),
        "step_size": float(np.asarray(ef["adapt_state.step_size"]).mean()),
        "tree_depth_saturated_frac": float((steps >= 2 ** 10 - 1).mean()),  # numpyro's default maximum tree depth, 10
        "median_num_steps": float(np.median(steps))}
for site, x in samples.items():
    x = np.asarray(x).reshape(np.asarray(x).shape[0], np.asarray(x).shape[1], -1)
    keep = x.std(axis=(0, 1)) > 0
    diag[f"max_rhat_{site}"] = float(np.nanmax(split_gelman_rubin(x[:, :, keep]))) if keep.any() else np.nan
    diag[f"min_ess_{site}"] = float(np.nanmin(effective_sample_size(x[:, :, keep]))) if keep.any() else np.nan
pd.Series(diag).to_frame("value").to_csv(out / f"diag_{tag(base, reference)}.tsv", sep="\t")
log(f"{formula}; reference {reference}; threshold_prob {params['threshold_prob']:.3f}; divergences {diag['divergences']}; "
    f"credible condition effects {int(res.credible.astype(bool).sum())}")
