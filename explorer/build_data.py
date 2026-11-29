"""Build the data of the static atlas explorer and assemble the site into one archive. Not a pipeline step.

Inputs (read only):
  RUN = $EXPLORER_RUN, default out/py/atlas/02_integration: atlas.h5ad (obs, obsm X_umap, var, X = log1p of
    library-size-normalised counts), 03_annotation/cells_manual_annotation.tsv.gz
  FIG_DATA = RUN/07_figures/data, the output of pipeline_py/07_figure_data.py for that run (make_figures.sh), the files
    08_figures.R builds the
    supplementary tables from (de_*, composition_*, reference_sensitivity.tsv, gsea_*, indirect.tsv.gz,
    indirect_gsea.tsv, table1.tsv). No result is recomputed: values are copied, renamed and, for SLE vs SjD composition,
    negated with the interval bounds swapped, as 08_figures.R does.
  SITE = explorer/site/ (HTML, CSS, JavaScript)
Cells: the analysed cells (a manual label other than low quality or platelets), subsample of 50,000 drawn as the explorer's
  size test did: strata cell type x dataset x condition, min(size, 30) per stratum, the rest in
  proportion (largest remainder), numpy default_rng(42), drawn without replacement.
Per-gene files data/genes/<gene index>.bin.gz, the size test's encoding, gzip level 9 of (little-endian):
  uint32 n | float32 vmax | n x uint32 delta-encoded cell indices (into data/cells.bin.gz) | n x uint8 round(v / vmax * 255)
data/cells.bin.gz: uint32 n | n x float32 UMAP_1 | n x float32 UMAP_2 | n x uint8 cell type | n x uint8 dataset |
  n x uint8 condition (codes index the lists in data/meta.json)
data/*.json.gz: the results, column arrays
Output: $OUT (default RUN/explorer_build): atlas_explorer_site.tar.gz (the site under atlas_explorer/), $OUT/build_manifest.tsv, $OUT/check_*.tsv
Usage: python build_data.py   (atlas container; one job, QOS short)
"""
import datetime
import os
import gzip
import io
import json
import struct
import tarfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

RUN = Path(os.environ.get("EXPLORER_RUN", Path(__file__).resolve().parent.parent / "out/py/atlas/02_integration"))  # the final run
FIG_DATA = RUN / "07_figures" / "data"  # make_figures.sh output for that run
SITE = Path(__file__).resolve().parent / "site"
OUT = Path(os.environ.get("EXPLORER_OUT", RUN / "explorer_build"))
OUT.mkdir(parents=True, exist_ok=True)
N_CELLS, MIN_PER_STRATUM, SEED = 50_000, 30, 42
EXCLUDED = ("low quality", "platelets")
ROOT = "atlas_explorer"

# display names and colours of the manuscript figures (pipeline_py/08_figures.R)
CT_ORDER = ["Naive CD4 T", "Memory CD4 T", "Regulatory T", "Naive CD8 T", "CD8 effector memory T", "CD8 effector T (TEMRA)",
            "MAIT and gamma-delta T", "NK", "Cycling T&NK", "Naive B", "Memory B", "Classical monocytes",
            "Non-classical monocytes", "cDC2", "pDC", "HSPC"]
CT_COLORS = ["#FB9A99", "#E41A1C", "#99000D", "#FDD0A2", "#FF7F00", "#A63603", "#E6C229", "#4DAF4A", "#A1D99B", "#9ECAE1",
             "#08519C", "#A65628", "#D9A066", "#F781BF", "#984EA3", "#999999"]
CT_DISPLAY = {"MAIT and gamma-delta T": "MAIT and γδ T"}
DATASETS = ["Perez", "GSE135779_adult", "GSE253568", "GSE316482", "HRA003613"]
DATASET_LABEL = {"Perez": "GSE174188", "GSE135779_adult": "GSE135779", "GSE253568": "GSE253568", "GSE316482": "GSE316482",
                 "HRA003613": "HRA003613"}
DATASET_COLORS = ["#F8766D", "#A3A500", "#00BF7D", "#00B0F6", "#E76BF3"]  # scales::hue_pal()(5), as DATASET_COLORS
CONDITIONS = ["control", "SLE", "SjD"]
CONDITION_LABEL = {"control": "HC", "SLE": "SLE", "SjD": "SjD"}
CONDITION_COLORS = ["#009E73", "#D55E00", "#0072B2"]


def log(*a):
    print(datetime.datetime.now().strftime("[%Y-%m-%d %H:%M:%S]"), *a, flush=True)


def gz(b):
    return gzip.compress(b, compresslevel=9, mtime=0)


def jgz(obj):
    return gz(json.dumps(obj, allow_nan=False, separators=(",", ":")).encode())


def col(x):
    """A column as a JSON list: floats as Python floats (exact round trip), NaN as null."""
    x = pd.Series(x)
    if x.dtype.kind == "f":
        return [None if np.isnan(v) else float(v) for v in x]
    if x.dtype.kind in "iu":
        return [int(v) for v in x]
    if x.dtype.kind == "b":
        return [bool(v) for v in x]
    return [None if (isinstance(v, float) and np.isnan(v)) else str(v) for v in x]


files = {}  # published path -> bytes

# --- cells and subsample ---
with h5py.File(RUN / "atlas.h5ad", "r") as f:
    obs = ad.io.read_elem(f["obs"])[["dataset", "condition"]].copy()
    var = ad.io.read_elem(f["var"])
    umap = f["obsm/X_umap"][:]
labels = pd.read_csv(RUN / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
obs["cell_type"] = labels["manual_celltype_annotation"].reindex(obs.index).values
for c in ("dataset", "condition", "cell_type"):
    obs[c] = obs[c].astype(str)
analysed = np.where((obs.cell_type != "nan") & ~obs.cell_type.isin(EXCLUDED))[0]
a = obs.iloc[analysed]
assert set(a.cell_type) == set(CT_ORDER) and set(a.dataset) == set(DATASETS) and set(a.condition) == set(CONDITIONS)
strata = (a.cell_type + "|" + a.dataset + "|" + a.condition).to_numpy()
rng = np.random.default_rng(SEED)
names, inv, size = np.unique(strata, return_inverse=True, return_counts=True)
g = np.minimum(size, MIN_PER_STRATUM)
rest = size - g
share = (N_CELLS - g.sum()) * rest / rest.sum()
n = g + np.floor(share).astype(int)
n[np.argsort(-(share - np.floor(share)))[:N_CELLS - n.sum()]] += 1
n = np.minimum(n, size)
pick = np.concatenate([rng.choice(np.where(inv == i)[0], n[i], replace=False) for i in range(len(names))])
rows = np.sort(analysed[pick])
s = obs.iloc[rows]
log(f"{len(analysed)} analysed cells; subsample {len(rows)} cells from {len(names)} strata")
ct_code = pd.Categorical(s.cell_type, categories=CT_ORDER).codes.astype(np.uint8)
ds_code = pd.Categorical(s.dataset, categories=DATASETS).codes.astype(np.uint8)
cd_code = pd.Categorical(s.condition, categories=CONDITIONS).codes.astype(np.uint8)
u = umap[rows].astype("<f4")
files["data/cells.bin.gz"] = gz(struct.pack("<I", len(rows)) + u[:, 0].tobytes() + u[:, 1].tobytes()
                                + ct_code.tobytes() + ds_code.tobytes() + cd_code.tobytes())
pd.DataFrame({"cell_id": s.index, "row": rows}).to_csv(OUT / "subsample_cells.tsv.gz", sep="\t", index=False)

# --- one pass over X: the subsample's rows ---
genes = var.index.to_numpy()
in_sub = np.zeros(len(obs), bool)
in_sub[rows] = True
parts = []
with h5py.File(RUN / "atlas.h5ad", "r") as f:
    X, ip = f["X"], f["X"]["indptr"][:]
    for i in range(0, len(obs), 100_000):
        j = min(i + 100_000, len(obs))
        b = sp.csr_matrix((X["data"][ip[i]:ip[j]], X["indices"][ip[i]:ip[j]], ip[i:j + 1] - ip[i]), shape=(j - i, len(genes)))
        w = np.where(in_sub[i:j])[0]
        if len(w):
            parts.append(b[w])
        log(f"rows {j}/{len(obs)}")
M = sp.vstack(parts).tocsc()  # subsample cells (in the order of cells.bin.gz) x genes, float64 as in the atlas
sp.save_npz(OUT / "subsample_X.npz", M.tocsr(), compressed=True)  # for the decoding check

# --- per-gene files ---
nz = np.zeros(len(genes), int)
for k in range(len(genes)):
    lo, hi = M.indptr[k], M.indptr[k + 1]
    idx, val = M.indices[lo:hi].astype(np.int64), M.data[lo:hi]
    vmax = float(val.max()) if len(val) else 0.0
    q = np.zeros(len(val), np.uint8) if vmax == 0 else np.round(val / vmax * 255).astype(np.uint8)
    files[f"data/genes/{k}.bin.gz"] = gz(struct.pack("<If", len(idx), vmax) + np.diff(idx, prepend=0).astype("<u4").tobytes() + q.tobytes())
    nz[k] = len(idx)
log(f"{len(genes)} per-gene files")

# --- results, from the files of the supplementary tables (07_figure_data.py output) ---
def ct_disp(x):
    return [CT_DISPLAY.get(v, v) for v in x]


def is_deg(p, lfc):  # the DEG rule of the paper (08_figures.R is_deg)
    return (~np.isnan(p)) & (p < 0.05) & (np.abs(lfc) >= 1)


for d, key in (("SLE", "SLE_vs_HC"), ("SjD", "SjD_vs_HC")):
    x = pd.read_csv(FIG_DATA / f"de_{d}_vs_control.tsv", sep="\t")
    files[f"data/de_{key}.json.gz"] = jgz({
        "cell_type": col(ct_disp(x.cell_type)), "gene": col(x.variable), "base_mean": col(x.baseMean), "log2fc": col(x.log_fc),
        "log2fc_se": col(x.lfcSE), "stat": col(x.stat), "p": col(x.p_value), "padj": col(x.adj_p_value),
        "deg": col(is_deg(x.adj_p_value.to_numpy(), x.log_fc.to_numpy())), "cases": col(x.n_case), "controls": col(x.n_control),
        "design": col(x.design)})
ind = pd.read_csv(FIG_DATA / "indirect.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
ind["class"] = ind["class"].fillna("")
files["data/de_SLE_vs_SjD.json.gz"] = jgz({
    "cell_type": col(ct_disp(ind.cell_type)), "gene": col(ind.variable), "log2fc_sle": col(ind.log_fc_sle),
    "log2fc_se_sle": col(ind.lfcSE_sle), "log2fc_sjd": col(ind.log_fc_sjd), "log2fc_se_sjd": col(ind.lfcSE_sjd),
    "diff": col(ind["diff"]), "se": col(ind.se), "z": col(ind.z), "p": col(ind.pvalue), "padj": col(ind.padj),
    "p_tost": col(ind.p_tost), "padj_tost": col(ind.padj_tost), "deg_sle": col(ind.deg_sle.astype(bool)),
    "deg_sjd": col(ind.deg_sjd.astype(bool)), "class": col(ind["class"])})
reference = (FIG_DATA / "composition_reference.txt").read_text().splitlines()[0]
sens = pd.read_csv(FIG_DATA / "reference_sensitivity.tsv", sep="\t")
comp = []
for contrast, fit, base, level, sign in (("SLE vs HC", "SLE_vs_control", "control", "SLE", 1), ("SjD vs HC", "SjD_vs_control", "control", "SjD", 1),
                                         ("SLE vs SjD", "SjD_vs_SLE", "SLE", "SjD", -1)):
    ef = pd.read_csv(FIG_DATA / f"composition_{fit}_effects.tsv", sep="\t")
    cr = pd.read_csv(FIG_DATA / f"composition_{fit}_credible.tsv", sep="\t")
    cr = cr[cr.Covariate == f"C(condition, Treatment('{base}'))[T.{level}]"].set_index("Cell Type").credible
    lo, hi = ef["ETI 89% lower"], ef["ETI 89% upper"]
    sv = sens[sens.contrast == contrast].set_index("cell_type")
    comp.append(pd.DataFrame({"contrast": contrast, "cell_type": ef.cell_type, "reference": ef.cell_type == reference,
                              "final_parameter": sign * ef["Final Parameter"], "eti_lower": lo if sign > 0 else -hi,
                              "eti_upper": hi if sign > 0 else -lo, "sd": ef.SD, "inclusion": ef["Inclusion probability"],
                              "log2fc": sign * ef["log2-fold change"], "credible": ef.cell_type.map(cr).astype(str).eq("True").values,
                              "credible_with": ef.cell_type.map(sv.credible_with).values,
                              "all_references": ef.cell_type.map(sv.all_references).eq("yes").values}))
comp = pd.concat(comp)
files["data/composition.json.gz"] = jgz({"reference": reference, **{k: col(ct_disp(comp[k]) if k == "cell_type" else comp[k]) for k in comp.columns}})
gs = pd.concat([pd.read_csv(FIG_DATA / "gsea_SLE_vs_control.tsv", sep="\t").assign(contrast="SLE vs HC"),
                pd.read_csv(FIG_DATA / "gsea_SjD_vs_control.tsv", sep="\t").assign(contrast="SjD vs HC"),
                pd.read_csv(FIG_DATA / "indirect_gsea.tsv", sep="\t").assign(contrast="SLE vs SjD")])
files["data/gsea.json.gz"] = jgz({"contrast": col(gs.contrast), "cell_type": col(ct_disp(gs.cell_type)), "gene_set": col(gs.gene_set),
                                  "nes": col(gs.score), "p": col(gs.pvalue), "padj": col(gs.padj)})

t1 = pd.read_csv(FIG_DATA / "table1.tsv", sep="\t")

# --- metadata ---
meta = {"built": datetime.date.today().isoformat(), "n_cells_subsample": int(len(rows)), "n_cells_analysed": int(len(analysed)),
        "n_cells_atlas": int(len(obs)), "genes": [str(x) for x in genes], "gene_nonzero_cells": [int(x) for x in nz],
        "cell_types": [CT_DISPLAY.get(c, c) for c in CT_ORDER], "cell_type_colors": CT_COLORS,
        "datasets": [DATASET_LABEL[d] for d in DATASETS], "dataset_colors": DATASET_COLORS,
        "conditions": [CONDITION_LABEL[c] for c in CONDITIONS], "condition_colors": CONDITION_COLORS,
        "table1": {k: col(v) for k, v in t1.assign(label=t1.dataset.map(DATASET_LABEL)).items()},
        "subsample_cells_per_cell_type": {CT_DISPLAY.get(k, k): int(v) for k, v in s.cell_type.value_counts().items()}}
files["data/meta.json"] = json.dumps(meta, allow_nan=False, separators=(",", ":")).encode()

# --- assemble the site ---
for p in sorted(SITE.rglob("*")):
    if p.is_file():
        files[p.relative_to(SITE).as_posix()] = p.read_bytes()
manifest = []
with tarfile.open(OUT / "atlas_explorer_site.tar.gz", "w:gz", compresslevel=6) as tar:
    for path in sorted(files):
        ti = tarfile.TarInfo(f"{ROOT}/{path}")
        ti.size, ti.mtime, ti.mode = len(files[path]), 0, 0o644
        tar.addfile(ti, io.BytesIO(files[path]))
        manifest.append({"path": path, "bytes": len(files[path])})
m = pd.DataFrame(manifest)
m.to_csv(OUT / "build_manifest.tsv", sep="\t", index=False)
log(f"site: {len(m)} files, {m.bytes.sum() / 1e6:.1f} MB; archive {(OUT / 'atlas_explorer_site.tar.gz').stat().st_size / 1e6:.1f} MB")
log("done")
