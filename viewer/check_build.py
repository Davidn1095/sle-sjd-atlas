"""Checks of the built viewer data (run after build_data.py; login node, python3 with numpy, scipy, h5py, openpyxl).

1. Per-gene files: decode genes from the archive with the viewer's encoding and compare with the atlas values of the
   subsample cells (subsample_X.npz, and the atlas X itself for a few genes); the error must be at most vmax / 510.
2. Results: every value of the result files the viewer loads against the supplementary workbooks (and Table 1),
   matched by key. The workbooks hold numbers as R's 15-significant-digit text: numbers count as identical when they agree
   within one unit in the 15th significant digit (relative difference <= 1e-14); the largest difference is reported.
Usage: python3 check_build.py <extracted site folder>   (VIEWER_RUN and VIEWER_OUT as for build_data.py; the
       workbooks are read from MANUSCRIPT_DIR, default ../manuscript)
"""
import gzip
import json
import os
import struct
import sys
from pathlib import Path

import h5py
import numpy as np
import openpyxl
import pandas as pd
import scipy.sparse as sp

SITE = Path(sys.argv[1])
RUN = Path(os.environ.get("VIEWER_RUN", Path(__file__).resolve().parent.parent / "out/py/atlas/02_integration"))  # the final run
OUT = Path(os.environ.get("VIEWER_OUT", RUN / "viewer_build"))
MS = Path(os.environ.get("MANUSCRIPT_DIR", Path(__file__).resolve().parent.parent / "manuscript"))
meta = json.loads((SITE / "data/meta.json").read_text())
genes = meta["genes"]
ok_all = True


def report(name, ok, detail):
    global ok_all
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


# ---------- 1. per-gene files ----------
M = sp.load_npz(OUT / "subsample_X.npz").tocsc()
rows = pd.read_csv(OUT / "subsample_cells.tsv.gz", sep="\t")["row"].to_numpy()
cells = gzip.decompress((SITE / "data/cells.bin.gz").read_bytes())
n = struct.unpack("<I", cells[:4])[0]
report("cells file", n == M.shape[0] == len(rows) == meta["n_cells_subsample"], f"{n} cells")


def decode(k):
    b = gzip.decompress((SITE / f"data/genes/{k}.bin.gz").read_bytes())
    m, vmax = struct.unpack("<If", b[:8])
    idx = np.cumsum(np.frombuffer(b, "<u4", m, 8).astype(np.int64))
    q = np.frombuffer(b, np.uint8, m, 8 + 4 * m)
    return idx, q.astype(np.float64) * np.float64(np.float32(vmax)) / 255, float(np.float32(vmax))


rng = np.random.default_rng(1)
named = ["IFI27", "ISG15", "CD3E", "MS4A1", "LYZ", "CD14", "FCGR3A", "NKG7", "GZMB", "LILRA4", "HBB", "MKI67", "XIST", "RPS4Y1", "MT-CO1"]
check = [genes.index(g) for g in named if g in genes] + list(rng.choice(len(genes), 85, replace=False))
worst, nfiles = 0.0, 0
for k in check:
    idx, val, vmax = decode(k)
    col = M[:, k]
    true = np.zeros(M.shape[0]); true[col.indices] = col.data
    dec = np.zeros(M.shape[0]); dec[idx] = val
    same_support = set(idx.tolist()) == set(col.indices.tolist())
    err = np.abs(dec - true).max() if M.shape[0] else 0
    bound = vmax / 510 * (1 + 1e-6) + 1e-6
    if not same_support or err > bound:
        report(f"gene {genes[k]}", False, f"support same {same_support}, max error {err:.3g}, bound {bound:.3g}")
    worst = max(worst, err / vmax if vmax else 0)
    nfiles += 1
report("per-gene files vs subsample matrix", True, f"{nfiles} genes ({', '.join(named)} and 85 random), "
       f"same non-zero cells, max error {worst:.5f} x vmax (bound 1/510 = {1 / 510:.5f})")
# the subsample matrix itself against the atlas X, for the named genes
with h5py.File(RUN / "atlas.h5ad", "r") as f:
    X = f["X"]
    ip = X["indptr"]
    names = [g for g in named if g in genes]
    ks = np.array([genes.index(g) for g in names])
    bad = 0
    for r_i, r in enumerate(rows[rng.choice(len(rows), 2000, replace=False)]):
        lo, hi = ip[r], ip[r + 1]
        ind, dat = X["indices"][lo:hi], X["data"][lo:hi]
        rowpos = np.searchsorted(rows, r)
        for k in ks:
            atlas = dat[ind == k][0] if (ind == k).any() else 0.0
            if atlas != M[rowpos, k]:
                bad += 1
report("subsample matrix vs atlas.h5ad X", bad == 0, f"2,000 random subsample cells x {len(ks)} named genes, {bad} differences")

# ---------- 2. results against the supplementary workbooks ----------
def jl(p):
    return json.loads(gzip.decompress((SITE / "data" / p).read_bytes()))


def sheet(f, header_row=2):
    ws = openpyxl.load_workbook(f, read_only=True).worksheets[0]
    vals = list(ws.iter_rows(values_only=True))
    df = pd.DataFrame(vals[header_row:], columns=vals[header_row - 1])
    return df[df.iloc[:, 1].notna()]  # drop the notes below the table


MAXREL = [0.0]


def same(a, b):
    """viewer value a vs workbook value b; returns (identical to 15 significant digits, exactly equal)"""
    if a is None or (isinstance(a, float) and np.isnan(a)):
        return (b is None or b == "" or b == "NA"), True
    if isinstance(a, bool):
        return (("yes" if a else "no") == b), True
    if isinstance(a, (int, float)) and not isinstance(b, str):
        if b is None:
            return False, False
        rel = abs(a - b) / max(abs(a), abs(b)) if a != b else 0.0
        MAXREL[0] = max(MAXREL[0], rel)
        return rel <= 1e-14, float(a) == float(b)  # within one unit in the 15th significant digit
    return str(a) == str(b), True


def compare(name, view, book, key, pairs):
    """view: viewer columns; book: workbook; key: workbook key columns; pairs: viewer column -> workbook column"""
    view = view.rename(columns={vc: bc for vc, bc in pairs.items()})
    v, b = view.set_index(key), book.set_index(key)
    keys_ok = len(v) == len(b) and v.index.is_unique and set(v.index) == set(b.index)
    b = b.reindex(v.index)
    cells = diff = inexact = 0
    MAXREL[0] = 0.0
    examples = []
    for c in pairs.values():
        if c in key:
            continue
        for kk, a, x in zip(v.index, v[c].tolist(), b[c].tolist()):
            s_, e_ = same(a, x)
            cells += 1
            diff += not s_
            inexact += not e_
            if not s_ and len(examples) < 5:
                examples.append(f"{kk} {c}: viewer {a!r}, workbook {x!r}")
    report(name, keys_ok and diff == 0, f"{len(v)} rows (keys match: {keys_ok}), {cells} values, {diff} differ"
           f"{' e.g. ' + '; '.join(examples) if examples else ''}; {inexact} not bit-identical to the workbook's 15-digit text, "
           f"largest relative difference {MAXREL[0]:.1e}")


S = MS / "supplementary"
DE = {"cell_type": "Cell type", "gene": "Gene", "base_mean": "Base mean", "log2fc": "log2FC", "log2fc_se": "log2FC SE",
      "stat": "Wald statistic", "p": "P", "padj": "Adjusted P", "deg": "DEG", "cases": "Cases", "controls": "Controls", "design": "Design"}
for f, js in (("supp_table_de_sle.xlsx", "de_SLE_vs_HC.json.gz"), ("supp_table_de_sjd.xlsx", "de_SjD_vs_HC.json.gz")):
    compare(f, pd.DataFrame(jl(js)), sheet(S / f), ["Cell type", "Gene"], DE)
IND = {"cell_type": "Cell type", "gene": "Gene", "log2fc_sle": "log2FC SLE", "log2fc_se_sle": "log2FC SE SLE",
       "log2fc_sjd": "log2FC SjD", "log2fc_se_sjd": "log2FC SE SjD", "diff": "Difference (SLE - SjD)", "se": "Difference SE",
       "z": "z", "p": "P", "padj": "Adjusted P", "p_tost": "Equivalence P", "padj_tost": "Adjusted equivalence P",
       "deg_sle": "DEG in SLE", "deg_sjd": "DEG in SjD", "class": "Class"}
book = sheet(S / "supp_table_sle_vs_sjd.xlsx")
book["Class"] = book["Class"].fillna("")
compare("supp_table_sle_vs_sjd.xlsx", pd.DataFrame(jl("de_SLE_vs_SjD.json.gz")), book, ["Cell type", "Gene"], IND)
comp = jl("composition.json.gz")
cv = pd.DataFrame({k: v for k, v in comp.items() if isinstance(v, list)})
cv["reference"] = np.where(cv.reference, "yes", "")
cv["credible_with"] = np.where(cv.reference == "yes", "", cv.credible_with)
book = sheet(S / "supp_table_composition.xlsx")
book = book[book["Contrast"].isin(["SLE vs HC", "SjD vs HC", "SLE vs SjD"])].fillna("")
compare("supp_table_composition.xlsx", cv, book, ["Contrast", "Cell type"],
        {"contrast": "Contrast", "cell_type": "Cell type", "reference": "Reference cell type", "final_parameter": "Final parameter",
         "eti_lower": "ETI 89% lower", "eti_upper": "ETI 89% upper", "sd": "SD", "inclusion": "Inclusion probability",
         "log2fc": "log2 fold change", "credible": "Credible (FDR 0.2)", "credible_with": "Credible with references"})
compare("supp_table_gsea.xlsx", pd.DataFrame(jl("gsea.json.gz")), sheet(S / "supp_table_gsea.xlsx"), ["Contrast", "Cell type", "Gene set"],
        {"contrast": "Contrast", "cell_type": "Cell type", "gene_set": "Gene set", "nes": "NES", "p": "P", "padj": "Adjusted P"})
t1 = pd.DataFrame(meta["table1"])
book = sheet(MS / "tables/table1.xlsx").iloc[:5]
book["label"] = t1.label.values  # rows in the same order (checked by disease and counts)
compare("table1.xlsx (front page)", t1, book, ["label"], {"disease": "Disease", "cases": "Cases", "controls": "Controls",
                                                         "cells_analysed": "Cells", "median_genes_per_cell": "Median genes per cell"})
print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
