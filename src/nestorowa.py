"""Shared helpers for the Nestorowa et al. (2016) re-analysis in Secchi et al."""
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESOURCES = ROOT / "resources"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

CELL_TYPES = ["LTHSC", "STHSC", "MPP1", "MPP2", "MPP3", "LMPP", "GMP", "MEP"]

# A cell is positive for a gene when its expression is strictly above the threshold.
# Mds1 is on its own scale, see add_mds1().
THRESHOLDS = {
    "Hoxb5": 3, "Vwf": 3, "Mds1": 2, "Flt3": 3, "Tcf15": 3,
    "Pdzk1ip1": 6, "Ctnnal1": 4, "Hlf": 5, "Mecom": 5,
}

# The four alternative HSC definitions, in the order used in Figure 2H-I
HSC_DEFINITIONS = ["Mds1+Flt3-", "Pdzk1ip1+", "Tcf15+", "Ctnnal1+Hlf+"]

COLORS = {
    "Hoxb5+Vwf+": "#4d8e00",
    "Hoxb5+Vwf-": "#f79402",
    **{d: "#4075a9" for d in HSC_DEFINITIONS + ["Mecom+Flt3-"]},
}


def read_genes(name):
    return (RESOURCES / name).read_text().split()


def load_nestorowa():
    """Processed Nestorowa data without the single cell of unknown type (1644 cells)."""
    adata = sc.read_h5ad(DATA / "Nestorowa_processed.h5ad")
    adata = adata[adata.obs["new_CT"] != "Unknown"].copy()
    adata.obs["new_CT"] = adata.obs["new_CT"].cat.remove_unused_categories()
    return adata


def get_expression(adata, genes):
    """Log-normalised expression (adata.raw), cells x genes."""
    return sc.get.obs_df(adata, keys=list(genes), use_raw=True)


def add_mds1(adata):
    """Log-normalised Mds1 expression from the re-aligned data.

    As in the paper, sc.pp.normalize_total is applied to the three-gene matrix
    (Mds1, Evi1, Flt3). The size factor is therefore the sum of those three genes,
    NOT the full library size, and the Mds1 threshold of 2 only applies to this scale.
    """
    counts = pd.read_csv(RESOURCES / "mds1_evi1_flt3_counts.csv", index_col="Cell.ID")
    counts = counts.loc[adata.obs["Cell.ID"].astype(str)]
    tmp = sc.AnnData(counts.astype("float32"))
    sc.pp.normalize_total(tmp)
    sc.pp.log1p(tmp)
    return pd.Series(np.asarray(tmp[:, "Mds1"].X).ravel(), index=adata.obs_names, name="Mds1")


def expression_table(adata):
    """Expression of every gene used to define a population."""
    df = get_expression(adata, [g for g in THRESHOLDS if g != "Mds1"])
    df["Mds1"] = add_mds1(adata)
    return df[list(THRESHOLDS)]


def define_populations(expr):
    """Label cells for each definition; cells outside a definition are NaN."""
    pos = pd.DataFrame({g: expr[g] > t for g, t in THRESHOLDS.items()})
    masks = {
        "Hoxb5+Vwf+": pos.Hoxb5 & pos.Vwf,
        "Hoxb5+Vwf-": pos.Hoxb5 & ~pos.Vwf,
        "Mds1+Flt3-": pos.Mds1 & ~pos.Flt3,
        "Pdzk1ip1+": pos.Pdzk1ip1,
        "Tcf15+": pos.Tcf15,
        "Ctnnal1+Hlf+": pos.Ctnnal1 & pos.Hlf,
        "Mecom+Flt3-": pos.Mecom & ~pos.Flt3,
    }
    out = pd.DataFrame(index=expr.index)
    for name, mask in masks.items():
        out[name] = pd.Categorical(np.where(mask, name, None), categories=[name])
    out["Hoxb5_Vwf"] = pd.Categorical(
        np.select([masks["Hoxb5+Vwf+"], masks["Hoxb5+Vwf-"]],
                  ["Hoxb5+Vwf+", "Hoxb5+Vwf-"], default=None),
        categories=["Hoxb5+Vwf+", "Hoxb5+Vwf-"])
    return out


def load_annotated():
    """Nestorowa data with the population labels added to .obs."""
    adata = load_nestorowa()
    adata.obs = adata.obs.join(define_populations(expression_table(adata)))
    return adata


def overlap_percentages(pops, columns):
    """Percentage of the cells in each row definition that are also in each column definition."""
    member = pops[columns].notna().astype(int)
    shared = member.T @ member
    return shared.div(member.sum(), axis=0) * 100
