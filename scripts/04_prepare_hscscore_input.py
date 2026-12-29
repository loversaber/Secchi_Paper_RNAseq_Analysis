"""Build the hscScore input matrix (results/hscscore_input.csv) from the GEO HTSeq counts.

Follows total_count_normalise() from https://github.com/fionahamey/hscScore, with
two choices made for the paper:
  * Vwf is set to 0, because it is used to define the populations being compared;
  * MolO genes outside the 4448 highly variable genes of the processed data are set to 0
    (20 of the 103 genes).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))
from nestorowa import DATA, RESULTS, load_nestorowa, read_genes

MEDIAN_COUNTS = 18704.5  # median MolO counts per cell in the hscScore training data

adata = load_nestorowa()
genes = read_genes("molo_genes.txt")
used = [g for g in genes if g in adata.var_names and g != "Vwf"]
ensembl = adata.raw.var.loc[used, "EnsemblID"]

htseq = pd.read_csv(DATA / "GSE81682_HTSeq_counts.txt", sep="\t", index_col=0)
htseq.columns = htseq.columns.str.replace("LT-HSC", "LT_HSC")
counts = htseq.loc[ensembl, adata.obs_names].T.astype(float)
counts.columns = used
counts = counts.reindex(columns=genes, fill_value=0.0)

total = counts.sum(axis=1).replace(0, 1)
np.log1p(counts.div(total / MEDIAN_COUNTS, axis=0)).to_csv(RESULTS / "hscscore_input.csv")
print(f"{counts.shape[0]} cells; {len(used)} of {len(genes)} MolO genes used")
