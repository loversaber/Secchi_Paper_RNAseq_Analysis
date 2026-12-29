"""Turn the featureCounts output into resources/mds1_evi1_flt3_counts.csv.

Sample names look like SLX-9501.N702_S508_SRR3557117_LT-HSC_002_Aligned.out.sort.bam.
Cells sequenced twice have a second file with "_Rep_" in its name; only the first run is used.
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))
from nestorowa import DATA, RESOURCES, load_nestorowa

fc = pd.read_csv(DATA / "featurecounts_mds1_evi1_flt3.txt", sep="\t", comment="#", index_col="Geneid")
counts = fc.iloc[:, 5:].T.rename(columns={"ENSMUSG00000042817": "Flt3"})
counts.index = [Path(p).name for p in counts.index]
counts = counts[~counts.index.str.contains("_Rep_")]
counts.index = [re.sub(r"^SLX-(\d+)\.(N\d+_S\d+)_.*", r"SLX.\1.\2", s) for s in counts.index]
counts.index.name = "Cell.ID"
assert counts.index.is_unique

cells = load_nestorowa().obs["Cell.ID"].astype(str)
counts.loc[cells, ["Mds1", "Evi1", "Flt3"]].to_csv(RESOURCES / "mds1_evi1_flt3_counts.csv")
print(f"{len(cells)} cells written")
