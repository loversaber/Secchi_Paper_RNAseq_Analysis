"""Predict the HSC score. Run in the scikit-learn 0.21.3 environment (environment_hscscore.yml).

Input:  results/hscscore_input.csv, data/hscScore_model.pkl
Output: resources/hsc_score.csv
"""
import pickle
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
with open(ROOT / "data" / "hscScore_model.pkl", "rb") as f:
    model = pickle.load(f)
X = pd.read_csv(ROOT / "results" / "hscscore_input.csv", index_col=0)
pd.Series(model.predict(X.values), index=X.index, name="HSC_score").to_csv(
    ROOT / "resources" / "hsc_score.csv", header=True, index_label="Cell.Name")
