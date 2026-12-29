# Secchi et al. – RNA-seq analysis

Re-analysis of the Nestorowa et al. (2016) mouse HSPC single-cell RNA-seq data (GEO
[GSE81682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682)) for Secchi et al., *Blood*,
[doi:10.1182/blood.2025031114](https://doi.org/10.1182/blood.2025031114).

## Where each figure is made

| Figure | Content | Code |
|---|---|---|
| 2A, 2E, S2E | Populations on the force-directed graph | `notebooks/01_populations.ipynb` |
| S2A, S2C, S2D | Expression thresholds | `notebooks/01_populations.ipynb` |
| 2B–D | HSC, repopulation and platelet-bias scores | `notebooks/02_signature_scores.ipynb` |
| 2F–I | Overlap between HSC definitions | `notebooks/03_definition_overlap.ipynb` |
| S2B, S6D | Differential expression and GSEA | `notebooks/04_differential_expression_gsea.ipynb` |

## Layout

- `notebooks/` – one executed notebook per group of panels
- `src/` – shared code: thresholds and population definitions (`nestorowa.py`), violin plots (`plots.R`)
- `scripts/` – upstream steps: alignment, *Mds1* counting, HSC score
- `resources/` – small inputs: gene signatures, custom GTF, *Mds1/Evi1/Flt3* counts, HSC scores, GSEA gene sets
- `results/` – figures and tables written by the notebooks
- `data/` – large inputs, not tracked; see [data/README.md](data/README.md)
- `archive/` – the original exploratory notebook first uploaded here

## Run

```bash
conda env create -f environment.yml
conda activate secchi_nestorowa
# put Nestorowa_processed.h5ad in data/, then
cd notebooks
jupyter nbconvert --to notebook --execute --inplace 0*.ipynb
```

The scripts are only needed to rebuild `resources/` from raw data:

```bash
scripts/01_align_star.sh FASTQ_DIR STAR_INDEX BAM_DIR   # STAR 2.7.3a, GRCm38 (Ensembl 81) + ERCC
scripts/02_featurecounts_mds1.sh BAM_DIR                # featureCounts 2.0.8
python scripts/03_make_mds1_count_table.py
python scripts/04_prepare_hscscore_input.py
conda run -n hscscore python scripts/05_run_hscscore.py # environment_hscscore.yml
```

## Population definitions

Log-normalised expression, strictly above the threshold for "+".

| Population | Definition | Cells |
|---|---|---|
| *Hoxb5*+*Vwf*+ | Hoxb5 > 3, Vwf > 3 | 24 |
| *Hoxb5*+*Vwf*– | Hoxb5 > 3, Vwf ≤ 3 | 43 |
| *Mds1*+*Flt3*– | Mds1 > 2, Flt3 ≤ 3 | 85 |
| *Pdzk1ip1*+ | Pdzk1ip1 > 6 | 200 |
| *Tcf15*+ | Tcf15 > 3 | 95 |
| *Ctnnal1*+*Hlf*+ | Ctnnal1 > 4, Hlf > 5 | 63 |
| *Mecom*+*Flt3*– | Mecom > 5, Flt3 ≤ 3 | 118 |

## Implementation notes

Details of the published analysis that the methods do not state, or state differently:

- **GSEA ranking (S2B, S6D)** uses the unadjusted *p* value: `-log10(p) × log2FC`.
- **Repopulation score (2C)** was computed on z-scored, not log-normalised, expression. Notebook 02 shows both.
- ***Mds1* expression** is normalised to the total of the three re-counted genes (*Mds1*, *Evi1*, *Flt3*), not to the
  full library, so its threshold is not comparable with those of the other genes.
- **HSC score (2B)**: 20 of the 103 MolO genes are not among the highly variable genes of the processed data and were
  set to 0, in addition to *Vwf*.
- **GSEA plots** in the paper come from the GSEA desktop application 4.3.3; notebook 04 repeats them with gseapy.

## Sources

Nestorowa et al., *Blood* 2016 (data); Hamey & Göttgens, *Exp Hematol* 2019 (hscScore); Wilson et al., *Cell Stem Cell*
2015 (MolO genes); MSigDB 2025.1.Mm (gene sets). The repopulation and platelet-bias signatures are cited in the
supplemental methods of the paper.

## Contact

Questions about the code: lq2021cambridge@gmail.com
