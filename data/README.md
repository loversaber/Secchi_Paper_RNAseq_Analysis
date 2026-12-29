# Input data

Large files are not tracked by git. Put them in this folder under these names.

| File | Needed for | Source |
|---|---|---|
| `Nestorowa_processed.h5ad` | all notebooks | Processed Nestorowa et al. data as AnnData: 1645 cells, `.raw` with log-normalised expression of 40,587 genes, `.X` scaled expression of 4,448 highly variable genes, force-directed graph in `.obsm["X_draw_graph_fa"]`, cell types in `.obs["new_CT"]`. Based on the data at <https://blood.stemcells.cam.ac.uk/single_cell_atlas.html>. |
| `GSE81682_HTSeq_counts.txt` | `scripts/04` | GEO [GSE81682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682), decompressed |
| `hscScore_model.pkl` | `scripts/05` | <https://github.com/fionahamey/hscScore> |
| `featurecounts_mds1_evi1_flt3.txt` | `scripts/03` | written by `scripts/02` |

Only the first file is needed to run the notebooks: the outputs of the scripts are in `resources/`.
