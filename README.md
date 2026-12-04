# SPACE-Tag-reproducibility
Notebooks for reproducing figures and results from the SPACE-Tag manuscript, starting from processed data objects.

## Repository structure
```
├── environment/          conda environment (sc_analysis.yml) and installed R package versions
├── utils/                shared plotting helpers (spatial maps)
├── fig1/                 Figure 1 notebooks, processed_data/ and plots/
├── fig2/                 Figure 2 notebooks, processed_data/ and plots/
├── suppfig/              Supplementary figure notebooks, processed_data/ and plots/
└── MANIFEST.tsv          processed data files used by each notebook (path, panels, size, md5, description)
```

## Notebooks
| Notebook | Panels |
|---|---|
| `fig1/01_fig_1b.ipynb` | Fig. 1b; per-sample QC table |
| `fig1/02_fig_1e.ipynb` | Fig. 1e (spatial clustering of STAMP topics) |
| `fig1/03_fig_1f.ipynb` | Fig. 1f (Splotch activation and repression scores) |
| `fig1/04_fig_1g.ipynb` | Fig. 1g (scCUT&Tag cell-type scores) |
| `fig2/01_fig_2b.ipynb` | Fig. 2b (entropy change) |
| `fig2/02_fig_2c_d.ipynb` | Fig. 2c, 2d (ChromHMM states) |
| `fig2/03_fig_2e_g.ipynb` | Fig. 2e, 2g (expression E-distance) |
| `fig2/04_fig_2f_h.ipynb` | Fig. 2f, 2h (differential expression) |
| `fig2/05_fig_2i_j_k_l.ipynb` | Fig. 2i–2l (isocortex H3K4me1 module and gene signature) |
| `suppfig/01_fig_s5.ipynb` | Supplementary Fig. 5a, 5b |
| `suppfig/02_fig_s12a_b.ipynb` | Supplementary Fig. 12a, 12b |
| `suppfig/03_fig_s12c.ipynb` | Supplementary Fig. 12c |
| `suppfig/04_fig_s12d.ipynb` | Supplementary Fig. 12d |
| `suppfig/05_fig_s12e_f.ipynb` | Supplementary Fig. 12e, 12f |
| `suppfig/06_fig_s13.ipynb` | Supplementary Fig. 13 |
| `suppfig/07_fig_s14a_b.ipynb` | Supplementary Fig. 14a, 14b |
| `suppfig/08_fig_s14c_d.ipynb` | Supplementary Fig. 14c, 14d |
| `suppfig/09_fig_s16.ipynb` | Supplementary Fig. 16 |
| `suppfig/10_fig_s17.ipynb` | Supplementary Fig. 17 |

## Environment
All notebooks run in the `sc_analysis` conda environment (R 4.3.1 with Seurat 5.3.0 and Signac 1.13.0; Python 3 for `02_fig_1e` and `03_fig_s12c`):
```
conda env create -f environment/sc_analysis.yml
```
`environment/sc_analysis_R_packages.tsv` lists the installed R package versions.

## Processed data
Each figure directory reads its inputs from `processed_data/`. The files and their checksums are listed in `MANIFEST.tsv`.

## Running the notebooks
Run notebooks from their own directory. Computationally intensive steps (model fitting, label transfer, peak quantification) are included in cells guarded by `RUN_UPSTREAM`, which is off by default; with it off, the notebooks read the precomputed results from `processed_data/`. Upstream cells refer to the original raw and intermediate data locations.
