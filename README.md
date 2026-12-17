# MDD synapse-assembly manuscript figures

R scripts that redraw the main and supplementary figures from locked panel CSV tables.

- Colour scheme: journal-plotting **cell**
- Font: Arial
- Export: PDF + PNG (600 dpi)
- Statistics are **not** recomputed (no MAGMA / S-LDSC / permutations)

## Repository layout

```
.
├── fig_01.R … fig_05.R   # main figures
├── fig_S1.R … fig_S4.R   # supplementary figures
├── 00_setup.R            # paths and packages
├── theme.R               # ggplot theme and colours
├── helpers.R             # readers, labels, export
├── run_all.R             # batch runner
├── install_packages.R
├── software_versions.txt
├── LICENSE
└── README.md
```

Generated files (`output/`, `figures/`) are ignored by git.

## Requirements

- R ≥ 4.3
- Packages listed in `software_versions.txt`

```bash
Rscript install_packages.R
```

## Run

```bash
# from this directory
Rscript run_all.R                 # all figures
Rscript run_all.R 1 2 4 5 S1 S3 S4
Rscript run_all.R 3 S2            # locus-related figures
```

Outputs:

- `output/Fig1.png` … `FigS4.pdf`
- copies under `figures/`

Override the CSV directory if needed:

```bash
export FIGURE_DATA_DIR=/path/to/csv_folder
Rscript run_all.R
```

## Panel mapping

| Figure | CSV panels |
|---|---|
| Fig1 | Fig1a; Fig1c; Fig1d; Fig1e + Fig1e_null (`GO:0007416 (parent)`) |
| Fig2 | Fig2a; Fig2b; Fig2d (`Submodule \| ct peaks`, ExN and InN); Fig2c; Fig2e; Fig2g |
| Fig3 | Fig3a_tracks / Fig3a_peaks / Fig3_genes; Fig3c + Fig3c_coloc (Ext6, merged, `prior_p12 = 1e-5`); Fig3d; Fig4a; Fig4b |
| Fig4 | Fig5a; Fig5b |
| Fig5 | Fig6a (`pooled == TRUE`); Fig6c (`matching == "length x expression"`, `cohort == "Pooled"`) |
| FigS1 | Fig1b; Fig2c + Fig2c_loo; Fig2d; Fig2h; Fig2i |
| FigS2 | Fig3e + Fig3e_genes; Fig4e; Fig4c + Fig4c_allen; Fig4d_cohorts + Fig4d_tests |
| FigS3 | Fig6a; FigS6f; Fig6f; Fig6b; Fig6c; Fig6d; Fig6e |
| FigS4 | FigS6a–e |

Lead SNPs are taken from `is_lead`. Linked-peak SNPs use `in_linked_peak`. Scripts do not modify files under `data/`.

## Data and code availability

Panel CSVs in `data/` are plotting source tables for the manuscript figures. Upstream public datasets (GEO accessions, PGC GWAS summary statistics, SingleBrain eQTL, etc.) are described in the manuscript Methods. Analysis code that produced intermediate objects is separate from this redraw repository.

## License

Code is released under the MIT License (`LICENSE`). Reuse of the CSV values should follow the terms of the original data generators and the manuscript data-availability statement.
