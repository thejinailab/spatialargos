# SpatialARGOS

SpatialARGOS identifies focal niches from lineage signals, without assigning cell identity, and compares niches and tissue architecture across spatial transcriptomics platforms that differ in resolution and gene coverage.

This repository holds the method and the scripts that reproduce the analyses of the accompanying manuscript (G. Jin, *SpatialARGOS identifies tissue architecture across spatial platforms*, submitted).

## The `.jinai` file

Every script starts from `.jinai` files, one per dataset (one section or one organoid). A `.jinai` file is a zip archive of open formats:

| Member | Content |
|---|---|
| `manifest.json` | dataset, platform, tissue, source, signatures and the markers each signature measured |
| `positions.parquet` | one row per position: `x_um`, `y_um` and one lineage signal per signature |
| `labels.parquet` | optional: domain labels of other methods, one column per method and seed |
| `scores.parquet` | optional: additional per-position scores used by a figure; for organoid fidelity, the sum and mean of log1p marker expression per lineage (`sum_<lineage>`, `mean_<lineage>`) |

No gene-level expression and no images are stored. The `.jinai` files of the manuscript are deposited in Zenodo (DOI in the manuscript).

To convert your own data, load it with the tools of your platform into an AnnData object (positions by genes, coordinates in micrometres in `.obsm["spatial"]`), then

```python
from spatialargos import io
ds = io.from_anndata(adata, dataset="my_section", platform="Xenium", tissue="colorectal cancer")
io.write("my_section.jinai", ds)
```

or, from the command line, `python -m spatialargos.io my_section.h5ad my_section.jinai --dataset my_section --platform Xenium`.

## Install

Python 3.10 or later.

```
pip install -r requirements.txt
```

Run scripts from the repository root with `PYTHONPATH=.`.

## Method (`spatialargos/`)

| Module | Step |
|---|---|
| `signatures.py` | lineage signatures: 24 colorectal and 16 brain marker lists, and the tissue structures they form; kidney, heart and lung marker lists and the structure maps used for organoid fidelity |
| `signals.py` | lineage signals s_ij from the markers each platform measures, z-scored within each platform |
| `aggregate.py` | spatial signature aggregation: k set from position spacing, mean over the k nearest positions |
| `niches.py` | focal niches (threshold tau, gap g, radius r_max) and compartments |
| `concordance.py` | niche-level lineage composition, concordance, niche recovery and tissue architecture recovery |
| `architecture.py` | tissue architecture profiles and similarity, with the label-permutation null |
| `fidelity.py` | organoid fidelity to a matched tissue at the level of cells, niches and tissue architecture |
| `io.py` | reading, writing and converting `.jinai` files |

## Reproducing the manuscript

Unpack the two data archives of the Zenodo deposit into `data/` (folders `colorectal/`, `brain/` and `fig2_fidelity/`), then run:

```
PYTHONPATH=. python scripts/run_colorectal.py data/colorectal/*.jinai --out results/colorectal   # Fig. 1
PYTHONPATH=. python scripts/run_benchmark.py  data/colorectal/*.jinai --out results/benchmark    # Fig. 1i, Extended Data Fig. 6
PYTHONPATH=. python scripts/run_brain.py      data/brain/*.jinai --out results/brain              # Extended Data Fig. 7, Supplementary Table 7
PYTHONPATH=. python scripts/run_fidelity.py   data/fig2_fidelity --out results/fidelity                # Fig. 2b,g,h, Supplementary Table 7
PYTHONPATH=. python scripts/run_fidelity.py   data/fig2_fidelity --out results/fidelity --tau_sweep    # also fidelity by tau: Supplementary Table 7, Extended Data Fig. 10
```

`run_fidelity.py` reads the 12 `.jinai` files of the seven organoid-to-tissue comparisons (`fig2_fidelity/` in the Zenodo deposit) and writes `fidelity.csv` (fidelity at the three levels and the two within-comparison P values), `fidelity_per_type.json` (the value of every niche type and structure) and `disease_vs_healthy.json`. With `--tau_sweep` it also scores tissue architecture at tau of 0.5, 0.75, 1, 1.25 and 1.5 s.d. (or at the values you give) and writes `fidelity_by_tau.csv` (fidelity, number of niches and fraction of positions inside niches in each sample) and `disease_vs_healthy_by_tau.csv` (one-sided Welch's t-test and exact rank-sum test at each tau). To score your own organoid against a reference section, write both with `io.from_anndata(adata, ..., signatures=..., fidelity=True)` and call `spatialargos.fidelity.fidelity(organoid, tissue, compartments, structures)`; the signature sets, compartments and structure maps of the manuscript are in `signatures.FIDELITY`.

Parameters used throughout: tau = 1 s.d.; g = 150 µm; r_max = 300 µm; k = (100 µm / d)^2, bounded between 4 and 80, where d is the median nearest-neighbour spacing; at least 20 positions per niche (10 in brain).

## Licence

Apache License 2.0 (see `LICENSE`). Copyright 2026 Guangxu Jin.

## Contact

Guangxu Jin, guangxu.jin@wfusm.edu
