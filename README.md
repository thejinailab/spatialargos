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
| `scores.parquet` | optional: additional module scores used by a figure |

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

Run scripts from the repository root with `PYTHONPATH=.`, or install with `pip install -e .`.

## Method (`spatialargos/`)

| Module | Step |
|---|---|
| `signatures.py` | lineage signatures: 24 colorectal and 16 brain marker lists, and the tissue structures they form |
| `signals.py` | lineage signals s_ij from the markers each platform measures, z-scored within each platform |
| `aggregate.py` | spatial signature aggregation: k set from position spacing, mean over the k nearest positions |
| `niches.py` | focal niches (threshold tau, gap g, radius r_max) and compartments |
| `concordance.py` | niche-level lineage composition, concordance, niche recovery and tissue architecture recovery |
| `architecture.py` | tissue architecture profiles and similarity, with the label-permutation null |
| `io.py` | reading, writing and converting `.jinai` files |

## Reproducing the manuscript

```
PYTHONPATH=. python scripts/run_colorectal.py data/crc_*.jinai --out results/colorectal   # Fig. 1
PYTHONPATH=. python scripts/run_benchmark.py  data/crc_*.jinai --out results/benchmark    # Fig. 1i, Extended Data Fig. 6
PYTHONPATH=. python scripts/run_brain.py      data/brain_*.jinai data/gbm_*.jinai --out results/brain   # Fig. 2
```

Parameters used throughout: tau = 1 s.d.; g = 150 µm; r_max = 300 µm; k = (100 µm / d)^2, bounded between 4 and 80, where d is the median nearest-neighbour spacing; at least 20 positions per niche (10 in brain).

## Licence

Apache License 2.0 (see `LICENSE`). Copyright 2026 Guangxu Jin.

## Contact

Guangxu Jin, guangxu.jin@wfusm.edu
