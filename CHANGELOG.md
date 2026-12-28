# Changelog

## v1.2 (2026-12-28)

Organoid fidelity to matched tissue (Fig. 2 of the manuscript).

- New `spatialargos/fidelity.py`: fidelity of an organoid to a reference tissue at the level of cells, niches and tissue architecture.
- New `scripts/run_fidelity.py`: the seven organoid-to-tissue comparisons, the within-comparison tests and the comparison of disease with healthy organoids.
- `spatialargos/signatures.py`: kidney, heart and lung marker lists, and the signature sets, compartments and structure maps used for fidelity (`FIDELITY`).
- `spatialargos/io.py`: `from_anndata(..., fidelity=True)` writes the sum and mean of marker expression per lineage to `scores.parquet`.
- `scripts/run_brain.py`: header updated; no change to the analysis.
- `README.md`: fidelity module and run command.

## v1.1 (2026-12-25)

First public release: lineage signals, spatial signature aggregation, focal niches, concordance, niche recovery and tissue architecture recovery across platforms, with the scripts for the colorectal cancer, brain and benchmark analyses.
