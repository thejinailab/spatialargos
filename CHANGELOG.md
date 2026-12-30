# Changelog

## v1.2 (2026-12-28, updated 2026-12-30)

Update of 2026-12-30:

- `scripts/run_fidelity.py`: new option `--tau_sweep`, tissue architecture fidelity, niches and coverage at each threshold tau, and disease against healthy organoids at each tau (Supplementary Table 7 and Extended Data Fig. 10). Results without the option are unchanged.
- `spatialargos/fidelity.py`: `architecture_at_tau`, `structure_units` and `coverage`; `structure_occupancy` takes `tau` (default 1).
- Data: the MERSCOPE section `merscope_dm1769_brain` is no longer part of the brain data, and the Xenium section `x10_brain_healthy` belongs to the normal group.
- `README.md`: data folders of the Zenodo deposit; `scripts/run_brain.py`: header updated.

Release of 2026-12-28:

Organoid fidelity to matched tissue (Fig. 2 of the manuscript).

- New `spatialargos/fidelity.py`: fidelity of an organoid to a reference tissue at the level of cells, niches and tissue architecture.
- New `scripts/run_fidelity.py`: the seven organoid-to-tissue comparisons, the within-comparison tests and the comparison of disease with healthy organoids.
- `spatialargos/signatures.py`: kidney, heart and lung marker lists, and the signature sets, compartments and structure maps used for fidelity (`FIDELITY`).
- `spatialargos/io.py`: `from_anndata(..., fidelity=True)` writes the sum and mean of marker expression per lineage to `scores.parquet`.
- `scripts/run_brain.py`: header updated; no change to the analysis.
- `README.md`: fidelity module and run command.

## v1.1 (2026-12-25)

First public release: lineage signals, spatial signature aggregation, focal niches, concordance, niche recovery and tissue architecture recovery across platforms, with the scripts for the colorectal cancer, brain and benchmark analyses.
