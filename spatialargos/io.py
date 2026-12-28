# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""The .jinai file: one dataset (one section or one organoid) as a zip archive.

    manifest.json    dataset, platform, tissue, source and accession, signatures, units, versions
    positions.parquet one row per position: x_um, y_um, then one column per lineage signal s_ij
    labels.parquet   optional; one row per position: domain labels of other methods (column per method
                     and seed; empty where a position was not in that method's subsample)
    scores.parquet   optional; one row per position: additional module scores used by a figure

Only coordinates and derived per-position values are stored; no gene-level expression and no images.
"""
from __future__ import annotations

import io
import json
import zipfile
from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np
import pandas as pd

FORMAT = "jinai"
FORMAT_VERSION = "1.0"


@dataclass
class Dataset:
    manifest: Dict
    xy: np.ndarray                      # (n, 2), micrometres
    signals: pd.DataFrame               # (n, signatures), lineage signals s_ij
    labels: Optional[pd.DataFrame] = None
    scores: Optional[pd.DataFrame] = None
    extra: Dict = field(default_factory=dict)

    @property
    def name(self) -> str:
        return self.manifest["dataset"]

    @property
    def platform(self) -> str:
        return self.manifest["platform"]

    def __len__(self) -> int:
        return self.xy.shape[0]


def _pq(df: pd.DataFrame) -> bytes:
    buf = io.BytesIO()
    df.to_parquet(buf, index=False)
    return buf.getvalue()


def write(path: str, ds: Dataset) -> None:
    pos = pd.DataFrame({"x_um": ds.xy[:, 0].astype("float32"), "y_um": ds.xy[:, 1].astype("float32")})
    pos = pd.concat([pos, ds.signals.reset_index(drop=True).astype("float32")], axis=1)
    man = dict(ds.manifest)
    man.update({"format": FORMAT, "format_version": FORMAT_VERSION, "n_positions": int(len(ds)),
                "signatures": list(ds.signals.columns)})
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("manifest.json", json.dumps(man, indent=2))
        z.writestr("positions.parquet", _pq(pos))
        if ds.labels is not None:
            z.writestr("labels.parquet", _pq(ds.labels.reset_index(drop=True)))
        if ds.scores is not None:
            z.writestr("scores.parquet", _pq(ds.scores.reset_index(drop=True).astype("float32")))


def read(path: str) -> Dataset:
    with zipfile.ZipFile(path) as z:
        man = json.loads(z.read("manifest.json"))
        if man.get("format") != FORMAT:
            raise ValueError(f"{path} is not a .jinai file")
        pos = pd.read_parquet(io.BytesIO(z.read("positions.parquet")))
        names = z.namelist()
        labels = pd.read_parquet(io.BytesIO(z.read("labels.parquet"))) if "labels.parquet" in names else None
        scores = pd.read_parquet(io.BytesIO(z.read("scores.parquet"))) if "scores.parquet" in names else None
    xy = pos[["x_um", "y_um"]].to_numpy(dtype=float)
    sig = pos[man["signatures"]].astype(float)
    return Dataset(man, xy, sig, labels, scores)


# ---------------------------------------------------------------------------------------------
# Converters from objects already loaded in memory. Reading and preparing each platform's own
# output files is left to the user; these functions take the loaded object as it is.
# ---------------------------------------------------------------------------------------------
def from_anndata(adata, dataset: str, platform: str, signatures: Optional[Dict] = None,
                 spatial_key: str = "spatial", fidelity: bool = False, **meta) -> Dataset:
    """AnnData (positions x genes, coordinates in micrometres in .obsm[spatial_key]) -> Dataset.

    Lineage signals are scored from the markers of each signature that the object measures.
    """
    from .signals import compute_signature_scores
    from .signatures import LINEAGE_SIGNATURES
    sigs = signatures or LINEAGE_SIGNATURES
    xy = np.asarray(adata.obsm[spatial_key], dtype=float)[:, :2]
    s, found = compute_signature_scores(adata, sigs)
    man = {"dataset": dataset, "platform": platform, "units": "micrometre",
           "markers_measured": {k: list(v) for k, v in found.items()}}
    man.update(meta)
    scores = None
    if fidelity:   # sum and mean of log1p marker expression per lineage, for scripts/run_fidelity.py
        from .fidelity import marker_scores
        scores = marker_scores(adata, sigs)
    return Dataset(man, xy, s.reset_index(drop=True), None, scores)


def from_table(xy, expression: pd.DataFrame, dataset: str, platform: str,
               signatures: Optional[Dict] = None, **meta) -> Dataset:
    """Coordinates (n x 2, micrometres) and an expression table (n positions x genes) -> Dataset."""
    import anndata as ad
    a = ad.AnnData(expression.to_numpy(dtype=np.float32))
    a.var_names = [str(c) for c in expression.columns]
    a.obsm["spatial"] = np.asarray(xy, dtype=float)
    return from_anndata(a, dataset, platform, signatures, **meta)


def convert(h5ad_path: str, out_path: str, dataset: str, platform: str, **meta) -> None:
    """Command-line helper: an AnnData file already prepared by the user -> .jinai."""
    import anndata as ad
    write(out_path, from_anndata(ad.read_h5ad(h5ad_path), dataset, platform, **meta))


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Convert a prepared AnnData (.h5ad) file to .jinai")
    ap.add_argument("h5ad"); ap.add_argument("out")
    ap.add_argument("--dataset", required=True); ap.add_argument("--platform", required=True)
    ap.add_argument("--tissue", default="")
    a = ap.parse_args()
    convert(a.h5ad, a.out, a.dataset, a.platform, tissue=a.tissue)
