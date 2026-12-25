# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
from __future__ import annotations
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
"""Lineage signals s_ij from an expression matrix (for users' own data)."""


def _find_gene(adata: ad.AnnData, gene: str) -> Optional[str]:
    if gene in adata.var_names:
        return gene
    up = gene.upper()
    for g in adata.var_names:
        if str(g).upper() == up:
            return g
    return None


def _expression(adata: ad.AnnData, gene: str) -> Optional[np.ndarray]:
    g = _find_gene(adata, gene)
    if g is None:
        return None
    idx = adata.var_names.get_loc(g)
    col = adata.X[:, idx]
    if sparse.issparse(col):
        col = col.toarray().ravel()
    return np.asarray(col, dtype=np.float32).ravel()


def compute_signature_scores(adata: ad.AnnData,
                             signatures: Dict[str, List[str]]
                             ) -> Tuple[pd.DataFrame, Dict[str, List[str]]]:
    n = adata.n_obs
    scores, genes_found = {}, {}
    for sig_name, gene_list in signatures.items():
        cols, found = [], []
        for g in gene_list:
            v = _expression(adata, g)
            if v is None:
                continue
            cols.append(np.log1p(v)); found.append(g)
        if not cols:
            scores[sig_name] = np.zeros(n, dtype=np.float32)
            genes_found[sig_name] = []
            continue
        s = np.stack(cols, axis=1).sum(axis=1)
        mu, sd = float(s.mean()), float(s.std())
        s = (s - mu) / sd if sd > 0 else np.zeros_like(s)
        scores[sig_name] = s.astype(np.float32)
        genes_found[sig_name] = found
    return pd.DataFrame(scores, index=adata.obs_names), genes_found
