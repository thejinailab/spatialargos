# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
from __future__ import annotations
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
"""Spatial signature aggregation: k set from position spacing, mean over the k nearest positions."""


TARGET_SMOOTH_RADIUS_UM = 100.0


TARGET_NICHE_GAP_UM_FACTOR = 1.5


MIN_K = 4


MAX_K = 80


GRID_CV_THRESHOLD = 0.15   # below this, positions are grid-like


def estimate_position_spacing(coords: np.ndarray, sample_size: int = 5000
                              ) -> Tuple[float, float]:
    """Return (median NN distance, coefficient of variation of NN distance)."""
    n = coords.shape[0]
    if n <= 2:
        return 1.0, 0.0
    sample_size = min(sample_size, n)
    idx = np.random.default_rng(42).choice(n, sample_size, replace=False)
    tree = cKDTree(coords)
    d, _ = tree.query(coords[idx], k=2)
    nn = d[:, 1]
    median = float(np.median(nn))
    cv = float(nn.std() / (nn.mean() + 1e-12))
    return median, cv


def adaptive_parameters(coords: np.ndarray,
                        target_smooth_radius_um: float,
                        target_gap_factor: float) -> Dict[str, float]:
    spacing, cv = estimate_position_spacing(coords)
    k_raw = (target_smooth_radius_um / spacing) ** 2
    smooth_k = int(np.clip(round(k_raw), MIN_K, MAX_K))
    return {
        "median_position_spacing_um": float(spacing),
        "nn_distance_cv": float(cv),
        "is_grid_like": bool(cv < GRID_CV_THRESHOLD),
        "target_smooth_radius_um": float(target_smooth_radius_um),
        "smooth_k": int(smooth_k),
        "niche_gap_um": float(target_smooth_radius_um * target_gap_factor),
        "effective_smooth_radius_um": float(spacing * np.sqrt(smooth_k)),
    }


def spatial_smooth(coords: np.ndarray, sig_df: pd.DataFrame, k: int) -> pd.DataFrame:
    tree = cKDTree(coords)
    _, nn = tree.query(coords, k=min(k + 1, len(coords)))
    return pd.DataFrame({c: sig_df[c].values[nn].mean(axis=1)
                         for c in sig_df.columns}, index=sig_df.index)
