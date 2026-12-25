# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
from __future__ import annotations
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
"""Focal niches (threshold tau, gap g, radius r_max) and compartments."""


DEFAULT_FOCAL_MAX_RADIUS_UM = 300.0


def _connected_components(coords: np.ndarray, idx: np.ndarray,
                          gap_um: float) -> List[np.ndarray]:
    """Union-find connected components among positions idx, within gap_um."""
    if len(idx) == 0:
        return []
    pts = coords[idx]
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=gap_um, output_type="ndarray")
    parent = np.arange(len(idx))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    roots = np.array([find(i) for i in range(len(idx))])
    return [idx[roots == r] for r in np.unique(roots)]


def _radius_of(coords: np.ndarray, members: np.ndarray) -> float:
    mc = coords[members]
    return float(np.percentile(np.linalg.norm(mc - mc.mean(axis=0), axis=1), 95))


def split_focal_component(coords: np.ndarray, members: np.ndarray,
                          sig_values: np.ndarray, max_radius_um: float,
                          min_positions: int) -> List[np.ndarray]:
    """Greedily split an oversized focal component into bounded sub-niches,
    seeding at signature-density peaks (highest signature value first)."""
    if len(members) == 0:
        return []
    mc = coords[members]
    mv = sig_values[members]
    order = np.argsort(-mv)  # highest signature first
    assigned = np.zeros(len(members), dtype=bool)
    tree = cKDTree(mc)
    sub_niches = []
    for i in order:
        if assigned[i]:
            continue
        nearby = tree.query_ball_point(mc[i], r=max_radius_um)
        nearby = [j for j in nearby if not assigned[j]]
        if len(nearby) < min_positions:
            assigned[i] = True
            continue
        for j in nearby:
            assigned[j] = True
        sub_niches.append(members[nearby])
    return sub_niches


def detect_focal_niches(coords: np.ndarray, sig_smooth: pd.DataFrame,
                        signature: str, z_threshold: float, min_positions: int,
                        gap_um: float, max_radius_um: float) -> List[Dict]:
    vals = sig_smooth[signature].values
    mask = vals >= z_threshold
    if mask.sum() < min_positions:
        return []
    above_idx = np.where(mask)[0]
    components = _connected_components(coords, above_idx, gap_um)
    niches = []
    for comp in components:
        if len(comp) < min_positions:
            continue
        r = _radius_of(coords, comp)
        if r <= max_radius_um:
            members_list = [comp]
        else:
            # Split oversized component into bounded focal sub-niches
            members_list = split_focal_component(
                coords, comp, vals, max_radius_um, min_positions)
        for members in members_list:
            if len(members) < min_positions:
                continue
            mc = coords[members]
            niches.append({
                "signature": signature,
                "niche_class": "focal",
                "n_positions": int(len(members)),
                "centroid_x": float(mc[:, 0].mean()),
                "centroid_y": float(mc[:, 1].mean()),
                "radius_um": _radius_of(coords, members),
                "member_indices": members.tolist(),
            })
    return niches


def detect_compartments(coords: np.ndarray, sig_smooth: pd.DataFrame,
                        signature: str, z_threshold: float,
                        min_positions: int, gap_um: float) -> List[Dict]:
    """Compartmental signatures: keep large connected regions, report as
    compartments with area (no size cap, no splitting)."""
    vals = sig_smooth[signature].values
    mask = vals >= z_threshold
    if mask.sum() < min_positions:
        return []
    above_idx = np.where(mask)[0]
    components = _connected_components(coords, above_idx, gap_um)
    comps = []
    for comp in components:
        if len(comp) < min_positions:
            continue
        mc = coords[comp]
        # Approximate area via bounding box × fill estimate, or convex-hull-free
        # proxy: n_positions × per-position area
        x_range = float(mc[:, 0].max() - mc[:, 0].min())
        y_range = float(mc[:, 1].max() - mc[:, 1].min())
        comps.append({
            "signature": signature,
            "niche_class": "compartment",
            "n_positions": int(len(comp)),
            "centroid_x": float(mc[:, 0].mean()),
            "centroid_y": float(mc[:, 1].mean()),
            "radius_um": _radius_of(coords, comp),
            "bbox_x_um": x_range,
            "bbox_y_um": y_range,
            "member_indices": comp.tolist(),
        })
    return comps
