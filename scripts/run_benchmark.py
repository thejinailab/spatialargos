#!/usr/bin/env python3
# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""Comparison with other methods on 100,000 positions per platform, two seeds (Fig. 1i, Extended Data Fig. 6).

    python scripts/run_benchmark.py data/crc_*.jinai --out results/benchmark

Each .jinai file carries the domain labels of CellCharter, BANKSY and cellular-neighborhood domains
(labels.parquet, one column per method and seed). Per-cell lineage assignment and random regions are
computed from the lineage signals. Every method is scored with the same niche recovery and tissue
architecture recovery, and differences are bootstrapped over the 14 niche types (10,000 replicates).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from spatialargos import io, aggregate, niches, concordance as cc
from spatialargos.signatures import FOCAL_SIGNATURES, LINEAGE_SIGNATURES, TISSUE_STRUCTURES

FOCAL = sorted(FOCAL_SIGNATURES)
ALL = sorted(LINEAGE_SIGNATURES)
DOMAIN_METHODS = ['cellcharter', 'banksy', 'cn']


def niche(sig, smooth, members, tag, n=None, r=float('nan')):
    return {'signature': sig, 'signature_mixture': smooth.iloc[members].mean(axis=0).to_dict(),
            'n_positions': int(n if n is not None else len(members)), 'radius_um': r, 'platform': tag}


def argos(xy, smooth, params, a, tag):
    return [niche(s, smooth, n['member_indices'], tag, n['n_positions'], n['radius_um'])
            for s in FOCAL for n in niches.detect_focal_niches(xy, smooth, s, a.tau, a.min_positions,
                                                               params['niche_gap_um'], a.r_max)]


def random_regions(xy, smooth, real, seed, tag):
    rng, tree, out = np.random.default_rng(seed + 202), cKDTree(xy), []
    for n in real:
        _, m = tree.query(xy[rng.integers(len(xy))], k=int(n['n_positions']))
        out.append(niche(n['signature'], smooth, np.atleast_1d(m), tag))
    return out


def per_cell(xy, raw, smooth, params, a, tag):
    lab = np.array(ALL)[np.argmax(raw[ALL].values, axis=1)]
    ind = pd.DataFrame({s: (lab == s).astype(np.float32) for s in FOCAL})
    return [niche(s, smooth, n['member_indices'], tag, n['n_positions'], n['radius_um'])
            for s in FOCAL for n in niches.detect_focal_niches(xy, ind, s, 1.0, a.min_positions,
                                                               params['niche_gap_um'], a.r_max)]


def from_domains(domains, raw, smooth, tag, min_size):
    out = []
    for d in np.unique(domains):
        m = np.where(domains == d)[0]
        if len(m) < min_size:
            continue
        zf = raw.iloc[m][FOCAL].mean(axis=0)
        if zf.max() > 0:
            out.append(niche(str(zf.idxmax()), smooth, m, tag))
    return out


def outcomes(mm):
    """One row per query: (niche type, niche recovery hit or None, tissue architecture recovery hit or None)."""
    plats = sorted({p for p, _ in mm})
    rows = []
    for pa in plats:
        sa = [s for p, s in mm if p == pa]
        for pb in plats:
            sb = [s for p, s in mm if p == pb]
            if pa == pb or not sb:
                continue
            for s in sa:
                c = {t: 1 - cc._js_divergence(mm[(pa, s)], mm[(pb, t)]) for t in sb}
                best = max(c, key=c.get)
                rows.append((s, int(best == s) if s in sb else None,
                             int(TISSUE_STRUCTURES[best] == TISSUE_STRUCTURES[s])
                             if any(TISSUE_STRUCTURES[t] == TISSUE_STRUCTURES[s] for t in sb) else None))
    return rows


def rate(rows, w, k):
    num = den = 0.0
    for s, *v in rows:
        if v[k] is not None:
            num += w.get(s, 0) * v[k]
            den += w.get(s, 0)
    return num / den if den else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--max_pos', type=int, default=100000)
    ap.add_argument('--seeds', type=int, nargs='+', default=[0, 1])
    ap.add_argument('--tau', type=float, default=1.0)
    ap.add_argument('--r_max', type=float, default=niches.DEFAULT_FOCAL_MAX_RADIUS_UM)
    ap.add_argument('--min_positions', type=int, default=20)
    ap.add_argument('--bootstrap', type=int, default=10000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    data = [io.read(f) for f in a.files]
    methods = ['SpatialARGOS', 'per-cell lineage assignment', 'random regions'] + DOMAIN_METHODS
    rows = {m: [] for m in methods}
    summary = {}
    for seed in a.seeds:
        res = {m: {} for m in methods}
        for ds in data:
            n = len(ds)
            idx = np.arange(n) if n <= a.max_pos else np.sort(np.random.default_rng(seed).choice(n, a.max_pos, replace=False))
            xy, raw = ds.xy[idx], ds.signals.iloc[idx].reset_index(drop=True)
            params = aggregate.adaptive_parameters(xy, aggregate.TARGET_SMOOTH_RADIUS_UM, aggregate.TARGET_NICHE_GAP_UM_FACTOR)
            smooth = aggregate.spatial_smooth(xy, raw, k=params['smooth_k'])
            tag = ds.platform
            res['SpatialARGOS'][tag] = argos(xy, smooth, params, a, tag)
            res['random regions'][tag] = random_regions(xy, smooth, res['SpatialARGOS'][tag], seed, tag)
            res['per-cell lineage assignment'][tag] = per_cell(xy, raw, smooth, params, a, tag)
            for m in DOMAIN_METHODS:
                col = f'{m}_s{seed}'
                if ds.labels is not None and col in ds.labels:
                    d = ds.labels[col].to_numpy()[idx]
                    res[m][tag] = from_domains(d, raw, smooth, tag, a.min_positions)
        for m in methods:
            if not res[m]:
                continue
            _, s = cc.concordance(res[m])
            mm = {tuple(k.split('|')): np.array(v) for k, v in s['mean_mixtures'].items()}
            rows[m] += outcomes(mm)
            summary[f'{m} seed {seed}'] = {'niche types on 2+ platforms': s['n_signatures_on_2plus'],
                                           'platform pairs': s['n_pairs'], 'median concordance': s['median'],
                                           'niche recovery': s['top1_identity'],
                                           'tissue architecture recovery': s['group_top1_identity']}
    rng = np.random.default_rng(11)
    ones = {s: 1 for s in FOCAL}
    boot = {}
    for k, level in ((0, 'niche recovery'), (1, 'tissue architecture recovery')):
        draws = [rng.choice(FOCAL, size=len(FOCAL), replace=True) for _ in range(a.bootstrap)]
        ws = [{s: int((d == s).sum()) for s in FOCAL} for d in draws]
        ref = np.array([rate(rows['SpatialARGOS'], w, k) for w in ws])
        for m in methods[1:]:
            if not rows[m]:
                continue
            dlt = ref - np.array([rate(rows[m], w, k) for w in ws])
            dlt = dlt[~np.isnan(dlt)]
            p = max(2 * min(np.mean(dlt <= 0), np.mean(dlt >= 0)), 1.0 / len(dlt))
            boot[f'{level}: SpatialARGOS minus {m}'] = {
                'difference': rate(rows['SpatialARGOS'], ones, k) - rate(rows[m], ones, k),
                'ci95': [float(np.percentile(dlt, 2.5)), float(np.percentile(dlt, 97.5))], 'P': float(p)}
    result = {'per method and seed': summary, 'bootstrap': boot}
    (out / 'benchmark.json').write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))


if __name__ == '__main__':
    main()
