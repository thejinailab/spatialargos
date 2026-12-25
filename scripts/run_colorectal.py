#!/usr/bin/env python3
# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""Colorectal cancer, five platforms: focal niches, niche recovery and tissue architecture recovery (Fig. 1).

    python scripts/run_colorectal.py data/crc_*.jinai --out results/colorectal

Optional --max_pos N --seed S reproduces the 100,000-position subsample used in the benchmark.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from spatialargos import io, aggregate, niches, concordance as cc
from spatialargos.signatures import FOCAL_SIGNATURES

FOCAL = sorted(FOCAL_SIGNATURES)


def subsample(ds, max_pos, seed):
    if not max_pos or len(ds) <= max_pos:
        return ds.xy, ds.signals
    idx = np.sort(np.random.default_rng(seed).choice(len(ds), max_pos, replace=False))
    return ds.xy[idx], ds.signals.iloc[idx].reset_index(drop=True)


def focal_niches(xy, smooth, params, a, tag):
    out = []
    for sig in FOCAL:
        for n in niches.detect_focal_niches(xy, smooth, sig, a.tau, a.min_positions,
                                            params['niche_gap_um'], a.r_max):
            out.append({'signature': sig, 'signature_mixture': smooth.iloc[n['member_indices']].mean(axis=0).to_dict(),
                        'n_positions': n['n_positions'], 'radius_um': n['radius_um'], 'platform': tag})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--tau', type=float, default=1.0)
    ap.add_argument('--gap_factor', type=float, default=aggregate.TARGET_NICHE_GAP_UM_FACTOR)
    ap.add_argument('--r_max', type=float, default=niches.DEFAULT_FOCAL_MAX_RADIUS_UM)
    ap.add_argument('--min_positions', type=int, default=20)
    ap.add_argument('--max_pos', type=int, default=0)
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res, info = {}, {}
    for f in a.files:
        ds = io.read(f)
        xy, sig = subsample(ds, a.max_pos, a.seed)
        params = aggregate.adaptive_parameters(xy, aggregate.TARGET_SMOOTH_RADIUS_UM, a.gap_factor)
        smooth = aggregate.spatial_smooth(xy, sig, k=params['smooth_k'])
        res[ds.platform] = focal_niches(xy, smooth, params, a, ds.platform)
        info[ds.platform] = {'positions': int(len(xy)), 'k': int(params['smooth_k']), 'focal_niches': len(res[ds.platform])}
        print(ds.platform, info[ds.platform], flush=True)
    pairs, full = cc.concordance(res, drop_self=False)
    _, ctx = cc.concordance(res, drop_self=True)
    pairs.to_csv(out / 'pairs.csv', index=False)
    summary = {'platforms': info,
               'niche_recovery': [round(full['top1_identity'] * full['top1_n']), full['top1_n']],
               'tissue_architecture_recovery': [round(full['group_top1_identity'] * full['group_top1_n']), full['group_top1_n']],
               'niche_recovery_defining_signature_removed': [round(ctx['top1_identity'] * ctx['top1_n']), ctx['top1_n']],
               'median_concordance': full['median'], 'niche_types_on_2plus_platforms': full['n_signatures_on_2plus'],
               'mean_mixtures': full['mean_mixtures']}
    (out / 'summary.json').write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k != 'mean_mixtures'}, indent=1))


if __name__ == '__main__':
    main()
