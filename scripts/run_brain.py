#!/usr/bin/env python3
# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""Brain tissue and organoids across platforms (Extended Data Fig. 7, Supplementary Table 7).

    python scripts/run_brain.py data/brain/*.jinai --out results/brain

Each .jinai manifest carries a group: Normal, AD, GBM (engineered GBM organoids), Dev (developmental
organoids), GBM_PDO (patient-derived GBM organoid), GBM_tissue (GBM sections) or Normal_Xenium (the
normal section used only as a reference for the GBM comparison).

1. Niche recovery of organoids and AD brain against normal brain, cross-platform pairs (Extended Data Fig. 7b).
2. Tissue architecture similarity to normal brain, with the label-permutation null (Extended Data Fig. 7e).
3. GBM organoids against GBM tissue and against normal brain at the cell, niche and tissue architecture
   levels, with the label-permutation null (earlier analysis, not reported in the manuscript; organoid
   fidelity in Fig. 2 is computed by scripts/run_fidelity.py).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu

from spatialargos import io, aggregate, niches, architecture as arch
from spatialargos.signatures import BRAIN_SIGNATURES, BRAIN_COMPARTMENTS, BRAIN_STRUCTURES

TYPES = sorted(BRAIN_SIGNATURES)


def units_of(ds, a):
    xy, raw = ds.xy, ds.signals
    params = aggregate.adaptive_parameters(xy, 100.0, aggregate.TARGET_NICHE_GAP_UM_FACTOR)
    sp = params['median_position_spacing_um']
    gap = aggregate.TARGET_NICHE_GAP_UM_FACTOR * max(100.0, sp)
    sm = aggregate.spatial_smooth(xy, raw, k=params['smooth_k'])
    types = [t for t in TYPES if ds.manifest['markers_measured'].get(t)]
    units = []
    for s in types:
        if s in BRAIN_COMPARTMENTS:
            parts = niches.detect_compartments(xy, sm, s, a.tau, a.min_positions, gap)
        else:
            parts = niches.detect_focal_niches(xy, sm, s, a.tau, a.min_positions, gap, a.r_max)
        units += [(s, np.asarray(p['member_indices'])) for p in parts]
    return {'xy': xy, 'raw': raw, 'sm': sm, 'types': types, 'units': units, 'spacing': sp}


# ----- 1. niche recovery ---------------------------------------------------------------------------
def jsd(p, q):
    p, q = np.asarray(p) + 1e-12, np.asarray(q) + 1e-12
    p, q = p / p.sum(), q / q.sum()
    m = 0.5 * (p + q)
    return 0.5 * float(np.sum(p * np.log(p / m))) + 0.5 * float(np.sum(q * np.log(q / m)))


def composition_table(sm, us):
    acc = {}
    for s, idx in us:
        v = sm.iloc[idx].mean(axis=0).clip(lower=0)
        acc.setdefault(s, []).append(np.array([float(v.get(t, 0.0)) for t in TYPES]))
    out = {}
    for s, vs in acc.items():
        m = np.mean(vs, axis=0)
        out[s] = m / m.sum() if m.sum() > 0 else m
    return out


def random_tables(U, seeds):
    tree = cKDTree(U['xy'])
    out = {}
    for sd in seeds:
        rng = np.random.default_rng(1000 + sd)
        ru = []
        for s, idx in U['units']:
            _, m = tree.query(U['xy'][rng.integers(len(U['xy']))], k=min(len(idx), len(U['xy'])))
            ru.append((s, np.atleast_1d(m)))
        out[sd] = composition_table(U['sm'], ru)
    return out


def identity(ta, tb):
    ex = nex = fam = nfam = 0
    for s, va in ta.items():
        if not tb:
            continue
        c = {t: 1 - jsd(va, vb) for t, vb in tb.items()}
        best = max(c, key=c.get)
        if s in tb:
            nex += 1
            ex += int(best == s)
        if any(BRAIN_STRUCTURES[t] == BRAIN_STRUCTURES[s] for t in tb):
            nfam += 1
            fam += int(BRAIN_STRUCTURES[best] == BRAIN_STRUCTURES[s])
    return ex, nex, fam, nfam


# ----- 3. cell and niche profiles ------------------------------------------------------------------
def cell_profile(xy, lab, types, k=6):
    _, nn = cKDTree(xy).query(xy, k=k + 1)
    nn = nn[:, 1:]
    T = {t: i for i, t in enumerate(types)}
    li = np.array([T[l] for l in lab])
    C = np.zeros((len(types), len(types)))
    np.add.at(C, (np.repeat(li, k), li[nn].ravel()), 1)
    f = np.bincount(li, minlength=len(types)) / len(li)
    tot = C.sum()
    return {s: {t: float(np.log2((C[i, j] / tot + 1e-4) / (f[i] * f[j] + 1e-4))) for j, t in enumerate(types) if f[j] > 0}
            for i, s in enumerate(types) if f[i] > 0}


def niche_profile(units, sm, types):
    acc = {}
    for s, idx in units:
        acc.setdefault(s, []).append(sm.iloc[idx][types].mean(axis=0).clip(lower=0).to_numpy())
    out = {}
    for s, vs in acc.items():
        m = np.mean(vs, axis=0)
        m = m / m.sum() if m.sum() > 0 else m
        out[s] = {t: float(m[j]) for j, t in enumerate(types)}
    return out


def similarity(prof, perms, refs):
    v, pv = [], []
    for r in refs:
        if not r or not prof:
            continue
        c, _ = arch.concordance(prof, r)
        if not np.isnan(c):
            v.append(c)
        for q in perms:
            c, _ = arch.concordance(q, r)
            if not np.isnan(c):
                pv.append(c)
    return v, pv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--tau', type=float, default=1.0)
    ap.add_argument('--r_max', type=float, default=300.0)
    ap.add_argument('--min_positions', type=int, default=10)
    ap.add_argument('--ring_um', type=float, default=100.0)
    ap.add_argument('--random_seeds', type=int, default=3)
    ap.add_argument('--nperm_brain', type=int, default=20)
    ap.add_argument('--nperm_gbm', type=int, default=100)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    S = {}
    for f in a.files:
        ds = io.read(f)
        U = units_of(ds, a)
        U.update(name=ds.name, group=ds.manifest['group'], platform=ds.platform)
        S[ds.name] = U
        print(ds.name, U['group'], U['platform'], 'units', len(U['units']), flush=True)
    result = {}

    # 1. niche recovery against normal brain
    seeds = list(range(a.random_seeds))
    core = [n for n in S if S[n]['group'] in ('Normal', 'AD', 'GBM', 'Dev')]
    for n in core:
        S[n]['real'] = composition_table(S[n]['sm'], S[n]['units'])
        S[n]['random'] = random_tables(S[n], seeds)
    rows = []
    for x in core:
        for y in core:
            gx, gy = S[x]['group'], S[y]['group']
            if x == y or gy not in ('Normal', 'AD') or S[x]['platform'] == S[y]['platform']:
                continue
            ex, nex, _, _ = identity(S[x]['real'], S[y]['real'])
            rex = rnex = 0
            for sd in seeds:
                e, ne, _, _ = identity(S[x]['random'][sd], S[y]['real'])
                rex += e
                rnex += ne
            rows.append({'a': x, 'b': y, 'group_a': gx, 'group_b': gy, 'hit': ex, 'n': nex, 'rand_hit': rex, 'rand_n': rnex})
    pr = pd.DataFrame(rows)
    pr.to_csv(out / 'niche_recovery_pairs.csv', index=False)
    rec = {}
    for (gx, gy), g in pr.groupby(['group_a', 'group_b']):
        rec[f'{gx} to {gy}'] = {'niche recovery': [int(g['hit'].sum()), int(g['n'].sum())],
                                'random regions': float(g['rand_hit'].sum() / max(g['rand_n'].sum(), 1))}
    result['niche recovery (cross-platform pairs)'] = rec

    # 2. tissue architecture similarity to normal brain
    for n in core:
        U = S[n]
        bin_um, ring = max(20.0, U['spacing']), max(a.ring_um, 1.5 * U['spacing'])
        U['arch'], _ = arch.profiles(U['xy'], U['units'], TYPES, bin_um, ring)
        rng = np.random.default_rng(909)
        U['arch_perm'] = [arch.profiles(U['xy'], arch.permute_labels(U['units'], rng), TYPES, bin_um, ring)[0]
                          for _ in range(a.nperm_brain)]
    per = {}
    for n in core:
        refs = [S[m]['arch'] for m in core if m != n and S[m]['group'] == 'Normal' and S[m]['platform'] != S[n]['platform']]
        v, pv = similarity(S[n]['arch'], S[n]['arch_perm'], refs)
        if v:
            per[n] = (S[n]['group'], float(np.median(v)), float(np.median(pv)) if pv else float('nan'))
    base = [x[1] for x in per.values() if x[0] == 'Normal']
    sim = {}
    for g in ('Normal', 'AD', 'GBM', 'Dev'):
        m = [x[1] for x in per.values() if x[0] == g]
        if m:
            sim[g] = {'n': len(m), 'median': float(np.median(m)), 'range': [float(min(m)), float(max(m))],
                      'null': float(np.nanmedian([x[2] for x in per.values() if x[0] == g])),
                      'P vs normal': float(mannwhitneyu(m, base).pvalue) if g != 'Normal' and len(m) >= 2 else None}
    result['tissue architecture similarity to normal brain'] = sim

    # 3. GBM organoids against GBM tissue and normal brain, three levels
    gbm_names = [n for n in S if S[n]['group'] in ('GBM', 'GBM_PDO', 'GBM_tissue', 'Normal', 'Normal_Xenium')]
    for n in gbm_names:
        U = S[n]
        types = U['types']
        lab = np.array(types)[np.argmax(U['raw'][types].values, axis=1)]
        bin_um, ring = max(20.0, U['spacing']), max(a.ring_um, 1.5 * U['spacing'])
        rng = np.random.default_rng(909)
        nperm = a.nperm_gbm if U['group'] in ('GBM', 'GBM_PDO') else 0
        U['cell'] = cell_profile(U['xy'], lab, types)
        U['cell_perm'] = [cell_profile(U['xy'], rng.permutation(lab), types) for _ in range(nperm)]
        U['niche'] = niche_profile(U['units'], U['sm'], types) if U['units'] else {}
        U['niche_perm'] = [niche_profile(arch.permute_labels(U['units'], rng), U['sm'], types) for _ in range(nperm)] if U['units'] else []
        if 'arch' not in U or nperm:
            U['arch'], _ = arch.profiles(U['xy'], U['units'], TYPES, bin_um, ring)
            U['arch_perm'] = [arch.profiles(U['xy'], arch.permute_labels(U['units'], rng), TYPES, bin_um, ring)[0]
                              for _ in range(nperm)]
    matched = [n for n in gbm_names if S[n]['group'] == 'GBM_tissue']
    normal = [n for n in gbm_names if S[n]['group'] in ('Normal', 'Normal_Xenium')]
    gbm = {}
    for o in [n for n in gbm_names if S[n]['group'] in ('GBM_PDO', 'GBM')]:
        for lvl in ('cell', 'niche', 'arch'):
            vm, pm = similarity(S[o][lvl], S[o][lvl + '_perm'], [S[m][lvl] for m in matched])
            vn, _ = similarity(S[o][lvl], [], [S[m][lvl] for m in normal])
            k = len(S[o][lvl + '_perm'])
            obs = float(np.median(vm))
            pmed = [np.median(pm[i::k]) for i in range(k)] if pm else []
            gbm.setdefault(o, {})[lvl] = {
                'similarity to GBM tissue': obs,
                'similarity to normal brain': float(np.median(vn)) if vn else float('nan'),
                'null': float(np.median(pm)) if pm else float('nan'),
                'P': (1 + sum(x >= obs for x in pmed)) / (1 + len(pmed)) if pmed else float('nan')}
    result['GBM organoids against GBM tissue'] = gbm
    (out / 'brain.json').write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))


if __name__ == '__main__':
    main()
