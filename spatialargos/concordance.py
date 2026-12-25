# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
from __future__ import annotations
import numpy as np
from scipy.stats import entropy as scipy_entropy
"""Niche-level lineage composition and concordance C = 1 - JSD."""


def _js_divergence(p, q) -> float:
    p = p + 1e-12; q = q + 1e-12
    p = p / p.sum(); q = q / q.sum()
    m = 0.5 * (p + q)
    return float(0.5 * scipy_entropy(p, m) + 0.5 * scipy_entropy(q, m))


# Niche recovery and tissue architecture recovery (colorectal cancer).
from .signatures import LINEAGE_SIGNATURES, FOCAL_SIGNATURES, TISSUE_STRUCTURES
import pandas as pd
ALL = sorted(LINEAGE_SIGNATURES.keys())
FOCAL = sorted(FOCAL_SIGNATURES)


def mean_mix(niches, drop_self):
    idx = {s: i for i, s in enumerate(ALL)}
    tab = {}
    for n in niches:
        v = np.zeros(len(ALL))
        for k, x in n['signature_mixture'].items():
            if k in idx:
                v[idx[k]] = max(float(x), 0.0)
        if drop_self:
            v[idx[n['signature']]] = 0.0
            for s in LINEAGE_SIGNATURES:
                if s != n['signature'] and set(LINEAGE_SIGNATURES[s]) & set(LINEAGE_SIGNATURES[n['signature']]):
                    v[idx[s]] = 0.0
        tab.setdefault((n['platform'], n['signature']), []).append(v)
    out = {}
    for key, vs in tab.items():
        m = np.mean(vs, axis=0)
        out[key] = m / m.sum() if m.sum() > 0 else m
    return out


def concordance(platform_niches, drop_self=False):
    niches = [n for v in platform_niches.values() for n in v]
    mm = mean_mix(niches, drop_self)
    plats = list(platform_niches.keys())
    rows = []
    for s in FOCAL:
        ps = [p for p in plats if (p, s) in mm]
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                jsd = _js_divergence(mm[(ps[i], s)], mm[(ps[j], s)])
                rows.append({'signature': s, 'platform_a': ps[i], 'platform_b': ps[j], 'concordance': 1 - jsd})
    df = pd.DataFrame(rows)
    # specificity: same-signature vs different-signature pairs across platforms, and top-1 identity
    mis, hit, tot = [], 0, 0
    for a in plats:
        for b in plats:
            if a == b:
                continue
            sa = [s for s in FOCAL if (a, s) in mm]
            sb = [s for s in FOCAL if (b, s) in mm]
            for s in sa:
                c = {t: 1 - _js_divergence(mm[(a, s)], mm[(b, t)]) for t in sb}
                if not c:
                    continue
                mis += [v for t, v in c.items() if t != s]
                if s in c:
                    tot += 1
                    hit += int(max(c, key=c.get) == s)
    ghit, gtot = 0, 0
    for a in plats:
        for b in plats:
            if a == b:
                continue
            sa = [s for s in FOCAL if (a, s) in mm]
            sb = [s for s in FOCAL if (b, s) in mm]
            for s in sa:
                if not any(TISSUE_STRUCTURES[t] == TISSUE_STRUCTURES[s] for t in sb):
                    continue
                c = {t: 1 - _js_divergence(mm[(a, s)], mm[(b, t)]) for t in sb}
                gtot += 1
                ghit += int(TISSUE_STRUCTURES[max(c, key=c.get)] == TISSUE_STRUCTURES[s])
    summ = {
        'group_top1_identity': (ghit / gtot) if gtot else float('nan'),
        'group_top1_n': int(gtot),
        'n_pairs': int(len(df)),
        'n_signatures_on_2plus': int(df['signature'].nunique()) if len(df) else 0,
        'median': float(df['concordance'].median()) if len(df) else float('nan'),
        'q1': float(df['concordance'].quantile(.25)) if len(df) else float('nan'),
        'q3': float(df['concordance'].quantile(.75)) if len(df) else float('nan'),
        'mismatched_median': float(np.median(mis)) if mis else float('nan'),
        'top1_identity': (hit / tot) if tot else float('nan'),
        'top1_n': int(tot),
    }
    summ['mean_mixtures'] = {p + '|' + s: [round(float(x), 6) for x in v] for (p, s), v in mm.items()}
    return df, summ
