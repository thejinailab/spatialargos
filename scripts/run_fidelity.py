#!/usr/bin/env python3
# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""Organoid fidelity to matched tissue at the level of cells, niches and tissue architecture
(Fig. 2b,g,h and Supplementary Table 7).

    python scripts/run_fidelity.py data/fidelity --out results/fidelity

data/fidelity holds one .jinai per organoid and per reference section (see PAIRS).

1. Fidelity of each organoid to its matched tissue at the three levels (Fig. 2b,g).
2. Within each comparison, tissue architecture against niches (one-sided exact Mann-Whitney test over
   structures and niche types) and against cells (one-sided one-sample t-test of the per-structure
   values against the cell-level value) (Fig. 2b).
3. Glioblastoma comparisons against healthy comparisons at each level (one-sided exact rank-sum test
   over all assignments of the comparisons) (Fig. 2h).
"""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from spatialargos import io
from spatialargos.fidelity import fidelity
from spatialargos.signatures import FIDELITY

# comparison, organoid, tissue, signature set, group
PAIRS = [('PRO organoid vs GBM tissue', 'egbo_PROorganoid', 'visium_gbm_cytassist', 'gbm', 'disease'),
         ('MES organoid vs GBM tissue', 'egbo_MESorganoid', 'visium_gbm_cytassist', 'gbm', 'disease'),
         ('Brain-slice co-culture vs GBM tissue', 'gse324268_GBM1_organoid', 'visium_gbm_cytassist', 'gbm', 'disease'),
         ('Brain organoid vs normal brain', 'egbo_WTorganoid', 'dlpfc_151673', 'brain', 'healthy'),
         ('Kidney organoid vs normal kidney', 'kidney_organoid', 'x10_kidney_normal', 'kidney', 'healthy'),
         ('Heart organoid vs normal heart', 'heart_organoid', 'visium_heart', 'heart', 'healthy'),
         ('Lung organoid vs normal lung', 'lung_organoid', 'x10_lung_healthy', 'lung', 'healthy')]


def rank_sum_exact(values, first):
    """One-sided exact rank-sum test (midranks): the first values are higher than the others."""
    rk = stats.rankdata(values)
    obs = rk[:first].sum()
    al = [rk[list(c)].sum() for c in combinations(range(len(values)), first)]
    return float(np.mean([x >= obs - 1e-9 for x in al]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('data')
    ap.add_argument('--out', default='results/fidelity')
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cache, rows, detail = {}, [], {}
    read = lambda n: cache.setdefault(n, io.read(str(Path(a.data) / (n + '.jinai'))))
    for name, org, tis, key, group in PAIRS:
        cfg = FIDELITY[key]
        r = fidelity(read(org), read(tis), cfg['compartments'], cfg['structures'])
        n, s = list(r['per_niche_type'].values()), list(r['per_structure'].values())
        rows.append(dict(comparison=name, group=group, organoid=org, tissue=tis, lineages=r['lineages'],
                         cell=r['cell'], niche=r['niche'], architecture=r['architecture'],
                         niche_types=len(n), structures=len(s),
                         P_architecture_vs_niche=float(stats.mannwhitneyu(s, n, alternative='greater', method='exact').pvalue),
                         P_architecture_vs_cell=float(stats.ttest_1samp(s, r['cell'], alternative='greater').pvalue)))
        detail[name] = dict(per_niche_type=r['per_niche_type'], per_structure=r['per_structure'])
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()}), flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(out / 'fidelity.csv', index=False)
    (out / 'fidelity_per_type.json').write_text(json.dumps(detail, indent=1))
    T = pd.concat([T[T.group == 'disease'], T[T.group == 'healthy']])
    nd = int((T.group == 'disease').sum())
    dh = {lv: rank_sum_exact(T[lv].to_numpy(), nd) for lv in ('cell', 'niche', 'architecture')}
    (out / 'disease_vs_healthy.json').write_text(json.dumps(dh, indent=1))
    print('disease vs healthy', {k: round(v, 4) for k, v in dh.items()})


if __name__ == '__main__':
    main()
