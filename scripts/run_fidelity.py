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
4. With --tau_sweep, tissue architecture fidelity, niches and coverage at each threshold tau, and the
   glioblastoma against the healthy comparisons at each tau (one-sided Welch's t-test and one-sided exact
   rank-sum test) (Supplementary Table 7 and Extended Data Fig. 10). Fidelity at the level of cells and
   niches does not depend on tau.
"""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from spatialargos import io
from spatialargos.fidelity import architecture_at_tau, fidelity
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


def tau_sweep(read, taus, out):
    """Tissue architecture fidelity of every comparison at each tau, and disease against healthy at each tau.
    A comparison in which either sample forms no niche is left out of the tests at that tau."""
    rows, tests = [], []
    for tau in taus:
        for name, org, tis, key, group in PAIRS:
            cfg = FIDELITY[key]
            r = architecture_at_tau(read(org), read(tis), cfg['compartments'], cfg['structures'], tau)
            r.pop('per_structure')
            rows.append(dict(comparison=name, group=group, **r))
        v = {g: np.array([r['architecture'] for r in rows if r['tau'] == tau and r['group'] == g and np.isfinite(r['architecture'])])
             for g in ('disease', 'healthy')}
        ok = min(len(v['disease']), len(v['healthy'])) >= 2
        tests.append(dict(tau=tau, n_disease=len(v['disease']), n_healthy=len(v['healthy']),
                          mean_disease=float(v['disease'].mean()) if len(v['disease']) else float('nan'),
                          mean_healthy=float(v['healthy'].mean()) if len(v['healthy']) else float('nan'),
                          P_welch=float(stats.ttest_ind(v['disease'], v['healthy'], equal_var=False,
                                                        alternative='greater').pvalue) if ok else float('nan'),
                          P_rank_sum=rank_sum_exact(np.concatenate([v['disease'], v['healthy']]),
                                                    len(v['disease'])) if ok else float('nan')))
        print(json.dumps({k: (round(x, 4) if isinstance(x, float) else x) for k, x in tests[-1].items()}), flush=True)
    pd.DataFrame(rows).to_csv(out / 'fidelity_by_tau.csv', index=False)
    pd.DataFrame(tests).to_csv(out / 'disease_vs_healthy_by_tau.csv', index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('data')
    ap.add_argument('--out', default='results/fidelity')
    ap.add_argument('--tau_sweep', type=float, nargs='*', default=None, metavar='TAU',
                    help='also score tissue architecture at these thresholds (s.d.); without values: 0.5 0.75 1 1.25 1.5')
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
    if a.tau_sweep is not None:
        tau_sweep(read, a.tau_sweep or [0.5, 0.75, 1.0, 1.25, 1.5], out)


if __name__ == '__main__':
    main()
