# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
"""Organoid fidelity to a matched tissue at the level of cells, niches and tissue architecture (Fig. 2).

Every score is 1 minus the Jensen-Shannon divergence (base 2), from 0 to 1.

cell          each position is assigned the lineage with the highest mean log1p marker expression, if the
              markers of that lineage sum to at least two counts; the score compares the numbers of
              positions per lineage in the organoid and in the tissue.
niche         positions with the same assignment are joined within 1.5 x max(100 um, spacing); a niche
              holds at least 0.25% of the positions of its sample (at least 10). Each niche type is
              described by the mean lineage profile of its niches. The score is the mean over the niche
              types found in either sample; a type found in one sample only scores 0.
architecture  SpatialARGOS niches and compartments are collapsed to structures. Each structure is
              described by the occupancy of the other structures in a ring around its units. The score
              is the mean over the structures found in either sample; one found in one sample only
              scores 0.

A .jinai file used here carries, in scores.parquet, the columns sum_<lineage> and mean_<lineage> (sum and
mean of the log1p marker expression of each lineage), written by io.from_anndata(..., fidelity=True).
"""
import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from . import aggregate, architecture as arch, niches as nm

MIN_SUM = 2 * np.log(2.0)


def marker_scores(adata, signatures):
    """Sum and mean of log1p marker expression per lineage (the columns stored in scores.parquet)."""
    import pandas as pd
    X = adata.X
    X = X.tocsc().astype(np.float32) if sparse.issparse(X) else sparse.csc_matrix(np.asarray(X, dtype=np.float32))
    X.data = np.log1p(X.data)
    names = [str(g) for g in adata.var_names]
    exact = {g: i for i, g in enumerate(names)}
    upper = {}
    for i, g in enumerate(names):
        upper.setdefault(g.upper(), i)
    find = lambda g: exact[g] if g in exact else upper.get(g.upper())
    out = {}
    for t in sorted(signatures):
        cols = [i for i in (find(g) for g in signatures[t]) if i is not None]
        if cols:
            s = np.asarray(X[:, cols].sum(axis=1)).ravel()
            out['sum_' + t] = s
            out['mean_' + t] = s / np.float32(len(cols))
    return pd.DataFrame(out)


def measured(ds):
    return sorted(c[4:] for c in ds.scores.columns if c.startswith('sum_'))


def spacing(xy):
    i = np.random.default_rng(42).choice(len(xy), min(5000, len(xy)), replace=False)
    return float(np.median(cKDTree(xy).query(xy[i], k=2)[0][:, 1]))


def jsd2(p, q):
    p, q = np.asarray(p, float) + 1e-12, np.asarray(q, float) + 1e-12
    p, q = p / p.sum(), q / q.sum()
    m = 0.5 * (p + q)
    return (0.5 * float(np.sum(p * np.log(p / m))) + 0.5 * float(np.sum(q * np.log(q / m)))) / np.log(2.0)


def _components(xy, idx, gap):
    if len(idx) == 0:
        return []
    pairs = cKDTree(xy[idx]).query_pairs(r=gap, output_type='ndarray')
    g = sparse.coo_matrix((np.ones(len(pairs), np.int8), (pairs[:, 0], pairs[:, 1])), shape=(len(idx), len(idx)))
    _, lab = connected_components(g, directed=False)
    order = np.argsort(lab, kind='stable')
    cuts = np.flatnonzero(np.diff(lab[order])) + 1
    return [idx[c] for c in np.split(order, cuts)]


def _label_niches(xy, mask, compartment, gap, minpos, r_max=300.0):
    idx = np.flatnonzero(mask)
    if len(idx) < minpos:
        return []
    vals = mask.astype(np.float32)
    out = []
    for comp in _components(xy, idx, gap):
        if len(comp) < minpos:
            continue
        if compartment or nm._radius_of(xy, comp) <= r_max:
            out.append(comp)
        else:
            out += [np.asarray(m) for m in nm.split_focal_component(xy, comp, vals, r_max, minpos) if len(m) >= minpos]
    return out


def cell_and_niche_tables(ds, types, compartments):
    """Positions per lineage, and the mean lineage profile of each niche type, for the lineages in types."""
    xy = ds.xy
    S = ds.scores[['sum_' + t for t in types]].to_numpy(np.float32)
    M = ds.scores[['mean_' + t for t in types]].to_numpy(np.float32)
    minpos = max(10, int(round(0.0025 * len(xy))))
    gap = 1.5 * max(100.0, spacing(xy))
    lab = M.argmax(axis=1)
    ok = S[np.arange(len(lab)), lab] >= MIN_SUM
    cells = np.bincount(lab[ok], minlength=len(types)).tolist()
    tot = M.sum(axis=1, keepdims=True)
    prof = M / np.where(tot > 0, tot, 1.0)
    res = {}
    for j, t in enumerate(types):
        parts = _label_niches(xy, (lab == j) & ok, t in compartments, gap, minpos)
        if parts:
            res[t] = np.mean([prof[p].mean(axis=0) for p in parts], axis=0)
    return cells, res


def _ring_occupancy(xy, units, structs, bin_um, ring_um):
    T = {t: i for i, t in enumerate(structs)}
    cover = np.zeros((len(xy), len(structs)), np.float32)
    for s, idx in units:
        cover[idx, T[s]] = 1.0
    bx, by, flat, shape = arch.grid(xy, bin_um)
    nb = shape[0] * shape[1]
    cnt = np.bincount(flat, minlength=nb).astype(np.float32)
    occ = np.zeros((nb, len(structs)), np.float32)
    for j in range(len(structs)):
        occ[:, j] = np.bincount(flat, weights=cover[:, j], minlength=nb)
    tis = cnt > 0
    occ[tis] /= cnt[tis, None]
    occ3 = occ.reshape(shape[0], shape[1], len(structs))
    tis2 = tis.reshape(shape)
    rbn = max(1, int(np.ceil(ring_um / bin_um)))
    st = arch.disk(rbn)
    acc = {}
    for s, idx in units:
        ux, uy = bx[idx], by[idx]
        lx, hx = max(0, ux.min() - rbn - 1), min(shape[0], ux.max() + rbn + 2)
        ly, hy = max(0, uy.min() - rbn - 1), min(shape[1], uy.max() + rbn + 2)
        m = np.zeros((hx - lx, hy - ly), bool)
        m[ux - lx, uy - ly] = True
        ring = ndimage.binary_dilation(m, structure=st) & ~m & tis2[lx:hx, ly:hy]
        if ring.sum():
            acc.setdefault(s, []).append(occ3[lx:hx, ly:hy][ring].mean(axis=0))
    return {s: np.mean(v, axis=0) for s, v in acc.items()}


def structure_units(ds, types, compartments, structures, tau=1.0):
    """SpatialARGOS niches and compartments of the lineages in types at the threshold tau (s.d.), as
    (structure, member positions), with the position spacing."""
    xy = ds.xy
    pr = aggregate.adaptive_parameters(xy, 100.0, aggregate.TARGET_NICHE_GAP_UM_FACTOR)
    sp = pr['median_position_spacing_um']
    gap = aggregate.TARGET_NICHE_GAP_UM_FACTOR * max(100.0, sp)
    sm = aggregate.spatial_smooth(xy, ds.signals, k=pr['smooth_k'])
    units = []
    for s in types:
        if s not in structures or s not in sm.columns:
            continue
        parts = (nm.detect_compartments(xy, sm, s, tau, 10, gap) if s in compartments
                 else nm.detect_focal_niches(xy, sm, s, tau, 10, gap, 300.0))
        units += [(structures[s], np.asarray(q['member_indices'])) for q in parts]
    return units, sp


def coverage(ds, units):
    """Fraction of the positions of a sample that lie inside at least one niche or compartment."""
    inside = np.zeros(len(ds.xy), bool)
    for _, idx in units:
        inside[idx] = True
    return float(inside.mean())


def structure_occupancy(ds, types, compartments, structures, tau=1.0):
    """Ring occupancy of every structure, from the SpatialARGOS niches and compartments of the lineages in types."""
    units, sp = structure_units(ds, types, compartments, structures, tau)
    return _occupancy_of(ds.xy, units, sp, types, structures)


def _occupancy_of(xy, units, sp, types, structures):
    structs = sorted({structures[t] for t in types if t in structures})
    occ = _ring_occupancy(xy, units, structs, max(20.0, sp), max(100.0, 1.5 * sp)) if units and len(structs) >= 3 else {}
    return structs, occ


def _structure_scores(structs, oo, ot):
    out = {}
    for s in structs:
        m = np.array([t != s for t in structs])
        p = s in oo and oo[s][m].sum() > 0
        q = s in ot and ot[s][m].sum() > 0
        if p or q:
            out[s] = 1 - jsd2(oo[s][m], ot[s][m]) if p and q else 0.0
    return out


def architecture_at_tau(organoid, tissue, compartments, structures, tau):
    """Tissue architecture fidelity at the threshold tau (s.d.), with the number of niches and compartments and the
    fraction of positions inside them in each sample. The fidelity is nan when either sample forms no niche."""
    types = sorted(set(measured(organoid)) & set(measured(tissue)))
    uo, so = structure_units(organoid, types, compartments, structures, tau)
    ut, st = structure_units(tissue, types, compartments, structures, tau)
    structs, oo = _occupancy_of(organoid.xy, uo, so, types, structures)
    _, ot = _occupancy_of(tissue.xy, ut, st, types, structures)
    per = _structure_scores(structs, oo, ot) if uo and ut else {}
    return dict(tau=float(tau), architecture=float(np.mean(list(per.values()))) if per else float('nan'),
                organoid_niches=len(uo), tissue_niches=len(ut),
                organoid_coverage=coverage(organoid, uo), tissue_coverage=coverage(tissue, ut),
                per_structure={k: float(v) for k, v in per.items()})


def fidelity(organoid, tissue, compartments, structures):
    """Fidelity of an organoid to a tissue (two io.Dataset objects) at the three levels, with the per-niche-type and
    per-structure values that the within-comparison tests use."""
    mo, mt = set(measured(organoid)), set(measured(tissue))
    types = sorted(mo & mt)
    co, no = cell_and_niche_tables(organoid, types, compartments)
    ct, nt = cell_and_niche_tables(tissue, types, compartments)
    cell = 1 - jsd2(co, ct) if sum(co) and sum(ct) else float('nan')
    per_niche = {t: (1 - jsd2(no[t], nt[t]) if t in no and t in nt else 0.0) for t in types if t in no or t in nt}
    structs, oo = structure_occupancy(organoid, types, compartments, structures)
    _, ot = structure_occupancy(tissue, types, compartments, structures)
    per_struct = _structure_scores(structs, oo, ot)
    mean = lambda d: float(np.mean(list(d.values()))) if d else float('nan')
    return dict(lineages=len(types), cell=float(cell), niche=mean(per_niche), architecture=mean(per_struct),
                per_niche_type={k: float(v) for k, v in per_niche.items()},
                per_structure={k: float(v) for k, v in per_struct.items()})
