# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
# Architecture-level profiles for SpatialARGOS units (focal niches and compartments).
# Architecture of a unit type s = how its units are placed relative to every other unit type:
# for each unit, the occupancy of each type t in a ring around the unit (outside its own footprint),
# as log2 enrichment over the tissue-wide occupancy of t; averaged over the units of s.
# Two samples are compared on the entries (s, t) that both carry.
# Outputs are aggregates only.
import numpy as np
from scipy import ndimage
from scipy.stats import spearmanr

EPS = 1e-3


def grid(xy, bin_um):
    x0, y0 = xy.min(axis=0)
    bx = np.floor((xy[:, 0] - x0) / bin_um).astype(int)
    by = np.floor((xy[:, 1] - y0) / bin_um).astype(int)
    shape = (bx.max() + 1, by.max() + 1)
    flat = bx * shape[1] + by
    return bx, by, flat, shape


def disk(r):
    r = int(max(1, round(r)))
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return (x * x + y * y) <= r * r


def profiles(xy, units, types, bin_um, ring_um):
    """units: list of (type, member_index_array). Returns {s: {t: E}} and per-unit count."""
    n = len(xy)
    T = {t: i for i, t in enumerate(types)}
    cover = np.zeros((n, len(types)), dtype=np.float32)
    for s, idx in units:
        cover[idx, T[s]] = 1.0
    bx, by, flat, shape = grid(xy, bin_um)
    nb = shape[0] * shape[1]
    cnt = np.bincount(flat, minlength=nb).astype(np.float32)
    occ = np.zeros((nb, len(types)), dtype=np.float32)
    for j in range(len(types)):
        occ[:, j] = np.bincount(flat, weights=cover[:, j], minlength=nb)
    tissue = cnt > 0
    occ[tissue] /= cnt[tissue, None]
    base = occ[tissue].mean(axis=0)
    occ3 = occ.reshape(shape[0], shape[1], len(types))
    tissue2 = tissue.reshape(shape)
    rb = max(1, int(np.ceil(ring_um / bin_um)))
    st = disk(rb)
    acc = {}
    for s, idx in units:
        ux, uy = bx[idx], by[idx]
        lo_x, hi_x = max(0, ux.min() - rb - 1), min(shape[0], ux.max() + rb + 2)
        lo_y, hi_y = max(0, uy.min() - rb - 1), min(shape[1], uy.max() + rb + 2)
        m = np.zeros((hi_x - lo_x, hi_y - lo_y), dtype=bool)
        m[ux - lo_x, uy - lo_y] = True
        ring = ndimage.binary_dilation(m, structure=st) & ~m & tissue2[lo_x:hi_x, lo_y:hi_y]
        if ring.sum() == 0:
            continue
        r = occ3[lo_x:hi_x, lo_y:hi_y][ring].mean(axis=0)
        e = np.log2((r + EPS) / (base + EPS))
        acc.setdefault(s, []).append(e)
    out = {}
    for s, es in acc.items():
        m = np.mean(es, axis=0)
        out[s] = {t: float(m[T[t]]) for t in types if base[T[t]] > 0}
    return out, {s: len(v) for s, v in acc.items()}


def shared_entries(pa, pb, rows=None):
    rs = sorted(set(pa) & set(pb)) if rows is None else [r for r in rows if r in pa and r in pb]
    va, vb = [], []
    for s in rs:
        cols = sorted(set(pa[s]) & set(pb[s]))
        for t in cols:
            va.append(pa[s][t]); vb.append(pb[s][t])
    return np.array(va), np.array(vb), rs


def concordance(pa, pb, rows=None):
    va, vb, rs = shared_entries(pa, pb, rows)
    if len(va) < 6 or np.std(va) == 0 or np.std(vb) == 0:
        return float('nan'), len(va)
    return float(spearmanr(va, vb).correlation), len(va)


def recovery(pa, pb, rows):
    """For each type s with a profile in A and B: is B's most similar row (Spearman over shared
    columns, excluding columns s and t) the same type? Returns hits, n."""
    hit = n = 0
    ra = [r for r in rows if r in pa]
    rbs = [r for r in rows if r in pb]
    for s in ra:
        if s not in pb:
            continue
        best, bv = None, -2.0
        for t in rbs:
            cols = sorted((set(pa[s]) & set(pb[t])) - {s, t})
            if len(cols) < 6:
                continue
            x = np.array([pa[s][c] for c in cols]); y = np.array([pb[t][c] for c in cols])
            if np.std(x) == 0 or np.std(y) == 0:
                continue
            c = spearmanr(x, y).correlation
            if c > bv:
                bv, best = c, t
        if best is None:
            continue
        n += 1
        hit += int(best == s)
    return hit, n


def permute_labels(units, rng):
    labs = [s for s, _ in units]
    rng.shuffle(labs)
    return [(l, idx) for l, (_, idx) in zip(labs, units)]
