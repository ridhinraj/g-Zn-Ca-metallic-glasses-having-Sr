"""Partial pair distribution functions and Warren-Cowley chemical short-range
order parameters, from the relaxed 300 K structures."""
import sys; sys.path.insert(0, "/home/claude/work")
import json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
import jncs_data as D

NAME = {1: "Mg", 2: "Zn", 3: "Ca", 4: "Sr"}
RMAX, NBIN = 10.0, 400


def partial_rdf(pos, L, ty, rmax=RMAX, nbin=NBIN):
    """g_ab(r) for every species pair, periodic."""
    N = len(pos); V = float(np.prod(L))
    edges = np.linspace(0, rmax, nbin + 1)
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    tree = cKDTree(pos % L, boxsize=L)
    pairs = tree.query_pairs(rmax, output_type="ndarray")
    d = np.linalg.norm(
        ((pos[pairs[:, 0]] - pos[pairs[:, 1]] + L / 2) % L) - L / 2, axis=1)
    ta, tb = ty[pairs[:, 0]], ty[pairs[:, 1]]
    out = {}
    counts = {t: int((ty == t).sum()) for t in NAME}
    for a in NAME:
        for b in NAME:
            if b < a or counts[a] == 0 or counts[b] == 0:
                continue
            m = ((ta == a) & (tb == b)) | ((ta == b) & (tb == a))
            h, _ = np.histogram(d[m], bins=edges)
            h = h * 2.0                                  # each pair counted once
            norm = counts[a] * counts[b] / V * shell
            if a == b:
                norm = counts[a] * (counts[a] - 1) / V * shell
            out[f"{NAME[a]}-{NAME[b]}"] = h / norm
    return r, out


def warren_cowley(pos, L, ty, cutoff):
    """alpha_ab = 1 - Z_ab/(c_b * Z_a).  Negative = preference for unlike pairs."""
    tree = cKDTree(pos % L, boxsize=L)
    nb = tree.query_ball_tree(tree, cutoff)
    N = len(pos)
    conc = {t: (ty == t).mean() for t in NAME}
    Z = {t: [] for t in NAME}
    Zab = {(a, b): [] for a in NAME for b in NAME}
    for i in range(N):
        n = [j for j in nb[i] if j != i]
        a = ty[i]; Z[a].append(len(n))
        tn = ty[n]
        for b in NAME:
            Zab[(a, b)].append(int((tn == b).sum()))
    res = {}
    for a in NAME:
        if not Z[a] or np.mean(Z[a]) == 0:
            continue
        Za = np.mean(Z[a])
        for b in NAME:
            if conc[b] == 0:
                continue
            res[f"{NAME[a]}-{NAME[b]}"] = 1.0 - np.mean(Zab[(a, b)]) / (conc[b] * Za)
    return res
