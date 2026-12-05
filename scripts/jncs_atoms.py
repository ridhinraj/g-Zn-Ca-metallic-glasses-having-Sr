"""Per-atom helpers: neighbour counts, grid contrast, neighbour regressions."""
import json, numpy as np
from scipy.spatial import cKDTree

STRAIN_INDEX = json.load(open("/home/claude/work/strain_index.json"))
VORO_INDEX = json.load(open("/home/claude/work/voro_index.json"))
MG, ZN, CA, SR = 1, 2, 3, 4
ETA_AT_20PCT = "eta_100"          # label 100 = 20% engineering strain
D2_AT_20PCT = "d2_100"


def strain_file(mode, x, R=2, seed=1):
    return STRAIN_INDEX.get(f"{mode}|{x}|{R}|{seed}")


def load_strain(mode, x, R=2, seed=1):
    p = strain_file(mode, x, R, seed)
    if p is None:
        return None
    z = np.load(p, allow_pickle=True)
    if ETA_AT_20PCT not in z.files:
        return None
    L = np.asarray(z["L0"], float)
    pos = np.asarray(z["pos0"], float) % L
    return dict(types=np.asarray(z["types"]).astype(int), pos=pos, L=L,
                eta=np.asarray(z[ETA_AT_20PCT], float),
                d2=np.asarray(z[D2_AT_20PCT], float))


def neighbour_counts(pos, L, types, cutoff=4.0):
    """Periodic count of Sr and Ca neighbours within `cutoff` of every atom."""
    tree = cKDTree(pos, boxsize=L)
    out = {}
    for name, t in (("nSr", SR), ("nCa", CA)):
        sel = np.flatnonzero(types == t)
        if sel.size == 0:
            out[name] = np.zeros(len(pos))
            continue
        sub = cKDTree(pos[sel], boxsize=L)
        cnt = np.array([len(i) for i in tree.query_ball_tree(sub, cutoff)],
                       dtype=float)
        cnt -= (types == t)                      # drop self
        out[name] = cnt
    return out


def grid_contrast(pos, L, eta, n=8):
    """std/mean of the cell-averaged strain on an n x n x n grid, and the share
    of total strain in the most deformed 10% of cells."""
    ij = np.floor(pos / L * n).astype(int) % n
    flat = (ij[:, 0] * n + ij[:, 1]) * n + ij[:, 2]
    tot = np.bincount(flat, weights=eta, minlength=n ** 3)
    cnt = np.bincount(flat, minlength=n ** 3)
    ok = cnt > 0
    cell = tot[ok] / cnt[ok]
    k = max(1, int(round(0.10 * cell.size)))
    top = np.sort(cell)[::-1][:k].sum() / cell.sum()
    return float(cell.std() / cell.mean()), float(top)


def ols(y, X):
    """Least squares with HC0-free classical SEs; returns beta and se."""
    X = np.column_stack([np.ones(len(y)), X])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = max(1, len(y) - X.shape[1])
    s2 = resid @ resid / dof
    cov = s2 * np.linalg.pinv(X.T @ X)
    return beta[1:], np.sqrt(np.maximum(np.diag(cov)[1:], 0))


def neighbour_model(values, types, nSr, nCa, standardize=True):
    """Regress `values` on species indicators plus Sr and Ca neighbour counts.
    Returns the Sr and Ca coefficients, in units of the sample mean (%)."""
    y = np.asarray(values, float)
    mu = np.mean(np.abs(y))
    if standardize:
        yy = (y - y.mean()) / y.std()
    else:
        yy = y
    cols = [(types == t).astype(float) for t in (ZN, CA, SR)]   # Mg is baseline
    X = np.column_stack(cols + [nSr, nCa])
    beta, se = ols(yy, X)
    sd = y.std()
    # express per-neighbour effect as a percentage of the mean magnitude
    scale = 100.0 * sd / mu if standardize else 100.0 / mu
    return dict(sr_pct=beta[-2] * scale, ca_pct=beta[-1] * scale,
                sr_se=se[-2] * scale, ca_se=se[-1] * scale,
                sr_std=beta[-2], ca_std=beta[-1])
