"""Size-matched null for the Sr-Sr claim.

The question the reviewer raised: is the apparent Sr-Sr avoidance chemistry, or
is it just that Sr is big and big atoms cannot sit close together?

Three nulls, each keeping the real atomic positions and only moving labels:
  random   - labels permuted over all sites (destroys size AND chemistry)
  sizeAE   - Ca and Sr labels permuted between themselves only
  sizebin  - labels permuted within deciles of Voronoi cell volume, so every
             species keeps its size distribution and only its *placement*
             becomes random

Statistic: N_SrSr, the mean number of Sr neighbours of an Sr atom inside a
cutoff that genuinely contains the Sr-Sr first shell.
"""
import sys, json
sys.path.insert(0, "/home/claude/work")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import jncs_data as D

RNG = np.random.default_rng(7)
NREP = 20
CUT = 5.6          # beyond the 4.51 A Sr-Sr first peak, below the 6.3 A minimum


def nn_count(pos, L, ty, a, b, cut):
    tree = cKDTree(pos % L, boxsize=L)
    ia = np.flatnonzero(ty == a)
    if len(ia) == 0:
        return np.nan
    nb = tree.query_ball_point(pos[ia] % L, cut)
    tot = 0
    for i, lst in zip(ia, nb):
        t = ty[np.asarray(lst, int)]
        tot += int((t == b).sum()) - (1 if a == b else 0)
    return tot / len(ia)


def perm_all(ty):
    t = ty.copy(); RNG.shuffle(t); return t


def perm_ae(ty):
    """Swap Ca(3) and Sr(4) labels among themselves only."""
    t = ty.copy()
    m = np.flatnonzero((ty == 3) | (ty == 4))
    sub = t[m].copy(); RNG.shuffle(sub); t[m] = sub
    return t


def perm_sizebin(ty, vol, nbin=10):
    """Permute labels within deciles of Voronoi volume."""
    t = ty.copy()
    q = np.quantile(vol, np.linspace(0, 1, nbin + 1))
    q[0] -= 1e-9; q[-1] += 1e-9
    for lo, hi in zip(q[:-1], q[1:]):
        m = np.flatnonzero((vol > lo) & (vol <= hi))
        sub = t[m].copy(); RNG.shuffle(sub); t[m] = sub
    return t


def main():
    vi = json.load(open("/home/claude/work/voro_index.json"))
    rows = []
    for k, p in sorted(vi.items()):
        x, Rr, s = map(int, k.split("|"))
        if Rr != 2 or x == 0:
            continue
        z = np.load(p, allow_pickle=True)
        pos = np.asarray(z["pos"], float); L = np.asarray(z["L"], float)
        ty = np.asarray(z["type"]).astype(int); vol = np.asarray(z["vol"], float)
        rec = dict(x=x, seed=s, Sr=D.SR[x], label=D.LABEL[x])
        rec["real"] = nn_count(pos, L, ty, 4, 4, CUT)
        for nm, fn in (("random", lambda: perm_all(ty)),
                       ("sizeAE", lambda: perm_ae(ty)),
                       ("sizebin", lambda: perm_sizebin(ty, vol))):
            vals = [nn_count(pos, L, fn(), 4, 4, CUT) for _ in range(NREP)]
            rec[nm] = float(np.mean(vals))
            rec[nm + "_sd"] = float(np.std(vals, ddof=1))
        # same for Ca-Ca, as an internal size reference
        rec["real_CaCa"] = nn_count(pos, L, ty, 3, 3, CUT)
        vals = [nn_count(pos, L, perm_sizebin(ty, vol), 3, 3, CUT) for _ in range(NREP)]
        rec["sizebin_CaCa"] = float(np.mean(vals))
        rows.append(rec)
        print("done", rec["label"], "seed", s, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv("/home/claude/out/csro_null.csv", index=False)
    return df


if __name__ == "__main__":
    main()
