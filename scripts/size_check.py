"""Finite-size check: 442,368-atom Sr0 and Sr2.07 glasses against the 55,296-atom seeds (Sections 2.3.2, 3.3).

    python3 scripts/size_check.py                 # mechanics table from the curves in size_check/
    python3 scripts/size_check.py --dumps DIR     # also local strain from the large-box dumps

DIR holds x0/ and x3/ as unpacked from the big0/big3 dump archives (runs/mechanics_big/...); the
dumps (~0.3 GB each) are not deposited. Outputs: tables/size_check_mechanics.csv and, with --dumps,
tables/size_check_strain.csv and tables/size_check_strain_fields.npz (the smoothed maps of Fig. S2).
"""
import argparse, os, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.signal import savgol_filter
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
SC = ROOT / "size_check"
LABEL = {0: "Sr0", 3: "Sr2.07"}


def mech(eps, sig, win=201, order=2, mod_lo=0.003, mod_hi=0.02, flow_lo=0.15):
    """Peak, Young's modulus and flow stress, as in Methods 2.3 (same as jncs_data.mech)."""
    sm = savgol_filter(sig, win, order)
    m = (eps >= mod_lo) & (eps <= mod_hi)
    f = eps > flow_lo
    return dict(peak=float(sm.max()), eps_peak=float(eps[np.argmax(sm)]),
                E=float(np.polyfit(eps[m], sig[m], 1)[0]),
                flow=float(sig[f].mean()) if eps.max() >= 0.199 else np.nan, eps_max=float(eps.max()))


def load(p):
    a = np.loadtxt(p, comments="#", skiprows=1)
    return a[:, 0], a[:, 1]


def mechanics():
    rows = []
    for x in (0, 3):
        for mode, fn in (("tensile", "tensile_curve.txt"), ("comp", "compression_curve.txt")):
            d = "tensile" if mode == "tensile" else "comp"
            r = mech(*load(SC / "runs" / "mechanics_big" / f"{d}_xbig{x}_R2_s1" / fn))
            rows.append(dict(box="442,368 atoms", mode=mode, glass=LABEL[x], seed=1, **r))
            for s in (1, 2, 3):
                p = SC / "small_box_curves" / f"{mode}_x{x}_R2_s{s}" / fn
                if p.exists():
                    rows.append(dict(box="55,296 atoms", mode=mode, glass=LABEL[x], seed=s, **mech(*load(p))))
    t = pd.DataFrame(rows)
    t.to_csv(ROOT / "tables" / "size_check_mechanics.csv", index=False, float_format="%.4f")
    print(t.groupby(["mode", "glass", "box"])[["peak", "E", "flow", "eps_peak"]].mean().round(3).to_string())


def read_frames(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            f.readline(); f.readline(); n = int(f.readline()); f.readline()
            lo, hi = [], []
            for _ in range(3):
                a = f.readline().split(); lo.append(float(a[0])); hi.append(float(a[1]))
            f.readline()
            yield np.array(lo), np.array(hi), np.loadtxt(f, max_rows=n)


def local_strain(d0, dt, i, N):
    """Falk-Langer von Mises strain (as in cross_potential/inputs/analyze_dumps_jang.py)."""
    S = lambda a, b: np.stack([np.stack([np.bincount(i, a[:, p] * b[:, q], N) for q in range(3)], -1) for p in range(3)], 1)
    X, Y = S(d0, d0), S(dt, d0)
    ok = np.abs(np.linalg.det(X)) > 1e-6
    X[~ok] = np.eye(3)
    J = Y @ np.linalg.inv(X)
    e = 0.5 * (J @ J.transpose(0, 2, 1) - np.eye(3))
    ex = (e[:, 0, 0] - e[:, 1, 1]) ** 2 + (e[:, 1, 1] - e[:, 2, 2]) ** 2 + (e[:, 0, 0] - e[:, 2, 2]) ** 2
    mis = np.sqrt(e[:, 0, 1] ** 2 + e[:, 1, 2] ** 2 + e[:, 0, 2] ** 2 + ex / 6.0)
    mis[~ok] = np.nan
    return mis


def strain_frames(path, want, cut=4.0):
    out = {}
    for k, (lo, hi, a) in enumerate(read_frames(path)):
        L = hi - lo; a = a[np.argsort(a[:, 0])]; s = (a[:, 2:5] - lo) / L; N = len(a)
        if k == 0:
            s0 = np.mod(s, 1.0); L0 = L.copy()
            pr = cKDTree(s0 * L, boxsize=L).query_pairs(cut, output_type="ndarray")
            pi = np.concatenate([pr[:, 0], pr[:, 1]]); pj = np.concatenate([pr[:, 1], pr[:, 0]])
            ds0 = s0[pj] - s0[pi]; nimg = np.round(ds0); d0 = (ds0 - nimg) * L
        if k in want:
            du = s - s0; du -= np.round(du)
            out[k] = dict(eta=local_strain(d0, (ds0 - nimg + du[pj] - du[pi]) * L, pi, N),
                          pos=np.mod(s, 1.0) * L, L=L.copy(), strain=(L[2] - L0[2]) / L0[2])
        if k >= max(want):
            return out


def contrast(pos, L, eta, nn=(16, 8, 32)):
    """std/mean of the cell-averaged strain; 16 x 8 x 32 cells = the cell size of the small boxes' 8 x 8 x 8 grid."""
    nn = np.array(nn); ij = np.floor(pos / L * nn).astype(int) % nn
    fl = (ij[:, 0] * nn[1] + ij[:, 1]) * nn[2] + ij[:, 2]
    e = np.nan_to_num(eta); tot = np.bincount(fl, e, nn.prod()); cnt = np.bincount(fl, minlength=nn.prod())
    c = tot[cnt > 0] / cnt[cnt > 0]
    return float(c.std() / c.mean())


def slab_field(pos, L, eta, slab=20.0, cell=2.5, sigma=1.6):
    """The same slab, binning and smoothing as Fig. 8 (scripts/fig05_strain_maps.py)."""
    eta = np.nan_to_num(eta); sel = np.abs(pos[:, 1] - L[1] / 2) < slab / 2
    nx, nz = int(L[0] / cell), int(L[2] / cell)
    ix = np.clip((pos[sel, 0] / L[0] * nx).astype(int), 0, nx - 1)
    iz = np.clip((pos[sel, 2] / L[2] * nz).astype(int), 0, nz - 1)
    fl = ix * nz + iz
    tot = np.bincount(fl, eta[sel], nx * nz).reshape(nx, nz)
    cnt = np.bincount(fl, minlength=nx * nz).reshape(nx, nz).astype(float)
    return (gaussian_filter(tot, sigma, mode="wrap") / np.maximum(gaussian_filter(cnt, sigma, mode="wrap"), 1e-9)).T


def strain(dumps):
    rows, fields = [], {}
    for x in (0, 3):
        for mode, fn, want in (("tensile", "tensile.dump", [10, 20]), ("comp", "compression.dump", [10, 12])):
            d = "tensile" if mode == "tensile" else "comp"
            fr = strain_frames(Path(dumps) / f"x{x}" / "runs" / "mechanics_big" / f"{d}_xbig{x}_R2_s1" / fn, want)
            for k, v in fr.items():
                pct = round(abs(v["strain"]) * 100)
                rows.append(dict(mode=mode, glass=LABEL[x], strain_pct=pct, mean_eta=float(np.nanmean(v["eta"])),
                                 contrast_C=contrast(v["pos"], v["L"], v["eta"])))
                if mode == "tensile":
                    fields[f"{LABEL[x]}_{pct}"] = slab_field(v["pos"], v["L"], v["eta"]).astype(np.float32)
                    fields[f"{LABEL[x]}_{pct}_L"] = v["L"]
                print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(ROOT / "tables" / "size_check_strain.csv", index=False, float_format="%.4f")
    np.savez_compressed(ROOT / "tables" / "size_check_strain_fields.npz", **fields)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--dumps")
    a = ap.parse_args()
    mechanics()
    if a.dumps:
        strain(a.dumps)
