#!/usr/bin/env python3
"""[JANG COPY: tag regex widened to accept jang_R*_s*; otherwise identical to dumpan/analyze_dumps.py]
Atomic shear-strain analysis of LAMMPS tensile/compression dumps (id type x y z, orthogonal box).
Usage: python3 analyze_dumps.py ROOT OUTDIR [--shard I --nshards N] [--cut 4.0] [--every 5] [--files f1 f2 ...]
Per dump: unwrap -> Falk-Langer local strain eta_Mises and D2min against frame 0 at every `every`-th frame.
Writes OUTDIR/<tag>.csv (one row per analysed frame) and OUTDIR/<tag>.npz (eta at analysed frames, float16)."""
import sys, os, re, glob, time, argparse, hashlib
import numpy as np
from scipy.spatial import cKDTree

def read_frames(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h: return
            assert h.startswith("ITEM: TIMESTEP"), h
            step = int(f.readline()); f.readline(); n = int(f.readline()); f.readline()
            lo = []; hi = []
            for _ in range(3):
                a = f.readline().split(); lo.append(float(a[0])); hi.append(float(a[1]))
            f.readline()
            data = np.loadtxt(f, max_rows=n)
            yield step, np.array(lo), np.array(hi), data

def local_strain(d0, dt, i, N):
    """d0,dt: pair vectors (M,3) ref/current, i: central atom index (M). Returns eta_mises, D2min (N,)"""
    def S(a, b):
        out = np.zeros((N, 3, 3))
        for p in range(3):
            for q in range(3):
                out[:, p, q] = np.bincount(i, a[:, p] * b[:, q], N)
        return out
    X = S(d0, d0); Y = S(dt, d0)          # X=sum d0 d0^T, Y=sum d d0^T
    ok = np.abs(np.linalg.det(X)) > 1e-6
    X[~ok] = np.eye(3)
    J = Y @ np.linalg.inv(X)               # d ~ J d0
    eta = 0.5 * (J @ J.transpose(0, 2, 1) - np.eye(3))
    ex = (eta[:, 0, 0] - eta[:, 1, 1]) ** 2 + (eta[:, 1, 1] - eta[:, 2, 2]) ** 2 + (eta[:, 0, 0] - eta[:, 2, 2]) ** 2
    mis = np.sqrt(eta[:, 0, 1] ** 2 + eta[:, 1, 2] ** 2 + eta[:, 0, 2] ** 2 + ex / 6.0)
    res = dt - np.einsum('mpq,mq->mp', J[i], d0)
    d2 = np.bincount(i, (res ** 2).sum(1), N)
    mis[~ok] = np.nan; d2[~ok] = np.nan
    return mis, d2

def analyse(path, out_prefix, cut=4.0, every=5, ngrid=8):
    """No frame-to-frame accumulation: displacement of every atom is taken directly against frame 0 in
    FRACTIONAL coordinates (minimum image), so box changes and lazily wrapped atoms cannot corrupt it."""
    import csv
    t0 = time.time(); rows = []; keep = {}
    ref = None
    for k, (step, lo, hi, a) in enumerate(read_frames(path)):
        L = hi - lo
        ids = a[:, 0].astype(int); order = np.argsort(ids); a = a[order]
        s = (a[:, 2:5] - lo) / L                      # fractional coords (may lie slightly outside [0,1))
        N = len(a)
        if ref is None:
            ref = dict(L=L, s0=s.copy(), types=a[:, 1].astype(np.int8), ids=ids[order])
            s0 = np.mod(s, 1.0); ref['s0'] = s0
            r0 = s0 * L
            tree = cKDTree(r0, boxsize=L)
            pairs = tree.query_pairs(cut, output_type='ndarray')
            pi = np.concatenate([pairs[:, 0], pairs[:, 1]]); pj = np.concatenate([pairs[:, 1], pairs[:, 0]])
            ds0 = s0[pj] - s0[pi]; nimg = np.round(ds0)
            d0 = (ds0 - nimg) * L
            cnt = np.bincount(pi, minlength=N)
            print(f"  N={N} pairs={len(pi)} mean_nn={cnt.mean():.1f} min_nn={cnt.min()}", flush=True)
            sprev = s0
        else:
            if N != len(s0): raise RuntimeError("atom count changed")
            if not np.array_equal(ids[order], ref['ids']): raise RuntimeError("ids changed")
        if k % every == 0:
            du = s - s0; du -= np.round(du)           # displacement in fractional units, minimum image vs frame 0
            dt = (ds0 - nimg + du[pj] - du[pi]) * L
            mis, d2 = local_strain(d0, dt, pi, N)
            eps_z = (L[2] - ref['L'][2]) / ref['L'][2]
            m = np.nan_to_num(mis)
            pos = np.mod(s, 1.0)
            g = np.minimum((pos * ngrid).astype(int), ngrid - 1)
            gid = (g[:, 0] * ngrid + g[:, 1]) * ngrid + g[:, 2]
            cs = np.bincount(gid, m, ngrid ** 3); cc = np.bincount(gid, minlength=ngrid ** 3)
            cm = cs[cc > 0] / cc[cc > 0]
            top = np.sort(cm)[::-1][:max(1, len(cm) // 10)].sum() / cm.sum() if cm.sum() > 0 else np.nan
            rows.append(dict(frame=k, step=step, strain_z=eps_z, Lx=L[0], Ly=L[1], Lz=L[2],
                             mean_eta=m.mean(), median_eta=np.median(m), p95_eta=np.percentile(m, 95), max_eta=m.max(),
                             frac_eta_gt_0p2=(m > 0.2).mean(), frac_eta_gt_0p3=(m > 0.3).mean(),
                             PR=(m ** 2).sum() ** 2 / (N * (m ** 4).sum()) if (m ** 4).sum() > 0 else np.nan,
                             cv_grid=cm.std() / cm.mean() if cm.mean() > 0 else np.nan, top10cells_share=top,
                             mean_D2min=np.nanmean(d2), p95_D2min=np.nanpercentile(d2, 95)))
            keep[f"eta_{k:03d}"] = mis.astype(np.float16)
            keep[f"d2_{k:03d}"] = d2.astype(np.float16)
    with open(out_prefix + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    np.savez_compressed(out_prefix + ".npz", types=ref['types'], pos0=(ref['s0'] * ref['L']).astype(np.float32), L0=ref['L'], **keep)
    print(f"  done {os.path.basename(os.path.dirname(path))}: {len(rows)} frames in {time.time()-t0:.0f}s", flush=True)

def tag_of(path):
    m = re.search(r'(comp|tensile)_((?:x\d|jang)_R\d_s\d)', path)
    base = f"{m.group(1)}_{m.group(2)}" if m else "unknown"
    return base + "_" + hashlib.md5(os.path.abspath(path).encode()).hexdigest()[:6]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root"); ap.add_argument("outdir")
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--cut", type=float, default=4.0); ap.add_argument("--every", type=int, default=5)
    ap.add_argument("--files", nargs="*")
    A = ap.parse_args()
    os.makedirs(A.outdir, exist_ok=True)
    files = A.files or sorted(p for p in glob.glob(os.path.join(A.root, "**", "*.dump"), recursive=True)
                              if re.search(r'(comp|tensile)_(?:x\d|jang)_R\d_s\d', p) and os.path.basename(p) in ("compression.dump", "tensile.dump"))
    files = files[A.shard::A.nshards]
    print(f"{len(files)} dumps in shard {A.shard}/{A.nshards}", flush=True)
    for p in files:
        pre = os.path.join(A.outdir, tag_of(p))
        if os.path.exists(pre + ".npz"): print("skip", p); continue
        sz = os.path.getsize(p)
        print(p, f"{sz/1e6:.0f} MB", flush=True)
        try: analyse(p, pre, A.cut, A.every)
        except Exception as e: print("  FAILED:", repr(e), flush=True)
