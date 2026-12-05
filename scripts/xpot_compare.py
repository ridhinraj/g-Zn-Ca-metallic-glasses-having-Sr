"""Cross-potential comparison: Sun et al. (main series, Sr0) vs Jang/Seol/Lee,
Mg66Zn30Ca4, identical protocol and analysis code."""
import sys, json, glob, os
sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd
import jncs_data as D
from jncs_atoms import neighbour_counts, neighbour_model, ols, load_strain

JR = "/home/claude/jang_res/runs_jang"
JA = "/home/claude/jang_an"
LMAP = {"106.979": "R1_s2", "106.969": "R1_s3", "106.921": "R2_s1", "106.885": "R2_s2"}
VI = json.load(open("/home/claude/work/voro_index.json"))


def logtable(path):
    rows, hdr = [], None
    for ln in open(path, errors="ignore"):
        f = ln.split()
        if f[:1] == ["Step"] and "Temp" in f:
            hdr = f; continue
        if hdr and len(f) == len(hdr):
            try: rows.append([float(x) for x in f])
            except ValueError: pass
    return pd.DataFrame(rows, columns=hdr)


def curve(p):
    e, s = [], []
    for ln in open(p):
        f = ln.split()
        if len(f) != 2: continue
        try: e.append(float(f[0])); s.append(float(f[1]))
        except ValueError: pass
    return np.array(e), np.array(s)


def species_ico(v, ty):
    ico = np.asarray(v["ico_thr"]).astype(bool)
    idx = np.asarray(v["idx_thr"])
    fam = (((idx[:, 0] == 0) & (idx[:, 1] == 0) & (idx[:, 2] == 12)) |
           ((idx[:, 0] == 0) & (idx[:, 1] == 1) & (idx[:, 2] == 10)) |
           ((idx[:, 0] == 0) & (idx[:, 1] == 2) & (idx[:, 2] == 8)))
    r = dict(full_all=100 * ico.mean(), fam_all=100 * fam.mean())
    for t, nm in ((1, "Mg"), (2, "Zn"), (3, "Ca")):
        m = ty == t
        r["full_" + nm] = 100 * ico[m].mean()
        r["fam_" + nm] = 100 * fam[m].mean()
    return r


def ico_coef(eta, ty, pos, L, ico, vol, cn):
    ok = np.isfinite(eta)
    y = (eta[ok] - eta[ok].mean()) / eta[ok].std()
    nb = neighbour_counts(pos, L, ty, 4.0)
    sp = [(ty == t).astype(float)[ok] for t in (2, 3, 4)]
    vz = ((vol - vol.mean()) / vol.std())[ok]
    bA, sA = ols(y, np.column_stack(sp + [vz, cn[ok], ico[ok].astype(float)]))
    bB, sB = ols(y, np.column_stack(sp + [vz, cn[ok], ico[ok].astype(float), nb["nCa"][ok]]))
    return bA[-1], bB[-2]


rows = []
# ---------------- Sun, Sr0 ----------------
m = D.master(); s0 = m[m.x == 0]
for R in (1, 2):
    g = s0[s0.R == R]
    for col, nm in (("Tg_fw", "Tg"), ("t_peak", "t_peak"), ("c_peak", "c_peak"),
                    ("t_E", "t_E"), ("c_E", "c_E")):
        for v in g[col].dropna():
            rows.append(dict(pot="Sun", R=R, q=nm, v=float(v)))
    for _, r in g.iterrows():
        rows.append(dict(pot="Sun", R=R, q="ct_ratio", v=r.c_peak / r.t_peak))
for R in (1, 2):
    for s in (1, 2, 3):
        k = "0|%d|%d" % (R, s)
        if k not in VI: continue
        v = np.load(VI[k]); ty = np.asarray(v["type"]).astype(int)
        for q, val in species_ico(v, ty).items():
            rows.append(dict(pot="Sun", R=R, q=q, v=val))
        for mode, md in (("tensile", "t"), ("comp", "c")):
            d = load_strain(mode, 0, R, s)
            if d is None: continue
            nb = neighbour_counts(d["pos"], d["L"], d["types"], 4.0)
            ok = np.isfinite(d["eta"])
            r = neighbour_model(d["eta"][ok], d["types"][ok], nb["nSr"][ok], nb["nCa"][ok])
            rows.append(dict(pot="Sun", R=R, q="Ca_" + md, v=r["ca_pct"]))
            a, b = ico_coef(d["eta"], d["types"], d["pos"], d["L"],
                            np.asarray(v["ico_thr"]).astype(bool),
                            np.asarray(v["vol"], float), np.asarray(v["cn_thr"], float))
            rows.append(dict(pot="Sun", R=R, q="ico_noCa", v=a))
            rows.append(dict(pot="Sun", R=R, q="ico_Ca", v=b))

# ---------------- Jang ----------------
from jncs_data import two_line_tg, mech
for run in ("R1_s2", "R1_s3", "R2_s1", "R2_s2"):
    R = int(run[1])
    d = logtable(f"{JR}/{run}/quench.log")
    fit = two_line_tg(d.Temp.values, d.Volume.values)
    if fit: rows.append(dict(pot="Jang", R=R, q="Tg", v=fit[0]))
mechs = {}
for p in glob.glob(f"{JR}/mechanics/*/*_curve.txt"):
    tag = os.path.basename(os.path.dirname(p))
    e, s = curve(p)
    if e.max() < 0.19: continue
    run = tag.split("jang_")[1]; R = int(run[1])
    mr = mech(e, s); md = "t" if tag.startswith("tensile") else "c"
    rows.append(dict(pot="Jang", R=R, q=md + "_peak", v=mr["peak"]))
    rows.append(dict(pot="Jang", R=R, q=md + "_E", v=mr["E"]))
    mechs[(run, md)] = mr["peak"]
for run in ("R1_s2", "R1_s3", "R2_s1", "R2_s2"):
    if (run, "t") in mechs and (run, "c") in mechs:
        rows.append(dict(pot="Jang", R=int(run[1]), q="ct_ratio", v=mechs[(run, "c")] / mechs[(run, "t")]))
VJ = {os.path.basename(p)[5:-4]: p for p in glob.glob(f"{JA}/voro_peratom/out_jang/jang_*.npz")}
for run, p in VJ.items():
    v = np.load(p); ty = np.asarray(v["type"]).astype(int)
    for q, val in species_ico(v, ty).items():
        rows.append(dict(pot="Jang", R=int(run[1]), q=q, v=val))
for p in sorted(glob.glob(f"{JA}/dumpan/out_jang/*.npz")):
    z = np.load(p); L = np.asarray(z["L0"], float)
    run = LMAP.get("%.3f" % L[0])
    if run is None or run not in VJ: continue
    md = "t" if os.path.basename(p).startswith("tensile") else "c"
    ty = np.asarray(z["types"]).astype(int); pos = np.asarray(z["pos0"], float) % L
    eta = np.asarray(z["eta_050"], float); ok = np.isfinite(eta)
    nb = neighbour_counts(pos, L, ty, 4.0)
    r = neighbour_model(eta[ok], ty[ok], nb["nSr"][ok], nb["nCa"][ok])
    rows.append(dict(pot="Jang", R=int(run[1]), q="Ca_" + md, v=r["ca_pct"]))
    v = np.load(VJ[run])
    a, b = ico_coef(eta, ty, pos, L, np.asarray(v["ico_thr"]).astype(bool),
                    np.asarray(v["vol"], float), np.asarray(v["cn_thr"], float))
    rows.append(dict(pot="Jang", R=int(run[1]), q="ico_noCa", v=a))
    rows.append(dict(pot="Jang", R=int(run[1]), q="ico_Ca", v=b))

df = pd.DataFrame(rows)
df.to_csv("/home/claude/out/xpot_raw.csv", index=False)
