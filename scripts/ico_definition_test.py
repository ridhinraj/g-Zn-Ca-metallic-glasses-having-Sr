"""Reproduce the Section 3.4 icosahedral regression with both definitions of
'full icosahedron': loose <0,0,12,x> (what fig01/radical_voronoi use) and strict
<0,0,12,0>. Model per Section 2.4: standardised eta at 20% on species indicators,
Voronoi volume z-scored within species, CN, icosahedron flag, and (model B)
Sr and Ca neighbour counts within 4 A."""
import sys, json
sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd
import jncs_data as D
from jncs_atoms import neighbour_counts, ols, load_strain
VI = json.load(open("/home/claude/work/voro_index.json"))

def fit(d, v, flag):
    ty = d["types"]; ok = np.isfinite(d["eta"])
    y = (d["eta"] - np.nanmean(d["eta"])) / np.nanstd(d["eta"])
    vol = np.asarray(v["vol"], float); vz = np.zeros_like(vol)
    for t in np.unique(ty):
        m = ty == t; vz[m] = (vol[m] - vol[m].mean()) / (vol[m].std() or 1)
    cn = np.asarray(v["cn_thr"], float)
    sp = [(ty == t).astype(float) for t in (2, 3, 4)]
    nb = neighbour_counts(d["pos"], d["L"], ty, 4.0)
    XA = np.column_stack(sp + [vz, cn, flag.astype(float)])[ok]
    XB = np.column_stack(sp + [vz, cn, flag.astype(float), nb["nSr"], nb["nCa"]])[ok]
    bA, sA = ols(y[ok], XA); bB, sB = ols(y[ok], XB)
    return bA[-1], sA[-1], bB[-3], sB[-3]

rows = []
for x in (0, 6, 3):
    for s in (1, 2, 3):
        k = "%d|2|%d" % (x, s)
        if k not in VI: continue
        v = np.load(VI[k]); it = np.asarray(v["idx_thr"])
        loose = (it[:, 0] == 0) & (it[:, 1] == 0) & (it[:, 2] == 12)
        strict = loose & (it[:, 3] == 0)
        for mode in ("tensile", "comp"):
            d = load_strain(mode, x, 2, s)
            if d is None or len(d["types"]) != len(loose): continue
            for nm, fl in (("loose", loose), ("strict", strict)):
                a, sa, b, sb = fit(d, v, fl)
                rows.append(dict(label=D.LABEL[x], seed=s, mode=mode, defn=nm,
                                 frac=100 * fl.mean(), noctl=a, noctl_se=sa, ctl=b, ctl_se=sb))
df = pd.DataFrame(rows)
df.to_csv("/home/claude/out/ico_definition_test.csv", index=False)
pd.set_option("display.width", 160)
print(df.round(3).to_string(index=False))
print()
g = df.assign(sr=df.label != "Sr0").groupby(["defn", "sr"])[["frac", "noctl", "ctl"]].mean().round(3)
print(g)
