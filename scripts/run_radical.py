import sys; sys.path.insert(0, "/home/claude/work")
import json, numpy as np, pandas as pd, radical_voronoi as RV, jncs_data as D
vi = json.load(open("/home/claude/work/voro_index.json")); m = D.master()
rows = []
for k, p in sorted(vi.items()):
    x, R, s = map(int, k.split("|"))
    z = np.load(p, allow_pickle=True)
    pos = np.asarray(z["pos"], float); L = np.asarray(z["L"], float)
    ty = np.asarray(z["type"]).astype(int)
    mm = m[(m.x == x) & (m.R == R) & (m.seed == s)]
    rec = dict(x=x, R=R, seed=s, Sr=D.SR[x],
               t_peak=float(mm.t_peak.iloc[0]), c_peak=float(mm.c_peak.iloc[0]),
               t_E=float(mm.t_E.iloc[0]), c_E=float(mm.c_E.iloc[0]))
    for use, tag in ((False, "std"), (True, "rad")):
        vol, cn, idx = RV.tessellate(pos, L, ty, use)
        full, fam = RV.family_flags(idx)
        fv, _ = RV.free_volume(vol, fam, ty)
        rec[f"fv_{tag}"] = fv; rec[f"full_{tag}"] = full.mean() * 100
        rec[f"fam_{tag}"] = fam.mean() * 100; rec[f"cn_{tag}"] = cn.mean()
    rows.append(rec)
    print(".", end="", flush=True)
pd.DataFrame(rows).to_csv("/home/claude/out/radical_vs_standard.csv", index=False)
print("\nwrote", len(rows), "structures")
