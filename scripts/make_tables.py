import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd, jncs_data as D
OUT = "/home/claude/out"
m = D.master()

# ---------------- Table 4: mean properties by cooling rate ----------------
spec = [("t_peak", "Tensile peak stress (GPa)", 3),
        ("c_peak", "Compressive peak stress (GPa)", 3),
        ("t_E", "Tensile modulus (GPa)", 1),
        ("c_E", "Compressive modulus (GPa)", 1),
        ("t_flow", "Tensile flow stress (GPa)", 3),
        ("c_flow", "Compressive flow stress (GPa)", 3),
        ("t_eps_peak", "Strain at tensile peak (%)", 2),
        ("asym", "Compression/tension peak ratio", 3),
        ("Tg_fw", "Glass transition Tg (K)", 1)]
rows = []
for col, lab, dp in spec:
    r = {"Quantity": lab}
    for R in (1, 2, 3):
        s = m[m.R == R][col].dropna()
        v = s * (100 if col == "t_eps_peak" else 1)
        r[D.RATE_LABEL[R]] = f"{v.mean():.{dp}f} ± {v.std():.{dp}f}"
        r[f"n ({D.RATE_LABEL[R]})"] = len(s)
    rows.append(r)
t4 = pd.DataFrame(rows)
t4.to_csv(f"{OUT}/Table4_properties_by_cooling_rate.csv", index=False)

def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |",
           "| " + " | ".join("---" for _ in cols) + " |"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)

t4v = t4[["Quantity"] + [D.RATE_LABEL[R] for R in (1, 2, 3)]]
open(f"{OUT}/Table4.md", "w").write(md(t4v))

# ---------------- Table 5: neighbour-resolved coefficients ----------------
st = pd.read_csv(f"{OUT}/Fig7a_strain_neighbour_coefficients.csv")
sp = pd.read_csv(f"{OUT}/Fig7bc_stress_neighbour_coefficients.csv")
rows = []
for mode, mlab in (("tensile", "Tension"), ("comp", "Compression")):
    for col, slab in (("sr_pct", "Sr"), ("ca_pct", "Ca")):
        s = st[(st["mode"] == mode)]
        s = s[s.Sr > 0] if slab == "Sr" else s
        rows.append({"Quantity": "Local shear strain at 20%",
                     "Loading": mlab, "Neighbour": slab,
                     "Change per neighbour (% of mean)":
                         f"{s[col].mean():+.1f} ({s[col].min():+.1f} to {s[col].max():+.1f})",
                     "n (structures)": len(s)})
for mode, mlab in (("tensile", "Tension"), ("comp", "Compression")):
    for col, slab in (("sr", "Sr"), ("ca", "Ca")):
        s = sp[(sp["mode"] == mode)]
        s = s[s.x > 0] if slab == "Sr" else s
        g = s.groupby("x")[col].mean()
        rows.append({"Quantity": "Axial stress sigma_zz, 3-10% strain",
                     "Loading": mlab, "Neighbour": slab,
                     "Change per neighbour (% of mean)":
                         f"{g.mean():+.1f} ({g.min():+.1f} to {g.max():+.1f})",
                     "n (structures)": g.size})
dd = pd.read_csv(f"{OUT}/Fig7c_load_offset_decomposition.csv")
for sl in ("Sr", "Ca"):
    s = dd[(dd.species == sl)]
    s = s[s.x > 0] if sl == "Sr" else s
    for k, klab in (("load", "load-carrying factor"), ("offset", "residual offset")):
        rows.append({"Quantity": f"Decomposed {klab}", "Loading": "both",
                     "Neighbour": sl,
                     "Change per neighbour (% of mean)":
                         f"{s[k].mean():+.1f} ({s[k].min():+.1f} to {s[k].max():+.1f})",
                     "n (structures)": len(s)})
t5 = pd.DataFrame(rows)
t5.to_csv(f"{OUT}/Table5_neighbour_coefficients.csv", index=False)
open(f"{OUT}/Table5.md", "w").write(md(t5))
print("TABLE 4\n"); print(md(t4v))
print("\n\nTABLE 5\n"); print(md(t5))
