"""Chemical-swap test (Sections 2.3.3 and 3.4.1): Sr/Ca labels exchanged in relaxed 1 K/ps glasses.

    python3 scripts/swap_test.py                   # mechanics, energies and contrasts from swap_test/
    python3 scripts/swap_test.py --configs DIR     # also count full icosahedra in the relaxed glasses (needs OVITO)

Glass labels: k0 = Sr0 control, k3 = Sr2.07 control, c2s = Sr labels on the Sr0 structure,
s2c = Ca labels on the Sr2.07 structure. DIR holds x{k0,k3,c2s,s2c}_R2_s{1,2,3}.data (relaxed, before
deformation; ~7 MB each, not deposited). Without --configs the icosahedron column is kept from the
existing tables/swap_test_values.csv. Outputs: tables/swap_test_values.csv, tables/swap_test_contrasts.csv.
"""
import argparse, glob, os
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from size_check import mech, load

ROOT = Path(__file__).resolve().parents[1]
SW = ROOT / "swap_test"
NAME = {"k0": "Sr0 control", "c2s": "Sr labels on Sr0 structure", "s2c": "Ca labels on Sr2.07 structure", "k3": "Sr2.07 control"}
N_ATOMS = 55296


def full_icosahedra(path):
    from ovito.io import import_file
    from ovito.modifiers import VoronoiAnalysisModifier
    pipe = import_file(path, atom_style="atomic")
    pipe.modifiers.append(VoronoiAnalysisModifier(compute_indices=True, relative_face_threshold=0.01))
    idx = np.asarray(pipe.compute().particles["Voronoi Index"])       # column j = faces with j+1 edges
    return 100 * float(((idx[:, 2] == 0) & (idx[:, 3] == 0) & (idx[:, 4] == 12) & (idx[:, 5] == 0)).mean())


def values(configs=None):
    old = pd.read_csv(ROOT / "tables" / "swap_test_values.csv") if (ROOT / "tables" / "swap_test_values.csv").exists() else None
    rows = []
    for v in NAME:
        for s in (1, 2, 3):
            r = dict(glass=v, name=NAME[v], seed=s)
            for mode, fn in (("tensile", "tensile_curve.txt"), ("comp", "compression_curve.txt")):
                m = mech(*load(SW / "mechanics" / f"{mode}_x{v}_R2_s{s}" / fn))
                r[f"peak_{mode}"], r[f"E_{mode}"] = m["peak"], m["E"]
            t = pd.read_csv(SW / "runs" / f"x{v}_R2_s{s}" / "thermo_relax.csv", sep=r"\s+")
            r["pe_eV_atom"] = t.tail(50)["pe"].mean() / N_ATOMS
            if configs:
                r["full_ico_pct"] = full_icosahedra(os.path.join(configs, f"x{v}_R2_s{s}.data"))
            elif old is not None:
                r["full_ico_pct"] = float(old[(old.glass == v) & (old.seed == s)].full_ico_pct.iloc[0])
            rows.append(r)
    return pd.DataFrame(rows)


CONTRASTS = {"Sr2.07 control - Sr0 control": [0, 1, 1, 1, 0, 0],
             "Sr vs Ca labels on Sr2.07 structure": [0, 1, 0, 1, 0, 0],
             "Sr vs Ca labels on Sr0 structure": [0, 1, 0, 0, 0, 0],
             "Sr2.07 vs Sr0 structure, Sr labels": [0, 0, 1, 1, 0, 0],
             "Sr2.07 vs Sr0 structure, Ca labels": [0, 0, 1, 0, 0, 0],
             "chemistry main effect": [0, 1, 0, .5, 0, 0],
             "packing main effect": [0, 0, 1, .5, 0, 0],
             "chemistry x packing interaction": [0, 0, 0, .5, 0, 0]}


def contrasts(V):
    chem = V.glass.isin(["k3", "c2s"]).astype(float); pack = V.glass.isin(["k3", "s2c"]).astype(float)
    X = np.column_stack([np.ones(len(V)), chem, pack, chem * pack, V.seed == 2, V.seed == 3]).astype(float)
    out = []
    for y in ("peak_tensile", "E_tensile", "peak_comp", "E_comp"):
        b, *_ = np.linalg.lstsq(X, V[y].to_numpy(), rcond=None)
        r = V[y].to_numpy() - X @ b; dof = len(V) - X.shape[1]
        cov = (r @ r / dof) * np.linalg.inv(X.T @ X); tq = stats.t.ppf(0.975, dof)
        for name, l in CONTRASTS.items():
            l = np.array(l, float); est = l @ b; se = np.sqrt(l @ cov @ l)
            out.append(dict(quantity=y, contrast=name, estimate=est, ci_lo=est - tq * se, ci_hi=est + tq * se,
                            p=2 * stats.t.sf(abs(est / se), dof)))
    return pd.DataFrame(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--configs")
    V = values(ap.parse_args().configs)
    V.to_csv(ROOT / "tables" / "swap_test_values.csv", index=False, float_format="%.5f")
    C = contrasts(V)
    C.to_csv(ROOT / "tables" / "swap_test_contrasts.csv", index=False, float_format="%.5g")
    print(V.groupby("name", sort=False)[["peak_tensile", "peak_comp", "E_tensile", "E_comp", "full_ico_pct", "pe_eV_atom"]].mean().round(4).to_string())
    for a, b in (("s2c", "k0"), ("c2s", "k3")):
        d = (V[V.glass == a].set_index("seed").pe_eV_atom - V[V.glass == b].set_index("seed").pe_eV_atom) * 1000
        print(f"energy {a} - {b}: {d.round(2).tolist()} meV/atom, mean {d.mean():.2f}")
    if "full_ico_pct" in V:
        print("Spearman ico vs tensile peak:", stats.spearmanr(V.full_ico_pct, V.peak_tensile))
