"""Chemical short-range order, done three ways, to test whether the
Sr-Sr avoidance survives a cutoff that can actually contain the Sr-Sr shell.

(1) alpha_ab with a single global cutoff  (what the draft did)
(2) alpha_ab with a PAIR-SPECIFIC cutoff = first minimum of g_ab beyond its
    first peak
(3) Cargill-Spaepen eta_ab, which normalises by the chemically random partial
    coordination Z_ab* = c_b Z_a Z_b / <Z> and so is not confounded when
    Z_a != Z_b

plus a label-scramble control: species labels permuted over the SAME sites,
which destroys chemistry while keeping every interatomic distance. If the
real alpha(Sr-Sr) matches the scrambled one, the signal is geometry.
"""
import sys, json
sys.path.insert(0, "/home/claude/work")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import jncs_data as D
import rdf_csro as R0

NAME = {1: "Mg", 2: "Zn", 3: "Ca", 4: "Sr"}
RNG = np.random.default_rng(0)


def first_min_after_peak(r, g, rmin_peak=2.0):
    """First minimum of g(r) strictly beyond its first significant peak."""
    ok = r >= rmin_peak
    if not ok.any() or np.nanmax(g[ok]) <= 0:
        return np.nan
    gg = np.where(np.isfinite(g), g, 0.0)
    # smooth lightly so shot noise does not create spurious minima
    k = np.ones(5) / 5.0
    gs = np.convolve(gg, k, mode="same")
    i0 = np.argmax(np.where(ok, gs, -np.inf))        # first peak index
    for i in range(i0 + 2, len(r) - 2):
        if gs[i] <= gs[i - 1] and gs[i] <= gs[i + 1]:
            return float(r[i])
    return np.nan


def pair_counts(pos, L, ty, cutoffs):
    """Z_ab using a separate cutoff for every ordered pair (a,b)."""
    tree = cKDTree(pos % L, boxsize=L)
    n = {t: int((ty == t).sum()) for t in NAME}
    Z = {}
    for a in NAME:
        if n[a] == 0:
            continue
        ia = np.flatnonzero(ty == a)
        for b in NAME:
            if n[b] == 0:
                continue
            rc = cutoffs.get(tuple(sorted((NAME[a], NAME[b]))), np.nan)
            if not np.isfinite(rc):
                Z[(a, b)] = np.nan
                continue
            nb = tree.query_ball_point(pos[ia] % L, rc)
            tot = 0
            for i, lst in zip(ia, nb):
                t = ty[lst]
                tot += int((t == b).sum()) - (1 if a == b else 0)
            Z[(a, b)] = tot / len(ia)
    return Z


def analyse(pos, L, ty, global_cut):
    out = {}
    conc = {t: float((ty == t).mean()) for t in NAME}

    # --- (1) global cutoff
    g1 = R0.warren_cowley(pos, L, ty, global_cut)
    for k, v in g1.items():
        out["a_glob_" + k] = v

    # --- pair-specific cutoffs from the partial RDFs
    r, part = R0.partial_rdf(pos, L, ty)
    cuts = {}
    for key, g in part.items():
        cuts[tuple(sorted(key.split("-")))] = first_min_after_peak(r, g)
        out["rc_" + key] = cuts[tuple(sorted(key.split("-")))]

    Z = pair_counts(pos, L, ty, cuts)
    Za = {a: np.nansum([Z.get((a, b), np.nan) for b in NAME]) for a in NAME}

    # --- (2) alpha with pair-specific cutoff
    for a in NAME:
        for b in NAME:
            if conc[b] == 0 or conc[a] == 0 or not np.isfinite(Z.get((a, b), np.nan)):
                continue
            if Za[a] > 0:
                out[f"a_pair_{NAME[a]}-{NAME[b]}"] = 1.0 - Z[(a, b)] / (conc[b] * Za[a])

    # --- (3) Cargill-Spaepen
    Zbar = sum(conc[a] * Za[a] for a in NAME if conc[a] > 0)
    for a in NAME:
        for b in NAME:
            if conc[a] == 0 or conc[b] == 0 or not np.isfinite(Z.get((a, b), np.nan)):
                continue
            Zstar = conc[b] * Za[a] * Za[b] / Zbar
            if Zstar <= 0:
                continue
            eta = Z[(a, b)] / Zstar - 1.0
            # Cargill-Spaepen maximum for the ordering direction
            if conc[b] * Za[b] < conc[a] * Za[a]:
                etamax = conc[a] * Za[a] / (conc[b] * Za[b]) - 1.0
            else:
                etamax = conc[b] * Za[b] / (conc[a] * Za[a]) - 1.0
            out[f"eta_{NAME[a]}-{NAME[b]}"] = eta
            out[f"etaN_{NAME[a]}-{NAME[b]}"] = eta / etamax if etamax > 0 else np.nan
            out[f"Z_{NAME[a]}-{NAME[b]}"] = Z[(a, b)]
        out[f"Ztot_{NAME[a]}"] = Za[a]

    # --- control: scramble species labels over the same sites
    tys = ty.copy()
    RNG.shuffle(tys)
    Zs = pair_counts(pos, L, tys, cuts)
    Zas = {a: np.nansum([Zs.get((a, b), np.nan) for b in NAME]) for a in NAME}
    for a in NAME:
        for b in NAME:
            if conc[b] == 0 or not np.isfinite(Zs.get((a, b), np.nan)) or Zas[a] <= 0:
                continue
            out[f"a_scram_{NAME[a]}-{NAME[b]}"] = 1.0 - Zs[(a, b)] / (conc[b] * Zas[a])
    return out


def main():
    vi = json.load(open("/home/claude/work/voro_index.json"))
    rows = []
    for k, p in sorted(vi.items()):
        x, Rr, s = map(int, k.split("|"))
        if Rr != 2:                      # the 1 K/ps set, as in the manuscript
            continue
        z = np.load(p, allow_pickle=True)
        pos = np.asarray(z["pos"], float)
        L = np.asarray(z["L"], float)
        ty = np.asarray(z["type"]).astype(int)
        rec = dict(x=x, seed=s, Sr=D.SR[x], label=D.LABEL[x])
        rec.update(analyse(pos, L, ty, 3.99))
        rows.append(rec)
        print("done", D.LABEL[x], "seed", s, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv("/home/claude/out/csro_v2.csv", index=False)
    return df


if __name__ == "__main__":
    main()
