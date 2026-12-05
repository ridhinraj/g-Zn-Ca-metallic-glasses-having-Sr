import sys; sys.path.insert(0, "/home/claude/work")
import json, numpy as np, pandas as pd, jncs_style as S, jncs_data as D
from scipy.stats import spearmanr
S.apply()
SPEC = {1: "Mg", 2: "Zn", 3: "Ca", 4: "Sr"}
vi = json.load(open("/home/claude/work/voro_index.json"))
m = D.master()
rows, sprows = [], []
for k, p in sorted(vi.items()):
    x, R, s = map(int, k.split("|"))
    z = np.load(p, allow_pickle=True)
    idx = np.asarray(z["idx_thr"]); cn = np.asarray(z["cn_thr"], float)
    vol = np.asarray(z["vol"], float); ty = np.asarray(z["type"]).astype(int)
    n3, n4, n5, n6 = idx[:, 0], idx[:, 1], idx[:, 2], idx[:, 3]
    # full icosahedron = <0,0,12,0> strictly. <0,0,12,x> with x > 0 are the
    # Z13-Z16 Frank-Kasper polyhedra around larger atoms and belong to the
    # icosahedral-like family, not to the full-icosahedron count.
    full = (n3 == 0) & (n4 == 0) & (n5 == 12) & (n6 == 0)
    fam = ((n3 == 0) & (n4 == 0) & (n5 == 12)) | ((n3 == 0) & (n4 == 1) & (n5 == 10)) | ((n3 == 0) & (n4 == 2) & (n5 == 8))
    mm = m[(m.x == x) & (m.R == R) & (m.seed == s)]
    rows.append(dict(x=x, R=R, seed=s, Sr=D.SR[x], rate=D.RATE_KPS[R],
                     full=full.mean() * 100, family=fam.mean() * 100, cn=cn.mean(),
                     V_free=(vol.mean() - vol[fam].mean()) / vol[fam].mean(),
                     t_peak=float(mm.t_peak.iloc[0]), c_peak=float(mm.c_peak.iloc[0])))
    if R == 2:
        for t, nm in SPEC.items():
            msk = ty == t
            if msk.sum() > 50:
                sprows.append(dict(x=x, seed=s, species=nm, family=fam[msk].mean() * 100))
d = pd.DataFrame(rows); sp = pd.DataFrame(sprows)
d.to_csv("/home/claude/out/Fig1_voronoi_free_volume.csv", index=False)
sp.to_csv("/home/claude/out/Fig1_voronoi_by_species.csv", index=False)

fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.70, nrows=2, ncols=2)

# (a) thresholded cluster fractions against Sr content
ax = axes[0][0]
s2 = d[d.R < 3]
ax2 = ax.twinx()
h = []
for k, (col, lab, a_) in enumerate((("family", "icosahedral-like family", ax),
                                    ("full", r"full $\langle 0,0,12,0\rangle$", ax2))):
    g = s2.groupby("Sr")[col].agg(["mean", "std"]).reset_index()
    e = a_.errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[k],
                    marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW, label=lab)
    h.append(e)
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel("Family (%)", color=S.COLORS[0])
ax2.set_ylabel(r"Full $\langle 0,0,12,0\rangle$ (%)", color=S.COLORS[1])
ax.tick_params(axis="y", colors=S.COLORS[0]); ax2.tick_params(axis="y", colors=S.COLORS[1])
ax2.spines["right"].set_color(S.COLORS[1]); ax2.spines["left"].set_color(S.COLORS[0])
ax.set_xlim(-0.15, 2.25); ax.tick_params(right=False); ax2.tick_params(top=False)
ax2.spines["top"].set_visible(False)
for a_ in (ax, ax2): a_.margins(y=0.30)
ax.legend(handles=h, labels=[x.get_label() for x in h], loc="lower center",
          fontsize=S.BASE_PT - 1.5)

# (b) thresholded cluster fractions against cooling rate
ax = axes[0][1]
mt = d[d.x.isin([0, 1, 2, 3])]
ax2 = ax.twinx()
h = []
for k, (col, lab, a_) in enumerate((("family", "icosahedral-like family", ax),
                                    ("full", r"full $\langle 0,0,12,0\rangle$", ax2))):
    g = mt.groupby("rate")[col].agg(["mean", "std"]).reset_index()
    e = a_.errorbar(g["rate"], g["mean"], yerr=g["std"], color=S.COLORS[k],
                    marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW, label=lab)
    h.append(e)
ax.set_xscale("log"); ax.set_xlim(0.055, 20)
ax.set_xlabel("Cooling rate (K/ps)")
ax.set_ylabel("Family (%)", color=S.COLORS[0])
ax2.set_ylabel(r"Full $\langle 0,0,12,0\rangle$ (%)", color=S.COLORS[1])
ax.tick_params(axis="y", colors=S.COLORS[0]); ax2.tick_params(axis="y", colors=S.COLORS[1])
ax2.spines["right"].set_color(S.COLORS[1]); ax2.spines["left"].set_color(S.COLORS[0])
ax.tick_params(right=False); ax2.tick_params(top=False)
ax2.spines["top"].set_visible(False)
for a_ in (ax, ax2): a_.margins(y=0.30)
ax.legend(handles=h, labels=[x.get_label() for x in h], loc="lower left",
          fontsize=S.BASE_PT - 1.5)

# (c) family by central species
ax = axes[1][0]
order = ["Mg", "Zn", "Ca", "Sr"]; xs = np.arange(4); w = 0.26
for k, x in enumerate([0, 3]):
    v = [sp[(sp.x == x) & (sp.species == nm)].family.mean() for nm in order]
    e = [sp[(sp.x == x) & (sp.species == nm)].family.std() for nm in order]
    ax.bar(xs + (k - 0.5) * w, v, w, yerr=e, color=S.COLORS[k],
           edgecolor=S.COLORS[k], lw=0.3, alpha=1.0 if k == 0 else 0.6,
           label=D.LABEL[x])
ax.set_xticks(xs); ax.set_xticklabels(order)
ax.set_xlabel("Central species"); ax.set_ylabel("Icosahedral-like family (%)")
ax.margins(y=0.28); ax.legend(loc="upper right")

# (d) free volume against peak stress under both tessellations
ax = axes[1][1]
import pandas as _pd
rv = _pd.read_csv("/home/claude/out/radical_vs_standard.csv")
rv = rv[rv.R < 3].copy()
from scipy.stats import spearmanr as _sp
for k, (col, lab) in enumerate((("fv_std", "standard Voronoi"),
                                ("fv_rad", "radical (Laguerre)"))):
    t = rv.copy()
    t["dV"] = t[col] - t.groupby("R")[col].transform("mean")
    t["dP"] = t.t_peak - t.groupby("R").t_peak.transform("mean")
    ax.plot(t.dV * 1e3, t.dP, ls="none", marker=S.MARKERS[k], mfc="none",
            mec=S.COLORS[k], ms=2.4, mew=0.4, label=lab)
    rho, pv = _sp(t.dV, t.dP)
    a, b = np.polyfit(t.dV * 1e3, t.dP, 1)
    xx = np.linspace((t.dV * 1e3).min(), (t.dV * 1e3).max(), 10)
    ax.plot(xx, a * xx + b, color=S.COLORS[k], lw=0.35)
    ax.annotate(rf"$\rho$ = {rho:+.2f}", (0.97, 0.88 - 0.13 * k),
                xycoords="axes fraction", ha="right", color=S.COLORS[k],
                fontsize=S.BASE_PT - 1.5)
ax.axhline(0, color="0.75", lw=0.3); ax.axvline(0, color="0.75", lw=0.3)
ax.set_xlabel(r"free volume $-$ rate mean ($\times 10^{-3}$)")
ax.set_ylabel("Tensile peak stress $-$ rate mean (GPa)")
ax.legend(loc="lower left", fontsize=S.BASE_PT - 1.5, frameon=True,
          facecolor="white", edgecolor="none", framealpha=0.85)
for ax, t in zip(axes.ravel(), "abcd"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.4)
print("structures:", len(d), "| R1+R2:", len(s2))
print(mt.groupby("rate")[["full","family"]].mean().round(3).to_string())
print("fig01", S.save(fig, "Fig1_structure"))
