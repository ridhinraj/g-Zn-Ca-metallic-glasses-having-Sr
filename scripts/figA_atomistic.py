import sys; sys.path.insert(0, "/home/claude/work")
import json, glob, os, numpy as np, jncs_style as S, jncs_data as D, jncs_atoms as A
S.apply()
SPECC = {1: ("#BBBBBB", "Mg", 1.6), 2: ("#0072B2", "Zn", 1.6),
         3: ("#009E73", "Ca", 5.0), 4: ("#D55E00", "Sr", 7.0)}
SLAB = 14.0
vi = json.load(open("/home/claude/work/voro_index.json"))

fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.30, ncols=3)

# (a) species slab for x3
z = np.load(vi["3|2|1"], allow_pickle=True)
pos = np.asarray(z["pos"], float); L = np.asarray(z["L"], float)
ty = np.asarray(z["type"]).astype(int); ico = np.asarray(z["ico_thr"]).astype(bool)
sel = np.abs(pos[:, 1] - L[1] / 2) < SLAB / 2
ax = axes[0]
for t in (1, 2, 3, 4):
    c, lab, sz = SPECC[t]
    m = sel & (ty == t)
    ax.scatter(pos[m, 0], pos[m, 2], s=sz, c=c, lw=0, label=f"{lab} ({m.sum()})",
               rasterized=True, zorder=2 if t < 3 else 3)
ax.set_aspect("equal"); ax.set_xlim(0, L[0]); ax.set_ylim(0, L[2])
ax.set_xlabel(r"$x$ ($\mathrm{\AA}$)"); ax.set_ylabel(r"$z$ ($\mathrm{\AA}$)")
ax.set_title(f"Sr2.07 — {SLAB:.0f} $\\mathrm{{\\AA}}$ slab", pad=2)
ax.legend(loc="upper right", fontsize=S.BASE_PT - 2.0, markerscale=1.8,
          labelspacing=0.15, borderpad=0.15)

# (b) icosahedral-like atoms, x0 vs x3
ax = axes[1]
for j, (key, lab, col) in enumerate((("0|2|1", "x0", "#000000"),
                                     ("3|2|1", "x3", "#D55E00"))):
    zz = np.load(vi[key], allow_pickle=True)
    p = np.asarray(zz["pos"], float); LL = np.asarray(zz["L"], float)
    idx = np.asarray(zz["idx_thr"]); n3, n4, n5 = idx[:, 0], idx[:, 1], idx[:, 2]
    fam = ((n3 == 0) & (n4 == 0) & (n5 == 12)) | ((n3 == 0) & (n4 == 1) & (n5 == 10)) \
        | ((n3 == 0) & (n4 == 2) & (n5 == 8))
    s = (np.abs(p[:, 1] - LL[1] / 2) < SLAB / 2) & fam
    ax.scatter(p[s, 0] + j * 0.0, p[s, 2], s=1.6, c=col, lw=0, alpha=0.65,
               label=f"{lab}: {fam.mean()*100:.1f}%", rasterized=True)
ax.set_aspect("equal"); ax.set_xlim(0, L[0]); ax.set_ylim(0, L[2])
ax.set_xlabel(r"$x$ ($\mathrm{\AA}$)")
ax.set_title("Icosahedral-like atoms", pad=2)
ax.legend(loc="upper right", fontsize=S.BASE_PT - 2.0, markerscale=2.2,
          labelspacing=0.15, borderpad=0.15)

# (c) per-atom axial stress near the peak, grouped by Sr neighbour count
ax = axes[2]
p = sorted(glob.glob("/home/claude/data/stress_an_c*/stress_an/tensile_x3_R2_s1.npz"))[0]
zz = np.load(p, allow_pickle=True)
eps = zz["steps"] * 1e-6; i = int(np.argmin(np.abs(eps - 0.08)))
szz = np.asarray(zz["szz"][i], float); nSr = np.asarray(zz["nSr"]); ty2 = np.asarray(zz["types"]).astype(int)
bins = np.linspace(-12, 14, 70)
for k, (m, lab) in enumerate(((nSr == 0, "no Sr neighbour"),
                              (nSr == 1, "1 Sr neighbour"),
                              (nSr >= 2, r"$\geq$2 Sr neighbours"))):
    ax.hist(szz[m], bins=bins, density=True, histtype="step", lw=0.6,
            color=S.COLORS[k], label=f"{lab} ({m.sum()/len(m)*100:.0f}%)")
    ax.axvline(szz[m].mean(), color=S.COLORS[k], lw=0.4, dashes=(2, 1.2))
ax.set_xlabel(r"per-atom axial stress $\sigma_{zz}$ (GPa)")
ax.set_ylabel("probability density")
ax.set_title(r"Sr2.07, tension at 8% strain", pad=2)
ax.legend(loc="upper right", fontsize=S.BASE_PT - 2.0)
for k, (m, lab) in enumerate(((nSr == 0, ""), (nSr == 1, ""), (nSr >= 2, ""))):
    print(f"  mean szz, {lab or k} Sr neighbours: {szz[m].mean():+.3f} GPa (n={m.sum()})")
for ax, t in zip(axes, "abc"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.4)
print("figA", S.save(fig, "FigA_atomistic", kind="combination"))
