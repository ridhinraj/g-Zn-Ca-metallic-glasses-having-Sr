import sys; sys.path.insert(0, "/home/claude/work")
import glob, os, json, numpy as np, pandas as pd, jncs_style as S, jncs_data as D, jncs_atoms as A
VORO = json.load(open("/home/claude/work/voro_index.json"))
S.apply()
COMPS = [0, 3, 6]

# ---- (a) local strain per Sr and per Ca neighbour, all seven compositions ----
rows = []
for mode in ("tensile", "comp"):
    for x in D.SR_ORDER:
        for seed in (1, 2, 3):
            d = A.load_strain(mode, x, 2, seed)
            if d is None:
                continue
            nb = A.neighbour_counts(d["pos"], d["L"], d["types"])
            r = A.neighbour_model(d["eta"], d["types"], nb["nSr"], nb["nCa"])
            rows.append(dict(mode=mode, x=x, seed=seed, Sr=D.SR[x], **r))
st = pd.DataFrame(rows)
st.to_csv("/home/claude/out/Fig7a_strain_neighbour_coefficients.csv", index=False)

# ---- (b,c) axial stress per neighbour. Coefficients are quoted as a
# percentage of the mean axial stress and carry its physical sign, so that a
# load-carrying contribution reverses between tension and compression. ----
srows = []
for p in sorted(glob.glob("/home/claude/data/stress_an_c*/stress_an/*.npz")):
    b = os.path.basename(p)
    mode = "tensile" if b.startswith("tensile") else "comp"
    x = int(b.split("_x")[1][0])
    z = np.load(p, allow_pickle=True)
    types = np.asarray(z["types"]).astype(int)
    nSr, nCa, eps, szz = z["nSr"], z["nCa"], z["steps"] * 1e-6, z["szz"]
    # The dump divides the virial by the MEAN atomic volume. Rescale each atom
    # by its own Voronoi cell volume from the relaxed structure, otherwise the
    # stress on large atoms (Sr cells are 46% above the mean) is overstated.
    zv = np.load(VORO[f"{x}|2|1"], allow_pickle=True)
    assert np.array_equal(np.asarray(zv["type"]).astype(int), types)
    vol = np.asarray(zv["vol"], float)
    corr = vol.mean() / vol
    for i in np.flatnonzero((eps >= 0.03) & (eps <= 0.10)):
        y = np.asarray(szz[i], float) * corr
        X = np.column_stack([(types == t).astype(float) for t in (2, 3, 4)] + [nSr, nCa])
        beta, se = A.ols(y, X)
        ref = abs(y.mean())
        srows.append(dict(mode=mode, x=x, eps=float(eps[i]),
                          sr=100 * beta[-2] / ref, ca=100 * beta[-1] / ref))
sp = pd.DataFrame(srows)
sp.to_csv("/home/claude/out/Fig7bc_stress_neighbour_coefficients.csv", index=False)

fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.26, ncols=3)

ax = axes[0]
for k, (col, lab) in enumerate((("sr_pct", "per Sr neighbour"),
                                ("ca_pct", "per Ca neighbour"))):
    sub = st[st.Sr > 0] if col == "sr_pct" else st   # x0 contains no Sr
    g = sub.groupby("Sr")[col].agg(["mean", "std"]).reset_index()
    ax.errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[k],
                marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW, label=lab)
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel("Change in local strain\n(% of mean)")
ax.set_xlim(-0.15, 2.25)
ax.set_ylim(-15.5, -3.5)
ax.legend(loc="lower left", bbox_to_anchor=(0.02, 0.02))

ax = axes[1]
xs = np.arange(len(COMPS)); w = 0.2
for k, (col, lab) in enumerate((("sr", "Sr"), ("ca", "Ca"))):
    for j, (mode, mlab) in enumerate((("tensile", "tension"), ("comp", "compression"))):
        v, e = [], []
        for x in COMPS:
            if col == "sr" and x == 0:          # Sr-free glass: no coefficient
                v.append(np.nan); e.append(np.nan); continue
            q = sp[(sp["mode"] == mode) & (sp.x == x)][col]
            v.append(q.mean()); e.append(q.std())
        ax.bar(xs + (2 * k + j - 1.5) * w, v, w, yerr=e,
               color=S.COLORS[k], alpha=1.0 if j == 0 else 0.45,
               edgecolor=S.COLORS[k], lw=0.3, label=f"{lab}, {mlab}")
ax.axhline(0, color="0.6", lw=0.3)
ax.set_xticks(xs); ax.set_xticklabels([f"x{x}" for x in COMPS])
ax.set_ylabel(r"Change in $\sigma_{zz}$" "\n(% of mean)")
ax.set_ylim(-12, 36)
ax.annotate("no Sr", (0 - 1.5 * w, 1.0), ha="center", va="bottom",
            fontsize=S.BASE_PT - 2.0, color="0.45", rotation=90)
ax.legend(loc="upper center", ncol=2, fontsize=S.BASE_PT - 2.0,
          columnspacing=0.8)

ax = axes[2]
dec = []
for x in COMPS:
    for col, lab in (("sr", "Sr"), ("ca", "Ca")):
        t = sp[(sp.x == x) & (sp["mode"] == "tensile")][col].mean()
        c = sp[(sp.x == x) & (sp["mode"] == "comp")][col].mean()
        dec.append(dict(x=x, species=lab, load=(t - c) / 2, offset=(t + c) / 2))
dd = pd.DataFrame(dec)
dd.to_csv("/home/claude/out/Fig7c_load_offset_decomposition.csv", index=False)
for k, lab in enumerate(("Sr", "Ca")):
    s = dd[(dd.species == lab)].copy()
    if lab == "Sr":
        s.loc[s.x == 0, ["load", "offset"]] = np.nan
    ax.bar(xs + (k - 0.5) * w * 1.6, s.load, w * 1.5, color=S.COLORS[k],
           edgecolor=S.COLORS[k], lw=0.3, label=f"{lab}: load-carrying")
    ax.bar(xs + (k - 0.5) * w * 1.6, s.offset, w * 1.5, bottom=0,
           color="none", edgecolor=S.COLORS[k], lw=0.6, hatch="////",
           label=f"{lab}: residual offset")
ax.axhline(0, color="0.6", lw=0.3)
ax.set_xticks(xs); ax.set_xticklabels([f"x{x}" for x in COMPS])
ax.set_ylabel("Decomposed contribution\n(% of mean)")
ax.set_ylim(-6, 30)
ax.annotate("no Sr", (0 - 0.8 * w, 0.5), ha="center", va="bottom",
            fontsize=S.BASE_PT - 2.0, color="0.45", rotation=90)
ax.legend(loc="upper center", ncol=2, fontsize=S.BASE_PT - 2.0,
          columnspacing=0.8)
for ax, t in zip(axes, "abc"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3)

print("(a) local strain, % of mean per neighbour")
print(st.groupby("Sr")[["sr_pct", "ca_pct"]].mean().round(2).to_string())
print(f"    Sr: {st[st.Sr>0].sr_pct.min():.1f} to {st[st.Sr>0].sr_pct.max():.1f}, "
      f"mean {st[st.Sr>0].sr_pct.mean():.1f} (n={(st.Sr>0).sum()});  "
      f"Ca: {st.ca_pct.min():.1f} to {st.ca_pct.max():.1f}, mean {st.ca_pct.mean():.1f}")
print("\n(b) axial stress, % of mean axial stress (physical sign)")
print(sp.groupby(["x", "mode"])[["sr", "ca"]].mean().round(2).to_string())
print("\n(c) decomposition")
print(dd.round(2).to_string(index=False))
print("fig07", S.save(fig, "Fig7_neighbour_effects"))
