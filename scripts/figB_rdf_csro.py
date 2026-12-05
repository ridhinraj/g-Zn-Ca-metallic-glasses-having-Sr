import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd, jncs_style as S, jncs_data as D
S.apply()
z = np.load("/home/claude/out/partial_rdf.npz")
r = z["r"]; df = pd.read_csv("/home/claude/out/warren_cowley.csv")
fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.27, ncols=3)

# (a) partial g(r) for the Sr-rich glass
ax = axes[0]
show = [("Zn-Ca", 0), ("Zn-Sr", 1), ("Mg-Zn", 2), ("Zn-Zn", 3), ("Sr-Sr", 4)]
for k, (pair, ci) in enumerate(show):
    key = f"x3_{pair}"
    if key not in z.files:
        continue
    ax.plot(r, z[key], color=S.COLORS[ci], dashes=S.DASHES[ci], lw=S.LW, label=pair)
ax.set_xlim(2, 8); ax.set_ylim(0, 21)
ax.set_xlabel(r"$r$ ($\mathrm{\AA}$)"); ax.set_ylabel(r"$g_{\alpha\beta}(r)$")
ax.set_title("Sr2.07", pad=2)
ax.legend(loc="upper right", fontsize=S.BASE_PT - 1.5)

# (b) Warren-Cowley against Sr content
ax = axes[1]
pairs = [("Zn-Ca", 0), ("Zn-Sr", 1), ("Mg-Ca", 2), ("Mg-Sr", 3), ("Zn-Zn", 4)]
for k, (p, ci) in enumerate(pairs):
    if p not in df.columns:
        continue
    g = df.groupby("Sr")[p].agg(["mean", "std"]).reset_index().dropna()
    g = g[g["mean"].abs() > 1e-9]
    ax.errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[ci],
                marker=S.MARKERS[ci], dashes=S.DASHES[ci], lw=S.LW, label=p)
ax.axhline(0, color="0.6", lw=0.3)
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel(r"Warren–Cowley $\alpha_{\alpha\beta}$".replace("\\u2013", "–"))
ax.set_xlim(-0.15, 2.25); ax.margins(y=0.20)
ax.legend(loc="center right", fontsize=S.BASE_PT - 1.5, ncol=1,
          frameon=True, facecolor="white", edgecolor="none", framealpha=0.85)

# (c) Sr-Sr neighbour count against size-matched nulls
ax = axes[2]
nl = pd.read_csv("/home/claude/out/csro_null.csv")
xs = np.array(sorted(nl.Sr.unique()))
series = [("sizebin", "size-matched null", 2),
          ("sizeAE", "Ca/Sr swap null", 3),
          ("real", "measured", 0)]
for nm, lab, ci in series:
    mu = np.array([nl[nl.Sr == x][nm].mean() for x in xs])
    sd = np.array([nl[nl.Sr == x][nm].std(ddof=1) for x in xs])
    ax.errorbar(xs, mu, yerr=sd, color=S.COLORS[ci], marker=S.MARKERS[ci],
                dashes=S.DASHES[ci], lw=S.LW, label=lab)
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel(r"Sr neighbours per Sr atom, $r < 5.6\ \mathrm{\AA}$")
ax.set_xlim(0.1, 2.25); ax.margins(y=0.22)
ax.legend(loc="lower right", fontsize=S.BASE_PT - 1.5, frameon=True,
          facecolor="white", edgecolor="none", framealpha=0.85)
for ax, t in zip(axes, "abc"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.4)
print("first-peak positions, x3:")
for pair in ("Zn-Ca", "Zn-Sr", "Mg-Ca", "Mg-Sr", "Sr-Sr"):
    k = f"x3_{pair}"
    if k in z.files:
        m = (r > 2.0) & (r < 5.0)
        print(f"  {pair:6s} r1 = {r[m][np.argmax(z[k][m])]:.2f} A, g_max = {z[k][m].max():.1f}")
print("figB", S.save(fig, "FigB_rdf_csro"))
