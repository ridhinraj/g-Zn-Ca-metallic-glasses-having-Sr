import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd, jncs_style as S, jncs_data as D, jncs_atoms as A
from scipy.stats import spearmanr
S.apply()
m = D.master()
rows = []
for mode in ("tensile", "comp"):
    for x in D.SR_ORDER:
        for seed in (1, 2, 3):
            d = A.load_strain(mode, x, 2, seed)
            if d is None:
                continue
            c, top = A.grid_contrast(d["pos"], d["L"], d["eta"])
            mm = m[(m.x == x) & (m.R == 2) & (m.seed == seed)]
            if mm.empty:
                continue
            rows.append(dict(mode=mode, x=x, seed=seed, Sr=D.SR[x], contrast=c,
                             top10=top, eta_mean=float(d["eta"].mean()),
                             d2_mean=float(d["d2"].mean()),
                             peak=float(mm["t_peak" if mode == "tensile" else "c_peak"].iloc[0])))
df = pd.DataFrame(rows)
df.to_csv("/home/claude/out/Fig6_localization_values.csv", index=False)

fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.42, ncols=2)
for k, (mode, lab) in enumerate((("tensile", "Tension"), ("comp", "Compression"))):
    s = df[df["mode"] == mode]
    if s.empty:
        continue
    g = s.groupby("Sr")["contrast"].agg(["mean", "std"]).reset_index()
    axes[0].errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[k],
                     marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW, label=lab)
    axes[1].plot(s.contrast, s.peak, ls="none", marker=S.MARKERS[k],
                 mfc="none", mec=S.COLORS[k], ms=2.6, mew=0.4, label=lab)
    if len(s) > 4:
        rho, p = spearmanr(s.contrast, s.peak)
        a, b = np.polyfit(s.contrast, s.peak, 1)
        xs = np.linspace(s.contrast.min(), s.contrast.max(), 10)
        axes[1].plot(xs, a * xs + b, color=S.COLORS[k], lw=0.35)
        axes[1].annotate(rf"$\rho$ = {rho:.2f}", (0.97, 0.12 + 0.13 * k),
                         xycoords="axes fraction", ha="right",
                         color=S.COLORS[k], fontsize=S.BASE_PT - 1.5)
axes[0].set_xlabel("Sr content (at.%)")
axes[0].set_ylabel(r"Strain contrast $C$ (8$^3$ grid)")
axes[1].set_xlabel(r"Strain contrast $C$")
axes[1].set_ylabel("Peak stress (GPa)")
axes[0].legend(loc="best")
for ax, t in zip(axes, "ab"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3)
print(df.groupby(["mode"]).size().to_dict())
print("fig06", S.save(fig, "Fig6_localization"))
