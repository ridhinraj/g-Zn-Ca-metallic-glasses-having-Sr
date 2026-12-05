import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd, jncs_style as S, jncs_data as D, jncs_atoms as A
from scipy.stats import spearmanr
S.apply()
m = D.master()
rows = []
for mode in ("tensile", "comp"):
    for x in D.SR_ORDER:
        for R in (1, 2, 3):
            for seed in (1, 2, 3):
                d = A.load_strain(mode, x, R, seed)
                if d is None:
                    continue
                c, top = A.grid_contrast(d["pos"], d["L"], d["eta"])
                mm = m[(m.x == x) & (m.R == R) & (m.seed == seed)]
                if mm.empty:
                    continue
                rows.append(dict(mode=mode, x=x, R=R, seed=seed, Sr=D.SR[x],
                                 rate=D.RATE_KPS[R], contrast=c, top10=top,
                                 eta=float(d["eta"].mean()), d2=float(d["d2"].mean()),
                                 peak=float(mm["t_peak" if mode == "tensile" else "c_peak"].iloc[0])))
df = pd.DataFrame(rows)
df.to_csv("/home/claude/out/Fig7_localization_values.csv", index=False)

fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.26, ncols=3)
MODES = (("tensile", "Tension"), ("comp", "Compression"))

# (a) contrast against cooling rate
ax = axes[0]
for k, (mode, lab) in enumerate(MODES):
    g = df[df["mode"] == mode].groupby("rate")["contrast"].agg(["mean", "std"]).reset_index()
    ax.errorbar(g["rate"], g["mean"], yerr=g["std"], color=S.COLORS[k],
                marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW, label=lab)
ax.set_xscale("log")
ax.set_xlabel("Cooling rate (K/ps)")
ax.set_ylabel(r"Strain contrast $C$ (8$^3$ grid)")
ax.set_xlim(0.055, 20); ax.margins(y=0.22)
ax.legend(loc="upper right")

# (b) contrast against Sr content, one series per rate
ax = axes[1]
sub = df[df["mode"] == "tensile"]
for i, R in enumerate((1, 2, 3)):
    g = sub[sub.R == R].groupby("Sr")["contrast"].agg(["mean", "std"]).reset_index()
    ax.errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[i],
                marker=S.MARKERS[i], dashes=S.DASHES[i], lw=S.LW,
                label=D.RATE_LABEL[R])
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel(r"Strain contrast $C$, tension")
ax.set_xlim(-0.15, 2.25); ax.margins(y=0.24)
ax.legend(loc="upper right", ncol=3, columnspacing=0.7)

# (c) peak stress against contrast, cooling-rate means removed from both
ax = axes[2]
txt = []
for k, (mode, lab) in enumerate(MODES):
    s = df[df["mode"] == mode].copy()
    s["dC"] = s.contrast - s.groupby("R").contrast.transform("mean")
    s["dP"] = s.peak - s.groupby("R").peak.transform("mean")
    ax.plot(s.dC, s.dP, ls="none", marker=S.MARKERS[k], mfc="none",
            mec=S.COLORS[k], ms=2.4, mew=0.4, label=lab)
    rho, p = spearmanr(s.dC, s.dP)
    a, b = np.polyfit(s.dC, s.dP, 1)
    xs = np.linspace(s.dC.min(), s.dC.max(), 10)
    ax.plot(xs, a * xs + b, color=S.COLORS[k], lw=0.35)
    txt.append((lab, rho, p, len(s)))
    ax.annotate(rf"$\rho$ = {rho:.2f}", (0.97, 0.06 + 0.12 * k),
                xycoords="axes fraction", ha="right", color=S.COLORS[k],
                fontsize=S.BASE_PT - 1.5)
ax.axhline(0, color="0.75", lw=0.3); ax.axvline(0, color="0.75", lw=0.3)
ax.set_xlabel(r"$C$ $-$ mean $C$ at that rate")
ax.set_ylabel("Peak stress $-$ rate mean (GPa)")
ax.legend(loc="upper left")
for ax, t in zip(axes, "abc"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3)

print("contrast by rate and mode:")
print(df.groupby(["rate", "mode"])["contrast"].agg(["mean", "std", "size"]).round(4).to_string())
print("\npartial Spearman, rate means removed:")
for lab, rho, p, n in txt:
    print(f"  {lab}: rho = {rho:+.2f}, p = {p:.2g}, n = {n}")
print("\nSr effect on contrast, rate as fixed factor (tension):")
s = df[df["mode"] == "tensile"]
import numpy as _np
X = _np.column_stack([_np.ones(len(s)), s.Sr, (s.R == 2).astype(float), (s.R == 3).astype(float)])
b, *_ = _np.linalg.lstsq(X, s.contrast.to_numpy(), rcond=None)
r = s.contrast.to_numpy() - X @ b
cov = (r @ r / (len(s) - 4)) * _np.linalg.pinv(X.T @ X)
print(f"  slope {b[1]:+.5f} +/- {1.96*_np.sqrt(cov[1,1]):.5f} per at.% Sr")
print("fig07", S.save(fig, "Fig7_localization"))
