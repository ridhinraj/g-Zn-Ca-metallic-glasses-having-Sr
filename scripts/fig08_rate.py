import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D
S.apply()
rows = []
for x in (0, 3):
    for etag, rate in ((8, 1e8), (10, 1e10)):
        for mode in ("tensile", "comp"):
            c = D.rate_curve(mode, x, etag, 1)
            if c is None:
                continue
            r = D.mech(*c)
            rows.append(dict(x=x, rate=rate, mode=mode, peak=r["peak"], E=r["E"]))
    for mode in ("tensile", "comp"):                      # 1e9 = main series, R3 seed 1
        c = D.curve(mode, x, 3, 1)
        if c is None:
            continue
        r = D.mech(*c)
        rows.append(dict(x=x, rate=1e9, mode=mode, peak=r["peak"], E=r["E"]))
import pandas as pd
df = pd.DataFrame(rows).sort_values(["x", "mode", "rate"])
df.to_csv("/home/claude/out/Fig8_rate_values.csv", index=False)

fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.42, ncols=2)
for q, ax, ylab in [("peak", axes[0], "Peak stress (GPa)"),
                    ("E", axes[1], "Young's modulus (GPa)")]:
    k = 0
    for x in (0, 3):
        for mode, msym in (("tensile", "Tension"), ("comp", "Compression")):
            s = df[(df.x == x) & (df["mode"] == mode)]
            ax.plot(s.rate, s[q], color=S.COLORS[k % 2], marker=S.MARKERS[k],
                    dashes=S.DASHES[0] if x == 0 else S.DASHES[1],
                    mfc="none" if x == 0 else S.COLORS[k % 2], lw=S.LW,
                    label=f"x{x} ({D.SR[x]:.2f} at.% Sr), {msym.lower()}" if q == "peak" else None)
            k += 1
    ax.set_xscale("log"); ax.set_xlabel(r"Strain rate (s$^{-1}$)")
    ax.set_ylabel(ylab)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.005),
           fontsize=S.BASE_PT - 1.0, columnspacing=1.2, frameon=False)
for a in axes:
    a.margins(y=0.16)
for ax, t in zip(axes, "ab"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.88))
print(df.to_string(index=False))
print("fig08", S.save(fig, "Fig8_strain_rate"))
