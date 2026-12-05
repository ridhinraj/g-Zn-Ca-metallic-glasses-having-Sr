import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D
S.apply()
m = D.master()
fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.40, nrows=2, ncols=3,
                     sharex=True)
rows = [("peak", "Peak stress (GPa)", "t_peak", "c_peak"),
        ("E", "Young's modulus (GPa)", "t_E", "c_E")]
for ri, (_, ylab, tcol, ccol) in enumerate(rows):
    for ci, R in enumerate([1, 2, 3]):
        ax = axes[ri][ci]
        s = m[m.R == R]
        for k, (col, lab) in enumerate([(tcol, "Tension"), (ccol, "Compression")]):
            ax.plot(s.Sr, s[col], ls="none", marker=S.MARKERS[k],
                    mfc="none", mec=S.COLORS[k], ms=2.2, mew=0.35, alpha=0.75)
            g = s.groupby("Sr")[col].agg(["mean", "std"]).reset_index()
            ax.errorbar(g.Sr, g["mean"], yerr=g["std"], color=S.COLORS[k],
                        marker=S.MARKERS[k], dashes=S.DASHES[k], lw=S.LW,
                        label=lab if (ri == 0 and ci == 0) else None)
            a, b = np.polyfit(s.Sr, s[col], 1)
            xs = np.linspace(0, 2.1, 10)
            ax.plot(xs, a * xs + b, color=S.COLORS[k], lw=0.3, alpha=0.9)
            ax.annotate(("T " if k == 0 else "C ") +
                        (f"{a:+.3f}" if ri == 0 else f"{a:+.2f}"),
                        (0.97, 0.04 + 0.11 * (1 - k)), xycoords="axes fraction",
                        ha="right", va="bottom", color=S.COLORS[k],
                        fontsize=S.BASE_PT - 1.5)
        if ri == 0:
            ax.set_title(D.RATE_LABEL[R], pad=2)
        if ri == 1:
            ax.set_xlabel("Sr content (at.%)")
        if ci == 0:
            ax.set_ylabel(ylab)
        ax.set_xlim(-0.15, 2.25)
        ax.margins(y=0.30)
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.005),
           frameon=False)
for ax, t in zip([axes[0][0], axes[0][1], axes[0][2],
                  axes[1][0], axes[1][1], axes[1][2]], "abcdef"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.95))
print("fig04", S.save(fig, "Fig4_Sr_effect"))
