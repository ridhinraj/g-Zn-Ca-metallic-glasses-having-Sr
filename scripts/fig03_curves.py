import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D
from scipy.signal import savgol_filter
S.apply()
fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.42, ncols=2, sharey=True)
import matplotlib as mpl
cmap = mpl.colormaps["viridis"]
used = []
for ax, mode, title in [(axes[0], "tensile", "Tension"), (axes[1], "comp", "Compression")]:
    for j, x in enumerate(D.SR_ORDER):
        for seed in (1, 3, 2):                 # first seed that exists
            c = D.curve(mode, x, 2, seed)
            if c is not None:
                break
        if c is None:
            continue
        eps, sig = c
        ax.plot(eps * 100, savgol_filter(sig, 51, 2), color=cmap(j / 6.0), lw=0.5,
                label=f"{D.SR[x]:.2f}" if mode == "tensile" else None)
        if mode == "tensile":
            used.append((x, seed))
    ax.set_xlabel("Engineering strain (%)")
    ax.annotate(title, (0.5, 0.965), xycoords="axes fraction",
                ha="center", va="top", fontsize=S.BASE_PT)
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 1.95)
    ax.set_xticks([0, 5, 10, 15, 20])
axes[0].set_ylabel("Stress (GPa)")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, title="Sr (at.%)", loc="upper center", ncol=7,
           bbox_to_anchor=(0.5, 1.005), columnspacing=1.0,
           title_fontsize=S.BASE_PT - 0.5, frameon=False)
for ax, t in zip(axes, "ab"):
    S.panel_label(ax, f"({t})")
axes[0].set_xticklabels(['0', '5', '10', '15', ''])
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.92), w_pad=1.4)
print("fig03 seeds used:", used)
print("fig03", S.save(fig, "Fig3_stress_strain"))
