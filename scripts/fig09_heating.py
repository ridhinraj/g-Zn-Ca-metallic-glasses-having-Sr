import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D
S.apply()
fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.42, ncols=2)
NAT = 55296
for i, x in enumerate((0, 3)):
    h = D.heating(x)
    T = h["temp"].to_numpy(); V = h["vol"].to_numpy() / 1000.0
    pe = h["pe"].to_numpy() / NAT
    o = np.argsort(T)
    axes[0].plot(T[o], V[o], color=S.COLORS[i], lw=0.4,
                 label=f"x{x} ({D.SR[x]:.2f} at.% Sr)")
    r = D.two_line_tg(T, V)
    if r:
        tg, (ag, bg), (al, bl) = r
        axes[0].axvline(tg, color=S.COLORS[i], lw=0.35, dashes=(1, 1.2))
        axes[0].annotate(f"{tg:.0f} K", (tg, V.min() + 0.04 * (V.max() - V.min()) + i * 0.05 * (V.max() - V.min())),
                         xytext=(3, 0), textcoords="offset points",
                         color=S.COLORS[i], fontsize=S.BASE_PT - 1.5)
    axes[1].plot(T[o], pe[o], color=S.COLORS[i], lw=0.4,
                 dashes=S.DASHES[i], label=f"x{x}")
    lin = (T >= 700)
    a, b = np.polyfit(T[lin], pe[lin], 1)
    res = np.max(np.abs(pe[lin] - (a * T[lin] + b)))
    axes[1].plot(T[o][T[o] >= 650], a * T[o][T[o] >= 650] + b,
                 color="0.3", lw=0.3)
    print(f"x{x}: max residual above 700 K = {res*1000:.2f} meV/atom")
axes[0].set_xlabel("Temperature (K)"); axes[0].set_ylabel(r"Volume (10$^3$ $\mathrm{\AA}^3$)")
axes[1].set_xlabel("Temperature (K)"); axes[1].set_ylabel("Potential energy (eV/atom)")
axes[0].legend(loc="upper left")
for ax, t in zip(axes, "ab"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3)
print("fig09", S.save(fig, "Fig9_heating"))
