import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D
S.apply()
m = D.master()
fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.30, ncols=4)

# (a) volume-temperature curve with the two-line fit
ax = axes[0]
q = D.quench_thermo(3, 3, 1)
T, V = q["Temp"].to_numpy(), q["Volume"].to_numpy() / 1000.0
o = np.argsort(-T)
ax.plot(T[o], V[o], color="0.55", lw=0.35, zorder=1)
r = D.two_line_tg(T, V)
if r:
    tg, (ag, bg), (al, bl) = r
    xs = np.linspace(280, 560, 50); ax.plot(xs, ag * xs + bg, color=S.COLORS[1], lw=0.7, zorder=3)
    xs = np.linspace(560, 920, 50); ax.plot(xs, al * xs + bl, color=S.COLORS[2], lw=0.7, dashes=(4, 1.5), zorder=3)
    ax.axvline(tg, color="k", lw=0.4, dashes=(1, 1.2))
    ax.annotate(rf"$T_\mathrm{{g}}$ = {tg:.0f} K", (tg, ag * tg + bg),
                xytext=(6, -14), textcoords="offset points", fontsize=S.BASE_PT - 0.5)
ax.set_xlim(300, 1000)
m_ = (T >= 300) & (T <= 1000)
ax.set_ylim(V[m_].min() * 0.998, V[m_].max() * 1.002)
ax.set_xlabel("Temperature (K)"); ax.set_ylabel(r"Volume (10$^3$ $\mathrm{\AA}^3$)")
ax.set_title("Sr2.07, 0.1 K/ps", pad=2)

# (b) Tg against cooling rate
ax = axes[1]
g = m.dropna(subset=["Tg_fw"]).groupby("rate_kps")["Tg_fw"].agg(["mean", "std", "size"]).reset_index()
ax.errorbar(g.rate_kps, g["mean"], yerr=g["std"], color=S.COLORS[0],
            marker=S.MARKERS[0], lw=S.LW)
ax.set_xscale("log"); ax.set_xlim(0.055, 20); ax.margins(y=0.18)
ax.set_xlabel("Cooling rate (K/ps)")
ax.set_ylabel(r"$T_\mathrm{g}$ (K)")
for _, r_ in g.iterrows():
    ax.annotate(f"n = {int(r_['size'])}", (r_.rate_kps, r_["mean"]),
                xytext=(7, -9), textcoords="offset points",
                ha="left", fontsize=S.BASE_PT - 1.5)

# (c) Tg against Sr content, per cooling rate
ax = axes[2]
for i, R in enumerate([1, 2, 3]):
    s = m[(m.R == R)].dropna(subset=["Tg_fw"])
    gg = s.groupby("Sr")["Tg_fw"].agg(["mean", "std"]).reset_index()
    ax.errorbar(gg.Sr, gg["mean"], yerr=gg["std"], color=S.COLORS[i],
                marker=S.MARKERS[i], dashes=S.DASHES[i], lw=S.LW,
                label=D.RATE_LABEL[R])
    if len(s) > 3:
        a, b = np.polyfit(s.Sr, s.Tg_fw, 1)
        xs = np.linspace(0, 2.1, 10)
        ax.plot(xs, a * xs + b, color=S.COLORS[i], lw=0.35, alpha=0.8)
ax.set_xlabel("Sr content (at.%)"); ax.set_ylabel(r"$T_\mathrm{g}$ (K)")
ax.legend(loc="best")
# (d) specific volume at 300 K against Sr content, 0.1 K/ps
import collections
from scipy import stats as _st
ax = axes[3]
_d = collections.defaultdict(list); _sr = []; _vv = []
for ln in open("/home/claude/out/r3_box.txt"):
    _k, _lo, _hi = ln.split()
    _L = float(_hi) - float(_lo); _v = _L ** 3 / 55296
    _x = int(_k[1]); _d[_x].append(_v); _sr.append(D.SR[_x]); _vv.append(_v)
_sr = np.array(_sr); _vv = np.array(_vv)
_reg = _st.linregress(_sr, _vv)
_xs = np.array([D.SR[x] for x in D.SR_ORDER])
_mu = np.array([np.mean(_d[x]) for x in D.SR_ORDER])
_sd = np.array([np.std(_d[x], ddof=1) for x in D.SR_ORDER])
_xf = np.linspace(-0.05, 2.15, 50)
ax.plot(_xf, _reg.intercept + _reg.slope * _xf, "-", lw=0.35,
        color=S.COLORS[2], alpha=0.8, zorder=1)
ax.errorbar(_xs, _mu, yerr=_sd, color=S.COLORS[2], marker=S.MARKERS[2],
            lw=S.LW, zorder=3)
ax.set_xlabel("Sr content (at.%)")
ax.set_ylabel(r"$V$ at 300 K ($\mathrm{\AA}^3$/atom)")
ax.set_xlim(-0.08, 2.18)
ax.annotate(r"$r$ = %.3f" % _reg.rvalue, (0.96, 0.06), xycoords="axes fraction",
            ha="right", va="bottom", fontsize=S.BASE_PT - 1.5)
ax.set_title("0.1 K/ps", pad=2)

for ax, t in zip(axes, "abcd"):
    S.panel_label(ax, f"({t})")
fig.tight_layout(pad=0.3)
print("fig02", S.save(fig, "Fig2_glass_transition"))
