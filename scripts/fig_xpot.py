"""Cross-potential test figure: Sun et al. vs Jang/Seol/Lee for Mg66Zn30Ca4."""
import sys, glob, os
sys.path.insert(0, "/home/claude/work")
import numpy as np, pandas as pd
import jncs_style as S, jncs_data as D
S.apply()
d = pd.read_csv("/home/claude/out/xpot_raw.csv")
SUN, JANG = S.COLORS[1], S.COLORS[2]

def ms(pot, q, R):
    v = d[(d.pot == pot) & (d.q == q) & (d.R == R)].v
    return v.mean(), (v.std(ddof=1) if len(v) > 1 else 0.0)

fig, axes = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.27, ncols=4)

# (a) strict <0,0,12,0> by central species, 1 K/ps
ax = axes[0]
sp = ["Mg", "Zn", "Ca"]; x = np.arange(3); w = 0.36
for k, (pot, c) in enumerate((("Sun", SUN), ("Jang", JANG))):
    mu = [ms(pot, "full_" + s, 2)[0] for s in sp]
    sd = [ms(pot, "full_" + s, 2)[1] for s in sp]
    ax.bar(x + (k - 0.5) * w, mu, w, yerr=sd, color=c, edgecolor=c, lw=0.3,
           error_kw=dict(lw=S.LW, capsize=1.5), label=("Sun et al." if pot == "Sun" else "Jang et al."))
ax.set_xticks(x); ax.set_xticklabels(sp)
ax.set_xlabel("Central species")
ax.set_ylabel(r"Full $\langle 0,0,12,0\rangle$ (%)")
ax.legend(loc="upper right", fontsize=S.BASE_PT - 1.5)
ax.set_ylim(0, 26)

# (b) icosahedral coefficient on local strain, without and with Ca control
ax = axes[1]
xs = np.array([0, 1])
for k, (pot, c, mk) in enumerate((("Sun", SUN, S.MARKERS[0]), ("Jang", JANG, S.MARKERS[1]))):
    mu = [ms(pot, q, 2)[0] for q in ("ico_noCa", "ico_Ca")]
    sd = [ms(pot, q, 2)[1] for q in ("ico_noCa", "ico_Ca")]
    ax.errorbar(xs + (k - 0.5) * 0.12, mu, yerr=sd, color=c, marker=mk, lw=S.LW,
                capsize=1.5, label=("Sun et al." if pot == "Sun" else "Jang et al."))
ax.axhline(0, color="0.6", lw=S.AXLW, dashes=(3, 2))
ax.set_xticks(xs); ax.set_xticklabels(["without Ca control", "with Ca control"])
ax.set_xlim(-0.4, 1.4)
ax.set_ylabel("Icosahedral coefficient on local strain")
ax.set_ylim(-0.42, 0.12)

# (c) Ca-neighbour coefficient
ax = axes[2]
for k, (pot, c) in enumerate((("Sun", SUN), ("Jang", JANG))):
    mu = [ms(pot, q, 2)[0] for q in ("Ca_t", "Ca_c")]
    sd = [ms(pot, q, 2)[1] for q in ("Ca_t", "Ca_c")]
    ax.bar(np.arange(2) + (k - 0.5) * w, mu, w, yerr=sd, color=c, edgecolor=c, lw=0.3,
           error_kw=dict(lw=S.LW, capsize=1.5))
ax.axhline(0, color="0.4", lw=S.AXLW)
ax.set_xticks([0, 1]); ax.set_xticklabels(["tension", "compression"])
ax.set_ylabel("Local strain per Ca neighbour (%)")
ax.set_ylim(-13, 1.5)

# (d) tensile stress-strain at 1 K/ps
ax = axes[3]
e, s = D.curve("tensile", 0, 2, 1)
ax.plot(e * 100, s, color=SUN, lw=S.LW, label="Sun et al.")
p = "/home/claude/jang_res/runs_jang/mechanics/tensile_jang_R2_s2/tensile_curve.txt"
E, Ss = [], []
for ln in open(p):
    f = ln.split()
    if len(f) == 2:
        try: E.append(float(f[0])); Ss.append(float(f[1]))
        except ValueError: pass
ax.plot(np.array(E) * 100, Ss, color=JANG, lw=S.LW, dashes=S.DASHES[1], label="Jang et al.")
ax.set_xlabel("Strain (%)"); ax.set_ylabel("Tensile stress (GPa)")
ax.set_xlim(0, 20); ax.set_ylim(0, 1.45)
ax.legend(loc="lower right", fontsize=S.BASE_PT - 1.5)

for a, t in zip(axes, "abcd"):
    S.panel_label(a, f"({t})")
fig.tight_layout(pad=0.35)
print("figxpot", S.save(fig, "FigX_cross_potential"))
