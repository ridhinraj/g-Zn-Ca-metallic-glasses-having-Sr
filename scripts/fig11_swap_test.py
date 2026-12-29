"""Fig. 11: chemical-swap test. Reads tables/swap_test_values.csv (scripts/swap_test.py)."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
import jncs_style as S
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
S.apply()
V = pd.read_csv(ROOT / "tables" / "swap_test_values.csv")
ORDER = ["k0", "c2s", "s2c", "k3"]
TICK = {"k0": "Sr0\ncontrol", "c2s": "Sr on\nSr0", "s2c": "Ca on\nSr2.07", "k3": "Sr2.07\ncontrol"}
LEG = {"k0": "Sr0 control", "c2s": "Sr labels on Sr0 structure", "s2c": "Ca labels on Sr2.07 structure", "k3": "Sr2.07 control"}
COL = {"k0": S.COLORS[1], "c2s": "#7FA9CF", "s2c": "#EBAE80", "k3": S.COLORS[2]}
rng = np.random.default_rng(1)

fig, ax = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.33, ncols=3, gridspec_kw=dict(width_ratios=[1.3, 1, 1.1]),
                   layout="constrained")
a = ax[0]
for i, v in enumerate(ORDER):
    d = V[V.glass == v]
    for off, c, mk in ((-0.17, "peak_tensile", "o"), (0.17, "peak_comp", "s")):
        a.plot(i + off + rng.uniform(-0.04, 0.04, len(d)), d[c], mk, ls="none", color=COL[v], mec="k", ms=3.2)
        a.hlines(d[c].mean(), i + off - 0.12, i + off + 0.12, color="k", lw=1.0)
a.set_xticks(range(4)); a.set_xticklabels([TICK[v] for v in ORDER]); a.tick_params(axis="x", which="both", top=False)
a.set_ylabel("Peak stress (GPa)"); a.set_ylim(0.95, 1.78); a.set_xlim(-0.6, 3.6)
a.legend(handles=[Line2D([], [], marker="o", ls="", color="0.6", mec="k", label="Tension"),
                  Line2D([], [], marker="s", ls="", color="0.6", mec="k", label="Compression")], loc="upper left",
         bbox_to_anchor=(0.06, 1.0))
S.panel_label(a, "(a)")
b = ax[1]
for i, v in enumerate(ORDER):
    d = V[V.glass == v]
    b.plot(i + rng.uniform(-0.08, 0.08, len(d)), d.full_ico_pct, "o", ls="none", color=COL[v], mec="k", ms=3.2)
    b.hlines(d.full_ico_pct.mean(), i - 0.2, i + 0.2, color="k", lw=1.0)
b.set_xticks(range(4)); b.set_xticklabels([TICK[v] for v in ORDER]); b.tick_params(axis="x", which="both", top=False)
b.set_ylabel(r"Full $\langle 0,0,12,0\rangle$ (%)"); b.set_xlim(-0.6, 3.6); b.set_ylim(0.55, 1.05)
S.panel_label(b, "(b)")
c = ax[2]
for v in ORDER:
    d = V[V.glass == v]
    c.plot(d.full_ico_pct, d.peak_tensile, "o", ls="none", color=COL[v], mec="k", ms=3.4, label=LEG[v])
rho, p = stats.spearmanr(V.full_ico_pct, V.peak_tensile)
c.text(0.97, 0.04, f"Spearman ρ = {rho:.2f}\np = {p:.2f}, n = {len(V)}", transform=c.transAxes, ha="right", va="bottom")
c.set_xlabel(r"Full $\langle 0,0,12,0\rangle$ (%)"); c.set_ylabel("Tensile peak stress (GPa)")
c.set_xlim(0.58, 1.03); c.set_ylim(1.03, 1.58)
c.legend(loc="upper left", bbox_to_anchor=(0.07, 1.0), handletextpad=0.2)
S.panel_label(c, "(c)")
print("fig11", S.save(fig, "Fig11_swap_test", kind="combination", outdir=str(ROOT / "figures")))
