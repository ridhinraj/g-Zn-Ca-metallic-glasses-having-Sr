"""Fig. S1: stress-strain curves of the 442,368-atom glasses over the 55,296-atom seeds (size_check/)."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.signal import savgol_filter
import jncs_style as S
from matplotlib.lines import Line2D
from size_check import load

ROOT = Path(__file__).resolve().parents[1]
SC = ROOT / "size_check"
S.apply()
COL = {0: S.COLORS[1], 3: S.COLORS[2]}
fig, ax = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.38, ncols=2, sharey=True, layout="constrained")
for a, mode, fn, title in ((ax[0], "tensile", "tensile_curve.txt", "Tension"),
                           (ax[1], "comp", "compression_curve.txt", "Compression")):
    for x in (0, 3):
        for s in (1, 2, 3):
            p = SC / "small_box_curves" / f"{mode}_x{x}_R2_s{s}" / fn
            if p.exists():
                e, y = load(p); a.plot(e * 100, savgol_filter(y, 201, 2), color=COL[x], lw=0.5, alpha=0.45)
        e, y = load(SC / "runs" / "mechanics_big" / f"{mode}_xbig{x}_R2_s1" / fn)
        a.plot(e * 100, savgol_filter(y, 201, 2), color=COL[x], lw=1.5)
    a.set_title(title); a.set_xlabel("Engineering strain (%)"); a.set_xlim(0, 20.5); a.set_ylim(-0.05, 1.75)
ax[0].set_ylabel("Stress (GPa)")
ax[1].legend(handles=[Line2D([], [], color=COL[0], lw=1.5, label="Sr0"), Line2D([], [], color=COL[3], lw=1.5, label="Sr2.07"),
                      Line2D([], [], color="0.3", lw=1.5, label="442,368 atoms (1 glass)"),
                      Line2D([], [], color="0.3", lw=0.5, alpha=0.5, label="55,296 atoms (seeds)")], loc="lower right")
S.panel_label(ax[0], "(a)"); S.panel_label(ax[1], "(b)")
print("figS1", S.save(fig, "FigS1_size_check", kind="line", outdir=str(ROOT / "figures")))
