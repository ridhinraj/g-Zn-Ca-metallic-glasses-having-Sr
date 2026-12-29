"""Fig. S2: local von Mises strain in the 442,368-atom glasses at 10% and 20% tension.
Reads tables/size_check_strain_fields.npz and tables/size_check_strain.csv (scripts/size_check.py --dumps)."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
import jncs_style as S

ROOT = Path(__file__).resolve().parents[1]
S.apply()
F = np.load(ROOT / "tables" / "size_check_strain_fields.npz")
C = pd.read_csv(ROOT / "tables" / "size_check_strain.csv")
fig = S.plt.figure(figsize=(S.W_DOUBLE, S.W_DOUBLE * 0.62))
pw, ph, bot = 0.18, 0.80, 0.09
xs = [0.07, 0.07 + pw + 0.01, 0.535, 0.535 + pw + 0.01]
axs = [fig.add_axes([x, bot, pw, ph]) for x in xs]
caxs = [fig.add_axes([xs[1] + pw + 0.012, bot, 0.013, ph]), fig.add_axes([xs[3] + pw + 0.012, bot, 0.013, ph])]
for g, strain in enumerate((10, 20)):
    vals = np.concatenate([F[f"{k}_{strain}"].ravel() for k in ("Sr0", "Sr2.07")])
    vmin, vmax = np.percentile(vals, [2, 98])
    for j, k in enumerate(("Sr0", "Sr2.07")):
        a = axs[2 * g + j]; L = F[f"{k}_{strain}_L"]
        im = a.imshow(F[f"{k}_{strain}"], origin="lower", extent=(0, L[0], 0, L[2]), cmap="inferno", vmin=vmin, vmax=vmax,
                      interpolation="bilinear", aspect="auto", rasterized=True)
        c = C[(C["mode"] == "tensile") & (C.glass == k) & (C.strain_pct == strain)].contrast_C.iloc[0]
        a.set_xlim(0, 215); a.set_ylim(0, 512)
        a.set_title(f"{k}, {strain}% strain\n$C$ = {c:.3f}", loc="right")
        a.set_xticks([0, 100, 200]); a.set_xlabel(r"$x$ ($\mathrm{\AA}$)")
        if 2 * g + j == 0:
            a.set_ylabel(r"$z$, loading axis ($\mathrm{\AA}$)")
        if j == 1:
            a.set_yticklabels([])
        a.text(0.0, 1.015, "(" + "abcd"[2 * g + j] + ")", transform=a.transAxes, ha="left", va="bottom",
               fontsize=S.BASE_PT + 0.5, fontweight="bold")
    cb = fig.colorbar(im, cax=caxs[g]); cb.set_label(r"local von Mises strain $\eta$")
print("figS2", S.save(fig, "FigS2_large_box_strain", kind="combination", outdir=str(ROOT / "figures")))
