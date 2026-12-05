import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S, jncs_data as D, jncs_atoms as A
from scipy.ndimage import gaussian_filter
S.apply()

SLAB = 20.0      # Angstrom slab thickness sliced along y
CELL = 2.5       # Angstrom binning before smoothing
SIGMA = 1.6      # Gaussian smoothing, in cells (~4 A)

fig, axes = S.figure(S.W_1P5, S.W_1P5 * 0.64, nrows=2, ncols=2,
                     layout="constrained")
panels = [(0, "tensile"), (3, "tensile"), (0, "comp"), (3, "comp")]

fields, metas = [], []
for x, mode in panels:
    d = A.load_strain(mode, x, 2, 1)
    if d is None:
        fields.append(None); metas.append(None); continue
    pos, L, eta = d["pos"], d["L"], d["eta"]
    sel = np.abs(pos[:, 1] - L[1] / 2.0) < SLAB / 2.0
    nx, nz = int(L[0] / CELL), int(L[2] / CELL)
    ix = np.clip((pos[sel, 0] / L[0] * nx).astype(int), 0, nx - 1)
    iz = np.clip((pos[sel, 2] / L[2] * nz).astype(int), 0, nz - 1)
    flat = ix * nz + iz
    tot = np.bincount(flat, weights=eta[sel], minlength=nx * nz).reshape(nx, nz)
    cnt = np.bincount(flat, minlength=nx * nz).reshape(nx, nz).astype(float)
    # smooth numerator and denominator together so empty cells do not bias
    f = gaussian_filter(tot, SIGMA, mode="wrap") / np.maximum(
        gaussian_filter(cnt, SIGMA, mode="wrap"), 1e-9)
    fields.append(f.T)                       # rows = z, cols = x
    metas.append((x, mode, L, A.grid_contrast(pos, L, eta)[0]))

vals = np.concatenate([f.ravel() for f in fields if f is not None])
vmin, vmax = np.percentile(vals, [2, 98])

for ax, f, meta in zip(axes.ravel(), fields, metas):
    if f is None:
        ax.set_axis_off(); continue
    x, mode, L, contrast = meta
    im = ax.imshow(f, origin="lower", extent=(0, L[0], 0, L[2]),
                   cmap="inferno", vmin=vmin, vmax=vmax,
                   interpolation="bilinear", rasterized=True)
    ax.set_aspect("equal")
    ax.set_xticks([0, 50, 100]); ax.set_yticks([0, 50, 100])
    ax.tick_params(colors="white", which="both")
    for sp in ax.spines.values():
        sp.set_color("0.2")
    ax.set_title(f"{D.LABEL[x]}, "
                 + ("tension" if mode == "tensile" else "compression"), pad=2,
                 color="black")
    ax.annotate(rf"$C$ = {contrast:.3f}", (0.97, 0.035),
                xycoords="axes fraction", ha="right", va="bottom",
                color="white", fontsize=S.BASE_PT - 1.0)
for ax in axes[1]:
    ax.set_xlabel(r"$x$ ($\mathrm{\AA}$)", color="black")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$z$ ($\mathrm{\AA}$)", color="black")
for ax in axes.ravel():
    ax.xaxis.label.set_color("black"); ax.yaxis.label.set_color("black")
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_color("black")
cb = fig.colorbar(im, ax=axes, fraction=0.035, pad=0.015)
cb.set_label(r"local von Mises strain $\eta$ at 20% strain")
cb.outline.set_linewidth(S.AXLW); cb.ax.tick_params(width=S.AXLW, length=1.8)
for ax, t in zip(axes.ravel(), "abcd"):
    S.panel_label(ax, f"({t})", color="white")
print("field range", round(vmin, 3), round(vmax, 3),
      "| contrasts", [round(m[3], 3) for m in metas if m])
print("fig05", S.save(fig, "Fig5_strain_maps", kind="combination"))
