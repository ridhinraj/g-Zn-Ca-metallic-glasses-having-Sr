import sys; sys.path.insert(0, "/home/claude/work")
import numpy as np, jncs_style as S
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
S.apply()
fig, ax = S.figure(S.W_DOUBLE, S.W_DOUBLE * 0.38)
ax.set_xlim(0, 100); ax.set_ylim(0, 46); ax.axis("off")
TEAL, ORANGE, GREEN, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#8E44AD", "#444444"
H = 18.5

def box(x, y, w, title, lines, fc, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, H, boxstyle="round,pad=0.4",
                                lw=0.5, facecolor=fc, edgecolor=ec))
    ax.text(x + w / 2, y + H - 2.2, title, ha="center", va="top",
            fontsize=S.BASE_PT, fontweight="bold", color=ec)
    for i, t in enumerate(lines):
        ax.text(x + w / 2, y + H - 5.3 - i * 2.55, t, ha="center", va="top",
                fontsize=S.BASE_PT - 1.0, color="black")

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=5, lw=0.5, color=GREY,
                                 shrinkA=0, shrinkB=0))

Y1, Y2 = 26.5, 4.0
box(1, Y1, 20, "Build", ["55,296 atoms, fcc scaffold",
                         "7 compositions, 3 seeds",
                         r"Mg$_{67}$Zn$_{30}$(Ca,Sr)$_{2.75}$",
                         "0 to 2.07 at.% Sr"], "#EAF2F8", TEAL)
arrow(21.4, Y1 + H / 2, 25.6, Y1 + H / 2)
box(26, Y1, 18, "Melt", ["heat 300 → 1400 K, 50 ps",
                         "hold 1400 K, 100 ps",
                         "NPT, zero pressure"], "#EAF2F8", TEAL)
arrow(44.4, Y1 + H / 2, 48.6, Y1 + H / 2)
box(49, Y1, 21, "Quench", [r"1400 → 300 K, NPT",
                           r"10 K/ps   (10$^{13}$ K/s)",
                           r"1 K/ps    (10$^{12}$ K/s)",
                           r"0.1 K/ps  (10$^{11}$ K/s)",
                           "63 glasses"], "#FDEBD8", ORANGE)
arrow(70.4, Y1 + H / 2, 74.6, Y1 + H / 2)
box(75, Y1, 20, "Relax", ["50 ps NPT, 300 K",
                          "50 ps NVT, 300 K",
                          "reference configuration"], "#FDEBD8", ORANGE)
arrow(85, Y1 - 0.4, 85, Y2 + H + 0.4)
box(75, Y2, 20, "Deform", ["uniaxial, 310 K",
                           r"$\dot\varepsilon$ = 10$^{9}$ s$^{-1}$, to 20%",
                           "tension and compression",
                           "126 stress–strain curves",
                           r"rate series 10$^{8}$–10$^{10}$ s$^{-1}$"],
    "#E8F6F0", GREEN)
arrow(74.6, Y2 + H / 2, 70.4, Y2 + H / 2)
box(47, Y2, 23, "Per-atom analysis", ["Falk–Langer local strain",
                                      "Voronoi, 1% face threshold",
                                      "free volume",
                                      "virial stress per atom",
                                      "Sr / Ca neighbour counts"],
    "#E8F6F0", GREEN)
arrow(46.6, Y2 + H / 2, 42.4, Y2 + H / 2)
box(20, Y2, 22, "Outcome", ["Sr: +6 to +8% strength",
                            "cooling rate: 5× larger",
                            "Sr stiffens its neighbourhood",
                            r"−12% local strain, +11% load"],
    "#F3EAF5", PURPLE)
ax.text(50, 0.4, "Thermal history is varied over two decades so that the composition "
                 "effect can be separated from it",
        ha="center", va="bottom", fontsize=S.BASE_PT - 1.0, color=GREY, style="italic")
print("schematic", S.save(fig, "Fig0_schematic"))
