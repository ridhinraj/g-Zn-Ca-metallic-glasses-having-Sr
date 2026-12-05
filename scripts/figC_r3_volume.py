"""Specific volume at 300 K vs Sr content, 0.1 K/ps, all 21 glasses.
Plus the cooling-rate dependence of the Tg-Sr slope."""
import os, sys, collections
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
import matplotlib.pyplot as plt
import jncs_style as S
import jncs_data as D
from jncs_data import SR, SR_ORDER

N = 55296
d = collections.defaultdict(list)
sr, vv = [], []
for ln in open("/home/claude/out/r3_box.txt"):
    k, lo, hi = ln.split()
    L = float(hi) - float(lo)
    v = L ** 3 / N
    x = int(k[1])
    d[x].append(v); sr.append(SR[x]); vv.append(v)
sr = np.array(sr); vv = np.array(vv)
reg = stats.linregress(sr, vv)

m = D.master()
rates, slopes, errs = [], [], []
for R in (1, 2, 3):
    s = m[m.R == R].dropna(subset=["Tg_fw"])
    rr = stats.linregress(s.Sr, s.Tg_fw)
    rates.append(D.RATE_KPS[R]); slopes.append(rr.slope); errs.append(rr.stderr)

fig, ax = plt.subplots(1, 2, figsize=(S.W_DOUBLE, 0.40 * S.W_DOUBLE))

a = ax[0]
xs = np.array([SR[x] for x in SR_ORDER])
mu = np.array([np.mean(d[x]) for x in SR_ORDER])
sd = np.array([np.std(d[x], ddof=1) for x in SR_ORDER])
xf = np.linspace(-0.05, 2.15, 50)
a.plot(xf, reg.intercept + reg.slope * xf, "-", lw=S.LW, color=S.COLORS[0], zorder=1)
a.errorbar(xs, mu, yerr=sd, fmt=S.MARKERS[0], ms=3.0, lw=S.LW, capsize=1.6,
           color=S.COLORS[0], mfc="white", mew=S.LW, zorder=3)
a.scatter(sr, vv, s=2.0, color=S.COLORS[0], alpha=0.35, zorder=2, linewidths=0)
a.set_xlabel("Sr content (at.%)")
a.set_ylabel(r"Specific volume at 300 K ($\mathrm{\AA^3\,atom^{-1}}$)")
a.set_xlim(-0.08, 2.18)
a.text(0.055, 0.82, "slope = %+.4f $\\mathrm{\\AA^3}$/at.%%\n$r$ = %.3f, $p$ = %.0e" %
       (reg.slope, reg.rvalue, reg.pvalue), transform=a.transAxes,
       va="top", ha="left", fontsize=S.BASE_PT - 1)
S.panel_label(a, "a")

b = ax[1]
b.errorbar(rates, slopes, yerr=errs, fmt=S.MARKERS[1], ms=3.0, lw=S.LW,
           capsize=1.6, color=S.COLORS[1], mfc="white", mew=S.LW)
b.axhline(0.0, color="0.6", lw=S.AXLW, ls=(0, (3, 2)), zorder=0)
b.set_xscale("log")
b.set_xlabel(r"Cooling rate (K ps$^{-1}$)")
b.set_ylabel(r"$\mathrm{d}T_\mathrm{g}/\mathrm{d}c_\mathrm{Sr}$ (K per at.%)")
b.invert_xaxis()
b.set_xticks([10, 1, 0.1])
b.set_xticklabels(["10", "1", "0.1"])
b.minorticks_off()
S.panel_label(b, "b")

fig.tight_layout(pad=0.3)
S.save(fig, "FigC_r3_volume", kind="line")

import pandas as pd
pd.DataFrame({"Sr_at_pct": xs, "V_per_atom_A3": mu, "sd": sd,
              "n": [len(d[x]) for x in SR_ORDER],
              "label": ["x%d" % x for x in SR_ORDER]}).to_csv(
    "/home/claude/out/r3_specific_volume.csv", index=False)
pd.DataFrame({"rate_kps": rates, "dTg_dSr": slopes, "stderr": errs}).to_csv(
    "/home/claude/out/tg_slope_vs_rate.csv", index=False)
print("slope %+.4f +/- %.4f  r=%.4f  p=%.3e" % (reg.slope, reg.stderr, reg.rvalue, reg.pvalue))
