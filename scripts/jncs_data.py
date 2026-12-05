"""Data loaders shared by the figure scripts. Paths are data-only; no code is
imported from the extracted archives."""
import glob, os, numpy as np, pandas as pd
from scipy.signal import savgol_filter

UP = "/mnt/user-data/uploads"
DATA = "/home/claude/data"
_CP = os.path.join(DATA, "status_curves_p240247mt")
CURVE_ROOTS = [os.path.join(_CP, "runs", "mechanics"),
               os.path.join(_CP, "for calcualtion", "Run", "mechanics")]
CURVES = CURVE_ROOTS[0]
RATE_DIRS = [os.path.join(DATA, d, "runs", "rate_series")
             for d in ("rate_c1", "rate_c2", "rate8_c1", "rate8_c2")]
HEAT = os.path.join(DATA, "heat_c3", "runs", "heating")
QUENCH = os.path.join(DATA, "thermo_pack_p240247mt", "master_analysis")

RATE_LABEL = {1: "10 K/ps", 2: "1 K/ps", 3: "0.1 K/ps"}
RATE_KPS = {1: 10.0, 2: 1.0, 3: 0.1}
# measured Sr content, at.% (Table 1), keyed by composition label number
SR = {0: 0.000, 4: 0.363, 1: 0.673, 5: 1.010, 2: 1.347, 6: 1.707, 3: 2.066}
CA = {0: 2.746, 4: 2.404, 1: 2.076, 5: 1.719, 2: 1.365, 6: 1.013, 3: 0.672}
SR_ORDER = [0, 4, 1, 5, 2, 6, 3]           # ascending Sr


def _u(pattern):
    hits = sorted(glob.glob(os.path.join(UP, pattern)))
    if not hits:
        raise FileNotFoundError(pattern)
    return hits[0]


def master():
    """Per-run summary of all 63 glasses (peaks, moduli, flow, Voronoi, Tg)."""
    df = pd.read_csv(_u("*master63_tg.csv"))
    df["rate_kps"] = df["R"].map(RATE_KPS)
    df["rate_label"] = df["R"].map(RATE_LABEL)
    df["Sr"] = df["x"].map(SR)
    df["Ca"] = df["x"].map(CA)
    return df


def voronoi():
    frames = [pd.read_csv(p) for p in sorted(glob.glob(os.path.join(UP, "*Voronoi_summary*.csv")))
              if os.path.getsize(p) > 100]
    df = pd.concat(frames, ignore_index=True).drop_duplicates("run")
    meta = df["run"].str.extract(r"x(?P<x>\d)_R(?P<R>\d)_s(?P<seed>\d)").astype(int)
    df = pd.concat([df, meta], axis=1)
    df["Sr"] = df["x"].map(SR)
    df["rate_label"] = df["R"].map(RATE_LABEL)
    return df


def curve(mode, x, R, seed, root=None):
    """Read one stress-strain curve. mode is 'tensile' or 'comp'."""
    fn = ("tensile" if mode == "tensile" else "compression") + "_curve.txt"
    for r in ([root] if root else CURVE_ROOTS):
        p = os.path.join(r, f"{mode}_x{x}_R{R}_s{seed}", fn)
        if os.path.exists(p):
            a = np.loadtxt(p, comments="#", skiprows=1)
            return a[:, 0], a[:, 1]
    return None


def rate_curve(mode, x, etag, seed=1):
    """Curve from the strain-rate series (etag 8 or 10)."""
    sub = "tensile" if mode == "tensile" else "compression"
    for root in RATE_DIRS:
        p = os.path.join(root, f"{sub}_x{x}_R3_s{seed}_e{etag}", f"{sub}_curve.txt")
        if os.path.exists(p):
            a = np.loadtxt(p, comments="#", skiprows=1)
            return a[:, 0], a[:, 1]
    return None


def mech(eps, sig, win=201, order=2, mod_lo=0.003, mod_hi=0.02, flow_lo=0.15):
    """Peak, Young's modulus and flow stress, exactly as Methods 2.3 defines them."""
    w = min(win, len(sig) - (1 - len(sig) % 2))
    if w % 2 == 0:
        w -= 1
    sm = savgol_filter(sig, w, order)
    peak = float(np.max(sm))
    eps_peak = float(eps[int(np.argmax(sm))])
    m = (eps >= mod_lo) & (eps <= mod_hi)
    E = float(np.polyfit(eps[m], sig[m], 1)[0]) if m.sum() > 2 else np.nan
    f = eps > flow_lo
    flow = float(np.mean(sig[f])) if f.sum() else np.nan
    return dict(peak=peak, eps_peak=eps_peak, E=E, flow=flow, smooth=sm)


def heating(x):
    p = os.path.join(HEAT, f"x{x}_R2_s1", "heat_thermo.csv")
    return pd.read_csv(p, sep=r"\s+")


def quench_thermo(x, R, seed):
    """Thermo table from a LAMMPS quench log (Step Temp PotEng ... Volume Density ...)."""
    p = os.path.join(QUENCH, f"quench_x{x}_R{R}_s{seed}.log")
    if not os.path.exists(p):
        return None
    rows, hdr, on = [], None, False
    with open(p, errors="ignore") as fh:
        for line in fh:
            t = line.split()
            if t[:1] == ["Step"]:
                hdr, on = t, True
                continue
            if on:
                if len(t) == len(hdr):
                    try:
                        rows.append([float(v) for v in t])
                    except ValueError:
                        on = False
                else:
                    on = False
    if not rows:
        return None
    return pd.DataFrame(rows, columns=hdr)


def two_line_tg(T, V, glass=(300, 400), liquid=(700, 900)):
    """Tg as the intersection of a glass-range and a liquid-range straight line."""
    g = (T >= glass[0]) & (T <= glass[1])
    l = (T >= liquid[0]) & (T <= liquid[1])
    if g.sum() < 3 or l.sum() < 3:
        return None
    ag, bg = np.polyfit(T[g], V[g], 1)
    al, bl = np.polyfit(T[l], V[l], 1)
    return float((bl - bg) / (ag - al)), (ag, bg), (al, bl)


# Publication labels: compositions named by measured Sr content, because the
# archive run IDs (x0..x6) are not ordered by Sr and have caused errors.
LABEL = {0: "Sr0", 4: "Sr0.36", 1: "Sr0.67", 5: "Sr1.01",
         2: "Sr1.35", 6: "Sr1.71", 3: "Sr2.07"}
