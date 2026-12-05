"""Re-extract Tg for all 63 glasses from every quench log available.

Pools three sources:
  qlogs_raw/            97 logs from the 2026-11-30 cluster tarball
  data/thermo_pack_*/runs/<run>/quench.log
  data/thermo_pack_*/master_analysis/quench_<run>.log
Picks, per run, the thermo table with the widest 300-900 K coverage, after
de-interleaving logs that two jobs wrote concurrently.
"""
import os, re, sys, glob
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from jncs_data import two_line_tg

RUN = re.compile(r"x([0-6])_R([123])_s([123])")
POOL = ["/home/claude/qlogs_raw", "/home/claude/data"]


def find_logs():
    """run key -> list of candidate log paths."""
    out = {}
    for root in POOL:
        for d, _, fs in os.walk(root):
            for f in fs:
                if not f.endswith(".log"):
                    continue
                if not (f.startswith("quench") or f == "quench.log"):
                    continue
                p = os.path.join(d, f)
                m = RUN.search(p)
                if m:
                    out.setdefault("x%s_R%s_s%s" % m.groups(), []).append(p)
    return out


def read_tables(path):
    """Every Step...  block in the log, as a list of DataFrames."""
    blocks, hdr, rows = [], None, []
    with open(path, errors="ignore") as fh:
        for line in fh:
            t = line.split()
            if t[:1] == ["Step"]:
                if hdr and rows:
                    blocks.append(pd.DataFrame(rows, columns=hdr))
                hdr, rows = t, []
                continue
            if hdr is None:
                continue
            if len(t) == len(hdr):
                try:
                    rows.append([float(v) for v in t])
                except ValueError:
                    if rows:
                        blocks.append(pd.DataFrame(rows, columns=hdr))
                    hdr, rows = None, []
            elif rows:
                blocks.append(pd.DataFrame(rows, columns=hdr))
                hdr, rows = None, []
    if hdr and rows:
        blocks.append(pd.DataFrame(rows, columns=hdr))
    return [b for b in blocks if {"Temp", "Volume"} <= set(b.columns) and len(b) > 10]


def deinterleave(df):
    """Two jobs writing one file -> duplicate Step values. Keep the longest
    monotonically increasing run of Step, which is one job's own output."""
    if "Step" not in df.columns:
        return df
    st = df.Step.values
    best, cur = (0, 0), [0]
    for i in range(1, len(st)):
        if st[i] > st[i - 1]:
            cur.append(i)
        else:
            if len(cur) > best[1] - best[0]:
                best = (cur[0], cur[-1] + 1)
            cur = [i]
    if len(cur) > best[1] - best[0]:
        best = (cur[0], cur[-1] + 1)
    return df.iloc[best[0]:best[1]] if best[1] > best[0] else df


def span(df):
    """How much of the 300-900 K window the table covers, and the counts the
    two-line fit needs."""
    T = df.Temp.values
    g = ((T >= 300) & (T <= 400)).sum()
    l = ((T >= 700) & (T <= 900)).sum()
    return g, l, float(T.min()), float(T.max()), len(df)


def best_table(paths):
    """The candidate table with the most usable glass+liquid points."""
    best, meta = None, None
    for p in paths:
        for b in read_tables(p):
            for cand, how in ((b, "raw"), (deinterleave(b), "deinterleaved")):
                g, l, tmin, tmax, n = span(cand)
                if g < 3 or l < 3:
                    continue
                score = min(g, l)
                if best is None or score > best[0]:
                    best = (score, cand)
                    meta = dict(path=p, how=how, n_glass=g, n_liq=l,
                                Tmin=tmin, Tmax=tmax, n=n)
    return (best[1] if best else None), meta


def main():
    logs = find_logs()
    rows = []
    for x in range(7):
        for R in (1, 2, 3):
            for s in (1, 2, 3):
                k = "x%d_R%d_s%d" % (x, R, s)
                paths = logs.get(k, [])
                tbl, meta = best_table(paths)
                rec = dict(run=k, x=x, R=R, seed=s, n_logs=len(paths))
                if tbl is None:
                    rec.update(Tg=np.nan, note="no usable table")
                else:
                    fit = two_line_tg(tbl.Temp.values, tbl.Volume.values)
                    rec.update(Tg=(fit[0] if fit else np.nan), **meta)
                    rec["path"] = os.path.relpath(meta["path"], "/home/claude")
                rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv("/home/claude/out/tg_refit.csv", index=False)
    return df


if __name__ == "__main__":
    d = main()
    print("Tg recovered: %d / 63" % d.Tg.notna().sum())
    print()
    for R in (1, 2, 3):
        sub = d[d.R == R]
        print("R%d  %d/21" % (R, sub.Tg.notna().sum()))
    print()
    print(d[d.Tg.isna()][["run", "n_logs", "note"]].to_string(index=False))
