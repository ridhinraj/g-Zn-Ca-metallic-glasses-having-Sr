#!/usr/bin/env python3
"""Make 3-type (Mg Zn Ca) data files from the Sr-free x0 configurations.

The main-series data files declare 4 atom types because the Sr series shares
one builder, but x0 contains no Sr atoms. The Jang Mg-Zn-Ca potential has
only three elements, so the vestigial fourth type is removed here rather
than mapped to NULL.

Type convention is unchanged: 1 = Mg, 2 = Zn, 3 = Ca.
"""
import sys, os, re

SRC = "configs/for_mechanics/x0_R1_s{s}.data"
DST = "configs_jang/start_s{s}.data"
MASS = {1: 24.305, 2: 65.38, 3: 40.078}

os.makedirs("configs_jang", exist_ok=True)
for s in (1, 2, 3):
    src, dst = SRC.format(s=s), DST.format(s=s)
    if not os.path.exists(src):
        sys.exit("missing %s" % src)
    lines = open(src).read().split("\n")
    out, i, n4 = [], 0, 0
    while i < len(lines):
        ln = lines[i]
        if re.match(r"^\s*4\s+atom types\s*$", ln):
            out.append("3 atom types")
        elif ln.strip() == "Masses":
            out.append(ln); out.append("")
            for t in (1, 2, 3):
                out.append("%d %s" % (t, MASS[t]))
            out.append("")          # LAMMPS needs a blank line before the next section
            # skip the original mass lines and the blank lines around them
            i += 1
            while i < len(lines) and (lines[i].strip() == "" or
                                      re.match(r"^\s*[1-4]\s+[\d.]+\s*$", lines[i])):
                i += 1
            continue
        else:
            f = ln.split()
            if len(f) >= 5 and f[0].isdigit() and f[1] == "4":
                n4 += 1          # drop any stray Sr atom (there should be none)
                i += 1
                continue
            out.append(ln)
        i += 1
    if n4:
        sys.exit("ERROR: %s contains %d type-4 atoms; not a Sr-free config" % (src, n4))
    open(dst, "w").write("\n".join(out))
    counts = {}
    for ln in out:
        f = ln.split()
        if len(f) >= 5 and f[0].isdigit() and f[1] in "123":
            counts[f[1]] = counts.get(f[1], 0) + 1
    tot = sum(counts.values())
    print("%s -> %s : %d atoms  Mg %.2f%%  Zn %.2f%%  Ca %.2f%%" % (
        src, dst, tot,
        100 * counts.get("1", 0) / tot,
        100 * counts.get("2", 0) / tot,
        100 * counts.get("3", 0) / tot))
