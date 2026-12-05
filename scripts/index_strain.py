import glob, os, re, numpy as np, json
roots = ["/home/claude/data/strain_npz_c1","/home/claude/data/strain_npz_c2","/home/claude/data/strain_npz_c3",
         "/home/claude/data/strain_npz_s23_c1","/home/claude/data/strain_npz_s23_c2","/home/claude/data/strain_npz_s23_c3",
         "/mnt/user-data/uploads"]
idx={}
for r in roots:
    for p in glob.glob(os.path.join(r,"**","*.npz"), recursive=True):
        b=os.path.basename(p)
        m=re.search(r"(tensile|comp)_x(\d)_R(\d)_s(\d)", b)
        if not m: continue
        try: z=np.load(p, allow_pickle=True); fl=set(z.files)
        except Exception: continue
        if not any(k.startswith("eta_") for k in fl): continue
        key=(m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)))
        idx.setdefault(key, p)
print("strain npz with eta:", len(idx))
for k in sorted(idx): print(" ", k, os.path.basename(idx[k]))
json.dump({"|".join(map(str,k)):v for k,v in idx.items()}, open("/home/claude/work/strain_index.json","w"), indent=0)
