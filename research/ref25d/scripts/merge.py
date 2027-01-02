"""python merge.py TAG CASE: join the frequency blocks out/TAG_CASE_first_last.npz into out/TAG_CASE.npz."""
import glob, os, sys
import numpy as np
import cases

tag, name = sys.argv[1:3]
parts = sorted(glob.glob(f"{cases.ROOT}/out/{tag}_{name}_*_*.npz"), key=lambda p: int(p.rsplit("_", 2)[1]))
data = [np.load(p) for p in parts]
f = np.concatenate([d["f"] for d in data])
assert len(f) == len(cases.F) and np.allclose(f, cases.F), (len(f), parts)
extra = {k: str(data[0][k]) for k in data[0].files if k not in ("f", "z", "seconds")}
np.savez(f"{cases.ROOT}/out/{tag}_{name}.npz", f=f, z=np.concatenate([d["z"] for d in data]), seconds=sum(float(d["seconds"]) for d in data), **extra)
for p in parts:
    os.remove(p)
print(f"merged {tag}_{name}: {len(parts)} blocks, {sum(float(d['seconds']) for d in data):.0f} s, {extra}")
