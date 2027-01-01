"""Which frequency and which entry carry the error at the probes / away from extrema? python where.py board [key=cur] [passes=0,3,6]"""
import glob, pathlib, sys
import numpy as np
import ana, h
name = sys.argv[1]
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
want = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0, 3, 6]
lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
ref, rc, hz = ana.load_ref(name, lv[-1])
d, r = ana.load_run(name, key)
z, cells = d[f"z_{r}"], d[f"cells_{r}"]
idx = ana.probe_idx(hz)
n = ref.shape[1]
print(f"{name} {key}: probes at " + " ".join(f"{hz[i]/1e6:.1f}" for i in idx) + " MHz; reference pitch/" + str(lv[-1]))
print("reference at the probes: |Z11| " + " ".join(f"{abs(ref[i, 0, 0]):.4g}" for i in idx) + (" |Z12| " + " ".join(f"{abs(ref[i, 0, 1]):.4g}" for i in idx) if n > 1 else ""))
# slope of |Z11| at the probes: d ln|Z| / d ln f from the reference sweep
ln = np.log(hz)
for a in range(min(n, 2)):
    s = np.gradient(np.log(abs(ref[:, a, a])), ln)
    print(f"d ln|Z{a+1}{a+1}| / d ln f at the probes: " + " ".join(f"{s[i]:+.1f}" for i in idx))
for p in want:
    if p >= len(cells):
        continue
    e = np.linalg.norm(z[p] - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))
    rel = abs(z[p] - ref) / abs(ref)
    print(f"pass {p} cells {cells[p]}: Frobenius error % at the probes " + " ".join(f"{100*e[i]:.3f}" for i in idx) + " | relative entry errors % at the worst probe: " + " ".join(f"Z{a+1}{b+1} {100*rel[idx[int(np.argmax(e[idx]))], a, b]:.3f}" for a in range(n) for b in range(a, n)) )
    # phase and magnitude parts of Z11 error at the worst probe
    k = idx[int(np.argmax(e[idx]))]
    q = z[p][k, 0, 0] / ref[k, 0, 0]
    print(f"        worst probe {hz[k]/1e6:.1f} MHz: Z11/Z11ref magnitude {100*(abs(q)-1):+.3f} %, phase {np.degrees(np.angle(q)):+.3f} deg")
