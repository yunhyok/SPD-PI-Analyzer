"""The private copy with no switch set must give the shipped program's numbers (band and bga boards, short)."""
import subprocess, sys
import numpy as np
CODE = '''
import sys, numpy as np
sys.path.insert(0, sys.argv[1])
from pi_analyzer import api
hz = np.array([1e3, 1e6, 3e7, 1e8, 1e9, 2e9])
for b in ("e2_band_short", "e2_bga_short", "e2_band_open"):
    r = api.analyze(f"boards/{b}.spd", hz, backend="cpu", workers=1, mesh="adaptive")
    print(b, " ".join(f"{abs(v):.9e}" for v in r.z[:, 0, 0]))
'''
out = [subprocess.run([sys.executable, "-c", CODE, p], capture_output=True, text=True, check=True).stdout
       for p in ("/home/user/SPD-PI-Analyzer", "variant")]
print(out[0])
a, b = (np.array([[float(v) for v in line.split()[1:]] for line in o.strip().splitlines()]) for o in out)
print("largest relative difference of |Z11|, repository against private copy:", float(abs(a / b - 1).max()))
assert abs(a / b - 1).max() < 1e-9
