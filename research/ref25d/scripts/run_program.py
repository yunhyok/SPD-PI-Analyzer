"""python run_program.py CASE MODE: PI Analyzer v0.4.0 (unmodified copy in variant/) on a case."""
import sys, time
import numpy as np
import cases
import os
sys.path.insert(0, cases.ROOT + "/" + os.environ.get("VARIANT", "variant"))
from pi_analyzer.api import analyze

name, mode = sys.argv[1:3]
began = time.perf_counter()
try:
    r = analyze(cases.write_spd(name), cases.F, backend="cpu", workers=1, mesh=mode)
except Exception as error:  # a refusal of the board is a result too
    print(f"{name} {mode}: {type(error).__name__}: {error}")
    sys.exit(1)
order = [r.names.index(p[0]) for p in cases.CASES[name]["ports"]]
z = r.z[:, order][:, :, order]
seconds = time.perf_counter() - began
np.savez(f"{cases.ROOT}/out/{os.environ.get("TAG", "prog")}_{name}_{mode}.npz", f=r.frequencies, z=z, seconds=seconds, warnings=list(r.warnings), details=list(r.details))
print(f"{name} {mode}: {seconds:.1f} s, warnings: {list(r.warnings)}")
for line in r.details:
    print("   ", line)
