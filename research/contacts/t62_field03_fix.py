"""The field03 table of t60 against a converged reference. t60 compared with the resolved-land run at scale 0.25, which
t61 shows is not converged (0.25 -> 0.125 -> 0.0625). Here: the same candidate values (taken from the dR / dL columns of
out/t60_field03.txt) against the Aitken limit of the three reference runs of out/t61_field03_ref.txt.
No new field solve; the reference still shares the 2.5D model and the solver with the candidates.
"""
import pathlib
import re

import numpy as np

OUT = pathlib.Path(__file__).parent / "out"
num = lambda text: np.array([float(x) for x in re.findall(r"[-+]?\d+\.?\d*", text)])
ref = []
for line in (OUT / "t61_field03_ref.txt").read_text().splitlines():
    m = re.match(r"field03 ref scale ([\d.]+): R mOhm \[(.*?)\] L pH \[(.*?)\]", line)
    if m:
        ref.append((float(m.group(1)), num(m.group(2)), num(m.group(3))))


def limit(v1, v2, v3):
    d1, d2 = v2 - v1, v3 - v2
    ok = (np.abs(d1) > 1.5 * np.abs(d2)) & (np.abs(d2) > 0)
    return np.where(ok, v3 + d2 * d2 / np.where(ok, d1 - d2, 1.0), v3)


r_lim, l_lim = limit(*(x[1] for x in ref)), limit(*(x[2] for x in ref))
print("reference runs (lands resolved, wells off), ports 1-7:")
for scale, r, l in ref:
    print(f"  scale {scale:<7} R % of the limit " + " ".join(f"{x:+6.2f}" for x in 100 * (r / r_lim - 1)) + "   L % " + " ".join(f"{x:+6.2f}" for x in 100 * (l / l_lim - 1)))
print(f"  Aitken limit R mOhm {np.round(r_lim, 4)}  L pH {np.round(l_lim, 2)}")
r0, l0 = ref[0][1], ref[0][2]
print("candidates against the limit (t60 had them against scale 0.25):")
for line in (OUT / "t60_field03.txt").read_text().splitlines():
    m = re.match(r"  (.{24}) R % .*\| dR uOhm (.*?) dL pH (.*?)(\| cells.*)?$", line)
    if not m or m.group(1).startswith("ref"):
        continue
    dr, dl = num(m.group(2)), num(m.group(3))
    if len(dr) != 7 or len(dl) != 7:
        print(f"  {m.group(1)} line cut in the stored output ({len(dr)}, {len(dl)} numbers)")
        continue
    er, el = 100 * ((r0 + dr * 1e-3) / r_lim - 1), 100 * ((l0 + dl) / l_lim - 1)
    print(f"  {m.group(1)} R % " + " ".join(f"{x:+6.2f}" for x in er) + "   L % " + " ".join(f"{x:+6.2f}" for x in el) + "  " + (m.group(4) or ""))
