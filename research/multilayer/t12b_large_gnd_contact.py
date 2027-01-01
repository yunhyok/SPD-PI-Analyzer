"""The boards of t12 (GND sheet larger than the power sheet) with the contact form of the prototype tree.

python t12b_large_gnd_contact.py  ->  appends to out/t12_large_gnd.txt   (a separate process: the prototype
tree and v0.4.0 are both packages called pi_analyzer)
"""
import numpy as np

import cases
from t05_summary import BANDS, errors
from t10_variant_b import run

if __name__ == "__main__":
    out = open("out/t12_large_gnd.txt", "a")
    d = np.load("out/t02_case_i.npz")
    hz, ref = d["hz"], d["ref_0.0001"]
    for scale in (1.0, 3.0):
        grow = (scale - 1) / 2
        box = (-grow * cases.W, -grow * cases.HH, (1 + grow) * cases.W, (1 + grow) * cases.HH)
        b = cases.two()
        b["sheets"] = [("P", 0, [cases.FULL], []), ("G", 1, [box], [])]
        for label, half in (("as prototyped", 0.5), ("GND sheet mu d", 0.0)):
            z = run(f"ig_{scale:g}", b, hz, half, True).z
            cells = []
            for bnd in BANDS:
                e = errors(z, ref, hz, bnd)
                cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
            line = f"contact form ({label}), GND area / power area = {scale * scale:4.2f}: " + " | ".join(cells)
            print(line)
            print(line, file=out, flush=True)
