"""E5c: the isolated-hole code (axi.py) at the parameters of the periodic finite-volume cell (fv3d.py Table B).

Thin plate (2 um against zero thickness in fv3d), a solid plane above at g2, r/g = 1, 2, 4, 8.
fv3d values are copied from out/e3_fv3d.txt (pitch 1.2 mm, phi 0.088, 10 um cells, r = 0.2 mm).
usage: python e5c_cross.py     (out/e5c_cross.txt)
"""
from axi import hole

FV = {  # (r/g, g2/g): (s passive, m, s driven)
    (8, 1): (0.454, 1.822, 0.874), (8, 3): (0.617, 1.136, 0.808), (4, 1): (0.399, 1.628, 0.772), (4, 3): (0.502, 0.939, 0.660),
    (2, 1): (0.306, 1.285, 0.595), (2, 3): (0.343, 0.654, 0.452), (1, 1): (0.191, 0.817, 0.375), (1, 3): (0.196, 0.378, 0.260),
}
OPEN = {8: (0.683, 0.715), 4: (0.523, 0.556), 2: (0.344, 0.375), 1: (0.196, 0.214), 0.5: (0.101, 0.111)}   # Table A, pitch 1.2
out = open(__file__.replace("e5c_cross.py", "out/e5c_cross.txt"), "w")


def say(line=""):
    print(line, flush=True)
    out.write(line + "\n")


r = 0.25
say("nothing above:   r/g   axi s    fv3d s   | axi m    fv3d m")
for x, (fs, fm) in OPEN.items():
    s, _, m, _, _ = hole(r, r / x, level=2)
    say(f"                {x:4.1f}   {s:.3f}    {fs:.3f}    | {m:.3f}    {fm:.3f}")
say("plane above:     r/g  g2/g  passive s: axi  fv3d | m: axi   fv3d  | driven s: axi  fv3d")
for (x, ratio), (fs, fm, fd) in FV.items():
    g = r / x
    s0, _, m0, _, _ = hole(r, g, g2=ratio * g, lid=True, level=2)
    s1, _, _, _, _ = hole(r, g, g2=ratio * g, lid=True, eta=1 / ratio, level=2)
    say(f"                {x:4.1f}  {ratio:3.0f}         {s0:.3f}  {fs:.3f}   |  {m0:.3f}  {fm:.3f}  |        {s1:.3f}  {fd:.3f}")
