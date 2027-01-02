"""Geometry check of the 3-D model of a board: area of the conductor and port faces per level.

usage: audit.py board [key=value mesh sizes]     (prints areas in mm2; compare with the drawing)
"""
import sys
import numpy as np
import ngsolve as ng
from boards import ALL
from fem3d import build, levels


def audit(board, h=None, margin=4.0, stretch=5.0):
    mesh, info, _ = build(board, stretch, h, margin, verbose=False)
    zs = levels(board)
    flat = ng.IfPos(ng.sqrt(ng.specialcf.normal(3)[2] ** 2) - 0.5, 1.0, 0.0)  # horizontal faces only
    rows = {}
    for name in info["boundaries"]:
        if name in ("default", "outer"):
            continue
        region = mesh.Boundaries(name)
        total = ng.Integrate(ng.CF(1), mesh, ng.BND, definedon=region)
        rows[name] = {"total": total}
        for k, zk in enumerate(zs):  # coordinates are the deformed (physical) ones
            near = ng.IfPos(0.01 - ng.sqrt((ng.z - zk) ** 2), 1.0, 0.0)
            rows[name][board["layers"][k]["name"]] = ng.Integrate(near * flat, mesh, ng.BND, definedon=region)
        rows[name]["vertical"] = ng.Integrate(1 - flat, mesh, ng.BND, definedon=region)
    return rows, info


if __name__ == "__main__":
    h = {k: float(v) for k, v in (a.split("=") for a in sys.argv[2:])}
    rows, info = audit(ALL[sys.argv[1]](), h)
    print(sys.argv[1], "tets", info["tets"], "materials", info["materials"])
    for name, row in rows.items():
        print(f"  {name}: " + ", ".join(f"{key} {value:.4f}" for key, value in row.items()))
