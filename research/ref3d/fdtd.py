"""FDTD (openEMS) model of a plate-stack board of boards.py: an independent check of fem3d.py.

Only what the check needs: copper boxes (zero-thickness PEC), one dielectric block of the board size,
"gap" ports (a lumped port between two layers), dielectric loss as a conductivity `kappa` (FDTD has
no constant loss tangent). One port is excited per run, so one column of Z is obtained.

usage: oems_venv/bin/python fdtd.py board tag [kappa=0.02225 res=0.5 edge=0.15 zcells=3 clear=8 air=1.5 end=1e-5 nrts=400000 fmax=12 port=0]
writes out/fdtd_<board>_<tag>.npz (f_ghz, z: column of the excited port, info).
"""
import json, os, shutil, sys, time
import numpy as np

from boards import ALL, F_GHZ
from fem3d import levels


def run(name, tag, a):
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS

    board = ALL[name]()
    W, H = board["size"]
    zs = levels(board)
    names = [layer["name"] for layer in board["layers"]]
    fmax = a["fmax"] * 1e9
    fdtd = openEMS(NrTS=int(a["nrts"]), EndCriteria=a["end"])
    fdtd.SetGaussExcite(fmax / 2, fmax / 2)
    fdtd.SetBoundaryCond(["PML_8"] * 6)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for k, layer in enumerate(board["layers"]):
        assert not layer.get("holes"), "fdtd.py handles plain boxes only"
        for i, (kind, x, y, w, h) in enumerate(layer.get("copper", [])):
            assert kind == "box"
            metal = csx.AddMetal(f"cu{k}_{i}")
            metal.AddBox(priority=10, start=[x, y, zs[k]], stop=[x + w, y + h, zs[k]])
            fdtd.AddEdges2Grid(dirs="xy", properties=metal, metal_edge_res=a["edge"])
    fr4 = csx.AddMaterial("fr4", epsilon=board["er"], kappa=a["kappa"])
    fr4.AddBox(priority=0, start=[0, 0, zs[-1]], stop=[W, H, zs[0]])
    ports = []
    for i, p in enumerate(board["ports"]):
        assert p["kind"] == "gap"
        lo, hi = zs[names.index(p["to"])], zs[names.index(p["from"])]  # from = positive pin
        ports.append(fdtd.AddLumpedPort(i + 1, 50, [p["x"] - p["wx"] / 2, p["y"] - p["wy"] / 2, lo], [p["x"] + p["wx"] / 2, p["y"] + p["wy"] / 2, hi],
                                        "z", 1.0 if i == int(a["port"]) else 0.0, priority=5, edges2grid="xy"))
        grid.AddLine("x", p["x"])
        grid.AddLine("y", p["y"])
    for k in range(len(zs) - 1):
        grid.AddLine("z", np.linspace(zs[k + 1], zs[k], int(a["zcells"]) + 1))
    grid.SmoothMeshLines("x", a["res"], 1.3)
    grid.SmoothMeshLines("y", a["res"], 1.3)
    reach = a["clear"] + 8 * a["air"]  # clear air, then the eight cells of the absorber
    grid.AddLine("x", [-reach, W + reach])
    grid.AddLine("y", [-reach, H + reach])
    grid.AddLine("z", [zs[-1] - reach, zs[0] + reach])
    for axis in "xyz":
        grid.SmoothMeshLines(axis, a["air"], 1.4)
    cells = [len(grid.GetLines(axis)) - 1 for axis in "xyz"]
    sim = os.path.abspath(f"out/fdtd_{name}_{tag}_sim")
    here = os.getcwd()
    t0 = time.time()
    fdtd.Run(sim, cleanup=True, numThreads=2, verbose=1)
    os.chdir(here)
    f = F_GHZ[F_GHZ <= a["fmax"] + 1e-9]
    z = []
    for port in ports:
        port.CalcPort(sim, f * 1e9)
        z.append(port.uf_tot / ports[int(a["port"])].if_tot)
    ut = np.loadtxt(os.path.join(sim, "port_ut_1"), comments="%")
    info = {"cells": cells, "seconds": round(time.time() - t0, 1), "timesteps_recorded": len(ut), "t_end_ns": float(ut[-1, 0] * 1e9),
            "dt_s": float(ut[1, 0] - ut[0, 0]), "u_end_over_max": float(abs(ut[-200:, 1]).max() / abs(ut[:, 1]).max()), "args": a,
            "lines": {axis: [float(v) for v in grid.GetLines(axis)] for axis in "xyz"}}
    np.savez(f"out/fdtd_{name}_{tag}.npz", f_ghz=f, z=np.array(z).T, info=json.dumps(info))
    shutil.rmtree(sim, ignore_errors=True)
    print("DONE", name, tag, {k: info[k] for k in ("cells", "seconds", "timesteps_recorded", "t_end_ns", "dt_s", "u_end_over_max")}, flush=True)


if __name__ == "__main__":
    args = {"kappa": 0.02225, "res": 0.5, "edge": 0.15, "zcells": 3, "clear": 8.0, "air": 1.5, "end": 1e-5, "nrts": 400000, "fmax": 12.0, "port": 0}
    args |= {k: float(v) for k, v in (s.split("=") for s in sys.argv[3:])}
    run(sys.argv[1], sys.argv[2], args)
