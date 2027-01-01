"""Experiment B: the blended mass inside the repository pipeline (private copy, variant/pi_analyzer).

Boards
  cavity  60 x 40 mm, two layers, three ports between the plane nodes (land 40 um), FR4 loss, 0.1-10 GHz.
          References: (1) analytic ring-port series of the plane pair (analytic.impedance, rho = 40 um);
          (2) the same pipeline at 0.4 x pitch (lambda/90, grid limit lifted) - same model, discretisation only.
  cavlow  the same with tand 0.002 and a 0.2 mm dielectric.
  ell     L-shaped power plane with a slot on a 30 x 20 mm board, four via ports, no parts, 0.1-10 GHz.
          Reference: the same pipeline at 0.4 x pitch (same model, so it only measures discretisation).
  ellcaps the same with four capacitors.

usage: expB.py run BOARD PITCH MASS MODAL [LATTICE [MESH [MODES [LIMIT]]]]   one pipeline run, saved in out/expB_*.npz
       expB.py table BOARD                                                  error tables from the saved runs
PITCH multiplies the pitch that mesh.planar chooses (lambda/36 at the top frequency): 1.8 -> lambda/20,
3 -> lambda/12 (what the 30,000-point limit of triangulate does to larger boards), 0.4 -> lambda/90.
MASS is the lumped part of the plane capacitance (1 = repository), MODAL "lumped" (repository) or "blend".
MESH is "fixed" (v0.4.0 contact rule, no refinement pass; default), "adaptive" or "uniform".
MODES is the limit of standing waves per sheet (repository 5), LIMIT the grid points per outline (repository 30000).
"""
import glob
import sys

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from boards import CAVITY_PORTS, cavity, ell, ell_caps  # noqa: E402

FTOP = 1e10
HZ = np.unique(np.r_[np.geomspace(1e8, FTOP, 101), np.linspace(1e9, FTOP, 181)])
TEXT = {"cavity": lambda: cavity(60, 40, CAVITY_PORTS), "cavlow": lambda: cavity(60, 40, CAVITY_PORTS, gap_mm=0.2, tand=0.002),
        "ell": ell, "ellcaps": ell_caps}


def name(board, pitch, mass, modal, lattice, mesh, modes, limit):
    extra = ("" if modes == 5 else f"_m{modes}") + ("" if limit == 30000 else f"_g{limit}")
    return f"{HERE}/out/expB_{board}_{pitch:g}_{mass:g}_{modal}_{lattice}_{mesh}{extra}.npz"


def run(board, pitch, mass, modal, lattice="square", mesh="fixed", modes=5, limit=30000):
    from pipe import run as pipeline

    pitch, mass, modes, limit = float(pitch), float(mass), int(modes), int(limit)
    r = pipeline(TEXT[board](), HZ, mass=mass, modal=modal, lattice=lattice, pitch=pitch, mesh=mesh, modes=modes, limit=limit)
    ix = r["index"]
    print(f"{board} pitch x{pitch:g} mass {mass:g} modal {modal} {lattice} {mesh} modes {modes} limit {limit}: cells {ix.get('cells')} "
          f"unknowns {ix.get('unknowns')} branches metal {ix.get('metal')} cap {ix.get('cap')} (negative {ix.get('negative_cap')}) "
          f"part {ix.get('part', 0)}; {r['seconds']:.1f} s wall, {r['cpu']:.1f} s cpu, stamps {r['galerkin_seconds']:.2f} s; "
          f"smallest stamp eigenvalue / largest {r['min_stamp_eig']:.1e}; reciprocity {r['reciprocity']:.1e}; "
          f"min eig Re Z {r['min_eig_re_z']:.3e} ohm")
    for w in r["warnings"]:
        print("   warning:", w)
    for line in r["details"]:
        print("   detail:", line)
    np.savez(name(board, pitch, mass, modal, lattice, mesh, modes, limit), z=r["z"], hz=r["hz"], seconds=r["seconds"], cpu=r["cpu"],
             galerkin=r["galerkin_seconds"], stamp=r["min_stamp_eig"], reciprocity=r["reciprocity"], passive=r["min_eig_re_z"],
             **{"ix_" + k: v for k, v in ix.items()})


def errors(z, ref, sel, kinds=("self", "transfer")):
    """|Z| error in percent over the frequencies `sel`: self (median, worst P90, max) and transfer."""
    n = z.shape[1]
    out = []
    groups = {"self": [(i, i) for i in range(n)], "transfer": [(i, j) for i in range(n) for j in range(i)]}
    for kind in kinds:
        e = np.array([100 * abs(abs(z[sel, i, j]) / abs(ref[sel, i, j]) - 1) for i, j in groups[kind]])
        out += [np.median(np.median(e, axis=1)), np.percentile(e, 90, axis=1).max(), e.max()]
    return out


def peaks(hz, y):
    """Frequencies of the local maxima of |y| above 2 GHz, refined by a parabola through three points."""
    y = np.log(abs(y))
    out = []
    for k in range(1, len(hz) - 1):
        if hz[k] > 2e9 and y[k] > y[k - 1] and y[k] > y[k + 1]:
            a, b, c = np.polyfit(hz[k - 1:k + 2] - hz[k], y[k - 1:k + 2], 2)
            out.append(hz[k] - b / (2 * a))
    return np.array(out)


def label(key):
    return f"x{key[0]:<4g} mass {key[1]:<5g} {key[2]:6s} {key[3]:6s} {key[4]:8s} {key[5]:>4s}"


def table(board):
    runs = {}
    for path in sorted(glob.glob(f"{HERE}/out/expB_{board}_*.npz")):
        key = path.split(f"expB_{board}_")[1][:-4].split("_")
        modes = next((k[1:] for k in key[5:] if k.startswith("m")), "5")
        runs[(float(key[0]), float(key[1]), key[2], key[3], key[4], "m" + modes)] = np.load(path)
    hz = HZ
    lin = np.isin(hz, np.linspace(1e9, FTOP, 181))
    bands = {"1-10 GHz lin": lin, "5-10 GHz lin": lin & (hz >= 5e9), "0.1-1 GHz log": hz <= 1e9}
    refs = {}
    if board in ("cavity", "cavlow"):
        from analytic import impedance, sheet_admittances

        d, tand = (1e-4, 0.02) if board == "cavity" else (2e-4, 0.002)
        ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, 4.0, tand)
        ports = [(x * 1e-3, y * 1e-3, 40e-6) for x, y in CAVITY_PORTS]
        refs["analytic series (transfer only; the self term of the pipeline holds a GND term that the plane pair has not)"] = \
            (impedance(hz, 0.060, 0.040, ports, ys, yc), ("transfer",))
    for key, r in runs.items():
        if key[0] < 1 and key[5] == "m5":
            refs[f"pipeline {label(key)} (same model: discretisation only)"] = (r["z"], ("self", "transfer"))
    order = sorted(runs.items(), key=lambda kv: (kv[0][5], kv[0][4], kv[0][3], -kv[0][0], -kv[0][1], kv[0][2]))
    for text, (ref, kinds) in refs.items():
        print(f"\n== {board}: |Z| error in percent against: {text}")
        print(f"   {'run':44s} | cells  unknowns  metal/cap branches | wall s stamps s | "
              + " | ".join(f"{b}: " + ", ".join(f"{k} med/P90/max" for k in kinds) for b in bands))
        for key, r in order:
            cells = [f"{x:7.3f}" for b in bands.values() for x in errors(r["z"], ref, b, kinds)]
            width = 3 * len(kinds)
            rows = " | ".join(" ".join(cells[i:i + width]) for i in range(0, len(cells), width))
            print(f"   {label(key):44s} | {int(r['ix_cells']):6d} {int(r['ix_unknowns']):7d} {int(r['ix_metal']):7d}/{int(r['ix_cap']):<7d} | "
                  f"{float(r['seconds']):6.1f} {float(r['galerkin']):7.2f} | {rows}")
    print(f"\n== {board}: passivity and reciprocity of every run")
    for key, r in order:
        print(f"   {label(key):44s} smallest/largest eigenvalue of the reduced stamps {float(r['stamp']):9.1e}   "
              f"reciprocity {float(r['reciprocity']):8.1e}   min eig Re Z {float(r['passive']):.3e} ohm   negative cap branches {int(r['ix_negative_cap'])}")
    for text, (ref, kinds) in list(refs.items())[:2]:
        i, j = (0, 0) if "self" in kinds else (1, 0)
        fr = peaks(hz, ref[:, i, j])
        print(f"\n== {board}: peaks of |Z{i + 1}{j + 1}| above 2 GHz, shift in percent against: {text} ({len(fr)} peaks at {np.round(fr / 1e9, 3)} GHz)")
        for key, r in order:
            fp = peaks(hz, r["z"][:, i, j])
            if len(fp) == len(fr):
                shift = 100 * (fp / fr - 1)
                print(f"   {label(key):44s} mean {shift.mean():+.3f}  worst {shift[np.argmax(abs(shift))]:+.3f}  top peak {shift[-1]:+.3f}")
            else:
                print(f"   {label(key):44s} {len(fp)} peaks (reference {len(fr)})")


if __name__ == "__main__":
    {"run": run, "table": table}[sys.argv[1]](*sys.argv[2:])
