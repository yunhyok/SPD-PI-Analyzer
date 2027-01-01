# ref3d - independent references for SPD PI Analyzer (research tool, not for bundling)

Field solvers and closed formulas that share no code and no model with `pi_analyzer`. Results, validation and
limits are in `REPORT.md`; this file says how to install and run.

| file | what | licence of the engine |
|---|---|---|
| `fem3d.py` | frequency-domain full-wave FEM (E-field, H(curl) elements of order 2 or 3 on curved tetrahedra, first-order absorbing boundary, Galerkin reduced-basis sweep) on NGSolve/Netgen 6.2.2608 | LGPL-2.1-only (wheel metadata) |
| `fdtd.py` | time-domain FDTD (openEMS 0.37.0, git 016ae13, built from source, PML) for plate stacks with box shapes and "gap" ports | GPL-3.0-or-later (openEMS), LGPL-3.0-or-later (CSXCAD) |
| `cavity.py` | analytic double series of a closed (magnetic wall) rectangular plane pair with rectangular ports | - |
| `edge_static.py`, `hole_static.py` | electrostatic fringing of a plate edge (2-D, adaptive) and of a hole in one plate (3-D unit cell) on NGSolve | LGPL-2.1-only |

Both engines are copyleft: research comparisons only, nothing of this may be bundled with the product.

## Files

- `boards.py`  board descriptions shared by FEM, FDTD and the SPD writer (`ALL[name]()`), frequency grid `F_GHZ`
- `spd.py`     board -> SPD text for the program (`python spd.py a_plain` writes `out/a_plain.spd`)
- `run_fem.py` `run_fem.py <board> <tag> [key=value ...]` -> `out/fem_<board>_<tag>.npz` (f_ghz, z, info, args)
- `run_prog.py` `run_prog.py <board> uniform|adaptive|fine [sigma=1e12] [extend_mm=0]` -> `out/prog_<board>_<mode>.npz`
  (the unmodified repository package; `REF3D_PROG=<dir>` runs another copy, `REF3D_TAG` adds a suffix to the output name)
- `fdtd.py`    `oems_venv/bin/python fdtd.py <board> <tag> [key=value ...]` -> `out/fdtd_<board>_<tag>.npz`
- `metrics.py` C, L, series resonance, peaks, `poles()` (natural frequencies and Q by a rational fit), |Z| deviation statistics
- `compare.py <board> [fem tag]` -> `out/compare_<board>.md` and `.json`; `summary.py [mode]` one row per board
- `deltas.py [a_plain tag] [board=tag ...]` change of a board variant relative to `a_plain`, 3-D and program
- `meshcheck.py <board> <tag a> <tag b>` two 3-D runs of one board against each other
- `xcheck3.py label=file.npz ...` poles, Q, peaks and C of several runs of one plate pair (FEM against FDTD)
- `audit.py <board> [key=value]` area of conductor and port faces per layer of the 3-D mesh
- `count.py <board> <margin> <order> [key=value]` mesh and unknown count without solving
- `margin_table.py`, `debug_column.py`, `run_cavity_closed.py`, `run_cavity_open.py` validation runs of REPORT.md section 3
- `queue.sh`   runs the lines of `queue.txt` one after another (one solver process at a time)
- `prog_copy/` a copy of `pi_analyzer` with one line of `mesh.py` made switchable (`REF3D_GROUND_SHARE`), for the
  experiment of REPORT.md section 5.4 (a); the repository itself was never changed

## Install (what was done in this container, Ubuntu 24.04, Python 3.12)

1. NGSolve (no system packages needed):
   `uv pip install --python .venv/bin/python --target ./pylib ngsolve mkl`
   (mkl is optional; `sparsecholesky` was the fastest direct solver here). Nothing goes into the project's venv.
   Run with `PYTHONPATH=$PWD/pylib LD_LIBRARY_PATH=$PWD/pylib/lib`.
2. openEMS: `apt-cache policy openems` shows no candidate on this image, and the PyPI project `openems` 0.0.0
   is a placeholder ("Install openEMS from source"), so it was built:
   - apt packages (see `logs/apt_openems.log`): libhdf5-dev, libboost-{chrono,date-time,program-options,serialization,system,thread}-dev,
     libboost-dev, libtinyxml-dev, libcurl4-openssl-dev, libjpeg-dev and their dependencies (35 new packages; cmake and g++ were present)
   - `git clone --recursive https://github.com/thliebig/openEMS-Project src/openEMS-Project` (commit e192646, 2026-12-31;
     openEMS 016ae13, CSXCAD 29c5c5f, fparser 4b9c845)
   - `bash build_openems.sh` (fparser, CSXCAD, openEMS; no GUI, no VTK) -> `./opt/openems`
   - Python bindings in their own environment `./oems_venv` (uv venv on /usr/bin/python3.12; numpy, h5py, cython, setuptools):
     `uv pip install` of `src/openEMS-Project/CSXCAD/python` and `src/openEMS-Project/openEMS/python` with
     `CSXCAD_INSTALL_PATH`/`OPENEMS_INSTALL_PATH` pointing at `./opt/openems` (reconstructed from the installed
     `direct_url.json`; the exact command lines of the first session were not logged).
   Run with `LD_LIBRARY_PATH=$PWD/opt/openems/lib`.

## Run a board

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$PWD/pylib LD_LIBRARY_PATH=$PWD/pylib/lib
PY=.venv/bin/python
$PY audit.py a_plain curv=1.0             # conductor and port areas per layer, with the mesh parameters of the run
$PY count.py a_plain 12 2 curv=1.0        # unknowns before solving
$PY run_fem.py a_plain base curv=1.0      # about 100 000 unknowns
PYTHONPATH= $PY run_prog.py a_plain adaptive      # empty PYTHONPATH: the program must see its own numpy
$PY compare.py a_plain base
$PY meshcheck.py a_plain base fine        # after a second run: run_fem.py a_plain fine via=0.06 port=0.1 rim=0.35 curv=1.0 grading=0.7
```

New board: add a function to `boards.py` (shapes are boxes and circles, vias are solid cylinders, planes are
zero-thickness perfect conductors, ports are a strap between two via tops on the first layer ("top"), a
current column between two layers ("gap") or a current cylinder ("column")), register it in `ALL`.

Mesh parameters (mm): `plane` size inside planes, `rim` along plane and slot edges, `via` on barrels, `port`,
`air` largest element, `grading` growth of the size (netgen), `curv` netgen curvature safety, `margin` air around
the board (12 mm; 4 mm is not enough), `order` 2 (3 costs about 2.8 times the unknowns), `tol` residual of the sweep.

## Expected run time and memory (2 threads, shared machine)

| model | unknowns | direct solves | total | peak memory |
|---|---|---|---|---|
| plate pair with a gap or column port | 63 000-108 000 | 8-13 | 2-5 min | 1.6-2.7 GB |
| via-fed board (`a_plain`, `c_*`) | 98 000-147 000 | 7-8 | 4-6 min | 2.6-3.8 GB |
| antipad field, two ground planes | 157 000-167 000 | 8 | 4.5-6 min | 3.2-4.2 GB |
| FDTD, 0.5 mm plate pair, `end=1e-7` | 178 000-391 000 cells | - | 42-147 s | below 1 GB |
| `edge_static.py` / `hole_static.py` | up to 155 000 / 287 000 | - | 1-2 min | not measured for the listed cases |
| the program itself | - | - | 0.1-1.1 s | about 0.1 GB |

Memory is the limit: about 2 GB per 80 000 unknowns with the air box; keep one solver process at a time.

## Rules learned the hard way (details in REPORT.md 3.5-3.7)

- Use `curv=1.0` whenever a circle matters, and run `audit.py` with exactly the parameters of the run: with
  `curv=0.5` small circles get three segments and the curved elements fold (wrong areas, garbage results).
- The 3-D capacitance converges from above at first order in the `rim` size: +1.5 % at rim 0.5 mm, +0.8 % at
  0.25 mm for h = 0.1 mm. Natural frequencies are then 0.1-0.9 % low. For 1 % questions refine the rim or use
  `edge_static.py` / `hole_static.py`.
- With the `column` port take C from Z21 (the self terms carry a spurious series capacitance).
- A strap ("top" port) must not be wider than the via top. Its loop inductance is part of L11: do not compare L11
  of a via-fed board with a 2.5-D port.
- FDTD: `end=1e-7`; with -40 dB the ring-down is cut and Q comes out 11 % low.
- Do not raise the order or the refinement of `hole_static.py` beyond the listed cases (order 4 with 5 um rim
  elements needs more than 10 GB).

## Limits

- perfect conductors only (an impedance-sheet option exists in `fem3d.py` but was not validated);
- zero-thickness planes, solid barrels, no pads unless `board["pad"]` is set, constant er and tan d;
- first-order absorbing boundary: the radiated power was 7-17 % below the FDTD value on the 0.5 mm plate pair;
- `fdtd.py` handles only boxes and "gap" ports and models loss as a conductivity.
