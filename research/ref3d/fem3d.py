"""3-D full-wave finite element reference for small multilayer boards (NGSolve, frequency domain).

E-field curl-curl formulation with H(curl) elements of order p on curved tetrahedra (e^{+jwt}):

    int curl E . curl v  -  k0^2 int er (1 - j tand) E . v  +  j k0 int_outer (n x E).(n x v)
        +  j k0 Z0 int kappa E . v  +  j k0 (Z0 / Zs) int_sheets (n x E).(n x v)  =  - j k0 Z0 int J . v

Copper is perfectly conducting (tangential E = 0) unless `sigma` is given in the board, in which case
planes are impedance sheets (see `sheet_impedance`). Lengths are millimetres, so k0 is in rad/mm and a
port current density is in A/mm or A/mm^2; impedances come out in ohms.

Port i carries 1 A with a prescribed density J_i and its voltage is V_i = -int E . J_i, hence
Z_ij = j k0 Z0 b_i^T A(k0)^-1 b_j with b_i = int J_i . v: complex symmetric by construction.

The thin stack is meshed in coordinates stretched along z by `stretch` and mapped back with a mesh
deformation, so tetrahedra are well shaped for the mesher and flat in physical space. The air above
and below the stack is not stretched.

The sweep is a Galerkin reduced basis over the candidate frequencies (greedy on the residual) and is
checked against direct solves at frequencies that are not snapshots.
"""

from __future__ import annotations

import json
import resource
import sys
import time

import numpy as np

Z0 = 376.730313668
C0 = 299.792458  # mm/ns, so k0 = 2 pi f[GHz] / C0 in rad/mm
MU0 = 4e-7 * np.pi


def levels(board):
    """z of every metal layer in mm, Top at 0, keeping the dielectric thicknesses (sheets have no thickness)."""
    z = [0.0]
    for gap in board["gaps"]:
        z.append(z[-1] - gap)
    return z


def _shape(occ, spec):
    kind = spec[0]
    if kind == "box":
        _, x, y, w, h = spec
        return occ.WorkPlane().MoveTo(x, y).Rectangle(w, h).Face()
    if kind == "circle":
        _, x, y, r = spec
        return occ.WorkPlane().MoveTo(x, y).Circle(r).Face()
    raise ValueError(kind)


def _outline(spec, step):
    """Points along the boundary of a shape, for local mesh size."""
    if spec[0] == "box":
        _, x, y, w, h = spec
        pts = []
        for (x0, y0), (x1, y1) in (((x, y), (x + w, y)), ((x + w, y), (x + w, y + h)), ((x + w, y + h), (x, y + h)), ((x, y + h), (x, y))):
            n = max(2, int(np.hypot(x1 - x0, y1 - y0) / step) + 1)
            pts += [(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t) for t in np.linspace(0, 1, n, endpoint=False)]
        return pts
    _, x, y, r = spec
    n = max(8, int(2 * np.pi * r / step) + 1)
    return [(x + r * np.cos(a), y + r * np.sin(a)) for a in np.linspace(0, 2 * np.pi, n, endpoint=False)]


def port_rect(port):
    """Axis-aligned rectangle (box spec) of a sheet port on Top, and the unit vector from - to +."""
    (px, py), (nx, ny), w = port["p"], port["n"], port["w"]
    if abs(py - ny) < 1e-12:
        return ["box", min(px, nx), py - w / 2, abs(px - nx), w], (np.sign(px - nx), 0.0, 0.0)
    if abs(px - nx) < 1e-12:
        return ["box", px - w / 2, min(py, ny), w, abs(py - ny)], (0.0, np.sign(py - ny), 0.0)
    raise ValueError("sheet ports must run along x or y")


def build(board, stretch=5.0, h=None, margin=3.0, verbose=True):
    """OCC geometry and mesh of the board. Returns (mesh, info)."""
    import netgen.occ as occ
    from netgen.meshing import MeshingParameters
    from ngsolve import CF, GridFunction, IfPos, Mesh, VectorH1, z as zc

    h = {"air": 3.0, "plane": 1.5, "rim": 0.25, "via": 0.06, "port": 0.1, "grading": 0.3, "skin": 0.0, "closeedge": 0.0, "curv": 2.0} | (h or {})
    W, H = board["size"]
    zs = levels(board)
    closed = board.get("closed", False)  # a cavity with magnetic side walls and no air: validation only
    layers = board["layers"]
    names = [layer["name"] for layer in layers]
    vias = board.get("vias", [])
    ports = board.get("ports", [])
    pad = board.get("pad", 0.0)

    # 1. planar overlay of every outline
    shapes = {"board": ["box", 0, 0, W, H]}
    if not closed:
        shapes["box"] = ["box", -margin, -margin, W + 2 * margin, H + 2 * margin]
    for k, layer in enumerate(layers):
        for i, spec in enumerate(layer.get("copper", [])):
            shapes[f"cu{k}_{i}"] = spec
        for i, spec in enumerate(layer.get("holes", [])):
            shapes[f"hole{k}_{i}"] = spec
    for i, via in enumerate(vias):
        shapes[f"via{i}"] = ["circle", via["x"], via["y"], via["r"]]
        if pad > via["r"]:
            shapes[f"pad{i}"] = ["circle", via["x"], via["y"], pad]
    for i, port in enumerate(ports):
        if port["kind"] == "top":
            shapes[f"port{i}"] = port_rect(port)[0]
        elif port["kind"] == "column":
            shapes[f"port{i}"] = ["circle", port["x"], port["y"], port["r"]]
        else:
            shapes[f"port{i}"] = ["box", port["x"] - port["wx"] / 2, port["y"] - port["wy"] / 2, port["wx"], port["wy"]]
    faces = {key: _shape(occ, spec) for key, spec in shapes.items()}

    def within(spec, x, y, tol=1e-6):
        if spec[0] == "box":
            return spec[1] - tol <= x <= spec[1] + spec[3] + tol and spec[2] - tol <= y <= spec[2] + spec[4] + tol
        return np.hypot(x - spec[1], y - spec[2]) <= spec[3] + tol

    def overlay(keys):
        """Atoms of the planar overlay of some shapes, each with the set of shapes it lies in.

        An atom is wholly inside or wholly outside every shape, and the shapes are convex, so it is inside
        exactly when every sampled point of its boundary is inside or on the outline."""
        atoms = occ.Glue([faces[key] for key in keys]).faces if len(keys) > 1 else [faces[keys[0]]]
        out = []
        for atom in atoms:
            points = []
            for edge in atom.edges:
                s0, s1 = edge.parameter_interval
                points += [edge.Value(s0 + t * (s1 - s0)) for t in (0.0, 0.25, 0.5, 0.75)]
            out.append((atom, {key for key in keys if all(within(shapes[key], q.x, q.y) for q in points)}))
        return out

    def copper(k, inside):
        return any(key.startswith(f"cu{k}_") for key in inside) and not any(key.startswith(f"hole{k}_") for key in inside)

    def zmap(z):
        """Physical z -> mesher z: only the stack is stretched, the air above and below keeps its size."""
        zb = zs[-1]
        return z if z >= 0 else (z * stretch if z >= zb else zb * stretch + (z - zb))

    solids = []

    def emit(atom, inside, hi, lo, medium):
        """The prism of one atom between two levels, with its material and the names of its faces."""
        prism = atom.Move((0, 0, zmap(lo))).Extrude((zmap(hi) - zmap(lo)) * occ.Z)
        material = medium if "board" in inside else "air"
        metal = False
        for i, via in enumerate(vias):
            a, b = zs[names.index(via["stops"][0])], zs[names.index(via["stops"][-1])]
            if f"via{i}" in inside and max(a, b) >= hi - 1e-12 and min(a, b) <= lo + 1e-12:
                metal = True
        for i, port in enumerate(ports):
            if port["kind"] in ("gap", "column") and f"port{i}" in inside:
                a, b = zs[names.index(port["from"])], zs[names.index(port["to"])]
                if max(a, b) >= hi - 1e-12 and min(a, b) <= lo + 1e-12:
                    material = f"{material}_port{i}"
        prism.mat("metal" if metal else material)
        for face, level in ((prism.faces.Max(occ.Z), hi), (prism.faces.Min(occ.Z), lo)):
            ks = [k for k, zk in enumerate(zs) if abs(zk - level) < 1e-12]
            if not ks:
                continue
            k = ks[0]
            # the end of a barrel is a land of its own radius (of radius `pad` on the first layer)
            on_via = any(
                names[k] in via["stops"] and (f"via{i}" in inside or (k == 0 and f"pad{i}" in inside))
                for i, via in enumerate(vias)
            )
            if copper(k, inside) or on_via:
                face.name = "pec" if not layers[k].get("sheet") else f"sheet{k}"
            else:
                for i, port in enumerate(ports):
                    if port["kind"] == "top" and k == 0 and f"port{i}" in inside:
                        face.name = f"port{i}"
        if metal:
            for face in prism.faces:
                face.name = "pec"
        for i, port in enumerate(ports):
            if port["kind"] == "column" and f"port{i}" in inside and material.endswith(f"_port{i}"):
                for face in prism.faces:
                    if abs(face.bounding_box[1][2] - face.bounding_box[0][2]) > 1e-5:
                        face.name = f"port{i}"
        solids.append(prism)

    atoms = overlay(list(shapes))
    for atom, inside in atoms:
        for k in range(len(zs) - 1):
            emit(atom, inside, zs[k], zs[k + 1], "fr4")
    if not closed:
        # Air: one block above and one below. Gluing imprints the outlines of the stack on them and the faces
        # keep the names given on the stack side, so no outline is extruded through the air (with h["skin"] > 0
        # the shapes that show on the outer face are extruded through a skin of that thickness instead).
        skin = min(h["skin"], margin / 2)
        for k, sign in ((0, 1.0), (len(zs) - 1, -1.0)):
            near, far = zs[k] + sign * skin, zs[k] + sign * margin
            if skin > 0:
                keys = ["box", "board"] + [key for key in shapes if key.startswith((f"cu{k}_", f"hole{k}_"))]
                keys += [f"via{i}" for i, via in enumerate(vias) if names[k] in via["stops"]]
                if k == 0:
                    keys += [key for key in shapes if key.startswith("pad")] + [f"port{i}" for i, port in enumerate(ports) if port["kind"] == "top"]
                for atom, inside in overlay(keys):
                    emit(atom, inside, max(zs[k], near), min(zs[k], near), "air")
            emit(faces["box"], {"box"}, max(near, far), min(near, far), "air")
    geo = occ.Glue(solids)
    (x0, y0, z0), (x1, y1, z1) = geo.bounding_box
    for face in [] if closed else geo.faces:
        c = face.center
        (fx0, fy0, fz0), (fx1, fy1, fz1) = face.bounding_box
        flat = [abs(fx1 - fx0) < 1e-5, abs(fy1 - fy0) < 1e-5, abs(fz1 - fz0) < 1e-5]  # OCC boxes carry a tolerance
        if (
            (flat[0] and min(abs(c.x - x0), abs(c.x - x1)) < 1e-5)
            or (flat[1] and min(abs(c.y - y0), abs(c.y - y1)) < 1e-5)
            or (flat[2] and min(abs(c.z - z0), abs(c.z - z1)) < 1e-5)
        ):
            if face.name not in ("pec",) and not str(face.name).startswith("sheet"):
                face.name = "outer"

    # 2. local mesh size along rims, barrels and ports
    # closeedgefac would set the size along every rim of the thin stack from its (stretched) thickness
    mp = MeshingParameters(maxh=h["air"], grading=h["grading"], closeedgefac=h["closeedge"] or None, curvaturesafety=h["curv"])
    def restrict(spec, level, size, spacing=None):
        for x, y in _outline(spec, spacing or size):
            mp.RestrictH(x=x, y=y, z=level * stretch, h=size)

    for k, layer in enumerate(layers):
        for spec in layer.get("copper", []) + layer.get("holes", []):
            rim = h["rim"] if spec[0] == "box" else min(h["rim"], max(h["via"], spec[3] / 2))
            restrict(spec, zs[k], rim)
        # the interior of a plane: a coarse lattice of size restrictions
        for spec in layer.get("copper", []):
            if spec[0] == "box":
                _, x, y, w, hh = spec
                for px in np.arange(x + h["plane"] / 2, x + w, h["plane"]):
                    for py in np.arange(y + h["plane"] / 2, y + hh, h["plane"]):
                        mp.RestrictH(x=px, y=py, z=zs[k] * stretch, h=h["plane"])
    for via in vias:
        a, b = sorted((zs[names.index(via["stops"][0])], zs[names.index(via["stops"][-1])]))
        for level in np.linspace(a, b, max(2, int((b - a) * stretch / (2 * h["via"])) + 1)):
            restrict(["circle", via["x"], via["y"], via["r"]], level, h["via"])
    for i, port in enumerate(ports):
        if port["kind"] == "top":
            restrict(port_rect(port)[0], 0.0, h["port"])
        else:
            a, b = sorted((zs[names.index(port["from"])], zs[names.index(port["to"])]))
            for level in np.linspace(a, b, 3):
                restrict(shapes[f"port{i}"], level, h["port"])
    t0 = time.time()
    geometry = occ.OCCGeometry(geo)
    for attempt in range(4):  # netgen sometimes fails on a thin stack; a slower growth of the size usually helps
        try:
            mesh = Mesh(geometry.GenerateMesh(mp=mp if attempt == 0 else MeshingParameters(mp, grading=h["grading"] - 0.1 * attempt)))
            break
        except Exception as error:
            if attempt == 3 or "Meshing failed" not in str(error):
                raise
            print(f"meshing failed with grading {h['grading'] - 0.1 * attempt:g}, retrying", flush=True)
    mesh.Curve(3)
    squash = GridFunction(VectorH1(mesh, order=1))
    zb = zs[-1] * stretch  # piecewise linear in z with kinks on the two faces of the stack, so exact at order 1
    squash.Set(CF((0, 0, (1 / stretch - 1) * IfPos(zc, 0, IfPos(zc - zb, zc, zb)))))
    mesh.SetDeformation(squash)
    info = {"tets": mesh.ne, "vertices": mesh.nv, "mesh_seconds": round(time.time() - t0, 1), "atoms": len(atoms), "solids": len(solids), "materials": sorted(set(mesh.GetMaterials())), "boundaries": sorted(set(mesh.GetBoundaries())), "grading_used": h["grading"] - 0.1 * attempt, "h": h, "stretch": stretch}
    if verbose:
        print("mesh", info, "materials", sorted(set(mesh.GetMaterials())), "boundaries", sorted(set(mesh.GetBoundaries())), flush=True)
    return mesh, info, squash


def sheet_impedance(f_ghz, sigma, t_mm):
    """Surface impedance in ohms of one face of a plate of thickness t that carries current on that face only."""
    w = 2 * np.pi * f_ghz * 1e9
    gamma = np.sqrt(1j * w * MU0 * sigma)  # (1 + j) / delta
    return gamma / sigma / np.tanh(gamma * t_mm * 1e-3)


def solve(board, f_ghz, order=2, stretch=5.0, h=None, margin=3.0, tol=1e-4, max_snapshots=40, checks=4, threads=2, verbose=True, max_dofs=260000, inverse="sparsecholesky"):
    """Z(f) of the ports, shape (nf, n, n). f_ghz: the frequencies wanted (also the candidate set of the sweep)."""
    import ngsolve as ng

    ng.SetNumThreads(threads)
    t_start = time.time()
    mesh, info, squash = build(board, stretch, h, margin, verbose)
    ports = board.get("ports", [])
    zs = levels(board)
    names = [layer["name"] for layer in board["layers"]]
    materials = sorted(set(mesh.GetMaterials()))
    domain = "|".join(m for m in materials if m != "metal")
    sheets = sorted({b for b in mesh.GetBoundaries() if b.startswith("sheet")})
    fes = ng.HCurl(mesh, order=order, complex=True, dirichlet="pec", definedon=mesh.Materials(domain))
    if fes.ndof > max_dofs:
        raise MemoryError(f"{fes.ndof} unknowns exceed max_dofs={max_dofs}: coarsen the mesh (see README)")
    u, v = fes.TnT()
    er, tand, kappa = board["er"], board.get("tand", 0.0), board.get("kappa", 0.0)  # kappa in S/m
    eps = mesh.MaterialCF({m: er * (1 - 1j * tand) for m in materials if m.startswith("fr4")}, default=1.0)
    lossy = mesh.Materials("|".join(m for m in materials if m.startswith("fr4")))
    dx = ng.dx(definedon=mesh.Materials(domain))
    forms = {
        "K": ng.curl(u) * ng.curl(v) * dx,
        "M": eps * u * v * dx,
        "C": (kappa * 1e-3 * Z0) * u * v * ng.dx(definedon=lossy) + 1e-30 * u * v * dx,
    }
    if "outer" in mesh.GetBoundaries():
        forms["C"] = forms["C"] + u.Trace() * v.Trace() * ng.ds("outer")
    if sheets:
        forms["S"] = u.Trace() * v.Trace() * ng.ds("|".join(sheets)) + 1e-30 * u * v * dx
    with ng.TaskManager():
        mats = {}
        for key, form in forms.items():
            a = ng.BilinearForm(fes, symmetric=True)
            a += form
            a.Assemble()
            mats[key] = a
        rhs = []
        for i, port in enumerate(ports):
            lf = ng.LinearForm(fes)
            if port["kind"] == "top":
                _, direction = port_rect(port)
                lf += ng.CF(tuple(d / port["w"] for d in direction)) * v.Trace() * ng.ds(f"port{i}")
            else:
                sign = 1.0 if zs[names.index(port["from"])] > zs[names.index(port["to"])] else -1.0  # from = positive pin
                region = "|".join(m for m in materials if m.endswith(f"_port{i}"))
                if port["kind"] == "gap":
                    lf += ng.CF((0, 0, sign / (port["wx"] * port["wy"]))) * v * ng.dx(definedon=mesh.Materials(region))
                else:
                    lf += ng.CF((0, 0, sign / (2 * np.pi * port["r"]))) * v.Trace() * ng.ds(f"port{i}")
            lf.Assemble()
            rhs.append(lf)
    free = np.flatnonzero(np.array(list(fes.FreeDofs())))
    ndof = len(free)
    B = np.column_stack([lf.vec.FV().NumPy()[free] for lf in rhs]).astype(complex)
    sigma = board.get("sigma")

    def coefficients(f):
        k0 = 2 * np.pi * f / C0
        c = {"K": 1.0, "M": -k0 * k0, "C": 1j * k0}
        if sheets:
            c["S"] = 1j * k0 * Z0 / sheet_impedance(f, sigma, board.get("sheet_t", 0.018))
        return k0, c

    work = mats["K"].mat.CreateMatrix()
    vec_b, vec_x = mats["K"].mat.CreateColVector(), mats["K"].mat.CreateColVector()

    def matvec(key, x):
        vec_x.FV().NumPy()[:] = 0
        vec_x.FV().NumPy()[free] = x
        vec_b.data = mats[key].mat * vec_x
        return vec_b.FV().NumPy()[free].copy()

    def direct(f):
        """Fields of all ports at one frequency (columns, free dofs only)."""
        k0, c = coefficients(f)
        work.AsVector().data = c["K"] * mats["K"].mat.AsVector()
        for key in c:
            if key != "K":
                work.AsVector().data += complex(c[key]) * mats[key].mat.AsVector()
        with ng.TaskManager():
            inv = work.Inverse(fes.FreeDofs(), inverse=inverse)
            out = np.empty((ndof, len(ports)), complex)
            for j, lf in enumerate(rhs):
                vec_b.data = lf.vec
                vec_x.data = inv * vec_b
                out[:, j] = vec_x.FV().NumPy()[free]
        del inv
        return out * (-1j * k0 * Z0)

    def impedance(f, fields):
        return -B.T @ fields

    f_ghz = np.asarray(f_ghz, float)
    rows = np.sort(np.random.default_rng(0).choice(ndof, size=min(ndof, 40000), replace=False))
    rows = np.union1d(rows, np.flatnonzero(np.abs(B).sum(axis=1)))
    picked = [float(f_ghz[0]), float(f_ghz[-1]), float(f_ghz[len(f_ghz) // 2])]
    # Galerkin basis, grown one real vector at a time: Q, Q^T m Q and sampled rows of m Q
    Q = np.empty((ndof, 0))
    red = {key: np.empty((0, 0), complex) for key in mats}
    img = {key: np.empty((len(rows), 0), complex) for key in mats}
    done, t_solve, history = 0, [], []
    while True:
        for f in picked[done:]:
            t0 = time.time()
            fields = direct(f)
            t_solve.append(time.time() - t0)
            for column in np.column_stack((fields.real, fields.imag)).T:
                w = column - Q @ (Q.T @ column)
                w -= Q @ (Q.T @ w)
                norm = np.linalg.norm(w)
                if norm < 1e-9 * np.linalg.norm(column):
                    continue
                w /= norm
                for key in mats:
                    mw = matvec(key, w)
                    side = Q.T @ mw
                    red[key] = np.block([[red[key], side[:, None]], [side[None, :], np.array([[w @ mw]])]])
                    img[key] = np.column_stack((img[key], mw[rows]))
                Q = np.column_stack((Q, w))
        done = len(picked)
        br = Q.T @ B
        zr = np.empty((len(f_ghz), len(ports), len(ports)), complex)
        res = np.empty(len(f_ghz))
        for n, f in enumerate(f_ghz):
            k0, c = coefficients(f)
            y = np.linalg.solve(sum(c[key] * red[key] for key in c), -1j * k0 * Z0 * br)
            zr[n] = -br.T @ y
            r = sum(c[key] * (img[key] @ y) for key in c) + 1j * k0 * Z0 * B[rows]
            res[n] = np.linalg.norm(r) / np.linalg.norm(k0 * Z0 * B[rows])
        worst = int(np.argmax(res))
        history.append((len(picked), float(res[worst]), float(f_ghz[worst])))
        if verbose:
            print(f"  sweep: {len(picked)} snapshots, basis {Q.shape[1]}, worst residual {res[worst]:.2e} at {f_ghz[worst]:.4f} GHz", flush=True)
        if res[worst] < tol or len(picked) >= max_snapshots or f_ghz[worst] in picked:
            break
        picked.append(float(f_ghz[worst]))
    # direct solves at frequencies that are not snapshots
    rng = np.random.default_rng(1)
    pool = [n for n, f in enumerate(f_ghz) if f not in picked]
    test = sorted(rng.choice(pool, size=min(checks, len(pool)), replace=False)) if pool else []
    check = []
    for n in test:
        zd = impedance(f_ghz[n], direct(f_ghz[n]))
        check.append(float(np.max(abs(zr[n] - zd) / np.max(abs(zd)))))
    info |= {
        "order": order,
        "dofs": int(ndof),
        "snapshots": sorted(picked),
        "seconds_per_solve": round(float(np.mean(t_solve)), 1),
        "sweep_residual": float(res.max()),
        "sweep_check_max_rel": max(check) if check else None,
        "sweep_check_at_ghz": [float(f_ghz[n]) for n in test],
        "reciprocity": float(np.max(abs(zr - zr.transpose(0, 2, 1))) / np.max(abs(zr))),
        "seconds": round(time.time() - t_start, 1),
        "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
    }
    if verbose:
        print("solve", {k: info[k] for k in ("order", "dofs", "seconds_per_solve", "sweep_check_max_rel", "seconds", "peak_rss_gb")}, flush=True)
    return zr, info


if __name__ == "__main__":
    # python fem3d.py board.json out.npz [order] [key=value mesh sizes ...]
    board = json.load(open(sys.argv[1]))
    order = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    h = {k: float(x) for k, x in (a.split("=") for a in sys.argv[4:])}
    stretch = h.pop("stretch", 5.0)
    f = np.asarray(board["f_ghz"]) if "f_ghz" in board else np.geomspace(0.05, 6.0, 241)
    z, info = solve(board, f, order=order, stretch=stretch, h=h)
    np.savez(sys.argv[2], f_ghz=f, z=z, info=json.dumps(info))
    print(json.dumps(info))
