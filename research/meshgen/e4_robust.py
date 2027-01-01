"""E4: robustness of the generators on awkward outlines (direct calls, v0.4.0 arguments: seeds and clear).

Outcome per case and generator: ok / exception text, vertices, min and max angle, recovery passes, ms.
Then a fuzz of board-like outlines (unions of boxes minus slots and circles, random contacts).
"""

import multiprocessing as mp
import sys
import time
from math import pi

import numpy as np
import shapely as sh

import lib

MM = 1e-3
NONE = np.empty((0, 2))


def plate(w=30, h=20):
    return sh.box(0, 0, w * MM, h * MM)


def webs(width_um, n=12, r=0.43):
    """A row of holes with webs of the given width between them."""
    p = plate()
    pitch = 2 * r + width_um * 1e-3
    y = 2 + pitch * np.arange(n)
    holes = sh.union_all([sh.Point(15 * MM, v * MM).buffer(r * MM) for v in y if v + r < 19.5])
    return p.difference(holes)


def cases():
    out = {}
    rng = np.random.default_rng(7)
    c2 = np.array([[6.0, 10.0], [24.0, 10.0]]) * MM
    for w in (300, 140, 80, 30, 10, 3, 1):
        out[f"webs {w} um"] = (webs(w), c2)
    out["hole tangent to the rim (touches at one point)"] = (plate().difference(sh.Point(15 * MM, 0.5 * MM).buffer(0.5 * MM)), c2)
    out["hole 1 um inside the rim"] = (plate().difference(sh.Point(15 * MM, 0.501 * MM).buffer(0.5 * MM)), c2)
    out["hole 1 nm inside the rim"] = (plate().difference(sh.Point(15 * MM, 0.500001 * MM).buffer(0.5 * MM)), c2)
    out["hole cutting 1 um through the rim"] = (plate().difference(sh.Point(15 * MM, 0.499 * MM).buffer(0.5 * MM)), c2)
    out["two holes 1 um apart"] = (plate().difference(sh.Point(15 * MM, 10 * MM).buffer(0.5 * MM)).difference(sh.Point(16.001 * MM, 10 * MM).buffer(0.5 * MM)), c2)
    out["two holes touching"] = (plate().difference(sh.Point(15 * MM, 10 * MM).buffer(0.5 * MM)).difference(sh.Point(16.0 * MM, 10 * MM).buffer(0.5 * MM)), c2)
    # Near-coincident ring vertices.
    for eps in (1e-6, 1e-8, 1e-10, 1e-12):
        ring = [(0, 0), (15 * MM, 0), (15 * MM + eps, eps), (30 * MM, 0), (30 * MM, 20 * MM), (0, 20 * MM)]
        out[f"ring vertices {eps:g} m apart"] = (sh.Polygon(ring), c2)
    # Contacts nearly on each other, on a ring vertex, on an edge, just inside an edge.
    for eps in (1e-5, 1e-7, 1e-9, 1e-11):
        out[f"two contacts {eps:g} m apart"] = (plate(), np.array([[6 * MM, 10 * MM], [6 * MM + eps, 10 * MM], [24 * MM, 10 * MM]]))
        out[f"contact {eps:g} m inside an edge"] = (plate(), np.array([[6 * MM, eps], [24 * MM, 10 * MM]]))
        out[f"contact {eps:g} m from a corner"] = (plate(), np.array([[eps, eps], [24 * MM, 10 * MM]]))
    out["contact on an edge"] = (plate(), np.array([[6 * MM, 0.0], [24 * MM, 10 * MM]]))
    out["contact on a ring vertex"] = (plate(), np.array([[0.0, 0.0], [24 * MM, 10 * MM]]))
    # Sharp notches and thin strips.
    for deg in (10, 1, 0.1):
        t = np.tan(np.radians(deg) / 2) * 10 * MM
        notch = sh.Polygon([(15 * MM - t, 0), (15 * MM + t, 0), (15 * MM, 10 * MM)])
        out[f"notch of {deg:g} degrees"] = (plate().difference(notch), c2)
        spike = sh.Polygon([(30 * MM, 10 * MM - t), (40 * MM, 10 * MM), (30 * MM, 10 * MM + t)])
        out[f"spike of {deg:g} degrees"] = (plate().union(spike), c2)
    for w in (100, 10, 1):
        out[f"strip 30 mm x {w} um"] = (sh.box(0, 0, 30 * MM, w * 1e-6), np.array([[1 * MM, w * 0.5e-6], [29 * MM, w * 0.5e-6]]))
        out[f"plates joined by a neck of {w} um x 2 mm"] = (
            sh.union_all([sh.box(0, 0, 14 * MM, 20 * MM), sh.box(16 * MM, 0, 30 * MM, 20 * MM), sh.box(13.9 * MM, 10 * MM, 16.1 * MM, 10 * MM + w * 1e-6)]), c2)
    # Dense arcs: a disc with 720 segments and a ring 50 um wide.
    out["disc with 720 segments"] = (sh.Point(0, 0).buffer(10 * MM, quad_segs=180), np.array([[-5 * MM, 0], [5 * MM, 0]]))
    out["annulus 50 um wide, 256 segments"] = (sh.Point(0, 0).buffer(5 * MM, quad_segs=64).difference(sh.Point(0, 0).buffer(4.95 * MM, quad_segs=64)),
                                                 np.array([[-4.975 * MM, 0], [4.975 * MM, 0]]))
    # Far from the origin: coordinates of 300 mm.
    out["plate at an offset of 300 mm"] = (sh.affinity.translate(webs(140), 300 * MM, 300 * MM), c2 + 300 * MM)
    out["plate at an offset of 10 m"] = (sh.affinity.translate(webs(140), 10.0, 10.0), c2 + 10.0)
    # Collinear ring vertices every 10 um along one edge.
    xs = np.arange(0, 30.0001, 0.01) * MM
    ring = [(x, 0) for x in xs] + [(30 * MM, 20 * MM), (0, 20 * MM)]
    out["3000 collinear ring vertices 10 um apart"] = (sh.Polygon(ring), c2)
    # A comb of 40 fingers of 100 um with 100 um gaps.
    fingers = sh.union_all([sh.box((5 + 0.2 * k) * MM, 10 * MM, (5.1 + 0.2 * k) * MM, 19 * MM) for k in range(40)])
    out["comb of 40 fingers of 100 um"] = (sh.box(0, 0, 30 * MM, 10 * MM).union(fingers), np.array([[6 * MM, 5 * MM], [(5.05 + 0.2 * 20) * MM, 18 * MM]]))
    return out


def generators():
    return {
        "current": lambda log: lib.make(log=log),
        "current+q20": lambda log: lib.with_quality(lib.make(), 20, log=log),
        "hex": lambda log: lib.make("hex", log=log),
        "triangle q30": lambda log: lib.make_triangle(30, log=log),
        "cdt(MPL) q25": lambda log: lib.make_cdt(25, log=log),
        "gmsh 6": lambda log: lib.make_gmsh(6, log=log),
    }


LIMIT = 20.0


def _child(pipe, factory, polygon, contacts, pitch):
    log = []
    clear = np.full(len(contacts), 125e-6)
    began = time.perf_counter()
    try:
        out = factory(log)(polygon, pitch, contacts, NONE, clear)
    except Exception as exc:  # noqa: BLE001
        pipe.send((f"FAIL {type(exc).__name__}: {str(exc)[:60]}", None, time.perf_counter() - began))
        return
    seconds = time.perf_counter() - began
    q = lib.quality(out[0], out[1])
    q = {k: v for k, v in q.items() if k not in ("ang", "area", "min_hist", "max_hist")}
    extra = f" rec {log[-1].get('recovery_passes')}" if "recovery_passes" in log[-1] else ""
    pipe.send((f"ok V {q['vertices']:6d} ang {q['min_angle']:5.1f}-{q['max_angle']:5.1f}{extra}", q, seconds))


def attempt(factory, polygon, contacts, pitch):
    """Run one generator in a forked child: (text, quality or None, seconds)."""
    ctx = mp.get_context("fork")
    here, there = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=_child, args=(there, factory, polygon, contacts, pitch))
    began = time.perf_counter()
    proc.start()
    there.close()
    result = None
    if here.poll(LIMIT):
        try:
            result = here.recv()
        except EOFError:
            result = None
    if result is None:
        alive = proc.is_alive()
        if alive:
            proc.kill()
        proc.join()
        text = f"HANG > {LIMIT:g} s (killed)" if alive else f"CRASH exit code {proc.exitcode}"
        return "FAIL " + text, None, time.perf_counter() - began
    proc.join()
    return result


def fuzz(count, seed=0):
    rng = np.random.default_rng(seed)
    gens = generators()
    fails = {k: [] for k in gens}
    worst = {k: [90.0, 0.0, 0.0, 0, 0] for k in gens}
    pieces = 0
    for n in range(count):
        parts = [sh.box(0, 0, 30 * MM, 20 * MM)]
        for _ in range(rng.integers(0, 4)):
            x, y = rng.uniform(0, 30), rng.uniform(0, 20)
            parts.append(sh.box(x * MM, y * MM, (x + rng.uniform(0.05, 12)) * MM, (y + rng.uniform(0.05, 12)) * MM))
        poly = sh.union_all(parts)
        cuts = []
        for _ in range(rng.integers(0, 6)):
            x, y = rng.uniform(0, 30), rng.uniform(0, 20)
            if rng.random() < 0.5:
                cuts.append(sh.Point(x * MM, y * MM).buffer(rng.choice([0.1, 0.25, 0.46, 1.5]) * MM))
            else:
                w, h = rng.choice([0.05, 0.15, 0.3, 1.0]), rng.uniform(1, 15)
                w, h = (w, h) if rng.random() < 0.5 else (h, w)
                cuts.append(sh.box(x * MM, y * MM, (x + w) * MM, (y + h) * MM))
        # A row of antipads with thin webs in half of the cases.
        if rng.random() < 0.5:
            r, web = rng.choice([0.2, 0.3, 0.43]), rng.choice([0.003, 0.03, 0.08, 0.14, 0.3])
            x0, y0 = rng.uniform(2, 20), rng.uniform(2, 18)
            cuts += [sh.Point((x0 + k * (2 * r + web)) * MM, y0 * MM).buffer(r * MM) for k in range(rng.integers(2, 10))]
        if cuts:
            poly = poly.difference(sh.union_all(cuts))
        for piece in sh.get_parts(poly):
            if piece.area < 1e-8:
                continue
            k = rng.integers(1, 6)
            pts = []
            minx, miny, maxx, maxy = piece.bounds
            while len(pts) < k:
                p = rng.uniform((minx, miny), (maxx, maxy))
                if piece.contains(sh.Point(p)):
                    pts.append(p)
            contacts = np.array(pts)
            # Snap a quarter of the contacts to a 50 um grid, as a via grid does.
            pitch = max(10e-6, min(1.388e-3, np.sqrt(piece.area / 270)))
            pieces += 1
            for name, factory in gens.items():
                text, q, seconds = attempt(factory, piece, contacts, pitch)
                if q is None:
                    fails[name].append((n, text, piece.wkt))
                else:
                    worst[name][0] = min(worst[name][0], q["min_angle"])
                    worst[name][1] = max(worst[name][1], q["max_angle"])
                    worst[name][2] += seconds
                    worst[name][3] += q["vertices"]
                    worst[name][4] = max(worst[name][4], q["vertices"])
    print(f"\nFUZZ {count} boards, {pieces} copper pieces (seed {seed})")
    for name in gens:
        print(f"  {name:14s} failures {len(fails[name]):3d}   worst min angle {worst[name][0]:6.2f}  worst max angle {worst[name][1]:7.2f}  "
              f"vertices total {worst[name][3]:8d} largest {worst[name][4]:7d}  time of the successful calls {worst[name][2]:.1f} s")
        for n, text, wkt in fails[name][:8]:
            print(f"      board {n}: {text}")
    (lib.R / "out" / f"e4_fuzz_fails_seed{seed}.txt").write_text(
        "\n".join(f"{name}\t{n}\t{text}\t{wkt}" for name in gens for n, text, wkt in fails[name]))
    return fails


def main():
    gens = generators()
    if len(sys.argv) > 1 and sys.argv[1] == "fuzz":
        fuzz(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 0)
        return
    print(f"{'case':46s} | " + " | ".join(f"{k:42s}" for k in gens))
    for name, (polygon, contacts) in cases().items():
        pitch = max(10e-6, min(1.388e-3, np.sqrt(polygon.area / 270)))
        cells = []
        for factory in gens.values():
            text, q, seconds = attempt(factory, polygon, contacts, pitch)
            cells.append(f"{text[:34]:34s} {seconds * 1e3:6.0f}ms")
        valid = "" if polygon.is_valid else " (INVALID polygon)"
        print(f"{(name + valid)[:46]:46s} | " + " | ".join(cells), flush=True)


if __name__ == "__main__":
    main()
